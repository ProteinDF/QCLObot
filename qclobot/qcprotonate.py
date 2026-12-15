#!/usr/bin/env python
# -*- coding: utf-8 -*-

import os
import shutil

import proteindf_bridge as bridge

from .taskobject import TaskObject
from .process import Process

import logging
logger = logging.getLogger(__name__)


def find_reduce(reduce_path=None):
    """ return the path of the reduce executable, or None.

    Order: `reduce_path`, the environment variable `QCLOBOT_REDUCE`,
    `$AMBERHOME/bin/reduce`, then `reduce` on PATH.
    """
    candidates = [reduce_path, os.environ.get('QCLOBOT_REDUCE', '')]
    amberhome = os.environ.get('AMBERHOME', '')
    if amberhome:
        candidates.append(os.path.join(amberhome, 'bin', 'reduce'))
    for path in candidates:
        if path and os.path.isfile(path) and os.access(path, os.X_OK):
            return path
    return shutil.which('reduce')


class QcProtonate(TaskObject):
    ''' execute protonate

    >>> tmp_pdb = bridge.Pdb('./data/sample/1AKG.pdb')
    >>> atomgroup = tmp_pdb.get_atomgroup()
    >>> p = QcProtonate(name='protonate_1akg', atomgroup=atomgroup)
    >>> p.protonate()
    USER  MOD reduce.3.24.130724 H: found=0, std=0, add=98, rem=0, adj=4
    ...

    >>> p.protonate_group()
    '''

    BACKENDS = ('reduce', 'bridge')

    def __init__(self, name, backend='reduce', reduce_path=None, his='auto'):
        """ initialize protonate object

        :param str name: task name
        :param str backend: 'reduce' (AmberTools reduce) or 'bridge'
            (ProteinDF_bridge, add_missing_hydrogens)
        :param str reduce_path: path of the reduce executable (backend 'reduce').
            If omitted, find_reduce() decides.
        :param str his: histidine protonation mode for the 'bridge' backend,
            'auto' or 'hip'
        """
        # initialize base object
        super(QcProtonate, self).__init__(name=name)

        # backend
        backend = str(backend)
        if backend not in self.BACKENDS:
            raise ValueError("unknown backend: {} (choose from {})".format(
                backend, ", ".join(self.BACKENDS)))
        self._data['backend'] = backend
        if reduce_path:
            self._data['reduce_path'] = str(reduce_path)
        self._data['his'] = str(his)
        self._AMBERHOME = os.environ.get('AMBERHOME', '')
        if backend == 'reduce':
            self._check_AMBERHOME()

    def _check_AMBERHOME(self):
        if len(self._AMBERHOME) == 0:
            logger.warning("environ parameter, AMBERHOME, looks like empty.")

    ####################################################################
    # property
    ####################################################################
    # backend ----------------------------------------------------------

    def _get_backend(self):
        return self._data.get("backend")
    backend = property(_get_backend)

    # reduce_path ------------------------------------------------------

    def _get_reduce_path(self):
        return self._data.get("reduce_path", "")
    reduce_path = property(_get_reduce_path)

    # his --------------------------------------------------------------

    def _get_his(self):
        return self._data.get("his", "auto")
    his = property(_get_his)

    # model_name -------------------------------------------------------
    def _get_model_name(self):
        return self._data.get("model_name", "model_1")
    model_name = property(_get_model_name)

    ####################################################################
    # method
    ####################################################################

    def find_reduce(self):
        """ see the module-level find_reduce() """
        return find_reduce(self.reduce_path)

    def run(self, output_path=""):
        return_code = -1
        self.cd_workdir()

        if self.backend == 'reduce':
            input_pdbfile = os.path.join(self.work_dir, 'original.pdb')
            self.atomgroup2pdb(self.model, input_pdbfile,
                               model_name=self.model_name)

            out_pdbfile = os.path.join(self.work_dir, 'protonated.pdb')
            return_code = self._run_reduce(input_pdbfile, out_pdbfile)
            if return_code == 0:
                output_atomgroup = self._pdb2brd(out_pdbfile)

                # pickup first model as result
                self.output_model = output_atomgroup.get_group(self.model_name)
        elif self.backend == 'bridge':
            return_code = self._run_bridge()

        if return_code == 0:
            if len(output_path) > 0:
                output_path = os.path.join(self.work_dir, output_path)
                logger.info("output protonated file: {}".format(output_path))
                protein = bridge.AtomGroup()
                protein.set_group("model_1", self.output_model)
                self.atomgroup2file(protein, output_path)

        self.restore_cwd()
        return return_code

    def _run_bridge(self):
        # add_missing_hydrogens() modifies the object in place; work on a copy
        output_model = bridge.AtomGroup(self.model)
        report = output_model.add_missing_hydrogens(his=self.his)
        logger.info("protonate (bridge): {}".format(report))
        self.output_model = output_model
        return 0

    def _pdb2brd(self, pdbfile):
        assert(isinstance(pdbfile, str))

        logger.info('pdb2brd: from {}'.format(pdbfile))
        pdb = bridge.Pdb(pdbfile, mode='amber')
        return pdb.get_atomgroup()

    def _run_reduce(self, in_pdbfile, out_pdbfile):
        assert(isinstance(in_pdbfile, str))
        assert(isinstance(out_pdbfile, str))

        reduce_cmd = self.find_reduce()
        if reduce_cmd is None:
            logger.error("reduce is not found: set `reduce_path`, the environment "
                         "variable QCLOBOT_REDUCE, or put reduce on PATH.")
            return -1

        p = Process()
        cmd = "{} {}".format(reduce_cmd,
                             in_pdbfile)
        p.cmd(cmd)
        return_code = p.commit(out_pdbfile,
                               stdout_through=False,
                               stderr_through=False)

        return return_code

    def protonate_group(self):
        d_atomgroup = self.output_model ^ self.model

        d_path = os.path.join(self.work_dir, 'add_group.brd')
        bridge.save_msgpack(d_atomgroup.get_raw_data(), d_path)

    ####################################################################
    # Archive
    ####################################################################
    def __setstate__(self, state):
        super(QcProtonate, self).__setstate__(state)

        if "backend" in state:
            self._data["backend"] = state["backend"]
        if "reduce_path" in state:
            self._data["reduce_path"] = state["reduce_path"]
        if "his" in state:
            self._data["his"] = state["his"]
        if "model_name" in state:
            self._data["model_name"] = state["model_name"]


if __name__ == '__main__':
    import doctest
    doctest.testmod(optionflags=doctest.ELLIPSIS)
