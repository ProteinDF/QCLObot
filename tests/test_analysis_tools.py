#!/usr/bin/env python
# -*- coding: utf-8 -*-

import contextlib
import importlib.util
import io
import os
import sys
import tempfile
import unittest
from unittest import mock

import proteindf_bridge as bridge
import qclobot as qclo
from qclobot.qcatom import QcAtom

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPTS_DIR = os.path.join(REPO_ROOT, "scripts")


def _load_script_module(module_name, script_filename):
    script_path = os.path.join(SCRIPTS_DIR, script_filename)
    spec = importlib.util.spec_from_file_location(module_name, script_path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _make_vector(values):
    vtr = bridge.Vector(len(values))
    for i, val in enumerate(values):
        vtr.set(i, val)
    return vtr


def _make_sample_frame_dir(tmpdir, name="sample_frame", is_finished_scf=False, nested=False):
    frame_dir = os.path.join(tmpdir, name)
    frame = qclo.QcFrame(frame_dir)

    frg1 = qclo.QcFragment(name="frag1")
    h1 = QcAtom("H")
    h1.xyz = bridge.Position(0.0, 0.0, 0.0)
    h1.basisset = "O-DZVP.H"

    h2 = QcAtom("H")
    h2.xyz = bridge.Position(0.0, 0.0, 0.74)
    h2.basisset = "O-DZVP.H"

    if nested:
        sub1 = qclo.QcFragment(name="sub1")
        sub1.set_atom("H1", h1)
        frg1.set_group("sub1", sub1)
        frg1.set_atom("H2", h2)
    else:
        frg1.set_atom("H1", h1)
        frg1.set_atom("H2", h2)

    frg2 = qclo.QcFragment(name="frag2")
    c1 = QcAtom("C")
    c1.xyz = bridge.Position(2.0, 0.0, 0.0)
    c1.basisset = "O-DZVP.C"
    frg2.set_atom("C1", c1)

    frame["frag1"] = frg1
    frame["frag2"] = frg2
    frame.is_finished_scf = is_finished_scf
    frame.save()
    return frame_dir


def _run_cli(module, argv):
    stdout_buf = io.StringIO()
    stderr_buf = io.StringIO()
    with mock.patch.object(sys, "argv", argv), \
            contextlib.redirect_stdout(stdout_buf), \
            contextlib.redirect_stderr(stderr_buf):
        module.main()
    return stdout_buf.getvalue(), stderr_buf.getvalue()


class TestQcFrameCheckConv(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cli = _load_script_module("qc_frame_checkconv_cli", "qc-frame-checkconv.py")

    def test_stdout_outputs_population_difference(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            frame_dir = _make_sample_frame_dir(tmpdir, is_finished_scf=True)

            def fake_pop(self_frame, dry_run=False, iteration=-1):
                if iteration == 0:
                    return _make_vector([0.8, 0.9, 6.3])
                return _make_vector([1.1, 0.7, 6.2])

            with mock.patch.object(qclo.QcFrame, "pop", autospec=True, side_effect=fake_pop) as mock_pop:
                stdout, _ = _run_cli(self.cli, ["qc-frame-checkconv.py", frame_dir])

            self.assertEqual(mock_pop.call_count, 2)
            self.assertEqual(mock_pop.call_args_list[0][1]["iteration"], 0)
            self.assertEqual(mock_pop.call_args_list[1][1]["iteration"], -1)

            expected = bridge.AtomGroup(qclo.QcFrame(frame_dir).frame_molecule)
            expected.assign_charges(_make_vector([0.3, -0.2, -0.1]))
            self.assertEqual(stdout, "{}\n".format(expected))
            self.assertIn("frag1", stdout)
            self.assertIn("frag2", stdout)
            self.assertIn("H", stdout)
            self.assertIn("C", stdout)

    def test_output_brd_writes_population_difference(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            frame_dir = _make_sample_frame_dir(tmpdir, is_finished_scf=True)
            out_path = os.path.join(tmpdir, "diff.brd")

            def fake_pop(self_frame, dry_run=False, iteration=-1):
                if iteration == 0:
                    return _make_vector([0.8, 0.9, 6.3])
                return _make_vector([1.1, 0.7, 6.2])

            with mock.patch.object(qclo.QcFrame, "pop", autospec=True, side_effect=fake_pop):
                stdout, _ = _run_cli(
                    self.cli,
                    ["qc-frame-checkconv.py", "-v", "-o", out_path, frame_dir],
                )

            self.assertIn("frame: {}".format(frame_dir), stdout)
            self.assertIn("output brd file: {}".format(out_path), stdout)
            self.assertTrue(os.path.isfile(out_path))

            loaded = bridge.load_atomgroup(out_path)
            atoms = loaded.get_atom_list()
            self.assertEqual([a.symbol for a in atoms], ["H", "H", "C"])
            for atom, expected_charge in zip(atoms, [0.3, -0.2, -0.1]):
                self.assertAlmostEqual(atom.charge, expected_charge, places=5)

    def test_nonexistent_directory_prints_message(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            missing_dir = os.path.join(tmpdir, "missing_frame")
            stdout, _ = _run_cli(self.cli, ["qc-frame-checkconv.py", missing_dir])
        self.assertEqual(stdout, "{} is not directory.\n".format(missing_dir))

    def test_missing_argument_exits_with_error(self):
        with self.assertRaises(SystemExit) as cm:
            _run_cli(self.cli, ["qc-frame-checkconv.py"])
        self.assertNotEqual(cm.exception.code, 0)


class TestQcInfoFrame(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cli = _load_script_module("qc_info_frame_cli", "qc-info-frame.py")

    def test_unfinished_scf_outputs_frame_ao_and_scf_false(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            frame_dir = _make_sample_frame_dir(tmpdir, is_finished_scf=False)
            stdout, _ = _run_cli(self.cli, ["qc-info-frame.py", frame_dir])

        lines = stdout.splitlines()
        self.assertEqual(
            lines,
            [
                "frame: {}".format(frame_dir),
                "AOs: 18",
                "SCF: False",
            ],
        )

    def test_finished_scf_outputs_molecule_with_charges(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            frame_dir = _make_sample_frame_dir(tmpdir, is_finished_scf=True)
            pop_values = [0.9, 1.1, 6.0]

            with mock.patch.object(
                qclo.QcFrame,
                "pop",
                autospec=True,
                return_value=_make_vector(pop_values),
            ) as mock_pop:
                stdout, _ = _run_cli(self.cli, ["qc-info-frame.py", frame_dir])

            mock_pop.assert_called_once()
            expected_mol = qclo.QcFrame(frame_dir).frame_molecule
            self.cli.assign_charges(expected_mol, _make_vector(pop_values))
            expected_output = "frame: {}\nAOs: 18\nSCF: True\n{}\n".format(
                frame_dir, expected_mol
            )
            self.assertEqual(stdout, expected_output)
            self.assertIn("frag1", stdout)
            self.assertIn("frag2", stdout)

    def test_assign_charges_updates_atom_charges(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            frame_dir = _make_sample_frame_dir(tmpdir)
            mol = qclo.QcFrame(frame_dir).frame_molecule
            next_idx = self.cli.assign_charges(mol, _make_vector([0.9, 1.1, 6.0]))

        self.assertEqual(next_idx, 3)
        atoms = mol.get_atom_list()
        for atom, expected_charge in zip(atoms, [0.9, 1.1, 6.0]):
            self.assertAlmostEqual(atom.charge, expected_charge, places=5)

    def test_nonexistent_directory_prints_message_and_exits_with_error(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            missing_dir = os.path.join(tmpdir, "missing_frame")
            stdout_buf = io.StringIO()
            stderr_buf = io.StringIO()
            with mock.patch.object(self.cli.qclo, "QcFrame") as mock_frame, \
                    mock.patch.object(sys, "argv", ["qc-info-frame.py", missing_dir]), \
                    contextlib.redirect_stdout(stdout_buf), \
                    contextlib.redirect_stderr(stderr_buf), \
                    self.assertRaises(SystemExit) as cm:
                self.cli.main()

        self.assertNotEqual(cm.exception.code, 0)
        self.assertIn("{} is not directory.".format(missing_dir), stdout_buf.getvalue())
        self.assertEqual(stderr_buf.getvalue(), "")
        mock_frame.assert_not_called()

    def test_missing_argument_exits_with_error(self):
        with self.assertRaises(SystemExit) as cm:
            _run_cli(self.cli, ["qc-info-frame.py"])
        self.assertNotEqual(cm.exception.code, 0)


class TestQcFrameOrb(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cli = _load_script_module("qc_frame_orb_cli", "qc-frame-orb.py")

    def test_outputs_orbital_list_and_indexed_lines(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            frame_dir = _make_sample_frame_dir(tmpdir)
            stdout, _ = _run_cli(self.cli, ["qc-frame-orb.py", "-v", frame_dir])

        lines = stdout.splitlines()
        self.assertEqual(lines[0], "frame: {}".format(frame_dir))
        self.assertEqual(lines[1], "<class 'list'> 18")

        orb_lines = lines[2:]
        self.assertEqual(len(orb_lines), 18)
        for i, line in enumerate(orb_lines, start=1):
            self.assertTrue(
                line.startswith("{:>5}: ".format(i)),
                "unexpected orbital index prefix: {}".format(line),
            )
        for line in orb_lines[:4]:
            self.assertIn("O-DZVP.H", line)
        for line in orb_lines[4:]:
            self.assertIn("O-DZVP.C", line)

    def test_nonexistent_directory_produces_no_output(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            missing_dir = os.path.join(tmpdir, "missing_frame")
            with mock.patch.object(self.cli.qclo, "QcFrame") as mock_frame:
                stdout, _ = _run_cli(self.cli, ["qc-frame-orb.py", missing_dir])
        self.assertEqual(stdout, "")
        mock_frame.assert_not_called()

    def test_missing_argument_exits_with_error(self):
        with self.assertRaises(SystemExit) as cm:
            _run_cli(self.cli, ["qc-frame-orb.py"])
        self.assertNotEqual(cm.exception.code, 0)


class TestQcFrameMolecule(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cli = _load_script_module("qc_frame_molecule_cli", "qc-frame-molecule.py")

    def test_without_output_path_prints_to_stdout(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            frame_dir = _make_sample_frame_dir(tmpdir)
            stdout, _ = _run_cli(self.cli, ["qc-frame-molecule.py", frame_dir])
            expected = bridge.AtomGroup(qclo.QcFrame(frame_dir).frame_molecule)

        self.assertEqual(stdout, "{}\n".format(expected))
        self.assertIn("frag1", stdout)
        self.assertIn("frag2", stdout)
        self.assertIn("H", stdout)
        self.assertIn("C", stdout)

    def test_output_option_writes_brd_file(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            frame_dir = _make_sample_frame_dir(tmpdir)
            out_path = os.path.join(tmpdir, "molecule.brd")
            stdout, _ = _run_cli(
                self.cli,
                ["qc-frame-molecule.py", "-o", out_path, frame_dir],
            )
            self.assertEqual(stdout, "")
            self.assertTrue(os.path.isfile(out_path))

            loaded = bridge.load_atomgroup(out_path)
            group_names = [name for name, _ in loaded.groups()]
            self.assertEqual(group_names, ["frag1", "frag2"])
            self.assertEqual([a.symbol for a in loaded.get_atom_list()], ["H", "H", "C"])

    def test_reference_option_restructures_atom_order(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            frame_dir = _make_sample_frame_dir(tmpdir)
            ref_path = os.path.join(tmpdir, "reference.brd")
            out_path = os.path.join(tmpdir, "restructured.brd")

            ref = bridge.AtomGroup()
            model1 = bridge.AtomGroup()
            chain_a = bridge.AtomGroup()
            c1 = bridge.Atom()
            c1.symbol = "C"
            c1.xyz = bridge.Position(2.0, 0.0, 0.0)
            chain_a.set_atom("C1", c1)
            model1.set_group("A", chain_a)

            chain_b = bridge.AtomGroup()
            h1 = bridge.Atom()
            h1.symbol = "H"
            h1.xyz = bridge.Position(0.0, 0.0, 0.0)
            chain_b.set_atom("H1", h1)
            h2 = bridge.Atom()
            h2.symbol = "H"
            h2.xyz = bridge.Position(0.0, 0.0, 0.74)
            chain_b.set_atom("H2", h2)
            model1.set_group("B", chain_b)
            ref.set_group("model_1", model1)

            bridge.save_atomgroup(ref, ref_path)

            stdout, _ = _run_cli(
                self.cli,
                ["qc-frame-molecule.py", "-r", ref_path, "-o", out_path, frame_dir],
            )
            self.assertEqual(stdout, "")
            self.assertTrue(os.path.isfile(out_path))

            loaded = bridge.load_atomgroup(out_path)
            top_group_names = [name for name, _ in loaded.groups()]
            self.assertEqual(top_group_names, ["model_1"])
            model = loaded["model_1"]
            self.assertIn("A", [name for name, _ in model.groups()])
            self.assertIn("B", [name for name, _ in model.groups()])
            self.assertEqual([a.symbol for a in model["A"].get_atom_list()], ["C"])
            self.assertEqual([a.symbol for a in model["B"].get_atom_list()], ["H", "H"])
            atoms = loaded.get_atom_list()
            self.assertEqual([a.symbol for a in atoms], ["C", "H", "H"])
            self.assertLess(atoms[0].xyz.distance_from(bridge.Position(2.0, 0.0, 0.0)), 1.0e-5)
            self.assertLess(atoms[1].xyz.distance_from(bridge.Position(0.0, 0.0, 0.0)), 1.0e-5)
            self.assertLess(atoms[2].xyz.distance_from(bridge.Position(0.0, 0.0, 0.74)), 1.0e-5)

    def test_calc_charges_option_assigns_population(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            frame_dir = _make_sample_frame_dir(tmpdir, is_finished_scf=True)
            out_path = os.path.join(tmpdir, "charged.brd")
            pop_values = [0.9, 1.1, 6.0]

            with mock.patch.object(
                qclo.QcFrame,
                "pop",
                autospec=True,
                return_value=_make_vector(pop_values),
            ) as mock_pop:
                _run_cli(
                    self.cli,
                    ["qc-frame-molecule.py", "-c", "-o", out_path, frame_dir],
                )

            mock_pop.assert_called_once()
            self.assertEqual(mock_pop.call_args[1]["iteration"], -1)

            loaded = bridge.load_atomgroup(out_path)
            atoms = loaded.get_atom_list()
            for atom, expected_charge in zip(atoms, pop_values):
                self.assertAlmostEqual(atom.charge, expected_charge, places=5)

    def test_nonexistent_directory_prints_message(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            missing_dir = os.path.join(tmpdir, "missing_frame")
            stdout, _ = _run_cli(self.cli, ["qc-frame-molecule.py", missing_dir])
        self.assertEqual(stdout, "{} is not directory.\n".format(missing_dir))

    def test_missing_argument_exits_with_error(self):
        with self.assertRaises(SystemExit) as cm:
            _run_cli(self.cli, ["qc-frame-molecule.py"])
        self.assertNotEqual(cm.exception.code, 0)


class TestQcFrameAtomList(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cli = _load_script_module("qc_frame_atomlist_cli", "_qc-frame-atomlist.py")

    def test_without_output_path_prints_flattened_fragments(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            frame_dir = _make_sample_frame_dir(tmpdir, nested=True)
            stdout, _ = _run_cli(self.cli, ["_qc-frame-atomlist.py", frame_dir])

            expected = bridge.AtomGroup()
            frame = qclo.QcFrame(frame_dir)
            for idx, (_, fragment) in enumerate(frame.fragments()):
                subgrp = bridge.AtomGroup()
                for atom_idx, atom in enumerate(self.cli.get_fragment_atoms(fragment)):
                    subgrp.set_atom(atom_idx, atom)
                expected.set_group(idx, subgrp)

        self.assertEqual(stdout, "{}\n".format(expected))
        self.assertIn("H", stdout)
        self.assertIn("C", stdout)

    def test_output_option_writes_msgpack_file(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            frame_dir = _make_sample_frame_dir(tmpdir, nested=True)
            out_path = os.path.join(tmpdir, "atomlist.mpac")
            stdout, _ = _run_cli(
                self.cli,
                ["_qc-frame-atomlist.py", "-v", "-o", out_path, frame_dir],
            )

            self.assertIn("frame: {}".format(frame_dir), stdout)
            self.assertIn("output bridge file: {}".format(out_path), stdout)
            self.assertTrue(os.path.isfile(out_path))

            raw = bridge.load_msgpack(out_path)
            loaded = bridge.AtomGroup(raw)
            groups = list(loaded.groups())
            self.assertEqual(len(groups), 2)
            self.assertEqual([a.symbol for a in groups[0][1].get_atom_list()], ["H", "H"])
            self.assertEqual([a.symbol for a in groups[1][1].get_atom_list()], ["C"])

    def test_get_fragment_atoms_flattens_nested_subfragments(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            frame_dir = _make_sample_frame_dir(tmpdir, nested=True)
            frame = qclo.QcFrame(frame_dir)
            frg1 = frame["frag1"]
            atoms = self.cli.get_fragment_atoms(frg1)

        self.assertEqual(len(atoms), 2)
        self.assertEqual([a.symbol for a in atoms], ["H", "H"])

    def test_nonexistent_directory_writes_stderr_and_exits_with_error(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            missing_dir = os.path.join(tmpdir, "missing_frame")
            stdout_buf = io.StringIO()
            stderr_buf = io.StringIO()
            with mock.patch.object(self.cli.qclo, "QcFrame") as mock_frame, \
                    mock.patch.object(sys, "argv", ["_qc-frame-atomlist.py", missing_dir]), \
                    contextlib.redirect_stdout(stdout_buf), \
                    contextlib.redirect_stderr(stderr_buf), \
                    self.assertRaises(SystemExit) as cm:
                self.cli.main()

        self.assertNotEqual(cm.exception.code, 0)
        self.assertEqual(stdout_buf.getvalue(), "")
        self.assertEqual(stderr_buf.getvalue(), "not found: {}\n".format(missing_dir))
        mock_frame.assert_not_called()

    def test_missing_argument_exits_with_error(self):
        with self.assertRaises(SystemExit) as cm:
            _run_cli(self.cli, ["_qc-frame-atomlist.py"])
        self.assertNotEqual(cm.exception.code, 0)


if __name__ == "__main__":
    unittest.main()
