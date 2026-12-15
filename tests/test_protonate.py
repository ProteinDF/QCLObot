#!/usr/bin/env python
# -*- coding: utf-8 -*-

import unittest
from qclobot.qcprotonate import QcProtonate, find_reduce
from qclobot.utils import get_model
import proteindf_bridge as bridge

def _load_model():
    pdb = bridge.Pdb("./data/sample/4tut.pdb")
    return pdb.get_atomgroup()["model_1"]


class TestProtonate(unittest.TestCase):
    def setUp(self):
        self.model = _load_model()

    @unittest.skipIf(find_reduce() is None, "reduce is not found")
    def test_protonate(self):
        protonate = QcProtonate(name="test_protonate")
        protonate.model = self.model
        retcode = protonate.run()
        self.assertEqual(retcode, 0)

        protonate.protonate_group()

    def test_unknown_backend(self):
        with self.assertRaises(ValueError):
            QcProtonate(name="test_protonate_x", backend="unknown")

    def test_reduce_path(self):
        # an invalid path falls through to the other candidates
        self.assertNotEqual(find_reduce("/nonexistent/reduce"), "/nonexistent/reduce")


class TestProtonateBridge(unittest.TestCase):
    def test_protonate_bridge(self):
        model = _load_model()
        n_before = len(list(model.get_atom_list()))

        protonate = QcProtonate(name="test_protonate_bridge", backend="bridge")
        protonate.model = model
        self.assertEqual(protonate.run(), 0)

        atoms = list(protonate.output_model.get_atom_list())
        hydrogens = [a for a in atoms if a.symbol == "H"]
        heavy = [a for a in atoms if a.symbol != "H"]
        self.assertGreater(len(atoms), n_before)
        self.assertEqual(len(heavy), n_before)
        self.assertGreater(len(hydrogens), 0)

        # every hydrogen sits at a bonded distance from a heavy atom
        for h in hydrogens:
            d = min(h.xyz.distance_from(a.xyz) for a in heavy)
            self.assertTrue(0.85 <= d <= 1.25, "{}: {:.3f}".format(h.path, d))


def test_suite():
    """
    builds the test suite.
    """
    def _suite(test_class):
        return unittest.makeSuite(test_class)

    suite = unittest.TestSuite()
    suite.addTests(_suite(TestProtonate))
    suite.addTests(_suite(TestProtonateBridge))
    return suite


if __name__ == '__main__':
    unittest.main(defaultTest = 'test_suite')
