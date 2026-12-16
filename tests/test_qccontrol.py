#!/usr/bin/env python
# -*- coding: utf-8 -*-

from collections import Counter
import math
import os
import tempfile
import unittest
from unittest import mock

import proteindf_bridge as bridge
import proteindf_tools as pdf

from qclobot.qccontrol import QcControl
from qclobot.qcerror import QcControlError


# Reference C1-H1x geometry in proteindf_bridge.Modeling.add_methyl
_REF_CH_LENGTH = math.sqrt((-0.85617) ** 2 + (-0.58901) ** 2 + (-0.35051) ** 2)
_REF_COS_HC1C2 = -0.35051 / _REF_CH_LENGTH


def _build_mini_peptide_atomgroup():
    """Build a small 3-residue (15-atom) AtomGroup for frame-building tests."""
    root = bridge.AtomGroup()
    model = bridge.AtomGroup(name="model_1")
    chain = bridge.AtomGroup(name="A")

    res1 = bridge.AtomGroup(name="1")
    res1.set_atom("N", bridge.Atom(symbol="N", name="N", position=bridge.Position(0.0, 0.0, 0.0)))
    res1.set_atom("H", bridge.Atom(symbol="H", name="H", position=bridge.Position(-0.5, 0.8, 0.0)))
    res1.set_atom("CA", bridge.Atom(symbol="C", name="CA", position=bridge.Position(1.46, 0.0, 0.0)))
    res1.set_atom("C", bridge.Atom(symbol="C", name="C", position=bridge.Position(2.0, 1.42, 0.0)))
    res1.set_atom("O", bridge.Atom(symbol="O", name="O", position=bridge.Position(1.3, 2.42, 0.0)))

    res2 = bridge.AtomGroup(name="2")
    res2.set_atom("N", bridge.Atom(symbol="N", name="N", position=bridge.Position(3.33, 1.48, 0.0)))
    res2.set_atom("H", bridge.Atom(symbol="H", name="H", position=bridge.Position(3.85, 0.62, 0.0)))
    res2.set_atom("CA", bridge.Atom(symbol="C", name="CA", position=bridge.Position(4.0, 2.77, 0.0)))
    res2.set_atom("C", bridge.Atom(symbol="C", name="C", position=bridge.Position(5.52, 2.65, 0.0)))
    res2.set_atom("O", bridge.Atom(symbol="O", name="O", position=bridge.Position(6.1, 1.57, 0.0)))

    # Proline-like residue: has CD instead of amide H
    res3 = bridge.AtomGroup(name="3")
    res3.set_atom("N", bridge.Atom(symbol="N", name="N", position=bridge.Position(6.1, 3.85, 0.0)))
    res3.set_atom("CD", bridge.Atom(symbol="C", name="CD", position=bridge.Position(5.5, 5.15, 0.0)))
    res3.set_atom("CA", bridge.Atom(symbol="C", name="CA", position=bridge.Position(7.55, 3.9, 0.0)))
    res3.set_atom("C", bridge.Atom(symbol="C", name="C", position=bridge.Position(8.0, 5.3, 0.0)))
    res3.set_atom("O", bridge.Atom(symbol="O", name="O", position=bridge.Position(7.2, 6.2, 0.0)))

    chain["1"] = res1
    chain["2"] = res2
    chain["3"] = res3
    model["A"] = chain
    root["model_1"] = model
    return root


def _distance(pos_a, pos_b):
    dx = pos_a.x - pos_b.x
    dy = pos_a.y - pos_b.y
    dz = pos_a.z - pos_b.z
    return math.sqrt(dx * dx + dy * dy + dz * dz)


def _dot(vec_a, vec_b):
    return vec_a.x * vec_b.x + vec_a.y * vec_b.y + vec_a.z * vec_b.z


class _FrameBuilderTestBase(unittest.TestCase):
    def setUp(self):
        self._orig_cwd = os.getcwd()
        self._tmpdir = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmpdir.cleanup)
        os.chdir(self._tmpdir.name)
        self.addCleanup(os.chdir, self._orig_cwd)

        self.brd_path = os.path.join(self._tmpdir.name, "mini.brd")
        bridge.save_atomgroup(_build_mini_peptide_atomgroup(), self.brd_path)

        patcher = mock.patch(
            "qclobot.qcframe.pdf.get_default_pdfparam",
            side_effect=lambda: pdf.PdfParam(),
        )
        patcher.start()
        self.addCleanup(patcher.stop)

    def _run_scenario(self, tasks):
        scenario = {"tasks": tasks}
        yml_path = os.path.join(self._tmpdir.name, "scenario.yml")
        bridge.save_yaml(scenario, yml_path)
        ctrl = QcControl()
        ctrl.run(yml_path)
        return ctrl


class TestAddCH3(_FrameBuilderTestBase):
    def test_add_ch3_atom_count_elements_and_geometry(self):
        ctrl = self._run_scenario([
            {"name": "default", "brd_file": self.brd_path, "basis_set": "DZVP2"},
            {
                "name": "frame_ch3",
                "fragments": [
                    {
                        "name": "cap_ch3",
                        "add_CH3": True,
                        "displacement": "/model_1/A/1/CA",
                        "root": "/model_1/A/1/C",
                    }
                ],
            },
        ])

        frame = ctrl.get_frame("frame_ch3")
        self.assertTrue(frame["cap_ch3"].margin)

        atoms = frame.frame_molecule.get_atom_list()
        self.assertEqual(len(atoms), 4)
        self.assertEqual(Counter(a.symbol for a in atoms), Counter({"C": 1, "H": 3}))

        c_atoms = [a for a in atoms if a.symbol == "C"]
        h_atoms = [a for a in atoms if a.symbol == "H"]
        pos_disp = bridge.Position(1.46, 0.0, 0.0)
        pos_root = bridge.Position(2.0, 1.42, 0.0)

        self.assertAlmostEqual(_distance(c_atoms[0].xyz, pos_disp), 0.0, places=5)

        vec_c1_c2 = pos_root - pos_disp
        len_c1_c2 = _distance(pos_root, pos_disp)
        for h_atom in h_atoms:
            ch_len = _distance(h_atom.xyz, pos_disp)
            self.assertAlmostEqual(ch_len, _REF_CH_LENGTH, places=3)

            vec_c1_h = h_atom.xyz - pos_disp
            cos_angle = _dot(vec_c1_h, vec_c1_c2) / (ch_len * len_c1_c2)
            self.assertLess(cos_angle, 0.0)
            self.assertAlmostEqual(cos_angle, _REF_COS_HC1C2, places=3)

        # The three hydrogens form an equilateral triangle
        hh_dists = [
            _distance(h_atoms[0].xyz, h_atoms[1].xyz),
            _distance(h_atoms[1].xyz, h_atoms[2].xyz),
            _distance(h_atoms[2].xyz, h_atoms[0].xyz),
        ]
        self.assertAlmostEqual(hh_dists[0], hh_dists[1], places=3)
        self.assertAlmostEqual(hh_dists[1], hh_dists[2], places=3)

    def test_add_ch3_reversed_root_and_displacement(self):
        ctrl = self._run_scenario([
            {"name": "default", "brd_file": self.brd_path, "basis_set": "DZVP2"},
            {
                "name": "frame_ch3_rev",
                "fragments": [
                    {
                        "name": "cap_ch3",
                        "add_CH3": True,
                        "displacement": "/model_1/A/1/C",
                        "root": "/model_1/A/1/CA",
                    }
                ],
            },
        ])

        frame = ctrl.get_frame("frame_ch3_rev")
        atoms = frame.frame_molecule.get_atom_list()
        self.assertEqual(len(atoms), 4)
        self.assertEqual(Counter(a.symbol for a in atoms), Counter({"C": 1, "H": 3}))

        c_atom = [a for a in atoms if a.symbol == "C"][0]
        h_atoms = [a for a in atoms if a.symbol == "H"]
        pos_disp = bridge.Position(2.0, 1.42, 0.0)
        pos_root = bridge.Position(1.46, 0.0, 0.0)

        self.assertAlmostEqual(_distance(c_atom.xyz, pos_disp), 0.0, places=5)
        vec_c1_c2 = pos_root - pos_disp
        for h_atom in h_atoms:
            self.assertLess(_dot(h_atom.xyz - pos_disp, vec_c1_c2), 0.0)

    def test_add_ch3_missing_displacement_raises_error(self):
        with self.assertLogs("qclobot.qccontrol", level="CRITICAL"):
            with self.assertRaises(QcControlError):
                self._run_scenario([
                    {"name": "default", "brd_file": self.brd_path, "basis_set": "DZVP2"},
                    {
                        "name": "frame_bad_disp",
                        "fragments": [
                            {
                                "name": "cap_ch3",
                                "add_CH3": True,
                                "displacement": "/model_1/A/1/NONEXISTENT",
                                "root": "/model_1/A/1/C",
                            }
                        ],
                    },
                ])

    def test_add_ch3_missing_root_raises_error(self):
        with self.assertLogs("qclobot.qccontrol", level="CRITICAL"):
            with self.assertRaises(QcControlError):
                self._run_scenario([
                    {"name": "default", "brd_file": self.brd_path, "basis_set": "DZVP2"},
                    {
                        "name": "frame_bad_root",
                        "fragments": [
                            {
                                "name": "cap_ch3",
                                "add_CH3": True,
                                "displacement": "/model_1/A/1/CA",
                                "root": "/model_1/A/1/NONEXISTENT",
                            }
                        ],
                    },
                ])


class TestAddAceAndNme(_FrameBuilderTestBase):
    def test_add_ace_elements_and_count(self):
        ctrl = self._run_scenario([
            {"name": "default", "brd_file": self.brd_path, "basis_set": "DZVP2"},
            {
                "name": "frame_ace",
                "fragments": [
                    {
                        "name": "ace_1",
                        "add_ACE": True,
                        "brd_select": "/model_1/A/1/",
                    }
                ],
            },
        ])

        frame = ctrl.get_frame("frame_ace")
        self.assertTrue(frame["ace_1"].margin)

        atoms = frame.frame_molecule.get_atom_list()
        self.assertEqual(len(atoms), 6)
        self.assertEqual(Counter(a.symbol for a in atoms), Counter({"C": 2, "O": 1, "H": 3}))

        pos_ca = bridge.Position(1.46, 0.0, 0.0)
        h_atoms = [a for a in atoms if a.symbol == "H"]
        for h_atom in h_atoms:
            self.assertAlmostEqual(_distance(h_atom.xyz, pos_ca), _REF_CH_LENGTH, places=3)

    def test_add_nme_elements_and_count(self):
        ctrl = self._run_scenario([
            {"name": "default", "brd_file": self.brd_path, "basis_set": "DZVP2"},
            {
                "name": "frame_nme",
                "fragments": [
                    {
                        "name": "nme_2",
                        "add_NME": True,
                        "brd_select": "/model_1/A/2/",
                    }
                ],
            },
        ])

        frame = ctrl.get_frame("frame_nme")
        self.assertTrue(frame["nme_2"].margin)

        atoms = frame.frame_molecule.get_atom_list()
        self.assertEqual(len(atoms), 6)
        self.assertEqual(Counter(a.symbol for a in atoms), Counter({"C": 1, "N": 1, "H": 4}))

    def test_add_nme_proline_uses_cd_as_h(self):
        ctrl = self._run_scenario([
            {"name": "default", "brd_file": self.brd_path, "basis_set": "DZVP2"},
            {
                "name": "frame_nme_pro",
                "fragments": [
                    {
                        "name": "nme_3",
                        "add_NME": True,
                        "brd_select": "/model_1/A/3/",
                    }
                ],
            },
        ])

        frame = ctrl.get_frame("frame_nme_pro")
        atoms = frame.frame_molecule.get_atom_list()
        self.assertEqual(len(atoms), 6)
        self.assertEqual(Counter(a.symbol for a in atoms), Counter({"C": 1, "N": 1, "H": 4}))

        pos_cd = bridge.Position(5.5, 5.15, 0.0)
        h_atoms = [a for a in atoms if a.symbol == "H"]
        self.assertTrue(any(_distance(h.xyz, pos_cd) < 1e-5 for h in h_atoms))


class TestAtomlist(_FrameBuilderTestBase):
    def test_atomlist_four_elements(self):
        ctrl = self._run_scenario([
            {"name": "default", "brd_file": self.brd_path, "basis_set": "DZVP2"},
            {
                "name": "frame_water",
                "fragments": [
                    {
                        "name": "wat",
                        "atomlist": [
                            ["O", 0.0, 0.0, 0.0],
                            ["H", 0.0, 0.757, 0.586],
                            ["H", 0.0, -0.757, 0.586],
                        ],
                    }
                ],
            },
        ])

        frame = ctrl.get_frame("frame_water")
        atoms = frame.frame_molecule.get_atom_list()
        self.assertEqual(len(atoms), 3)
        self.assertEqual(Counter(a.symbol for a in atoms), Counter({"O": 1, "H": 2}))

        self.assertEqual(atoms[0].symbol, "O")
        self.assertAlmostEqual(atoms[0].xyz.x, 0.0)
        self.assertAlmostEqual(atoms[0].xyz.y, 0.0)
        self.assertAlmostEqual(atoms[0].xyz.z, 0.0)
        self.assertAlmostEqual(atoms[0].charge, 0.0)

        self.assertEqual(atoms[1].symbol, "H")
        self.assertAlmostEqual(atoms[1].xyz.y, 0.757)
        self.assertAlmostEqual(atoms[1].xyz.z, 0.586)
        self.assertAlmostEqual(atoms[1].charge, 0.0)

    def test_atomlist_five_elements_with_charges_and_dummy_x(self):
        ctrl = self._run_scenario([
            {"name": "default", "brd_file": self.brd_path, "basis_set": "DZVP2"},
            {
                "name": "frame_charges",
                "fragments": [
                    {
                        "name": "charges",
                        "atomlist": [
                            ["X", 1.0, 2.0, 3.0, -0.5],
                            ["X", -1.0, 0.5, 2.5, 0.75],
                            ["Na", 0.0, 0.0, 5.0, 1.0],
                        ],
                    }
                ],
            },
        ])

        frame = ctrl.get_frame("frame_charges")
        atoms = frame.frame_molecule.get_atom_list()
        self.assertEqual(len(atoms), 3)
        self.assertEqual(Counter(a.symbol for a in atoms), Counter({"X": 2, "Na": 1}))

        expected = [
            ("X", (1.0, 2.0, 3.0), -0.5),
            ("X", (-1.0, 0.5, 2.5), 0.75),
            ("Na", (0.0, 0.0, 5.0), 1.0),
        ]
        for atom, (sym, (x, y, z), charge) in zip(atoms, expected):
            self.assertEqual(atom.symbol, sym)
            self.assertAlmostEqual(atom.xyz.x, x)
            self.assertAlmostEqual(atom.xyz.y, y)
            self.assertAlmostEqual(atom.xyz.z, z)
            self.assertAlmostEqual(atom.charge, charge)

    def test_atomlist_mixed_four_and_five_elements(self):
        ctrl = self._run_scenario([
            {"name": "default", "brd_file": self.brd_path, "basis_set": "DZVP2"},
            {
                "name": "frame_mixed",
                "fragments": [
                    {
                        "name": "mixed",
                        "atomlist": [
                            ["O", 0.0, 0.0, 0.0],
                            ["X", 2.0, 0.0, 0.0, -1.0],
                        ],
                    }
                ],
            },
        ])

        frame = ctrl.get_frame("frame_mixed")
        atoms = frame.frame_molecule.get_atom_list()
        self.assertEqual(len(atoms), 2)
        self.assertEqual(Counter(a.symbol for a in atoms), Counter({"O": 1, "X": 1}))
        self.assertAlmostEqual(atoms[0].charge, 0.0)
        self.assertAlmostEqual(atoms[1].charge, -1.0)

    def test_atomlist_invalid_element_count_raises_error(self):
        invalid_lines = [
            ["H", 0.0, 0.0],
            ["X", 1.0, 2.0, 3.0, -1.0, 99.0],
            "H 0.0 0.0",
        ]
        for bad_line in invalid_lines:
            with self.subTest(bad_line=bad_line):
                with self.assertRaises(QcControlError) as ctx:
                    self._run_scenario([
                        {"name": "default", "brd_file": self.brd_path, "basis_set": "DZVP2"},
                        {
                            "name": "frame_invalid",
                            "fragments": [
                                {
                                    "name": "bad_list",
                                    "atomlist": [
                                        ["O", 0.0, 0.0, 0.0],
                                        bad_line,
                                    ],
                                }
                            ],
                        },
                    ])
                expected_in_err = str(bad_line.split() if isinstance(bad_line, str) else bad_line)
                self.assertIn(expected_in_err, str(ctx.exception))

    def test_atomlist_invalid_item_type_raises_error(self):
        for bad_item in [123, {"symbol": "O"}]:
            with self.subTest(bad_item=bad_item):
                with self.assertRaises(QcControlError) as ctx:
                    self._run_scenario([
                        {"name": "default", "brd_file": self.brd_path, "basis_set": "DZVP2"},
                        {
                            "name": "frame_invalid_item",
                            "fragments": [
                                {
                                    "name": "bad_item",
                                    "atomlist": [bad_item],
                                }
                            ],
                        },
                    ])
                self.assertIn(str(bad_item), str(ctx.exception))

    def test_atomlist_not_list_raises_error(self):
        for bad_atomlist in ["O 0.0 0.0 0.0", {"O": [0.0, 0.0, 0.0]}, 123]:
            with self.subTest(bad_atomlist=bad_atomlist):
                with self.assertRaises(QcControlError) as ctx:
                    self._run_scenario([
                        {"name": "default", "brd_file": self.brd_path, "basis_set": "DZVP2"},
                        {
                            "name": "frame_not_list",
                            "fragments": [
                                {
                                    "name": "not_list",
                                    "atomlist": bad_atomlist,
                                }
                            ],
                        },
                    ])
                self.assertIn(str(bad_atomlist), str(ctx.exception))

    def test_atomlist_string_four_elements(self):
        ctrl = self._run_scenario([
            {"name": "default", "brd_file": self.brd_path, "basis_set": "DZVP2"},
            {
                "name": "frame_water_str",
                "fragments": [
                    {
                        "name": "wat",
                        "atomlist": [
                            "O 0.0 0.0 0.0",
                            "H 0.0 0.757 0.586",
                            "H 0.0 -0.757 0.586",
                        ],
                    }
                ],
            },
        ])

        frame = ctrl.get_frame("frame_water_str")
        atoms = frame.frame_molecule.get_atom_list()
        self.assertEqual(len(atoms), 3)
        self.assertEqual(Counter(a.symbol for a in atoms), Counter({"O": 1, "H": 2}))

        expected = [
            ("O", (0.0, 0.0, 0.0), 0.0),
            ("H", (0.0, 0.757, 0.586), 0.0),
            ("H", (0.0, -0.757, 0.586), 0.0),
        ]
        for atom, (sym, (x, y, z), charge) in zip(atoms, expected):
            self.assertEqual(atom.symbol, sym)
            self.assertAlmostEqual(atom.xyz.x, x)
            self.assertAlmostEqual(atom.xyz.y, y)
            self.assertAlmostEqual(atom.xyz.z, z)
            self.assertAlmostEqual(atom.charge, charge)

    def test_atomlist_string_five_elements_with_charges_and_dummy_x(self):
        ctrl = self._run_scenario([
            {"name": "default", "brd_file": self.brd_path, "basis_set": "DZVP2"},
            {
                "name": "frame_charges_str",
                "fragments": [
                    {
                        "name": "charges",
                        "atomlist": [
                            "X 1.0 2.0 3.0 -0.5",
                            "X -1.0 0.5 2.5 0.75",
                            "Na 0.0 0.0 5.0 1.0",
                        ],
                    }
                ],
            },
        ])

        frame = ctrl.get_frame("frame_charges_str")
        atoms = frame.frame_molecule.get_atom_list()
        self.assertEqual(len(atoms), 3)
        self.assertEqual(Counter(a.symbol for a in atoms), Counter({"X": 2, "Na": 1}))

        expected = [
            ("X", (1.0, 2.0, 3.0), -0.5),
            ("X", (-1.0, 0.5, 2.5), 0.75),
            ("Na", (0.0, 0.0, 5.0), 1.0),
        ]
        for atom, (sym, (x, y, z), charge) in zip(atoms, expected):
            self.assertEqual(atom.symbol, sym)
            self.assertAlmostEqual(atom.xyz.x, x)
            self.assertAlmostEqual(atom.xyz.y, y)
            self.assertAlmostEqual(atom.xyz.z, z)
            self.assertAlmostEqual(atom.charge, charge)


class TestBrdSelect(_FrameBuilderTestBase):
    def test_brd_select_path_and_except_single_atom(self):
        ctrl = self._run_scenario([
            {"name": "default", "brd_file": self.brd_path, "basis_set": "DZVP2"},
            {
                "name": "frame_except_o",
                "fragments": [
                    {
                        "name": "res1_no_o",
                        "brd_select": {
                            "path": "/model_1/A/1/",
                            "except": "/model_1/A/1/O",
                        },
                    }
                ],
            },
        ])

        frame = ctrl.get_frame("frame_except_o")
        atoms = frame.frame_molecule.get_atom_list()
        self.assertEqual(len(atoms), 4)
        self.assertEqual(Counter(a.symbol for a in atoms), Counter({"N": 1, "H": 1, "C": 2}))
        self.assertNotIn("O", [a.symbol for a in atoms])

    def test_brd_select_path_and_except_wildcard(self):
        ctrl = self._run_scenario([
            {"name": "default", "brd_file": self.brd_path, "basis_set": "DZVP2"},
            {
                "name": "frame_except_c",
                "fragments": [
                    {
                        "name": "res1_no_c",
                        "brd_select": {
                            "path": "/model_1/A/1/",
                            "except": "/model_1/A/1/C*",
                        },
                    }
                ],
            },
        ])

        frame = ctrl.get_frame("frame_except_c")
        atoms = frame.frame_molecule.get_atom_list()
        self.assertEqual(len(atoms), 3)
        self.assertEqual(Counter(a.symbol for a in atoms), Counter({"N": 1, "H": 1, "O": 1}))
        self.assertNotIn("C", [a.symbol for a in atoms])

    def test_brd_select_path_without_except(self):
        ctrl = self._run_scenario([
            {"name": "default", "brd_file": self.brd_path, "basis_set": "DZVP2"},
            {
                "name": "frame_all_res1",
                "fragments": [
                    {
                        "name": "res1",
                        "brd_select": {"path": "/model_1/A/1/"},
                    }
                ],
            },
        ])

        frame = ctrl.get_frame("frame_all_res1")
        atoms = frame.frame_molecule.get_atom_list()
        self.assertEqual(len(atoms), 5)
        self.assertEqual(Counter(a.symbol for a in atoms), Counter({"N": 1, "H": 1, "C": 2, "O": 1}))

    def test_brd_select_dict_missing_path_raises_error(self):
        with self.assertRaises(QcControlError):
            self._run_scenario([
                {"name": "default", "brd_file": self.brd_path, "basis_set": "DZVP2"},
                {
                    "name": "frame_no_path",
                    "fragments": [
                        {
                            "name": "bad",
                            "brd_select": {"except": "/model_1/A/1/O"},
                        }
                    ],
                },
            ])

    def test_frame_combines_brd_select_caps_and_atomlist_in_order(self):
        ctrl = self._run_scenario([
            {"name": "default", "brd_file": self.brd_path, "basis_set": "DZVP2"},
            {
                "name": "frame_combined",
                "fragments": [
                    {
                        "name": "core",
                        "brd_select": {
                            "path": "/model_1/A/2/",
                            "except": "/model_1/A/2/O",
                        },
                    },
                    {
                        "name": "ace_cap",
                        "add_ACE": True,
                        "brd_select": "/model_1/A/1/",
                    },
                    {
                        "name": "nme_cap",
                        "add_NME": True,
                        "brd_select": "/model_1/A/3/",
                    },
                    {
                        "name": "env_charge",
                        "atomlist": [
                            ["X", 10.0, 0.0, 0.0, -0.25],
                        ],
                    },
                ],
            },
        ])

        frame = ctrl.get_frame("frame_combined")
        atoms = frame.frame_molecule.get_atom_list()
        # 4 (core without O) + 6 (ACE) + 6 (NME) + 1 (X) = 17
        self.assertEqual(len(atoms), 17)
        self.assertEqual(
            Counter(a.symbol for a in atoms),
            Counter({"C": 5, "N": 2, "O": 1, "H": 8, "X": 1}),
        )
        # Last atom comes from the last fragment (env_charge)
        self.assertEqual(atoms[-1].symbol, "X")
        self.assertAlmostEqual(atoms[-1].charge, -0.25)


if __name__ == "__main__":
    unittest.main()
