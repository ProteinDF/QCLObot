#!/usr/bin/env python
# -*- coding: utf-8 -*-

import contextlib
import importlib.util
import io
import logging
import os
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

import proteindf_bridge as bridge

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPTS_DIR = os.path.join(REPO_ROOT, "scripts")

_SMALL_PDB_WITH_WATER = "\n".join([
    "ATOM      1  N   GLY A   1       0.000   0.000   0.000  1.00  1.00           N  ",
    "ATOM      2  CA  GLY A   1       1.458   0.000   0.000  1.00  1.00           C  ",
    "ATOM      3  C   GLY A   1       2.009   1.420   0.000  1.00  1.00           C  ",
    "ATOM      4  O   GLY A   1       1.251   2.390   0.000  1.00  1.00           O  ",
    "HETATM    5  O   HOH A 101       5.000   0.000   0.000  1.00  1.00           O  ",
    "HETATM    6  O   WAT A 102       6.000   0.000   0.000  1.00  1.00           O  ",
    "END",
]) + "\n"

_SMALL_PDB_GLY_ONLY = "\n".join([
    "ATOM      1  N   GLY A   1       0.000   0.000   0.000  1.00  1.00           N  ",
    "ATOM      2  CA  GLY A   1       1.458   0.000   0.000  1.00  1.00           C  ",
    "ATOM      3  C   GLY A   1       2.009   1.420   0.000  1.00  1.00           C  ",
    "ATOM      4  O   GLY A   1       1.251   2.390   0.000  1.00  1.00           O  ",
    "END",
]) + "\n"


def _load_script_module(module_name, script_filename):
    script_path = os.path.join(SCRIPTS_DIR, script_filename)
    spec = importlib.util.spec_from_file_location(module_name, script_path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _run_cli(module, argv):
    stdout_buf = io.StringIO()
    stderr_buf = io.StringIO()
    with mock.patch.object(sys, "argv", argv), \
            contextlib.redirect_stdout(stdout_buf), \
            contextlib.redirect_stderr(stderr_buf):
        module.main()
    return stdout_buf.getvalue(), stderr_buf.getvalue()


def _build_two_atom_model(n_charge=0.0, ca_charge=0.0):
    model = bridge.AtomGroup(name="model_1")
    chain = bridge.AtomGroup(name="A")
    res = bridge.AtomGroup(name="GLY")

    atom_n = bridge.Atom(
        symbol="N",
        name="N",
        position=bridge.Position(0.0, 0.0, 0.0),
    )
    atom_n.charge = n_charge

    atom_ca = bridge.Atom(
        symbol="C",
        name="CA",
        position=bridge.Position(1.458, 0.0, 0.0),
    )
    atom_ca.charge = ca_charge

    res.set_atom("N", atom_n)
    res.set_atom("CA", atom_ca)
    chain.set_group("1", res)
    model.set_group("A", chain)
    return model


def _write_two_atom_brd(tmpdir, filename="input.brd"):
    root = bridge.AtomGroup()
    root.set_group("model_1", _build_two_atom_model())
    brd_path = os.path.join(tmpdir, filename)
    bridge.save_msgpack(root.get_raw_data(), brd_path)
    return brd_path


def _write_pdb_as_brd(tmpdir, pdb_contents, pdb_name="mini.pdb", brd_name="mini.brd"):
    pdb_path = os.path.join(tmpdir, pdb_name)
    with open(pdb_path, "w") as fout:
        fout.write(pdb_contents)
    pdb = bridge.Pdb(pdb_path)
    atomgroup = pdb.get_atomgroup()
    brd_path = os.path.join(tmpdir, brd_name)
    bridge.save_msgpack(atomgroup.get_raw_data(), brd_path)
    return brd_path, atomgroup


class TestRespCharge(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cli = _load_script_module("resp_charge_cli", "resp-charge.py")

    def test_applies_charges_and_writes_output_brd(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            input_brd = _write_two_atom_brd(tmpdir, "input.brd")
            output_brd = os.path.join(tmpdir, "charged.brd")
            created_instances = []

            class FakeAmberObject(object):
                def __init__(self, name=""):
                    self.name = name
                    self.model = None
                    self.output_model = None
                    self.charge_called = False
                    created_instances.append(self)

                def charge(self):
                    self.charge_called = True
                    self.output_model = _build_two_atom_model(
                        n_charge=-0.4157,
                        ca_charge=0.4157,
                    )

            with mock.patch.object(self.cli.qclo, "AmberObject", FakeAmberObject):
                stdout, _ = _run_cli(
                    self.cli,
                    ["resp-charge.py", input_brd, "-o", output_brd],
                )

            self.assertEqual(stdout, "")
            self.assertEqual(len(created_instances), 1)
            amber = created_instances[0]
            self.assertEqual(amber.name, "QM-charge")
            self.assertTrue(amber.charge_called)
            self.assertEqual(amber.model.get_number_of_all_atoms(), 2)

            self.assertTrue(os.path.isfile(output_brd))
            loaded = bridge.AtomGroup(bridge.load_msgpack(output_brd))
            loaded_model = loaded.get_group("model_1")
            self.assertEqual(loaded_model.get_number_of_all_atoms(), 2)

            res = loaded_model.get_group("A").get_group("1")
            atoms_by_name = {atm.name: atm for _, atm in res.atoms()}
            self.assertAlmostEqual(atoms_by_name["N"].charge, -0.4157, places=5)
            self.assertAlmostEqual(atoms_by_name["CA"].charge, 0.4157, places=5)
            self.assertLess(
                atoms_by_name["CA"].xyz.distance_from(bridge.Position(1.458, 0.0, 0.0)),
                1.0e-5,
            )

    def test_verbose_flag_prints_reading_and_writing_paths(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            input_brd = _write_two_atom_brd(tmpdir, "input.brd")
            output_brd = os.path.join(tmpdir, "charged.brd")

            class FakeAmberObject(object):
                def __init__(self, name=""):
                    self.name = name
                    self.model = None
                    self.output_model = None

                def charge(self):
                    self.output_model = _build_two_atom_model(
                        n_charge=-0.25,
                        ca_charge=0.25,
                    )

            with mock.patch.object(self.cli.qclo, "AmberObject", FakeAmberObject):
                stdout, _ = _run_cli(
                    self.cli,
                    ["resp-charge.py", input_brd, "-o", output_brd, "-v"],
                )

            self.assertIn("reading: {}".format(input_brd), stdout)
            self.assertIn("writing: {}".format(output_brd), stdout)
            self.assertTrue(os.path.isfile(output_brd))

    def test_without_output_option_prints_charged_atomgroup_to_stdout(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            input_brd = _write_two_atom_brd(tmpdir, "input.brd")
            charged_model = _build_two_atom_model(
                n_charge=-0.4157,
                ca_charge=0.4157,
            )

            class FakeAmberObject(object):
                def __init__(self, name=""):
                    self.name = name
                    self.model = None
                    self.output_model = None

                def charge(self):
                    self.output_model = charged_model

            with mock.patch.object(self.cli.qclo, "AmberObject", FakeAmberObject), \
                    mock.patch.object(self.cli.bridge, "save_msgpack") as mock_save:
                stdout, _ = _run_cli(self.cli, ["resp-charge.py", input_brd])

            expected = bridge.AtomGroup()
            expected.set_group("model_1", charged_model)
            self.assertEqual(stdout, "{}\n".format(expected))
            mock_save.assert_not_called()
            self.assertEqual(os.listdir(tmpdir), ["input.brd"])

    def test_missing_file_argument_exits_with_error(self):
        with self.assertRaises(SystemExit) as cm:
            _run_cli(self.cli, ["resp-charge.py"])
        self.assertNotEqual(cm.exception.code, 0)

    def test_nonexistent_input_file_raises_error(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            missing_brd = os.path.join(tmpdir, "does_not_exist.brd")
            output_brd = os.path.join(tmpdir, "out.brd")
            with self.assertRaises(OSError):
                _run_cli(self.cli, ["resp-charge.py", missing_brd, "-o", output_brd])


class TestRemoveWat(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cli = _load_script_module("remove_wat_cli", "remove_wat.py")

    def test_removes_hoh_and_wat_and_writes_output_brd(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            input_brd, initial_ag = _write_pdb_as_brd(
                tmpdir, _SMALL_PDB_WITH_WATER, "with_wat.pdb", "with_wat.brd"
            )
            self.assertEqual(initial_ag.get_number_of_all_atoms(), 6)

            output_brd = os.path.join(tmpdir, "no_wat.brd")
            # scripts/remove_wat.py references `brdige` (typo for `bridge`);
            # inject it via patch so water removal behavior can be verified
            # without modifying the script under test.
            with mock.patch.object(self.cli, "brdige", bridge, create=True):
                stdout, _ = _run_cli(
                    self.cli,
                    ["remove_wat.py", input_brd, "-o", output_brd, "-v"],
                )

            self.assertIn("reading: {}".format(input_brd), stdout)
            self.assertIn("writing: {}".format(output_brd), stdout)
            self.assertTrue(os.path.isfile(output_brd))

            loaded = bridge.load_atomgroup(output_brd)
            self.assertEqual(loaded.get_number_of_all_atoms(), 4)

            chain_a = loaded.get_group("model_1").get_group("A")
            remaining_res_names = [res.name for _, res in chain_a.groups()]
            self.assertEqual(remaining_res_names, ["GLY"])

            gly_res = list(chain_a.groups())[0][1]
            atom_names = {atm.name.strip() for _, atm in gly_res.atoms()}
            self.assertEqual(atom_names, {"N", "CA", "C", "O"})
            ca_atoms = [atm for _, atm in gly_res.atoms() if atm.name.strip() == "CA"]
            self.assertEqual(len(ca_atoms), 1)
            self.assertLess(
                ca_atoms[0].xyz.distance_from(bridge.Position(1.458, 0.0, 0.0)),
                1.0e-3,
            )

    def test_without_output_option_prints_filtered_atomgroup_to_stdout(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            input_brd, initial_ag = _write_pdb_as_brd(
                tmpdir, _SMALL_PDB_WITH_WATER, "with_wat.pdb", "with_wat.brd"
            )
            with mock.patch.object(self.cli, "brdige", bridge, create=True):
                stdout, _ = _run_cli(self.cli, ["remove_wat.py", input_brd])

            expected = bridge.AtomGroup(initial_ag)
            expected ^= expected.select(bridge.Select_Name("HOH"))
            expected ^= expected.select(bridge.Select_Name("WAT"))
            self.assertEqual(stdout, "{}\n".format(expected))
            self.assertIn("CA", stdout)
            self.assertNotIn("HOH", stdout)
            self.assertNotIn("WAT", stdout)

    def test_remove_wat_helper_removes_hoh_and_wat_groups(self):
        root = bridge.AtomGroup()
        gly = bridge.AtomGroup(name="GLY")
        gly.set_atom("N", bridge.Atom(symbol="N", name="N", position=bridge.Position(0.0, 0.0, 0.0)))
        hoh = bridge.AtomGroup(name="HOH")
        hoh.set_atom("O", bridge.Atom(symbol="O", name="O", position=bridge.Position(5.0, 0.0, 0.0)))
        wat = bridge.AtomGroup(name="WAT")
        wat.set_atom("O", bridge.Atom(symbol="O", name="O", position=bridge.Position(6.0, 0.0, 0.0)))

        root.set_group("GLY", gly)
        root.set_group("HOH", hoh)
        root.set_group("WAT", wat)

        stdout_buf = io.StringIO()
        with mock.patch.object(self.cli, "brdige", bridge, create=True), \
                contextlib.redirect_stdout(stdout_buf):
            filtered = self.cli.remove_wat(root)

        self.assertEqual(filtered.get_number_of_all_atoms(), 1)
        group_keys = [key for key, _ in filtered.groups()]
        self.assertEqual(group_keys, ["GLY"])

    def test_missing_file_argument_exits_with_error(self):
        with self.assertRaises(SystemExit) as cm:
            _run_cli(self.cli, ["remove_wat.py"])
        self.assertNotEqual(cm.exception.code, 0)

    def test_nonexistent_input_file_raises_error(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            missing_brd = os.path.join(tmpdir, "does_not_exist.brd")
            output_brd = os.path.join(tmpdir, "out.brd")
            with mock.patch.object(self.cli, "brdige", bridge, create=True):
                with self.assertRaises(OSError):
                    _run_cli(self.cli, ["remove_wat.py", missing_brd, "-o", output_brd])


class TestRelaxProtein(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cli = _load_script_module("relax_protein_cli", "relax_protein.py")

    def test_main_dispatches_step1_step2_step3(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            input_brd = _write_two_atom_brd(tmpdir, "input.brd")
            log_path = os.path.join(tmpdir, "relax_test.log")

            for step in (1, 2, 3):
                with self.subTest(step=step):
                    mock_relax_instance = mock.MagicMock()
                    with mock.patch.object(self.cli, "setup_logging") as mock_setup_logging, \
                            mock.patch.object(
                                self.cli, "Relax", return_value=mock_relax_instance
                            ) as mock_relax_cls:
                        stdout, _ = _run_cli(
                            self.cli,
                            [
                                "relax_protein.py",
                                input_brd,
                                str(step),
                                "-l",
                                log_path,
                                "-v",
                                "-d",
                            ],
                        )

                    mock_setup_logging.assert_called_once_with(log_path, True)
                    mock_relax_cls.assert_called_once()
                    passed_models = mock_relax_cls.call_args[0][0]
                    self.assertEqual(passed_models.get_number_of_all_atoms(), 2)

                    self.assertEqual(mock_relax_instance.step1.call_count, 1 if step == 1 else 0)
                    self.assertEqual(mock_relax_instance.step2.call_count, 1 if step == 2 else 0)
                    self.assertEqual(mock_relax_instance.step3.call_count, 1 if step == 3 else 0)

                    self.assertIn("reading: {}".format(input_brd), stdout)
                    self.assertIn("finish", stdout)

    def test_setup_logging_configures_default_and_debug_levels(self):
        fake_root_logger = mock.MagicMock()
        with mock.patch.object(self.cli.logging, "basicConfig") as mock_basic_config, \
                mock.patch.object(self.cli.logging, "getLogger", return_value=fake_root_logger):
            self.cli.setup_logging("", is_debug=False)

        mock_basic_config.assert_called_once()
        kwargs = mock_basic_config.call_args[1]
        self.assertEqual(kwargs["filename"], "relax.log")
        self.assertEqual(kwargs["level"], logging.INFO)
        fake_root_logger.addHandler.assert_called_once()

        fake_root_logger_debug = mock.MagicMock()
        with mock.patch.object(self.cli.logging, "basicConfig") as mock_basic_config_dbg, \
                mock.patch.object(self.cli.logging, "getLogger", return_value=fake_root_logger_debug):
            self.cli.setup_logging("custom.log", is_debug=True)

        kwargs_dbg = mock_basic_config_dbg.call_args[1]
        self.assertEqual(kwargs_dbg["filename"], "custom.log")
        self.assertEqual(kwargs_dbg["level"], logging.DEBUG)
        fake_root_logger_debug.addHandler.assert_called_once()

    def test_relax_init_and_pre_command_helpers(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            _, atomgroup = _write_pdb_as_brd(
                tmpdir, _SMALL_PDB_GLY_ONLY, "gly.pdb", "gly.brd"
            )

            with mock.patch.object(self.cli.Relax, "_prepare") as mock_prepare:
                relax = self.cli.Relax(atomgroup)

            mock_prepare.assert_called_once()
            self.assertEqual(relax._num_of_models, 1)
            self.assertEqual(relax._model_name, "model_1")
            self.assertEqual(relax._num_of_chains, 1)
            self.assertEqual(relax._model.get_number_of_all_atoms(), 4)

            leaprc_lines = relax._get_leaprc_source_lines()
            self.assertIn("source leaprc.protein.ff14SB\n", leaprc_lines)
            self.assertIn("source leaprc.water.tip3p\n", leaprc_lines)
            self.assertIn("source leaprc.gaff\n", leaprc_lines)

            relax._ligands = ["LIG"]
            ambparam_str = relax._get_load_ambparam_str()
            self.assertEqual(
                ambparam_str,
                "loadAmberParams LIG.frcmod\nloadAmberPrep LIG.prep\n",
            )

            out_pdb = os.path.join(tmpdir, "md1_input.pdb")
            relax._save_pdb(out_pdb)
            self.assertTrue(os.path.isfile(out_pdb))
            with open(out_pdb, "r") as fin:
                pdb_text = fin.read()
            self.assertIn("GLY", pdb_text)
            self.assertIn("CA", pdb_text)

            fake_proc = mock.MagicMock()
            fake_proc.communicate.return_value = (b"ok", b"")
            fake_proc.returncode = 0
            with mock.patch.object(
                self.cli.subprocess, "Popen", return_value=fake_proc
            ) as mock_popen:
                relax._do_leap("leap_md1.in")

            mock_popen.assert_called_once_with(
                ["tleap", "-s", "-f", "leap_md1.in"],
                stdin=subprocess.PIPE,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )

    def test_main_invalid_step_raises_runtime_error(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            input_brd = _write_two_atom_brd(tmpdir, "input.brd")
            with mock.patch.object(self.cli, "setup_logging"), \
                    mock.patch.object(self.cli, "Relax"):
                with self.assertRaises(RuntimeError):
                    _run_cli(self.cli, ["relax_protein.py", input_brd, "4"])

    def test_main_non_integer_step_exits_with_error(self):
        with self.assertRaises(SystemExit) as cm:
            _run_cli(self.cli, ["relax_protein.py", "input.brd", "invalid"])
        self.assertNotEqual(cm.exception.code, 0)

    def test_main_missing_arguments_exits_with_error(self):
        with self.assertRaises(SystemExit) as cm:
            _run_cli(self.cli, ["relax_protein.py"])
        self.assertNotEqual(cm.exception.code, 0)

    def test_main_nonexistent_input_file_raises_error(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            missing_brd = os.path.join(tmpdir, "does_not_exist.brd")
            with mock.patch.object(self.cli, "setup_logging"):
                with self.assertRaises(OSError):
                    _run_cli(self.cli, ["relax_protein.py", missing_brd, "1"])


if __name__ == "__main__":
    unittest.main()
