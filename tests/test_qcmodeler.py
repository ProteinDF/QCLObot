#!/usr/bin/env python
# -*- coding: utf-8 -*-

import contextlib
import importlib.util
import io
import os
import subprocess
import sys
import tempfile
import unittest
from unittest import mock
import cProfile
from pstats import Stats

from qclobot.qcmodeler import QcModeler
from qclobot.qcprotonate import find_reduce
import proteindf_bridge as bridge

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MODELER_SCRIPT = os.path.join(REPO_ROOT, "scripts", "QCLObot_modeler.py")


def _load_modeler_cli_module():
    spec = importlib.util.spec_from_file_location(
        "qclobot_modeler_cli", MODELER_SCRIPT
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

def _has_tleap():
    amberhome = os.environ.get("AMBERHOME", "")
    if not amberhome:
        return False
    tleap_path = os.path.join(amberhome, "bin", "tleap")
    return os.path.isfile(tleap_path) and os.access(tleap_path, os.X_OK)


use_profiler = False

class TestQcModeler(unittest.TestCase):
    def setUp(self):
        if use_profiler:
            self.pr = cProfile.Profile()
            self.pr.enable()

    def tearDown(self):
        if use_profiler:
            p = Stats (self.pr)
            p.strip_dirs()
            p.sort_stats ('cumtime')
            p.print_stats()

    @unittest.skipIf(find_reduce() is None, "reduce is not found")
    @unittest.skipUnless(_has_tleap(), "tleap ($AMBERHOME/bin/tleap) is not found")
    def test_run(self):
        pr = cProfile.Profile()
        pr.enable()

        modeler = QcModeler()
        modeler.run("./data/sample/modeler.yml")

        pr.disable()
        with tempfile.TemporaryDirectory() as tmpdir:
            pr.dump_stats(os.path.join(tmpdir, "test_modeler.profile"))


class TestQcModelerTaskDispatch(unittest.TestCase):
    def setUp(self):
        self.modeler = QcModeler()

    def test_dispatch_protonate(self):
        sentinel = object()
        args = {"src": "in.pdb"}
        with mock.patch.object(
            self.modeler, "_run_protonate", return_value=sentinel
        ) as m:
            self.modeler._run_task_cmd({"name": "p1", "protonate": args})
        m.assert_called_once_with("p1", args)
        self.assertIs(self.modeler.global_tasks["p1"], sentinel)

    def test_dispatch_remove_wat(self):
        sentinel = object()
        args = {"reference": "p1"}
        with mock.patch.object(
            self.modeler, "_run_remove_wat", return_value=sentinel
        ) as m:
            self.modeler._run_task_cmd({"name": "rw1", "remove_wat": args})
        m.assert_called_once_with("rw1", args)
        self.assertIs(self.modeler.global_tasks["rw1"], sentinel)

    def test_dispatch_neutralize(self):
        sentinel = object()
        args = {"reference": "rw1"}
        with mock.patch.object(
            self.modeler, "_run_neutralize", return_value=sentinel
        ) as m:
            self.modeler._run_task_cmd({"name": "n1", "neutralize": args})
        m.assert_called_once_with("n1", args)
        self.assertIs(self.modeler.global_tasks["n1"], sentinel)

    def test_dispatch_opt(self):
        sentinel = object()
        args = {"reference": "n1"}
        with mock.patch.object(
            self.modeler, "_run_opt", return_value=sentinel
        ) as m:
            self.modeler._run_task_cmd({"name": "o1", "opt": args})
        m.assert_called_once_with("o1", args)
        self.assertIs(self.modeler.global_tasks["o1"], sentinel)

    def test_dispatch_md(self):
        sentinel = object()
        args = {"reference": "o1", "steps": 10}
        with mock.patch.object(
            self.modeler, "_run_md", return_value=sentinel
        ) as m:
            self.modeler._run_task_cmd({"name": "m1", "md": args})
        m.assert_called_once_with("m1", args)
        self.assertIs(self.modeler.global_tasks["m1"], sentinel)

    def test_dispatch_unknown_task_logs_warning(self):
        with self.assertLogs("qclobot.qcmodeler", level="WARNING") as cm:
            self.modeler._run_task_cmd({"name": "u1", "unknown_cmd": {}})
        self.assertTrue(
            any("not found task command" in msg and "unknown_cmd" in msg for msg in cm.output)
        )
        self.assertNotIn("u1", self.modeler.global_tasks)

    def test_opt_and_md_call_amber_setup(self):
        mock_amber = mock.MagicMock()
        args_opt = {"reference": "n1", "dest": "opt.pdb"}
        with mock.patch.object(
            self.modeler, "_run_amber_setup", return_value=mock_amber
        ) as m_setup:
            result = self.modeler._run_opt("o1", args_opt)
        m_setup.assert_called_once_with("o1", args_opt)
        mock_amber.opt.assert_called_once_with()
        mock_amber.write_output_model.assert_called_once_with("opt.pdb")
        self.assertIs(result, mock_amber)

        mock_amber_md = mock.MagicMock()
        args_md = {"reference": "o1", "steps": 50, "dt": 0.001}
        with mock.patch.object(
            self.modeler, "_run_amber_setup", return_value=mock_amber_md
        ) as m_setup:
            result = self.modeler._run_md("m1", args_md)
        m_setup.assert_called_once_with("m1", args_md)
        mock_amber_md.md.assert_called_once_with(steps=50, dt=0.001)
        mock_amber_md.write_output_model.assert_not_called()
        self.assertIs(result, mock_amber_md)

    def test_amber_setup_solvation_and_belly_mask(self):
        dummy_model = object()
        args = {
            "reference": "n1",
            "solvation": {"method": "box", "model": "TIP3PBOX"},
            "belly_mask": ["Water", "IONS"],
        }
        with mock.patch("qclobot.qcmodeler.AmberObject") as mock_amber_cls, \
                mock.patch.object(
                    self.modeler, "_get_input_model", return_value=dummy_model
                ) as mock_get_input:
            amber = self.modeler._run_amber_setup("a1", args)
        mock_amber_cls.assert_called_once_with(name="a1")
        mock_get_input.assert_called_once_with(args)
        self.assertIs(amber.model, dummy_model)
        self.assertEqual(amber.solvation_method, "box")
        self.assertEqual(amber.solvation_model, "TIP3PBOX")
        self.assertTrue(amber.use_belly)
        self.assertTrue(amber.bellymask_WAT)
        self.assertTrue(amber.bellymask_ions)


class TestQcModelerInputModel(unittest.TestCase):
    def setUp(self):
        self.modeler = QcModeler()

    def test_get_reference_task_existing(self):
        task_obj = mock.MagicMock()
        self.modeler.global_tasks["task1"] = task_obj
        self.assertIs(self.modeler._get_reference_task("task1"), task_obj)

    def test_get_reference_task_missing_raises(self):
        with self.assertLogs("qclobot.qcmodeler", level="CRITICAL") as cm:
            with self.assertRaises(RuntimeError):
                self.modeler._get_reference_task("nonexistent")
        self.assertTrue(
            any("unknown task name" in msg and "nonexistent" in msg for msg in cm.output)
        )

    def test_get_input_model_from_reference(self):
        dummy_model = object()
        ref_task = mock.MagicMock()
        ref_task.output_model = dummy_model
        self.modeler.global_tasks["prev"] = ref_task

        with mock.patch.object(bridge.Format, "is_protein", return_value=True):
            result = self.modeler._get_input_model({"reference": "prev"})
        self.assertIs(result, dummy_model)

    def test_get_input_model_from_missing_reference_raises(self):
        with self.assertLogs("qclobot.qcmodeler", level="CRITICAL"):
            with self.assertRaises(RuntimeError):
                self.modeler._get_input_model({"reference": "missing"})

    def test_get_input_model_from_src_protein(self):
        dummy_protein = object()
        with mock.patch(
            "qclobot.qcmodeler.file2atomgroup", return_value=dummy_protein
        ) as mock_load, \
                mock.patch.object(bridge.Format, "is_models", return_value=False), \
                mock.patch.object(bridge.Format, "is_protein", return_value=True):
            result = self.modeler._get_input_model({"src": "input.pdb"})
        mock_load.assert_called_once_with("input.pdb")
        self.assertIs(result, dummy_protein)

    def test_get_input_model_from_src_models_picks_first(self):
        first_model = object()
        dummy_models = mock.MagicMock()
        dummy_models.get_number_of_groups.return_value = 2
        dummy_models.groups.return_value = [
            ("model_1", first_model),
            ("model_2", object()),
        ]
        dummy_models.get_group.return_value = first_model

        with mock.patch(
            "qclobot.qcmodeler.file2atomgroup", return_value=dummy_models
        ) as mock_load, \
                mock.patch.object(bridge.Format, "is_models", return_value=True), \
                mock.patch.object(bridge.Format, "is_protein", return_value=True):
            result = self.modeler._get_input_model({"src": "multi.pdb"})
        mock_load.assert_called_once_with("multi.pdb")
        dummy_models.get_group.assert_called_once_with("model_1")
        self.assertIs(result, first_model)

    def test_get_input_model_src_none_raises(self):
        with self.assertLogs("qclobot.qcmodeler", level="CRITICAL"):
            with self.assertRaises(RuntimeError):
                self.modeler._get_input_model({"src": None})

    def test_get_input_model_without_src_or_reference_raises(self):
        with self.assertLogs("qclobot.qcmodeler", level="CRITICAL"), \
                mock.patch.object(bridge.Format, "is_protein", return_value=False):
            with self.assertRaises(AssertionError):
                self.modeler._get_input_model({})


class TestQcModelerTaskArgs(unittest.TestCase):
    def setUp(self):
        self.modeler = QcModeler()

    def test_run_protonate_defaults(self):
        dummy_input = object()
        dummy_output = object()
        mock_prot = mock.MagicMock()
        mock_prot.output_model = dummy_output

        args = {"src": "in.pdb"}
        with mock.patch("qclobot.qcmodeler.QcProtonate", return_value=mock_prot) as mock_cls, \
                mock.patch.object(
                    self.modeler, "_get_input_model", return_value=dummy_input
                ) as mock_get_input, \
                mock.patch.object(bridge.Format, "is_protein", return_value=True):
            result = self.modeler._run_protonate("prot_default", args)

        mock_cls.assert_called_once_with(
            name="prot_default",
            backend="reduce",
            reduce_path=None,
            his="auto",
        )
        mock_get_input.assert_called_once_with(args)
        self.assertIs(mock_prot.model, dummy_input)
        mock_prot.run.assert_called_once_with()
        mock_prot.write_output_model.assert_not_called()
        self.assertIs(result, mock_prot)

    def test_run_protonate_custom_args_and_dest(self):
        dummy_input = object()
        dummy_output = object()
        mock_prot = mock.MagicMock()
        mock_prot.output_model = dummy_output

        args = {
            "reference": "prev",
            "backend": "bridge",
            "reduce_path": "/fake/reduce",
            "his": "hip",
            "dest": "protonated.pdb",
        }
        with mock.patch("qclobot.qcmodeler.QcProtonate", return_value=mock_prot) as mock_cls, \
                mock.patch.object(
                    self.modeler, "_get_input_model", return_value=dummy_input
                ) as mock_get_input, \
                mock.patch.object(bridge.Format, "is_protein", return_value=True):
            with contextlib.redirect_stdout(io.StringIO()):
                result = self.modeler._run_protonate("prot_custom", args)

        mock_cls.assert_called_once_with(
            name="prot_custom",
            backend="bridge",
            reduce_path="/fake/reduce",
            his="hip",
        )
        mock_get_input.assert_called_once_with(args)
        self.assertIs(mock_prot.model, dummy_input)
        mock_prot.run.assert_called_once_with()
        mock_prot.write_output_model.assert_called_once_with("protonated.pdb")
        self.assertIs(result, mock_prot)

    def test_run_remove_wat_without_dest(self):
        dummy_input = object()
        dummy_output = object()
        mock_rmwat = mock.MagicMock()
        mock_rmwat.output_model = dummy_output

        args = {"reference": "prot"}
        with mock.patch("qclobot.qcmodeler.QcRemoveWAT", return_value=mock_rmwat) as mock_cls, \
                mock.patch.object(
                    self.modeler, "_get_input_model", return_value=dummy_input
                ) as mock_get_input, \
                mock.patch.object(bridge.Format, "is_protein", return_value=True):
            result = self.modeler._run_remove_wat("rmwat1", args)

        mock_cls.assert_called_once_with(name="rmwat1")
        mock_get_input.assert_called_once_with(args)
        self.assertIs(mock_rmwat.model, dummy_input)
        mock_rmwat.run.assert_called_once_with()
        mock_rmwat.write_output_model.assert_not_called()
        self.assertIs(result, mock_rmwat)

    def test_run_remove_wat_with_dest(self):
        dummy_input = object()
        dummy_output = object()
        mock_rmwat = mock.MagicMock()
        mock_rmwat.output_model = dummy_output

        args = {"src": "in.pdb", "dest": "nowat.pdb"}
        with mock.patch("qclobot.qcmodeler.QcRemoveWAT", return_value=mock_rmwat) as mock_cls, \
                mock.patch.object(
                    self.modeler, "_get_input_model", return_value=dummy_input
                ) as mock_get_input, \
                mock.patch.object(bridge.Format, "is_protein", return_value=True):
            with contextlib.redirect_stdout(io.StringIO()):
                result = self.modeler._run_remove_wat("rmwat2", args)

        mock_cls.assert_called_once_with(name="rmwat2")
        mock_get_input.assert_called_once_with(args)
        self.assertIs(mock_rmwat.model, dummy_input)
        mock_rmwat.run.assert_called_once_with()
        mock_rmwat.write_output_model.assert_called_once_with("nowat.pdb")
        self.assertIs(result, mock_rmwat)


class TestQCLObotModelerCLI(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cli = _load_modeler_cli_module()

    def _run_main(self, argv):
        mock_modeler = mock.MagicMock()
        with mock.patch.object(sys, "argv", argv), \
                mock.patch.object(self.cli, "setup_logging") as mock_setup_log, \
                mock.patch.object(self.cli.logging.config, "fileConfig") as mock_file_cfg, \
                mock.patch.object(self.cli.qclo, "QcModeler", return_value=mock_modeler):
            self.cli.main()
        return mock_setup_log, mock_file_cfg, mock_modeler

    def test_cli_scenario_path_default(self):
        mock_setup_log, mock_file_cfg, mock_modeler = self._run_main(
            ["QCLObot_modeler.py", "scenario.yml"]
        )
        mock_setup_log.assert_called_once_with("", False)
        mock_file_cfg.assert_not_called()
        mock_modeler.run.assert_called_once_with("scenario.yml")

    def test_cli_logfile_option(self):
        mock_setup_log, mock_file_cfg, mock_modeler = self._run_main(
            ["QCLObot_modeler.py", "-l", "custom.log", "scenario.yml"]
        )
        mock_setup_log.assert_called_once_with("custom.log", False)
        mock_file_cfg.assert_not_called()
        mock_modeler.run.assert_called_once_with("scenario.yml")

    def test_cli_debug_option(self):
        mock_setup_log, mock_file_cfg, mock_modeler = self._run_main(
            ["QCLObot_modeler.py", "-d", "scenario.yml"]
        )
        mock_setup_log.assert_called_once_with("", True)
        mock_file_cfg.assert_not_called()
        mock_modeler.run.assert_called_once_with("scenario.yml")

    def test_cli_logfile_and_debug_options(self):
        mock_setup_log, mock_file_cfg, mock_modeler = self._run_main(
            ["QCLObot_modeler.py", "-l", "debug.log", "-d", "scenario.yml"]
        )
        mock_setup_log.assert_called_once_with("debug.log", True)
        mock_file_cfg.assert_not_called()
        mock_modeler.run.assert_called_once_with("scenario.yml")

    def test_cli_logconfig_option(self):
        mock_setup_log, mock_file_cfg, mock_modeler = self._run_main(
            ["QCLObot_modeler.py", "-L", "log.ini", "scenario.yml"]
        )
        mock_file_cfg.assert_called_once_with("log.ini")
        mock_setup_log.assert_not_called()
        mock_modeler.run.assert_called_once_with("scenario.yml")

    def test_cli_missing_scenario_arg_exits(self):
        with mock.patch.object(sys, "argv", ["QCLObot_modeler.py"]), \
                contextlib.redirect_stderr(io.StringIO()):
            with self.assertRaises(SystemExit) as cm:
                self.cli.main()
        self.assertNotEqual(cm.exception.code, 0)

    def test_cli_nonexistent_scenario_file_exits_with_error(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            missing_yaml = os.path.join(tmpdir, "nonexistent.yml")
            log_file = os.path.join(tmpdir, "test.log")
            env = os.environ.copy()
            existing_pp = env.get("PYTHONPATH", "")
            env["PYTHONPATH"] = (
                REPO_ROOT + os.pathsep + existing_pp if existing_pp else REPO_ROOT
            )
            proc = subprocess.run(
                [sys.executable, MODELER_SCRIPT, "-l", log_file, missing_yaml],
                cwd=tmpdir,
                env=env,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                universal_newlines=True,
            )
        self.assertNotEqual(proc.returncode, 0)
        self.assertNotIn("ModuleNotFoundError", proc.stderr)

def test_suite():
    """
    builds the test suite.
    """
    def _suite(test_class):
        return unittest.makeSuite(test_class)

    suite = unittest.TestSuite()
    suite.addTests(_suite(TestAmberObject))
    return suite

if __name__ == '__main__':
    print("check: RUN")
    unittest.main(defaultTest = 'test_suite')
