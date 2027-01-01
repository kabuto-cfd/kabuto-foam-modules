#!/usr/bin/env python3
# Copyright (C) 2026 Kabuto CFD. GPL-3.0-or-later
"""test_runtime.py: what the wrappers do before a program starts (no OpenFOAM needed): the solver a case asks for, the refusal of
one the package does not hold, the environment. python3 packaging/runtime-wheel/test_runtime.py"""
import contextlib
import io
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parent))
import kabuto_runtime as kr  # noqa: E402


class Runtime(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()
        self.addCleanup(self.dir.cleanup)
        root = Path(self.dir.name)
        self.case = root / "case"
        (self.case / "system").mkdir(parents=True)
        (root / "bin").mkdir()
        (root / "lib").mkdir()
        for name in ("foamRun", "foamMultiRun", "checkMesh", "prepMonolithicCHT"):
            (root / "bin" / name).write_text("")
        for name in (
            "libfluidSolver.so",
            "libsolidSolver.so",
            "libbasicFluidSolver.so",
            "libmonolithicFluidSolver.so",
            "libmonolithicEnergySolver.so",
        ):
            (root / "lib" / name).write_text("")
        for k, v in (("BIN", root / "bin"), ("LIB", root / "lib")):
            p = mock.patch.object(kr, k, v)
            p.start()
            self.addCleanup(p.stop)

    def control(self, text):
        (self.case / "system" / "controlDict").write_text(text)

    def start(self, *argv):
        with mock.patch.object(sys, "argv", list(argv)), mock.patch.object(os, "execve") as go:
            kr._run()
        return go.call_args[0]

    def test_the_solver_is_read_from_the_case(self):
        self.control("// solver old;\n/* solver older; */\napplication foamRun;\nsolver          fluid;\n")
        self.assertEqual(kr._asked_solvers("foamRun", ["-case", str(self.case)]), ["fluid"])
        self.assertEqual(kr._asked_solvers("foamRun", ["-solver", "solid"]), ["solid"])
        self.control("regionSolvers\n{\n    air fluid;\n    chip   solid;\n}\n")
        self.assertEqual(kr._asked_solvers("foamMultiRun", ["-case", str(self.case)]), ["fluid", "solid"])

    def test_a_solver_left_out_is_said(self):
        self.control("solver incompressibleVoF;\n")
        with self.assertRaises(SystemExit) as stop:
            self.start("/x/foamRun", "-case", str(self.case))
        self.assertIn("'incompressibleVoF' is not in kabuto-cfd-runtime", str(stop.exception))
        self.assertIn("runs: fluid, monolithicEnergy, monolithicFluid, solid.", str(stop.exception))

    def test_a_solver_it_holds_starts(self):
        self.control("solver fluid;\n")
        program, argv, env = self.start("/x/foamRun", "-case", str(self.case), "-parallel")
        self.assertEqual(argv[1:], ["-case", str(self.case), "-parallel"])
        self.assertEqual(Path(program).name, "foamRun")
        self.assertEqual(env["WM_PROJECT_VERSION"], "14")
        self.assertIn("MPI_BUFFER_SIZE", env)

    def test_monolithic_cht_solvers_and_prep_start(self):
        self.control("regionSolvers\n{\n    fluid   monolithicFluid;\n    region0 monolithicEnergy;\n}\n")
        program, argv, env = self.start("/x/foamMultiRun", "-case", str(self.case))
        self.assertEqual(Path(program).name, "foamMultiRun")
        self.assertIn("monolithicEnergy", kr.solvers())
        self.assertIn("monolithicFluid", kr.solvers())
        prep_prog, prep_argv, _ = self.start("/x/prepMonolithicCHT", "-case", str(self.case))
        self.assertEqual(Path(prep_prog).name, "prepMonolithicCHT")
        self.assertEqual(prep_argv[1:], ["-case", str(self.case)])

    def test_no_case_is_the_program_s_own_matter(self):
        self.start("/x/foamRun", "-help")
        self.start("/x/checkMesh")

    def test_another_installation_s_libraries_stay_out(self):
        env = kr.environment({"LD_LIBRARY_PATH": "/opt/openfoam13/lib:/opt/mine"})
        self.assertNotIn("openfoam13", env["LD_LIBRARY_PATH"])
        self.assertIn("/opt/mine", env["LD_LIBRARY_PATH"])

    def test_the_lines_for_a_shell(self):
        out = io.StringIO()
        with mock.patch.object(sys, "argv", ["/x y/kabuto-runtime-env"]), contextlib.redirect_stdout(out):
            kr._print_environment()
        self.assertIn("export WM_PROJECT_VERSION='14'", out.getvalue())
        self.assertIn("export PATH='/x y':\"$PATH\"", out.getvalue())


class Build(unittest.TestCase):
    def test_the_commit_of_the_add_ons_is_asked_for(self):
        for more in ([], ["--modules-commit", "f0516b8"]):
            ran = subprocess.run([sys.executable, str(Path(__file__).with_name("build.py")), "--modules", "."] + more, capture_output=True, text=True)
            self.assertEqual(ran.returncode, 1)
            self.assertIn("--modules needs --modules-commit", ran.stderr)


if __name__ == "__main__":
    unittest.main()
