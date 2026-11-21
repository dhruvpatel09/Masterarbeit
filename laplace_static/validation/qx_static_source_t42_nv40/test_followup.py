"""Offline native, archived-data and campaign checks for the 40-mode follow-up."""
import contextlib
import csv
import io
import os
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import campaign
import focused_plan as plan
import paired
import test_pilot
from parents import legacy


class FollowupTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.build = Path(cls.tmp.name)
        plan.generate(cls.build)
        cls.checks = plan.study.validator(cls.build)
        cls.fixture = test_pilot.synthetic(cls.build)
        for name in ("expected_keys","direct_keys","legacy_keys","block_keys"):
            setattr(cls.fixture, name, getattr(plan, name))
        cls.configs = tuple(range(100,801,10))
        cls.central, _ = paired.baseline(cls.configs)
        with paired.PILOT_CSV.open(newline="") as stream:
            cls.pilots = {n: [] for n in plan.study.PILOT}
            for row in csv.DictReader(stream):
                if row["Nv_src"] == row["Nv_sink"] == "40" and int(row["R"]) in plan.RADII:
                    cls.pilots[int(row["cfg"])].append(row)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    @classmethod
    def scan_fixture(cls, cfg):
        s = cls.fixture.scan_fixture(cfg,plan.SPEC)
        return s.replace("source_time_v1","source_time_nv40_v1").replace("40,60,80,100","40").replace("4,12,24,32","4,12")

    def test_native_kernel_and_configuration_inventory(self):
        self.assertEqual(len(plan.TASKS),68)
        self.assertEqual(len(set(plan.TASKS)),68)
        self.assertEqual(plan.TASKS[:9],(170,110,210,310,410,510,610,710,800))
        self.assertEqual(set(plan.TASKS[1:]),set(self.configs)-set(plan.study.PILOT)-{100})
        matrix = plan.PARENT.parent / "qx_static_matrix"
        includes = [self.build, plan.PARENT.parent / "qx_static_extension/tests",
                    plan.study.ROOT / "solver/include",plan.PARENT.parent / "qx_n640_diagnostic/inputs/qcd_include",
                    plan.PARENT.parent / "hyp_projection_configs_qx_200_230",matrix,matrix / "tests"]
        cc = ["gcc","-std=c11"] + ["-I"+str(d) for d in includes]
        subprocess.run(cc + ["-fsyntax-only","-Werror=implicit-function-declaration","-Werror=format",
                             str(self.build / "scan.c")],check=True)
        exe = self.build / "test_cutoff"
        subprocess.run(cc + ["-O2","-DNV=100",str(plan.HERE / "test_cutoff.c"),"-lm","-o",str(exe)],check=True)
        subprocess.run([str(exe)],check=True)

    def test_replay_and_damaged_outputs(self):
        path = self.build / "fixture.out"
        data = self.scan_fixture(110)
        path.write_text(data)
        rows, blocks, summary = self.checks.scan(path,110)
        self.assertEqual((len(rows),len(blocks),summary["direct_tests"],summary["legacy_tests"]),(136,768,48,48))
        self.assertEqual((summary["equal_time_gram_checks"],summary["endpoint_loads"]),(8,17))
        for prefix, changes in (("MATRIX_RT",{"t1":59}),("MATRIX_DIRECT",{"Nv_src":60}),
                                ("MATRIX_BLOCK",{"rank":77}),("MODE_LOAD",{"loaded_t":41}),
                                ("MATRIX_END",{"records":4352})):
            path.write_text(self.fixture.replace_record(data,prefix,changes))
            with self.assertRaises(ValueError):
                self.checks.scan(path,110)
        path.write_text(self.fixture.audit_fixture(800))
        self.assertEqual(self.checks.audit(path,800)["modes"],1700)
        with self.assertRaises(ValueError):
            self.checks.audit(path,100)

    def test_measured_pilot_and_central_reference(self):
        self.assertEqual(len(self.central),71)
        self.assertTrue(all(len(values)==34 for values in self.central.values()))
        archived = plan.study.pin("inputs/reference_t90_axis_average.csv")
        with archived.open(newline="") as stream:
            seen = 0
            for row in csv.DictReader(stream):
                r,t = int(row["R"]),int(row["tau"])
                if row["Nv_src"] != "40" or row["Nv_sink"] != "40" or r not in plan.RADII or t not in plan.TAUS:
                    continue
                actual = self.central[int(row["configuration"])][r,t]
                reference = paired.contraction(row)
                legacy.near(actual.real,reference.real)
                legacy.near(actual.imag,reference.imag)
                seen += 1
            self.assertEqual(seen,102)
        vals = self.pilots[plan.CALIBRATION]
        self.assertEqual(paired.pilot_check(vals)["rows"],136)
        bad = [dict(row) for row in vals]
        bad[0]["L_RE"] = 1
        with self.assertRaises(ValueError):
            paired.pilot_check(bad)
        for cfg, vals in self.pilots.items():
            result = paired.paired_rows(cfg,vals,self.central[cfg])
            end, = (row for row in result if row["R_over_a"] == 12 and row["tau_over_a"] == 16)
            self.assertLess(end["delta_Re_over_Re90_0"],0)
            self.assertLess(end["own_normalized_delta_Re"],0)
            zeros = [row for row in result if row["tau_over_a"] == 0]
            self.assertTrue(all(row["own_normalized_delta_Re"] == 0 for row in zeros))

    def test_resume_calibration_and_partial_collection(self):
        env = dict(SLURM_ARRAY_TASK_ID="0",SLURM_JOB_ID="777",SLURM_NTASKS="64",SLURM_JOB_NUM_NODES="8")
        def launch(name, args, child_env, out):
            cfg = int(child_env["QX_CFG"])
            data = self.fixture.audit_fixture(cfg) if name=="audit" else self.scan_fixture(cfg)
            (out / (name+".out")).write_text(data)
            (out / (name+".err")).write_text("")
        inputs = dict(gauge={"path":"/sample/gauge"},values={"path":"/sample/values"},vector_root="/sample")
        with tempfile.TemporaryDirectory() as tmp, contextlib.ExitStack() as stack:
            tmp = Path(tmp)
            stack.enter_context(contextlib.redirect_stdout(io.StringIO()))
            stack.enter_context(mock.patch.dict(os.environ,env))
            for key, value in (("NATIVE",self.build),("RUNS",tmp / "runs"),("checked_build",lambda:"fixture"),
                               ("launch",launch)):
                stack.enter_context(mock.patch.object(campaign,key,value))
            stack.enter_context(mock.patch.object(plan.study,"physical",return_value=inputs))
            with mock.patch.object(campaign,"pilot_check",side_effect=ValueError("wrong control")):
                with self.assertRaises(ValueError):
                    campaign.run()
            self.assertIsNone(campaign.completed(170))
            stack.enter_context(mock.patch.object(campaign,"pilot_check",return_value={"fixture":True}))
            for task in range(9):
                os.environ["SLURM_ARRAY_TASK_ID"] = str(task)
                campaign.run()
            with mock.patch.object(campaign,"launch",side_effect=AssertionError("duplicate launch")):
                campaign.run()
            with self.assertRaises(ValueError):
                campaign.collect("all",tmp / "all")
            self.assertFalse((tmp / "all").exists())
            campaign.collect("first",tmp / "first")
            campaign.collect("first",tmp / "first")
            summary = plan.study.read(tmp / "first/SUMMARY.json")
            self.assertEqual((len(summary["configurations"]),summary["matched_rows"]),(8,272))
            self.assertNotIn(170,summary["configurations"])
            self.assertEqual(summary["endpoint_tau16"]["r12"]["pairs"],8)
            out, _ = campaign.completed(110)
            (out / "scan.err").write_text("altered")
            with self.assertRaises(ValueError):
                campaign.completed(110)

    def test_n100_registered_and_recorded_paths(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            view, origin = tmp / "view", tmp / "origin"
            view.mkdir()
            directory = origin / "eigenvectors"
            directory.mkdir(parents=True)
            (view / "eigenvectors").symlink_to(directory,target_is_directory=True)
            marker = view / "COMPLETED.json"
            plan.study.write(marker,{"source_run":str(origin)})
            (directory / "qX_p2n100_evec_t43.h5").write_bytes(b"x")
            (directory / "qX_p2n100_evec_t44.h5").touch()
            rec = dict(configuration=100,run=str(view),completion_marker_sha256=plan.study.digest(marker))
            read = plan.study.read
            buf = io.StringIO()
            with mock.patch.object(plan.study,"read",side_effect=lambda path: [rec] if path.name=="RUNS.json" else read(path)):
                with contextlib.redirect_stdout(buf):
                    campaign.n100()
            self.assertEqual(buf.getvalue().count("nonempty/readable 1/17"),2)
            self.assertIn("empty [44]",buf.getvalue())
            self.assertIn("missing [42, 45",buf.getvalue())


if __name__ == "__main__":
    unittest.main()
