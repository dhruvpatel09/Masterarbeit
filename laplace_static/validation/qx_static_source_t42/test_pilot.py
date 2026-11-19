#!/usr/bin/env python3
"""Local acquisition, paired-control and retry checks. No gauge reads or Slurm launches."""
import contextlib
import csv
import io
import importlib.util
import os
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import pilot
import study
from compare import compare, shared_audit_member, verify_shared_slice


def synthetic(out):
    source = (study.NATIVE/"tests/synthetic_outputs.py").read_text()
    source = source.replace("from pilot_plan import", "from study import")
    source = source.replace("times=design.audit_times(cfg)", "times=range(42,59)")
    source = source.replace("t0+32","t0+16").replace("tau_max=32","tau_max=16")
    source = source.replace("range(1,33)","range(1,17)").replace("count=32*64**3","count=16*64**3")
    path = out/"short_fixture.py"
    path.write_text(source)
    spec = importlib.util.spec_from_file_location("qx_t42_test_data",str(path))
    fixture = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(fixture)
    return fixture


class PilotTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.out = Path(cls.tmp.name)
        study.generate(cls.out)
        cls.checks = study.validator(cls.out)
        cls.fixture = synthetic(cls.out)
        cls.logs = {}
        with study.open_previous() as archive:
            for idx,cfg in enumerate((170,640,650)):
                # Preserve the actual shared slice in the fixture; all other times and the scan are synthetic.
                raw = archive.read(shared_audit_member(archive,idx,cfg)).decode().splitlines(True)
                shared = [l for l in raw if l.startswith(("MODE ","SLICE ")) and " t=58 " in l]
                audit = cls.fixture.audit_fixture(cfg).splitlines(True)
                audit = [l for l in audit if not (l.startswith(("MODE ","SLICE ")) and " t=58 " in l)]
                cls.logs[cfg] = {"audit":"".join(audit[:-1]+shared+audit[-1:]),
                                 "scan":cls.fixture.scan_fixture(cfg,study.SPEC)}

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_native_scanner_and_temporal_paths(self):
        from parents import generator
        extractor = generator.load_parent().parent.function
        functions = [extractor((self.out/"kernels.h").read_text(),n) for n in ("mat3_zero","mat3_mul")]
        functions.append(extractor((self.out/"io_helpers.h").read_text(),"temporal_product"))
        (self.out/"time_functions.h").write_text("\n".join(functions))
        text = (study.NATIVE/"tests/temporal_paths.c").read_text()
        loop = text.index("    for(int sample=")
        end = text.index("        temporal_product",loop)
        text = text[:loop] + (
            "    for (int tau=0; tau<=16; ++tau) {\n"
            "        int first=42,end=42+tau; qcd_complex_16 p[3][3];\n") + text[end:]
        text = text[:text.index("    for(int i=0;i<3;i++) {\n        int cfg=")] + """
    for (int cfg=100; cfg<=800; cfg+=10) for (int t=0; t<192; t++) {
        assert(source_time_scan_allowed(cfg,10,t) == (t==42 && (cfg==170||cfg==640||cfg==650)));
        assert(!source_time_scan_allowed(cfg,40,t));
    }
    free(u.D);
    return 0;
}
"""
        path = self.out/"paths.c"
        path.write_text(text)
        tests = study.HERE.parent/"qx_static_extension/tests"
        matrix = study.HERE.parent/"qx_static_matrix"
        include = [self.out,tests,study.ROOT/"solver/include",study.HERE.parent/"qx_n640_diagnostic/inputs/qcd_include",
                   study.HERE.parent/"hyp_projection_configs_qx_200_230",matrix]
        inc = ["-I"+str(p) for p in include]
        subprocess.run(["gcc","-std=c11","-fsyntax-only","-Werror=implicit-function-declaration","-Werror=format"]+
                       inc+[str(self.out/"scan.c")],check=True)
        for source,exe in ((path,"paths"),(matrix/"tests/mixed_contractions.c","mixed100")):
            binary = self.out/exe
            subprocess.run(["gcc","-std=c11","-O2","-DNV=100"]+inc+[str(source),"-lm","-o",str(binary)],check=True)
            subprocess.run([str(binary)],check=True)

    def test_complete_and_damaged_short_geometry(self):
        cfg = 650
        scan = self.out/"test_scan.out"
        audit = self.out/"test_audit.out"
        text = self.logs[cfg]["scan"]
        scan.write_text(text)
        rows,blocks,summary = self.checks.scan(scan,cfg)
        self.assertEqual((len(rows),len(blocks),summary["endpoint_loads"]),(4352,18432,17))
        self.assertEqual((summary["direct_tests"],summary["legacy_tests"]),(1536,384))
        self.assertEqual({int(r["t1"]) for r in rows},set(range(42,59)))
        for name,change in (("MATRIX_RT",{"t1":59}),("MODE_LOAD",{"loaded_t":41}),
                            ("MATRIX_BLOCK",{"rank":99}),("MATRIX_END",{"records":8448}),
                            ("SU3_WINDOW",{"t1":74})):
            scan.write_text(self.fixture.replace_record(text,name,change))
            with self.assertRaises(ValueError):
                self.checks.scan(scan,cfg)
        audit.write_text(self.logs[cfg]["audit"])
        self.assertEqual(self.checks.audit(audit,cfg)["modes"],1700)
        audit.write_text(self.fixture.replace_record(self.logs[cfg]["audit"],"MODE",{"t":41}))
        with self.assertRaises(ValueError):
            self.checks.audit(audit,cfg)

    def test_archived_paired_controls(self):
        with study.pin("inputs/reference_t90_axis_average.csv").open(newline="") as stream:
            null_rows = [dict(r,cfg=r["configuration"],t0="42",t1=str(42+int(r["tau"])))
                         for r in csv.DictReader(stream) if int(r["tau"])<=16]
        matrices,projections = compare(null_rows)
        self.assertEqual((len(matrices),len(projections)),(612,5508))
        self.assertTrue(all(r["relative_delta"]==0 for r in matrices if r["control_t0"]==90))
        self.assertTrue(all(r["delta_RE"]==r["delta_IM"]==0 for r in projections if r["control_t0"]==90))

    def test_retry_collection_and_shared_endpoint(self):
        def launch(name,args,env,out):
            (out/(name+".out")).write_text(self.logs[int(env["QX_CFG"])][name])
            (out/(name+".err")).write_text("")
        fake_inputs = dict(gauge={"path":"/sample/gauge"},values={"path":"/sample/values"},vector_root="/sample")
        env = {"SLURM_ARRAY_TASK_ID":"0","SLURM_JOB_ID":"1234","SLURM_NTASKS":"64","SLURM_JOB_NUM_NODES":"8"}
        with tempfile.TemporaryDirectory() as tmp, contextlib.ExitStack() as stack:
            root = Path(tmp)
            stack.enter_context(contextlib.redirect_stdout(io.StringIO()))
            for key,val in (("RUNS",root/"runs"),("BUILD",self.out),
                            ("verified_build",lambda:"fixture"),("physical",lambda cfg:fake_inputs)):
                stack.enter_context(mock.patch.object(pilot,key,val))
            stack.enter_context(mock.patch.dict(os.environ,env))
            with mock.patch.object(pilot,"capture",side_effect=RuntimeError("forced failure")):
                with self.assertRaises(RuntimeError):
                    pilot.run()
            self.assertIsNone(pilot.completed(170))
            with self.assertRaises(ValueError):
                pilot.collect(root/"results")
            stack.enter_context(mock.patch.object(pilot,"capture",side_effect=launch))
            for task in range(3):
                os.environ["SLURM_ARRAY_TASK_ID"] = str(task)
                pilot.run()
            with mock.patch.object(pilot,"capture",side_effect=AssertionError("duplicate MPI launch")):
                pilot.run()
            pilot.collect(root/"results")
            pilot.collect(root/"results")
            summary = study.read(root/"results/SUMMARY.json")
            self.assertEqual((summary["matrix_rows"],summary["audited_modes"],summary["shared_t58_eigenvalues_checked"]),
                             (13056,5100,300))
            case = pilot.completed(650)[0]
            text = (case/"audit.out").read_text()
            line = next(l for l in text.splitlines() if l.startswith("MODE ") and " t=58 " in l)
            dirty = self.fixture.replace_record(line+"\n","MODE",{"lambda":0.25}).strip()
            (case/"audit.out").write_text(text.replace(line,dirty,1))
            with self.assertRaises(ValueError):
                verify_shared_slice([(cfg,pilot.completed(cfg)[0]) for cfg in (170,640)]+[(650,case)])
            with self.assertRaises(ValueError):
                pilot.completed(650)


if __name__ == "__main__":
    unittest.main()
