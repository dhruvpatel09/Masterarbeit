#!/usr/bin/env python3
"""Local tests for the weighted kernel, published audit and scan validation."""
import contextlib
import io
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest import mock

import checks
import pilot
from inputs import (AXES, CASE, CFG, CONFIGURATIONS, CUTS, HERE, PROFILES, RADII, REFERENCE, T0, TAUS,
                    archived_values, central_text, eigenvalues, flat_references, generate, legacy, physical,
                    study, write_table)


class PilotTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.out = Path(cls.tmp.name)
        generate(cls.out)
        with study.open_previous() as archive:
            cls.spectrum = archived_values(archive)
            cls.old_audit = archive.read(CASE+"audit97.out").decode().splitlines()
            cls.old_scan = archive.read(REFERENCE).decode()

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_native_kernel_and_scanner(self):
        matrix = HERE.parent/"qx_static_matrix"
        incl = [self.out,HERE,HERE.parent/"qx_static_extension/tests",study.ROOT/"solver/include",
                HERE.parent/"qx_n640_diagnostic/inputs/qcd_include",HERE.parent/"hyp_projection_configs_qx_200_230",
                matrix,matrix/"tests"]
        cmd = [os.environ.get("CC_FOR_TESTS","gcc"), "-std=c11", "-Werror=implicit-function-declaration",
               "-Werror=format"] + ["-I"+str(p) for p in incl]
        subprocess.run(cmd+["-fsyntax-only",str(self.out/"scan.c")],check=True)
        binary = self.out/"test_gaussian"
        subprocess.run(cmd+["-O2","-DNV=100",str(HERE/"test_gaussian.c"),"-lm","-o",str(binary)],check=True)
        subprocess.run([str(binary)],check=True)
        measurement = self.out/"test_measurement"
        subprocess.run(cmd+["-O2","-DNV=100",str(HERE/"test_measurement.c"),"-lm","-o",str(measurement)],check=True)
        table = self.out/"consumer-table"
        table.write_text("".join("650 %d %d %.17g\n" % (t,i,y) for (t,i),y in sorted(self.spectrum.items())))
        result = subprocess.check_output([str(measurement),str(table)],universal_newlines=True)
        rows = legacy.rows(result,"PROFILE")
        self.assertEqual(len(rows),34)
        def weight(name,t,i):
            if name=="flat":
                return 1.
            sigma = int(name[1:]) / 1000.
            return math.exp(-.5*((self.spectrum[t,i]-.010)/sigma)**2)
        for row in rows:
            self.assertEqual((row["cfg"],row["t0"],row["t1"],row["tau"],row["R"],row["axis"],row["Nsrc"]),
                             ("650","90","96","6","12","0","262144"))
            expected = weight(row["sink"],96,7)
            if row["Nv"]=="100":
                expected += 4*weight(row["sink"],96,63)
            expected *= weight(row["src"],90,1)
            self.assertTrue(math.isclose(float(row["re"]),expected,rel_tol=3e-14))
            self.assertEqual(float(row["im"]),0.)
        table.write_text(table.read_text().replace("650 91 0 ","650 90 0 ",1))
        with (self.out/"bad-table.err").open("w") as err:
            self.assertNotEqual(subprocess.run([str(measurement),str(table)],stderr=err,stdout=err).returncode,0)
        for cfg in (170,640):
            audit = self.out / ("audit-%d" % cfg)
            audit.write_text(central_text(cfg,"audit.out"))
            wt = self.out / ("weights-%d" % cfg)
            self.assertEqual(write_table(audit,wt,cfg)["modes"],3300)
            result = subprocess.check_output([str(measurement),str(wt),str(cfg)],universal_newlines=True)
            self.assertEqual({row["cfg"] for row in legacy.rows(result,"PROFILE")},{str(cfg)})
            with (self.out/"wrong-config.err").open("w") as err:
                self.assertNotEqual(subprocess.run([str(measurement),str(wt),"650"],stderr=err,stdout=err).returncode,0)

    def test_live_audit_and_physical_slice_table(self):
        rows = []
        for ln in self.old_audit:
            if ln.startswith(("MODE ","SLICE ")):
                t = int(ln.split()[2].split("=")[1])
                if t-T0 in TAUS:
                    rows.append(ln)
        rows.append("QUALITY_END cfg=650 slices=33 status=PASS")
        audit = self.out/"audit-fixture"
        audit.write_text("\n".join(rows)+"\n")
        table = self.out/"table-fixture"
        self.assertEqual(write_table(audit,table)["modes"],3300)
        first, *_, last = table.read_text().splitlines()
        self.assertEqual(first.split()[:3],["650","90","0"])
        self.assertEqual(last.split()[:3],["650","122","99"])
        self.assertAlmostEqual(self.spectrum[96,99],.04483129311490738)
        self.assertNotEqual(self.spectrum[90,0],self.spectrum[91,0])
        bad = rows[:]
        bad[0] = bad[0].replace("lambda="+bad[0].split("lambda=")[1].split()[0],"lambda=0.015")
        audit.write_text("\n".join(bad)+"\n")
        with self.assertRaises(ValueError):
            write_table(audit,self.out/"rejected-fixture")

    def fixture(self,cfg=CFG):
        # Only an ingestion fixture. Relabel the archived four-hard-cutoff matrix
        # as four profiles to exercise complete native text and axis reductions.
        scan = self.old_scan if cfg == CFG else central_text(cfg,"p10.out")
        begin = next(ln for ln in scan.splitlines() if ln.startswith("MATRIX_BEGIN"))
        numerical = begin[begin.index("temporal_change="):]
        lines = [("PROFILE_BEGIN cfg=%d piter=10 saved_Nv=100 cutoffs=40,100 mu=0.010 sigma=0.004,0.007,0.010,0.040 "
                  "ranks=64 grid=1x4x4x4 t0=90 tau_min=0 tau_max=32 radii=4,12,24,32 temporal_bc=open hyp_steps=1 " % cfg)+numerical]
        lines.extend(ln for ln in scan.splitlines() if ln.startswith(("SU3_","PERIODIC_ROUNDTRIP ")))
        slots = dict(zip((40,60,80,100),PROFILES))
        for row in legacy.rows(scan,"MATRIX_RT"):
            s,k = int(row["Nv_src"]),int(row["Nv_sink"])
            row.setdefault("t1",str(T0+int(row["tau"])))
            prefix = "PROFILE cfg={cfg} t0=90 t1={t1} tau={tau} R={R} axis={axis} ".format(**row)
            suffix = " Nsrc={Nsrc} re={L_RE} im={L_IM}".format(**row)
            for c in CUTS:
                lines.append(prefix+"Nv=%d src=%s sink=%s"%(c,slots[s],slots[k])+suffix)
            if s==k and s in CUTS:
                lines.append(prefix+"Nv=%d src=flat sink=flat"%s+suffix)
        for t,r,a,i in sorted(checks.DIRECT):
            lines.append("PROFILE_DIRECT tau=%d R=%d axis=%d site=%d entries=34 max_error_over_tolerance=0"%
                         (t,r,a,i))
        lines.append("PROFILE_END cfg=%d piter=10 records=17952 status=PASS" % cfg)
        return lines

    def test_complete_and_corrupt_collections(self):
        lines = self.fixture()
        path = self.out/"scan-fixture"
        path.write_text("\n".join(lines))
        rows,s = checks.validate(path)
        self.assertEqual(len(rows),17952)
        self.assertEqual(s["gaussian_rows"],16896)
        self.assertEqual(s["flat_controls"],1056)
        self.assertEqual(s["checked_mode_pair_sums"],3264)
        self.assertEqual(s["normalized_equal_time_gram_checks"],32)
        cases = [("Nv=40 src=flat sink=flat","re","1"),
                 ("Nv=100 src=g040 sink=g004","t1","4"),
                 ("PROFILE_DIRECT ","entries","16")]
        for pattern,field,bad in cases:
            damaged = lines[:]
            i = next(i for i,ln in enumerate(damaged) if pattern in ln)
            parts = damaged[i].split()
            damaged[i]=" ".join(field+"="+bad if t.startswith(field+"=") else t for t in parts)
            path.write_text("\n".join(damaged))
            with self.subTest(field=field), self.assertRaises(ValueError):
                checks.validate(path)

    def test_interruption_publication_and_retry(self):
        lines = [ln for ln in self.old_audit if ln.startswith(("MODE ","SLICE "))
                 and int(ln.split()[2].split("=")[1])-T0 in TAUS]
        audit = "\n".join(lines+["QUALITY_END cfg=650 slices=33 status=PASS"])+"\n"
        scan = "\n".join(self.fixture())+"\n"
        def launch(name,args,env,case):
            (case/(name+".out")).write_text(audit if name=="audit" else scan)
            (case/(name+".err")).write_text("")
        inputs = dict(gauge={"path":"/example/qX_p2n650"},eigenvalues={"path":"/example/eval"},
                      vector_root="/example/vec",eigenvalue_sha256="fixture")
        with tempfile.TemporaryDirectory() as tmp, contextlib.ExitStack() as ctx:
            root = Path(tmp)
            build = root/"build"
            build.mkdir()
            (build/"test-binary").write_text("fixture")
            (build/"manifest.sha256").write_text(study.digest(build/"test-binary")+"  test-binary\n")
            dest = root/"results"
            ctx.enter_context(contextlib.redirect_stdout(io.StringIO()))
            ctx.enter_context(mock.patch.dict(os.environ,SLURM_JOB_ID="123",SLURM_NTASKS="64",SLURM_JOB_NUM_NODES="8"))
            for key,val in dict(BUILD=build,HERE=root,RUNS=root/"runs",RESULTS=dest,physical=lambda cfg:inputs).items():
                ctx.enter_context(mock.patch.object(pilot,key,val))
            with mock.patch.object(pilot,"launch",side_effect=RuntimeError("fixture interruption")):
                with self.assertRaises(RuntimeError):
                    pilot.run()
            self.assertFalse(dest.exists())
            with mock.patch.object(pilot,"launch",side_effect=launch) as mocked:
                pilot.run()
                pilot.run()
                self.assertEqual(mocked.call_count,2)
            report = pilot.checked_results()
            self.assertEqual(report["checks"]["flat_controls"],1056)
            self.assertEqual(report["audit"]["modes"],3300)
            pilot.report()
            del report["reference_job"]
            study.write(dest/"SUMMARY.json",report)
            with mock.patch.object(pilot,"BUILD",root/"missing"), mock.patch.object(pilot,"launch") as runner:
                pilot.run()
                runner.assert_not_called()
            with (dest/"correlators.csv").open("a") as stream:
                stream.write("damaged\n")
            with self.assertRaises(ValueError):
                pilot.checked_results()

    def test_spectrum_and_unpublished_status(self):
        with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()) as std:
            with mock.patch.object(pilot,"RESULTS",Path(tmp)/"absent"):
                pilot.report()
            pilot.spectrum()
            self.assertIn("Awaiting",std.getvalue())
            self.assertIn("48.731366%",std.getvalue())
        self.assertEqual(len(flat_references()), len(TAUS)*len(RADII)*len(AXES)*len(CUTS))

    def test_central_reference_and_input_paths(self):
        self.assertEqual(eigenvalues(central_text(650,"audit.out")), self.spectrum)
        original = {}
        for row in legacy.rows(self.old_scan,"MATRIX_RT"):
            if row["Nv_src"] == row["Nv_sink"] and int(row["Nv_src"]) in CUTS:
                key = tuple(int(row[k]) for k in ("tau","R","axis","Nv_src"))
                original[key] = complex(float(row["L_RE"]),float(row["L_IM"]))
        self.assertEqual(flat_references(650),original)
        for cfg in CONFIGURATIONS:
            record = json.loads(central_text(cfg,"CASE.json"))["input"]
            eig = Path(record["eigenvalues"])
            paths = [Path(row["path"]) for row in record["vectors"]]
            if cfg == 640:
                self.assertIn("assembled",paths[0].parts)
            actual_digest = study.digest
            def digest(path):
                return record["eigenvalue_sha256"] if path == eig else actual_digest(path)
            sizes = {Path(item["path"]):item["size"] for item in [record["gauge"]]+record["vectors"]}
            sizes[eig] = 1
            def fingerprint(path):
                return {"path":str(path),"bytes":sizes[path]}
            with mock.patch.dict(os.environ,QX_ROOT=str(Path(record["gauge"]["path"]).parent)), \
                 mock.patch.object(study,"digest",side_effect=digest),mock.patch("os.access",return_value=True), \
                 mock.patch.object(study.inventory,"fingerprint",side_effect=fingerprint):
                info = physical(cfg)
                sizes[paths[0]] -= 1
                with self.assertRaisesRegex(ValueError,"byte count"):
                    physical(cfg)
            self.assertEqual(info["configuration"],cfg)
            self.assertEqual(info["eigenvalues"]["path"],str(eig))
            self.assertEqual([Path(v["path"]) for v in info["vectors"]],paths)
            self.assertEqual([p.name for p in paths],["qX_p2n%d_evec_t%d.h5" % (cfg,T0+t) for t in TAUS])

    def test_two_repeats_publish_separately(self):
        with tempfile.TemporaryDirectory() as tmp, contextlib.ExitStack() as ctx:
            root = Path(tmp)
            build = root/"build_central"
            build.mkdir()
            (build/"binary").write_text("fixture")
            (build/"manifest.sha256").write_text(study.digest(build/"binary")+"  binary\n")
            for k,v in dict(BUILD=build,HERE=root,RUNS=root/"runs",RESULTS=root/"results").items():
                ctx.enter_context(mock.patch.object(pilot,k,v))
            ctx.enter_context(contextlib.redirect_stdout(io.StringIO()))
            ctx.enter_context(mock.patch.dict(os.environ,SLURM_JOB_ID="123",SLURM_NTASKS="64",SLURM_JOB_NUM_NODES="8"))
            for cfg in (170,640):
                scan = "\n".join(self.fixture(cfg))
                audit = central_text(cfg,"audit.out")
                inp = dict(gauge={"path":"/data/qX_p2n%d" % cfg},eigenvalues={"path":"/data/values"},
                           vector_root="/data/vectors",eigenvalue_sha256="test")
                def launch(name,args,env,case):
                    self.assertEqual(env["QX_CFG"],str(cfg))
                    if name == "audit":
                        self.assertEqual(args[0],str(cfg))
                    else:
                        self.assertEqual(Path(args[0]).read_text().split()[0],str(cfg))
                    (case/(name+".out")).write_text(audit if name=="audit" else scan)
                    (case/(name+".err")).write_text("")
                with mock.patch.object(pilot,"physical",return_value=inp), \
                     mock.patch.object(pilot,"launch",side_effect=launch) as runner:
                    pilot.run(cfg)
                    pilot.run(cfg)
                    self.assertEqual(runner.call_count,2)
                receipt = pilot.checked_results(cfg)
                self.assertEqual(receipt["checks"]["flat_controls"],1056)
                self.assertEqual(receipt["checks"]["rows"],17952)
                self.assertEqual(receipt["configuration"],cfg)
            self.assertFalse(pilot.result_dir(650).exists())
            self.assertNotEqual(pilot.result_dir(170),pilot.result_dir(640))
            with self.assertRaises(ValueError):
                checks.validate(next((root/"runs/n170").glob("job_*/scan.out")),640)

    def test_signed_pairs_and_metric_omissions(self):
        try:
            import numpy as np
        except ImportError:
            self.skipTest("NumPy needed for the comparison report")
        import compare
        expected = {170: ((17,"26"),(10,"14")), 640: ((21,"25"),(8,"12")),
                    650: ((22,"31"),(16,"25"))}
        for cfg in CONFIGURATIONS:
            refs = flat_references(cfg)
            entries = {(r,n,t,"flat","flat"):z for (t,r,a,n),z in refs.items() if a == -1}
            for n,counts in zip(CUTS,expected[cfg]):
                pairs, first, p16, p32 = compare.signed_diagonal(entries,24,n,"flat")
                self.assertEqual((pairs,first),counts)
                self.assertAlmostEqual(p16,100*refs[16,24,-1,n].real/refs[0,24,-1,n].real)
                self.assertAlmostEqual(p32,100*refs[32,24,-1,n].real/refs[0,24,-1,n].real)
        mat = np.diag([4.,9.,1.,16.]).astype(complex)
        mat[0,1], mat[1,0] = 4.8j, -4.8j
        data = {(24,40,0,s,k):mat[i,j] for i,s in enumerate(PROFILES) for j,k in enumerate(PROFILES)}
        metric = compare.normalized_metric(data,24,40)
        self.assertAlmostEqual(compare.condition(metric),9.)
        for i,cond in enumerate([1.,1.,9.,9.]):
            keep = [j for j in range(4) if i != j]
            self.assertAlmostEqual(compare.condition(metric[np.ix_(keep,keep)]),cond)


if __name__=="__main__":
    unittest.main()
