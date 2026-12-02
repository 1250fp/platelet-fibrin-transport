import os
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from planarclot import cli, cuda_mechanics as cu, mechanical_runner as runner
from planarclot.state import StepDiagnostics


class RunModeTests(unittest.TestCase):
    def test_cli_modes_and_default_output_folders(self):
        for flags, diagnostics, out in [
            ([], False, "runs_corrected"), (["--diagnostics"], True, "runs_diagnostic"),
            (["--diagnostics", "--out", "trial"], True, "trial"),
        ]:
            with self.subTest(flags=flags), patch.object(cli, "run_stack") as run, redirect_stdout(StringIO()):
                self.assertEqual(cli.main(flags), 0)
                run.assert_called_once_with(8, 1, 2.233, out, diagnostics=diagnostics)

    @staticmethod
    def stub(status=0):
        st = SimpleNamespace(step=0, time_s=0., nodes_um=np.zeros((2,2)), cohesion_pairs=[(0,1)])
        session = Mock(noise_substeps=0)
        session.add_cohesion_links.return_value = 0
        result = np.zeros(17)
        result[:2] = [1, status]
        result[16] = 1.25
        session.integrate_chunk.return_value = result
        return st, session

    def test_production_skips_only_summary_degree_and_preserves_clock_and_search(self):
        cfg = runner.slab_config(8, 1, 1, 2.233)
        for enabled in (False, True):
            st, session = self.stub()
            with self.subTest(enabled=enabled), patch.object(cu, "_session", return_value=session), \
                    patch.object(cu, "cohesion_degrees", wraps=cu.cohesion_degrees) as degree:
                # No flag on the diagnostic call also checks the legacy Python API.
                kw = {} if enabled else {"diagnostics":False}
                result = cu.integrate_interval_cuda(st, cfg, None, cfg.dt_s, **kw)
                if enabled:
                    self.assertIsInstance(result, StepDiagnostics)
                    self.assertEqual(result.maximum_cohesion_degree, 1)
                    degree.assert_called_once_with(st)
                else:
                    self.assertIsNone(result)
                    degree.assert_not_called()
                session.add_cohesion_links.assert_called_once_with(st,cfg)
                session.download.assert_called_once_with(st)
                self.assertEqual((st.step,st.time_s), (1,cfg.dt_s))

    def test_failed_steps_still_abort_in_both_modes(self):
        cfg = runner.slab_config(8, 1, 1, 2.233)
        for status, error in [(2,"exceeded"),(3,"invalid substep"),(4,"Safety stop"),(5,"singular")]:
            for enabled in (False,True):
                st, session = self.stub(status)
                with self.subTest(status=status,enabled=enabled), patch.object(cu, "_session", return_value=session):
                    with self.assertRaisesRegex((RuntimeError,FloatingPointError),error):
                        cu.integrate_interval_cuda(st,cfg,None,cfg.dt_s,diagnostics=enabled)
                    self.assertEqual((st.step,st.time_s),(0,0.))

    @unittest.skipUnless(os.environ.get("TEST_CUDA") == "1", "requires NVIDIA GPU")
    def test_gpu_outputs_and_interval_reports(self):
        cfg = runner.slab_config(8, 1, 1, 2.233)
        cfg.duration_s = .004
        cfg.output_interval_s = .002
        with TemporaryDirectory() as tmp:
            paths = [Path(tmp)/n for n in ("production.npz","diagnostic.npz")]
            for mode, path in zip((False,True),paths):
                log = StringIO()
                with redirect_stdout(log):
                    runner.run_slab(cfg,path,8,1,1,runner.provenance(),diagnostics=mode)
                if mode:
                    lines = log.getvalue().splitlines()
                    self.assertEqual(len(lines),2)
                    for line,steps in zip(lines,("1-2","3-4")):
                        self.assertIn(f"steps={steps}]",line)
                        self.assertIn("peak_cohesive_degree=",line)
                        self.assertRegex(line,r"internal_substeps=[1-9][0-9]*")
                else:
                    self.assertEqual(log.getvalue(),"")
            with np.load(paths[0]) as a, np.load(paths[1]) as b:
                self.assertEqual(set(a.files),set(b.files))
                for k in ("frames_done","state_step","times_s","frame_gpu_substeps","cohesion_count",
                          "cohesion_pairs","filopodia_node_ids","seed","config_json"):
                    np.testing.assert_array_equal(a[k],b[k])
                for k in ("nodes_um","platelets_um"):
                    np.testing.assert_allclose(a[k],b[k],atol=1e-9,rtol=0)
