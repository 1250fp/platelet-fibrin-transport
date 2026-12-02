"""The GPU step reply controls integration and fail-fast behavior, not reporting."""
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from planarclot import cuda_mechanics as cu, mechanical_runner as runner


class IntegratorSafetyTests(unittest.TestCase):
    def setUp(self):
        self.cfg = runner.slab_config(8, 1, 1, 2.233)
        self.st = SimpleNamespace(step=0, time_s=0.)
        self.session = Mock(noise_substeps=0)

    def advance(self):
        with patch.object(cu, "_session", return_value=self.session):
            return cu.integrate_interval_cuda(self.st, self.cfg, None, self.cfg.dt_s)

    def test_substeps_finish_one_outer_interval(self):
        self.session.integrate_chunk.side_effect = [(1, 0, .0005, 0.), (1, 0, 0., 0.)]
        self.assertIsNone(self.advance())
        self.assertEqual(self.session.noise_substeps, 2)
        self.assertEqual((self.st.step, self.st.time_s), (1, self.cfg.dt_s))
        self.session.add_cohesion_links.assert_called_once_with(self.st, self.cfg)
        self.session.download.assert_called_once_with(self.st)

    def test_failures_do_not_advance_the_outer_clock(self):
        for code, error in [(2, "exceeded"), (3, "invalid substep"), (4, "requested 1.25 um"),
                            (5, "singular"), (99, "Unexpected CUDA")]:
            self.session.integrate_chunk.return_value = (0, code, self.cfg.dt_s, 1.25)
            with self.subTest(code=code), self.assertRaisesRegex((RuntimeError, FloatingPointError), error):
                self.advance()
            self.assertEqual((self.st.step, self.st.time_s), (0, 0.))
