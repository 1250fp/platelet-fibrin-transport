"""Regression checks for permanent-link uploads and neighbor search; no time integration."""
from copy import deepcopy
import os
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from planarclot import cohesion
from planarclot.config import PlanarClotConfig
from planarclot.cuda_mechanics import CudaSession
from planarclot.state import SimulationState


class LinkUpload(unittest.TestCase):
    def test_restart_append_and_reallocation(self):
        s = CudaSession.__new__(CudaSession)
        s.runtime = Mock()
        s.cohesion_count = -1
        s.cohesion_pairs = Mock(pointer=1000, nbytes=32)
        s.cohesion_l0 = Mock(pointer=2000, nbytes=32)
        st = SimpleNamespace(cohesion_pairs=[(0, 1), (1, 2)], cohesion_L0_um=[.05, .09])

        def check(start):
            s.runtime.upload.reset_mock()
            s._upload_cohesion(st)
            if start is None:
                s.runtime.upload.assert_not_called()
                return
            (pairs, _), (lengths, _) = s.runtime.upload.call_args_list
            self.assertEqual((pairs[0], lengths[0]), (1000 + 8*start, 2000 + 8*start))
            np.testing.assert_array_equal(pairs[1], st.cohesion_pairs[start:])
            np.testing.assert_array_equal(lengths[1], st.cohesion_L0_um[start:])

        check(0)  # fresh session from a checkpoint with pre-existing links
        check(None)
        st.cohesion_pairs.append((2, 3))
        st.cohesion_L0_um.append(.04)
        check(2)
        st.cohesion_pairs.extend([(3, 4), (4, 5)])
        st.cohesion_L0_um.extend([.03, .02])
        check(0)
        s.cohesion_pairs.ensure.assert_called_once_with(64)
        s.cohesion_l0.ensure.assert_called_once_with(64)
        check(None)


@unittest.skipUnless(os.environ.get("PLANARCLOT_TEST_CUDA") == "1", "opt-in frozen CUDA geometry")
class FrozenSearch(unittest.TestCase):
    def test_candidates_and_accepted_order_match_all_pairs(self):
        r = 0.1
        # Negative cells, exactly on/just beyond cutoff, coincident nodes, and
        # distant cells aliasing the same lookup bucket (no periodic distance).
        xy = np.array([[0., 0.], [r, 0.], [np.nextafter(r, np.inf), 0.],
                       [-.01, -.01], [.01, .01], [.01, .01], [8., 8.],
                       [8.04, 8.], [-.13, 0.], [-.12, 0.], [.124, .124], [.126, .126]])
        n = len(xy)
        neighbors = [[1], [0]] + [[] for _ in range(n - 2)]
        st = SimulationState(xy, np.empty((0, 2)), np.array([[0, 1]]), np.array([r]),
                             np.empty((0, 3), int), np.empty(0), np.empty(0),
                             [frozenset({0 if i in (0, 3) else i}) for i in range(n)],
                             [[0], [0]] + [[] for _ in range(n - 2)], neighbors)
        cfg = PlanarClotConfig(cohesion_distance_um=r)
        ref = deepcopy(st)
        gpu = CudaSession(st, cfg)
        for frame in range(2):
            if frame:
                st.nodes_um[6] = [-.13, .01]  # moves to a different neighborhood
                ref.nodes_um[:] = st.nodes_um
                gpu._upload_positions(st)
            st.time_s = ref.time_s = float(frame)
            dx, dy = st.nodes_um.T
            expected = [(i, j) for i in range(n) for j in range(i + 1, n)
                        if (dx[j]-dx[i])*(dx[j]-dx[i]) + (dy[j]-dy[i])*(dy[j]-dy[i]) <= r*r]
            inv = gpu._index_cohesion_nodes(r)
            found = gpu._gather_cohesion_count(r*r, inv, 1)  # force output resize/retry
            self.assertEqual(sorted(zip(*gpu._download_cohesion_candidates(found))), expected)
            with patch.object(cohesion, "NeighborIndex") as index:
                index.return_value.query_pairs.return_value = expected
                cohesion.add_new_cohesion_links(ref, cfg)
            gpu.add_cohesion_links(st, cfg)
            self.assertEqual(st.cohesion_pairs, ref.cohesion_pairs)
            self.assertEqual(st.cohesion_birth_time_s, ref.cohesion_birth_time_s)
            np.testing.assert_allclose(st.cohesion_L0_um, ref.cohesion_L0_um, rtol=1e-14, atol=0)
