# dingo : a python library for metabolic networks sampling and analysis
# dingo is part of GeomScale project

# Licensed under GNU LGPL.3, see LICENCE file

import math
import os
import sys
import unittest
import numpy as np
from dingo import MetabolicNetwork, PolytopeSampler
from dingo.pyoptinterface_based_impl import set_default_solver
from volestipy import HPolytope


def _hypercube(d, half_width=1.0):
    A = np.vstack((np.eye(d), -np.eye(d))).astype(np.float64)
    b = np.full(2 * d, half_width, dtype=np.float64)
    return A, b


def _box(widths):
    d = len(widths)
    A = np.vstack((np.eye(d), -np.eye(d))).astype(np.float64)
    b = np.concatenate((np.asarray(widths, dtype=np.float64), np.zeros(d, dtype=np.float64)))
    return A, b


def _simplex(d):
    A = np.vstack((-np.eye(d), np.ones((1, d)))).astype(np.float64)
    b = np.concatenate((np.zeros(d, dtype=np.float64), np.ones(1, dtype=np.float64)))
    return A, b


class TestVolume(unittest.TestCase):

    def test_hypercube_all_methods(self):
        d = 5
        exact = 2.0 ** d
        A, b = _hypercube(d, half_width=1.0)

        for vol_method, walk_method in (
            ("cooling_balls", "billiard"),
            ("cooling_gaussian", "gaussian_CDHR"),
            ("sequence_of_balls", "CDHR"),
        ):
            vol = PolytopeSampler.volume_of_polytope(
                A, b, vol_method=vol_method, walk_method=walk_method, epsilon=0.1, seed=42
            )
            rel_err = abs(vol - exact) / exact
            self.assertLess(
                rel_err,
                0.25,
                f"{vol_method}/{walk_method}: got {vol}, expected {exact}",
            )

    def test_log_volume_and_seed_reproducibility(self):
        d = 5
        exact_log = d * math.log(2.0)
        A, b = _hypercube(d, half_width=1.0)

        lv1 = PolytopeSampler.volume_of_polytope(
            A, b, vol_method="cooling_balls", walk_method="billiard",
            epsilon=0.1, seed=1234, log_volume=True
        )
        lv2 = PolytopeSampler.volume_of_polytope(
            A, b, vol_method="cooling_balls", walk_method="billiard",
            epsilon=0.1, seed=1234, log_volume=True
        )
        self.assertEqual(lv1, lv2)
        self.assertAlmostEqual(lv1, exact_log, delta=0.25)

    def test_anisotropic_box_with_rounding(self):
        widths = [1.0, 100.0, 0.01, 10.0]
        exact = 10.0
        A, b = _box(widths)

        vol = PolytopeSampler.volume_of_polytope(
            A, b,
            vol_method="cooling_balls",
            walk_method="billiard",
            epsilon=0.1,
            rounding_method="john_position",
            seed=7,
        )
        self.assertLess(abs(vol - exact) / exact, 0.25)

    def test_simplex(self):
        d = 5
        exact = 1.0 / math.factorial(d)
        A, b = _simplex(d)

        vol = PolytopeSampler.volume_of_polytope(
            A, b,
            vol_method="cooling_balls",
            walk_method="billiard",
            epsilon=0.1,
            seed=11,
        )
        self.assertLess(abs(vol - exact) / exact, 0.25)

    def test_invalid_arguments_raise(self):
        A, b = _hypercube(3)
        P = HPolytope(A, b)

        with self.assertRaises(ValueError):
            P.compute_volume(vol_method="unknown", walk_method="billiard")
        with self.assertRaises(ValueError):
            # Mismatched walk for cooling_gaussian (previously returned uninitialized memory)
            P.compute_volume(vol_method="cooling_gaussian", walk_method="CDHR")
        with self.assertRaises(ValueError):
            P.compute_volume(walk_len=0)
        with self.assertRaises(ValueError):
            P.compute_volume(epsilon=-0.1)

    def test_metabolic_network_flux_volume(self):
        input_file_json = os.path.join(os.getcwd(), "ext_data", "e_coli_core.json")
        model = MetabolicNetwork.from_json(input_file_json)
        model.set_opt_percentage(90)
        sampler = PolytopeSampler(model)

        A0, b0, _, _ = sampler.get_polytope()
        A_before, b_before = A0.copy(), b0.copy()

        log_vol_john = sampler.compute_volume(
            vol_method="cooling_balls",
            walk_method="billiard",
            epsilon=0.15,
            rounding_method="john_position",
            seed=42,
            log_volume=True,
        )
        log_vol_barrier = sampler.compute_volume(
            vol_method="cooling_balls",
            walk_method="billiard",
            epsilon=0.15,
            rounding_method="log_barrier",
            seed=42,
            log_volume=True,
        )
        self.assertTrue(math.isfinite(log_vol_john))
        self.assertTrue(math.isfinite(log_vol_barrier))
        # Different rounding transforms must agree after Jacobian adjustment
        self.assertAlmostEqual(log_vol_john, log_vol_barrier, delta=0.5)
        # compute_volume must not mutate sampler's stored polytope
        self.assertTrue(np.array_equal(sampler.A, A_before))
        self.assertTrue(np.array_equal(sampler.b, b_before))

    def test_embedded_subspace_jacobian(self):
        from dingo.utils import get_matrices_of_full_dim_polytope

        # 3D box [0,2] x [0,5] x [0,10] (exact volume 100.0) embedded in R^6
        rng = np.random.default_rng(0)
        Q, _ = np.linalg.qr(rng.normal(size=(6, 6)))
        Aeq = Q[:, 3:].T
        beq = np.zeros(3)
        B = Q[:, :3].T
        A = np.vstack((B, -B))
        b = np.array([2.0, 5.0, 10.0, 0.0, 0.0, 0.0])

        Af, bf, N, _ = get_matrices_of_full_dim_polytope(A, b, Aeq, beq)
        log_vol_full = PolytopeSampler.volume_of_polytope(
            Af, bf, epsilon=0.1, seed=42, log_volume=True
        )
        svals = np.linalg.svd(N, compute_uv=False)
        vol_subspace = math.exp(log_vol_full + float(np.sum(np.log(svals))))
        self.assertLess(abs(vol_subspace - 100.0) / 100.0, 0.25)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        set_default_solver(sys.argv[1])
        sys.argv.pop(1)
    unittest.main()
