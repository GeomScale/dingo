# dingo : a python library for metabolic networks sampling and analysis
# dingo is part of GeomScale project

# Licensed under GNU LGPL.3, see LICENCE file

import unittest
import os
import sys
import numpy as np
from dingo import MetabolicNetwork, PolytopeSampler
from dingo.pyoptinterface_based_impl import set_default_solver


class TestRepeatedSampling(unittest.TestCase):

    def assert_within_bounds(self, model, steady_states, tol=1e-05):
        lb = model.lb[:, None]
        ub = model.ub[:, None]
        self.assertTrue(np.all(steady_states >= lb - tol))
        self.assertTrue(np.all(steady_states <= ub + tol))

    def test_repeated_mmcs_calls(self):

        input_file_json = os.getcwd() + "/ext_data/e_coli_core.json"
        model = MetabolicNetwork.from_json(input_file_json)
        sampler = PolytopeSampler(model)

        A0, b0, _, _ = sampler.get_polytope()
        A0, b0 = A0.copy(), b0.copy()

        for _ in range(3):
            steady_states = sampler.generate_steady_states(ess=1000)
            self.assert_within_bounds(model, steady_states)

            # mmcs normalizes the rows, so compare them up to scale
            expected = np.c_[A0 @ sampler.T, b0 - A0 @ sampler.T_shift]
            actual = np.c_[sampler.A, sampler.b]
            expected /= np.linalg.norm(expected[:, :-1], axis=1)[:, None]
            actual /= np.linalg.norm(actual[:, :-1], axis=1)[:, None]
            self.assertTrue(np.allclose(actual, expected, atol=1e-06))

    def test_no_multiphase_after_mmcs(self):

        input_file_json = os.getcwd() + "/ext_data/e_coli_core.json"
        model = MetabolicNetwork.from_json(input_file_json)
        sampler = PolytopeSampler(model)

        sampler.generate_steady_states(ess=1000)
        steady_states = sampler.generate_steady_states_no_multiphase(n=1000)
        self.assert_within_bounds(model, steady_states)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        set_default_solver(sys.argv[1])
        sys.argv.pop(1)
    unittest.main()
