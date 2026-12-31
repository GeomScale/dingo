# dingo : a python library for metabolic networks sampling and analysis
# dingo is part of GeomScale project

# Copyright (c) 2021 Apostolos Chalkis
# Copyright (c) 2024 Ke Shi

# Licensed under GNU LGPL.3, see LICENCE file


import numpy as np
import warnings
import math
from dingo.MetabolicNetwork import MetabolicNetwork
from dingo.utils import (
    map_samples_to_steady_states,
    get_matrices_of_low_dim_polytope,
    get_matrices_of_full_dim_polytope,
)

from dingo.pyoptinterface_based_impl import fba,fva,inner_ball,remove_redundant_facets

from volestipy import HPolytope


class PolytopeSampler:
    def __init__(self, metabol_net):

        if not isinstance(metabol_net, MetabolicNetwork):
            raise Exception("An unknown input object given for initialization.")

        self._metabolic_network = metabol_net
        self._A = []
        self._b = []
        self._N = []
        self._N_shift = []
        self._T = []
        self._T_shift = []
        self._parameters = {}
        self._parameters["nullspace_method"] = "sparseQR"
        self._parameters["opt_percentage"] = self.metabolic_network.parameters[
            "opt_percentage"
        ]
        self._parameters["distribution"] = "uniform"
        self._parameters["first_run_of_mmcs"] = True
        self._parameters["remove_redundant_facets"] = True

        self._parameters["tol"] = 1e-06
        self._parameters["solver"] = None

    def get_polytope(self):
        """A member function to derive the corresponding full dimensional polytope
        and a isometric linear transformation that maps the latter to the initial space.
        """

        if (
            len(self._A) == 0
            or len(self._b) == 0
            or len(self._N) == 0
            or len(self._N_shift) == 0
            or len(self._T) == 0
            or len(self._T_shift) == 0
        ):

            (
                max_flux_vector,
                max_objective,
            ) = self._metabolic_network.fba()

            if (
                self._parameters["remove_redundant_facets"]
            ):

                A, b, Aeq, beq = remove_redundant_facets(
                    self._metabolic_network.lb,
                    self._metabolic_network.ub,
                    self._metabolic_network.S,
                    self._metabolic_network.objective_function,
                    self._parameters["opt_percentage"],
                    self._parameters["solver"],
                )
            else:

                (
                    min_fluxes,
                    max_fluxes,
                    max_flux_vector,
                    max_objective,
                ) = self._metabolic_network.fva()

                A, b, Aeq, beq = get_matrices_of_low_dim_polytope(
                    self._metabolic_network.S,
                    self._metabolic_network.lb,
                    self._metabolic_network.ub,
                    min_fluxes,
                    max_fluxes,
                )

            if (
                A.shape[0] != b.size
                or A.shape[1] != Aeq.shape[1]
                or Aeq.shape[0] != beq.size
            ):
                raise Exception("Preprocess for full dimensional polytope failed.")

            A = np.vstack((A, -self._metabolic_network.objective_function))

            b = np.append(
                b,
                -np.floor(max_objective / self._parameters["tol"])
                * self._parameters["tol"]
                * self._parameters["opt_percentage"]
                / 100,
            )

            (
                self._A,
                self._b,
                self._N,
                self._N_shift,
            ) = get_matrices_of_full_dim_polytope(A, b, Aeq, beq)

            n = self._A.shape[1]
            self._T = np.eye(n)
            self._T_shift = np.zeros(n)

        return self._A, self._b, self._N, self._N_shift

    def generate_steady_states(
        self, ess=1000, psrf=False, parallel_mmcs=False, num_threads=1
    ):
        """A member function to sample steady states.

        Keyword arguments:
        ess -- the target effective sample size
        psrf -- a boolean flag to request PSRF smaller than 1.1 for all marginal fluxes
        parallel_mmcs -- a boolean flag to request the parallel mmcs
        num_threads -- the number of threads to use for parallel mmcs
        """

        self.get_polytope()

        P = HPolytope(self._A, self._b)

        self._A, self._b, Tr, Tr_shift, samples = P.mmcs(
            ess, psrf, parallel_mmcs, num_threads, self._parameters["solver"]
        )

        if self._parameters["first_run_of_mmcs"]:
            steady_states = map_samples_to_steady_states(
                samples, self._N, self._N_shift
            )
            self._parameters["first_run_of_mmcs"] = False
        else:
            steady_states = map_samples_to_steady_states(
                samples, self._N, self._N_shift, self._T, self._T_shift
            )

        self._T = np.dot(self._T, Tr)
        self._T_shift = np.add(self._T_shift, Tr_shift)

        return steady_states

    def generate_steady_states_no_multiphase(
        self, method = 'billiard_walk', n=1000, burn_in=0, thinning=1,
        variance=1.0, bias_vector=None
    ):
        """A member function to sample steady states.

        Keyword arguments:
        method -- An MCMC method to sample, i.e. {'billiard_walk', 'cdhr', 'rdhr', 'ball_walk', 'dikin_walk', 'john_walk', 'vaidya_walk', 'gaussian_hmc_walk', 'exponential_hmc_walk', 'hmc_leapfrog_gaussian', 'hmc_leapfrog_exponential'}
        n -- the number of steady states to sample
        burn_in -- the number of points to burn before sampling
        thinning -- the walk length of the chain
        """
        if method == "mmcs":
            raise ValueError("method cannot be 'mmcs'. Use generate_steady_states() instead.")

        self.get_polytope()

        P = HPolytope(self._A, self._b)

        if bias_vector is None:
            bias_vector = np.ones(self._A.shape[1], dtype=np.float64)
        else:
            bias_vector = bias_vector.astype('float64')

        samples = P.generate_samples(method.encode('utf-8'), n, burn_in, thinning, variance, bias_vector, self._parameters["solver"])
        samples_T = samples.T

        steady_states = map_samples_to_steady_states(
                samples_T, self._N, self._N_shift
            )

        return steady_states

    def compute_volume(
        self,
        vol_method="cooling_balls",
        walk_method="billiard",
        walk_len=1,
        epsilon=0.1,
        rounding_method="john_position",
        seed=None,
        log_volume=False,
    ):
        """Approximate the d-dimensional volume of the metabolic network's flux polytope.

        Because the full-dimensional polytope in `PolytopeSampler` is derived through
        the nullspace/scaling map `N` (and optionally a rounding transform `T`), the
        volume in the original flux subspace is adjusted by the log-Jacobians of `N`,
        `self._T`, and any temporary rounding step.

        Keyword arguments:
        vol_method -- volume algorithm: {'cooling_balls', 'cooling_gaussian', 'sequence_of_balls'}
        walk_method -- random walk compatible with `vol_method`
        walk_len -- walk length per sample step
        epsilon -- relative error tolerance (> 0)
        rounding_method -- optional rounding before volume estimation (e.g. 'john_position'), or None
        seed -- integer RNG seed for reproducibility (None uses current time)
        log_volume -- if True, return natural log of the volume (recommended in high dimensions)
        """
        self.get_polytope()

        solver = self._parameters["solver"]
        A_vol = np.ascontiguousarray(self._A, dtype=np.float64)
        b_vol = np.ascontiguousarray(self._b, dtype=np.float64)

        log_jac_round = 0.0
        if rounding_method is not None:
            P_init = HPolytope(A_vol, b_vol)
            A_vol, b_vol, Tr, _, _ = P_init.rounding(rounding_method, solver)
            A_vol = np.ascontiguousarray(A_vol, dtype=np.float64)
            b_vol = np.ascontiguousarray(b_vol, dtype=np.float64)
            _, log_jac_round = np.linalg.slogdet(Tr)

        P_vol = HPolytope(A_vol, b_vol)
        log_vol_poly = P_vol.compute_volume(
            walk_len=walk_len,
            epsilon=epsilon,
            vol_method=vol_method,
            walk_method=walk_method,
            seed=seed,
            log_volume=True,
            solver=solver,
        )

        # Account for the linear maps from the sampled polytope back to flux space:
        # x = N (T z + T_shift) + N_shift, where N includes gmscale column scaling.
        singular_vals = np.linalg.svd(self._N, compute_uv=False)
        log_jac_N = float(np.sum(np.log(singular_vals)))
        _, log_jac_T = np.linalg.slogdet(self._T)

        total_log_vol = float(log_vol_poly + log_jac_round + log_jac_T + log_jac_N)
        if log_volume:
            return total_log_vol
        return float(np.exp(total_log_vol))

    @staticmethod
    def volume_of_polytope(
        A,
        b,
        vol_method="cooling_balls",
        walk_method="billiard",
        walk_len=1,
        epsilon=0.1,
        rounding_method=None,
        seed=None,
        log_volume=False,
        solver=None,
    ):
        """Approximate the volume of a full-dimensional H-polytope {x | A x <= b}.

        Keyword arguments:
        A -- an mxn matrix containing the facet normal vectors row-wise
        b -- an m-dimensional vector such that A x <= b
        vol_method -- volume algorithm: {'cooling_balls', 'cooling_gaussian', 'sequence_of_balls'}
        walk_method -- random walk compatible with `vol_method`
        walk_len -- walk length per sample step
        epsilon -- relative error tolerance (> 0)
        rounding_method -- optional rounding before volume estimation (e.g. 'john_position'), or None
        seed -- integer RNG seed for reproducibility (None uses current time)
        log_volume -- if True, return natural log of the volume
        solver -- LP solver name for inner-ball computation (None uses default)
        """
        A_vol = np.ascontiguousarray(A, dtype=np.float64)
        b_vol = np.ascontiguousarray(b, dtype=np.float64)

        log_jac_round = 0.0
        if rounding_method is not None:
            P_init = HPolytope(A_vol, b_vol)
            A_vol, b_vol, Tr, _, _ = P_init.rounding(rounding_method, solver)
            A_vol = np.ascontiguousarray(A_vol, dtype=np.float64)
            b_vol = np.ascontiguousarray(b_vol, dtype=np.float64)
            _, log_jac_round = np.linalg.slogdet(Tr)

        P_vol = HPolytope(A_vol, b_vol)
        log_vol_poly = P_vol.compute_volume(
            walk_len=walk_len,
            epsilon=epsilon,
            vol_method=vol_method,
            walk_method=walk_method,
            seed=seed,
            log_volume=True,
            solver=solver,
        )

        total_log_vol = float(log_vol_poly + log_jac_round)
        if log_volume:
            return total_log_vol
        return float(np.exp(total_log_vol))

    @staticmethod
    def sample_from_polytope(
        A, b, ess=1000, psrf=False, parallel_mmcs=False, num_threads=1, solver=None
    ):
        """A static function to sample from a full dimensional polytope.

        Keyword arguments:
        A -- an mxn matrix that contains the normal vectors of the facets of the polytope row-wise
        b -- a m-dimensional vector, s.t. A*x <= b
        ess -- the target effective sample size
        psrf -- a boolean flag to request PSRF smaller than 1.1 for all marginal fluxes
        parallel_mmcs -- a boolean flag to request the parallel mmcs
        num_threads -- the number of threads to use for parallel mmcs
        """

        P = HPolytope(A, b)

        A, b, Tr, Tr_shift, samples = P.mmcs(
            ess, psrf, parallel_mmcs, num_threads, solver
        )


        return samples

    @staticmethod
    def sample_from_polytope_no_multiphase(
        A, b, method = 'billiard_walk', n=1000, burn_in=0, thinning=1, variance=1.0, bias_vector=None, solver=None
    ):
        """A static function to sample from a full dimensional polytope with an MCMC method.

        Keyword arguments:
        A -- an mxn matrix that contains the normal vectors of the facets of the polytope row-wise
        b -- a m-dimensional vector, s.t. A*x <= b
        method -- An MCMC method to sample, i.e. {'billiard_walk', 'cdhr', 'rdhr', 'ball_walk', 'dikin_walk', 'john_walk', 'vaidya_walk', 'gaussian_hmc_walk', 'exponential_hmc_walk', 'hmc_leapfrog_gaussian', 'hmc_leapfrog_exponential'}
        n -- the number of steady states to sample
        burn_in -- the number of points to burn before sampling
        thinning -- the walk length of the chain
        """
        if bias_vector is None:
            bias_vector = np.ones(A.shape[1], dtype=np.float64)
        else:
            bias_vector = bias_vector.astype('float64')

        P = HPolytope(A, b)

        samples = P.generate_samples(method.encode('utf-8'), n, burn_in, thinning, variance, bias_vector, solver)

        samples_T = samples.T
        return samples_T

    @staticmethod
    def round_polytope(
        A, b, method = "john_position", solver = None
    ):
        P = HPolytope(A, b)
        A, b, Tr, Tr_shift, round_value = P.rounding(method, solver)

        return A, b, Tr, Tr_shift

    @staticmethod
    def sample_from_fva_output(
        min_fluxes,
        max_fluxes,
        objective_function,
        max_objective,
        S,
        opt_percentage=100,
        ess=1000,
        psrf=False,
        parallel_mmcs=False,
        num_threads=1,
        solver = None
    ):
        """A static function to sample steady states when the output of FVA is given.

        Keyword arguments:
        min_fluxes -- minimum values of the fluxes, i.e., a n-dimensional vector
        max_fluxes -- maximum values for the fluxes, i.e., a n-dimensional vector
        objective_function -- the objective function
        max_objective -- the maximum value of the objective function
        S -- stoichiometric matrix
        opt_percentage -- consider solutions that give you at least a certain
                      percentage of the optimal solution (default is to consider
                      optimal solutions only)
        ess -- the target effective sample size
        psrf -- a boolean flag to request PSRF smaller than 1.1 for all marginal fluxes
        parallel_mmcs -- a boolean flag to request the parallel mmcs
        num_threads -- the number of threads to use for parallel mmcs
        """

        A, b, Aeq, beq = get_matrices_of_low_dim_polytope(
            S, min_fluxes, max_fluxes, opt_percentage, tol
        )

        A = np.vstack((A, -objective_function))
        b = np.append(
            b,
            -(opt_percentage / 100)
            * self._parameters["tol"]
            * math.floor(max_objective / self._parameters["tol"]),
        )

        A, b, N, N_shift = get_matrices_of_full_dim_polytope(A, b, Aeq, beq)

        P = HPolytope(A, b)

        A, b, Tr, Tr_shift, samples = P.mmcs(
            ess, psrf, parallel_mmcs, num_threads, solver
        )

        steady_states = map_samples_to_steady_states(samples, N, N_shift)

        return steady_states

    @property
    def A(self):
        return self._A

    @property
    def b(self):
        return self._b

    @property
    def T(self):
        return self._T

    @property
    def T_shift(self):
        return self._T_shift

    @property
    def N(self):
        return self._N

    @property
    def N_shift(self):
        return self._N_shift

    @property
    def metabolic_network(self):
        return self._metabolic_network

    def facet_redundancy_removal(self, value):
        self._parameters["remove_redundant_facets"] = value

    def set_solver(self, solver):
        self._parameters["solver"] = solver

    def set_distribution(self, value):

        self._parameters["distribution"] = value

    def set_nullspace_method(self, value):

        self._parameters["nullspace_method"] = value

    def set_tol(self, value):

        self._parameters["tol"] = value

    def set_opt_percentage(self, value):

        self._parameters["opt_percentage"] = value
