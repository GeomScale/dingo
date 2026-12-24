
from cobra.io import load_json_model
from dingo import MetabolicNetwork
from dingo.preprocess import PreProcess
from unittest.mock import patch
import unittest
import numpy as np


class _FakeReaction:
    def __init__(self, lower=-10.0, upper=1000.0):
        self._lower = lower
        self._upper = upper

    @property
    def lower_bound(self):
        return self._lower

    @lower_bound.setter
    def lower_bound(self, value):
        self._lower = value

    @property
    def upper_bound(self):
        return self._upper

    @upper_bound.setter
    def upper_bound(self, value):
        self._upper = value

    @property
    def bounds(self):
        return (self._lower, self._upper)

    @bounds.setter
    def bounds(self, value):
        self._lower, self._upper = value


class _FakeReactions:
    def __init__(self, reactions):
        self._reactions = reactions

    def get_by_id(self, reaction_id):
        return self._reactions[reaction_id]


class _FakeSolution:
    def __init__(self, objective_value):
        self.objective_value = objective_value


class _FakeModel:
    def __init__(self, reactions):
        self.reactions = _FakeReactions(reactions)
        self._optimize_calls = 0

    def optimize(self):
        self._optimize_calls += 1
        if self._optimize_calls == 1:
            return _FakeSolution(1.0)
        raise RuntimeError("infeasible")


class _FakeReducedModel:
    def __init__(self, reactions):
        self.reactions = reactions


class _FakeSampler:
    def generate_steady_states(self):
        return np.zeros((1, 10))


class TestPreprocess(unittest.TestCase):

    def test_mle_restores_objective_bound_on_failure(self):
        objective_reaction = _FakeReaction(lower=0.0, upper=1000.0)
        model = _FakeModel({"BIOMASS": objective_reaction})

        preprocess = PreProcess.__new__(PreProcess)
        preprocess._model = model
        preprocess._objective = "BIOMASS"
        preprocess._tol = 1e-6

        with patch(
            "dingo.preprocess.cobra.flux_analysis.flux_variability_analysis",
            side_effect=RuntimeError("FVA failed"),
        ):
            with self.assertRaises(RuntimeError):
                preprocess._metabolically_less_efficient()

        self.assertEqual(objective_reaction.lower_bound, 0.0)

    def test_reduce_extend_restores_bounds_when_optimize_raises(self):
        reaction = _FakeReaction(lower=-10.0, upper=1000.0)
        model = _FakeModel({"R1": reaction})
        final_model = object()

        preprocess = PreProcess.__new__(PreProcess)
        preprocess._model = model
        preprocess._tol = 1e-6
        preprocess._verbose = False
        preprocess._blocked_reactions = []
        preprocess._mle_reactions = []
        preprocess._zero_flux_reactions = []
        preprocess._initial_reactions = ["R1"]
        preprocess._essential_reactions = []
        preprocess._reaction_bounds_dict = {"R1": (-10.0, 1000.0)}

        with patch(
            "dingo.preprocess.MetabolicNetwork.from_cobra_model",
            side_effect=[_FakeReducedModel(["R1"]), final_model],
        ), patch("dingo.preprocess.PolytopeSampler", return_value=_FakeSampler()), patch(
            "dingo.preprocess.correlated_reactions",
            return_value=np.array([[1.0]]),
        ):
            removed_reactions, dingo_model = preprocess.reduce(extend=True)

        self.assertEqual(removed_reactions, [])
        self.assertIs(dingo_model, final_model)
        self.assertEqual(reaction.bounds, (-10.0, 1000.0))

    def test_preprocess(self):

        # load cobra model
        cobra_model = load_json_model("ext_data/e_coli_core.json")
        
        # convert cobra to dingo model
        initial_dingo_model = MetabolicNetwork.from_cobra_model(cobra_model)
        
        # perform an FBA to find the initial FBA solution
        initial_fba_solution = initial_dingo_model.fba()[1]


        # call the reduce function from the PreProcess class 
        # with extend=False to remove reactions from the model        
        obj = PreProcess(cobra_model, tol=1e-5, open_exchanges=False, verbose=False)  
        removed_reactions, final_dingo_model = obj.reduce(extend=False)      
        
        # calculate the count of removed reactions with extend set to False        
        removed_reactions_count = len(removed_reactions)
        self.assertTrue( 46 - removed_reactions_count == 0 )

        # calculate the count of reactions with bounds equal to 0 
        # with extend set to False from the dingo model
        dingo_removed_reactions = np.sum((final_dingo_model.lb == 0) & (final_dingo_model.ub == 0))
        self.assertTrue( 46 - dingo_removed_reactions == 0 )
        
        # perform an FBA to check the solution after reactions removal
        final_fba_solution = final_dingo_model.fba()[1]
        self.assertTrue(abs(final_fba_solution - initial_fba_solution) < 1e-03)       


        # load models in cobra and dingo format again to restore bounds
        cobra_model = load_json_model("ext_data/e_coli_core.json")
        
        # convert cobra to dingo model
        initial_dingo_model = MetabolicNetwork.from_cobra_model(cobra_model)
     
        # call the reduce function from the PreProcess class 
        # with extend=True to remove additional reactions from the model        
        obj = PreProcess(cobra_model, tol=1e-6, open_exchanges=False, verbose=False)        
        removed_reactions, final_dingo_model = obj.reduce(extend=True)        
    
        # calculate the count of removed reactions with extend set to True        
        removed_reactions_count = len(removed_reactions)
        self.assertTrue( 46 - removed_reactions_count <= 0 )

        # calculate the count of reactions with bounds equal to 0 
        # with extend set to True from the dingo model
        dingo_removed_reactions = np.sum((final_dingo_model.lb == 0) & (final_dingo_model.ub == 0))
        self.assertTrue( 46 - dingo_removed_reactions <= 0 )
        
        # perform an FBA to check the result after reactions removal
        final_fba_solution = final_dingo_model.fba()[1]
        self.assertTrue(abs(final_fba_solution - initial_fba_solution) < 1e-03)   


if __name__ == "__main__":
    unittest.main()

 