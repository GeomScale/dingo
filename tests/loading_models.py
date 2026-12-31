# dingo : a python library for metabolic networks sampling and analysis
# dingo is part of GeomScale project

# Licensed under GNU LGPL.3, see LICENCE file

import unittest
import os
import cobra
from dingo.loading_models import parse_cobra_model

class TestParseCobraModel(unittest.TestCase):

    def load_model(self):
        input_file_json = os.getcwd() + "/ext_data/e_coli_core.json"
        return cobra.io.load_json_model(input_file_json)

    def test_objective_coefficient_one(self):

        model = self.load_model()
        res = parse_cobra_model(model)
        biomass_index, biomass_function = res[5], res[6]

        self.assertEqual(model.reactions[biomass_index].id, "BIOMASS_Ecoli_core_w_GAM")
        self.assertEqual(biomass_function[biomass_index], 1)
        self.assertEqual(biomass_function.sum(), 1)

    def test_objective_coefficient_not_one(self):

        model = self.load_model()
        model.objective = {model.reactions.get_by_id("BIOMASS_Ecoli_core_w_GAM"): 2}
        res = parse_cobra_model(model)

        self.assertEqual(model.reactions[res[5]].id, "BIOMASS_Ecoli_core_w_GAM")
        self.assertEqual(res[6][res[5]], 2)

    def test_no_objective(self):

        model = self.load_model()
        model.objective = {}

        with self.assertRaises(ValueError):
            parse_cobra_model(model)

if __name__ == "__main__":
    unittest.main()
