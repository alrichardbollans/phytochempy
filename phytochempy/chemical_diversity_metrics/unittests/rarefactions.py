import os
import unittest

import pandas as pd

from phytochempy.chemical_diversity_metrics import add_pathway_information_columns, get_group_level_version_for_all_pathways, \
    get_pathway_based_diversity_measures, NP_PATHWAYS, rarefy_diversity_for_group, compile_rarified_calculations
from phytochempy.chemical_diversity_metrics.compound_distance_metrics import calculate_FAD_measures
from phytochempy.compound_properties import get_npclassifier_classes_from_df

_input_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'inputs')


class MyTestCase(unittest.TestCase):

    def setUp(self):
        df = pd.DataFrame({'Standard_SMILES': ['C(C)O', 'CO', 'C(C)N', 'C', 'CO'], 'Groups': ['A', 'A', 'A', 'B', 'B']})
        self.df = get_npclassifier_classes_from_df(df, 'Standard_SMILES', _input_dir)

    def test_multiple(self):
        rarified_A = rarefy_diversity_for_group(self.df, 'Groups', 'A', 2, ['FAD', 'MFAD', 'APWD'], calculate_FAD_measures)

        FADs = calculate_FAD_measures(self.df, 'Groups')
        AFADS = FADs[FADs['Groups'] == 'A']
        BFADS = FADs[FADs['Groups'] == 'B']

        assert round(rarified_A[0]['APWD_Rare'], 2) == round(AFADS['APWD'].iloc[0], 2)  # APWD is similar when target size is similar to group size

        rarified_B = rarefy_diversity_for_group(self.df, 'Groups', 'B', 2, ['FAD', 'MFAD', 'APWD'], calculate_FAD_measures)
        assert round(rarified_B[0]['APWD_Rare'], 2) == round(BFADS['APWD'].iloc[0], 2)  # APWD is similar when target size is similar to group size
        assert round(rarified_B[0]['FAD_Rare'], 2) == round(BFADS['FAD'].iloc[0], 2)  # FAD is similar when target size is same as group size

        print(AFADS)

    def test_pways(self):

        rarified_A = rarefy_diversity_for_group(self.df, 'Groups', 'A', 3, ['H', 'Hbc', 'G', 'J'], get_pathway_based_diversity_measures,
                                                compound_id_col='Standard_SMILES', iterations=10)

        FADs = get_pathway_based_diversity_measures(self.df, 'Groups','Standard_SMILES')
        AFADS = FADs[FADs['Groups'] == 'A']
        BFADS = FADs[FADs['Groups'] == 'B']

        assert round(rarified_A[0]['H_Rare'], 2) == round(AFADS['H'].iloc[0], 2)


        # H is similar when target size is similar to group size
        try:
            rarified_B = rarefy_diversity_for_group(self.df, 'Groups', 'B', 3, ['H', 'Hbc', 'G', 'J'], get_pathway_based_diversity_measures,
                                                    compound_id_col='Standard_SMILES', iterations=10)
        except ValueError:
            print('ok')
        else:
            raise ValueError

    def test_compiling(self):
        fad_all_groups, pathway_all_groups = compile_rarified_calculations(self.df, 'Groups',2, 'Standard_SMILES', 10)

        assert len(fad_all_groups) == 2
        assert len(pathway_all_groups) == 2
        print(fad_all_groups)

        baseline_fad_measures  = calculate_FAD_measures(self.df, 'Groups')
        assert len(baseline_fad_measures) == 2

        for g in baseline_fad_measures['Groups'].values:
            for m in ['FAD', 'MFAD', 'APWD']:
                apwd = baseline_fad_measures[baseline_fad_measures['Groups'] == g][m].iloc[0]

                rare_apwd = fad_all_groups[fad_all_groups['Groups'] == g][f'{m}_Rare'].iloc[0]
                if m == 'APWD':
                    assert apwd < rare_apwd * 1.1
                    assert apwd > rare_apwd * 0.9
                else:
                    assert rare_apwd <= apwd

        baseline_pathway_measures = get_pathway_based_diversity_measures(self.df, 'Groups','Standard_SMILES')
        for g in baseline_pathway_measures['Groups'].values:
            for m in ['H', 'Hbc', 'G', 'J']:
                apwd = baseline_pathway_measures[baseline_pathway_measures['Groups'] == g][m].iloc[0]
                rare_apwd = pathway_all_groups[pathway_all_groups['Groups'] == g][f'{m}_Rare'].iloc[0]
                if m == 'J':
                    assert apwd < rare_apwd * 1.1
                    assert apwd > rare_apwd * 0.9
                else:
                    assert rare_apwd <= apwd


if __name__ == '__main__':
    unittest.main()
