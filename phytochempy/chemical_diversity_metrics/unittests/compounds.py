import unittest

import pandas as pd

from phytochempy.chemical_diversity_metrics.compound_distance_metrics import calculate_FAD_measures, \
    _sum_pairwise_distances


class MyTestCase(unittest.TestCase):

    def setUp(self):
        pass

    def test_zero(self):
        df = pd.DataFrame({'Standard_SMILES': ['C(C)O', 'C(C)O']})
        distmat, N = _sum_pairwise_distances(df['Standard_SMILES'])
        assert distmat == 0, f'{distmat}'

    def test_one(self):
        df1 = pd.DataFrame({'Standard_SMILES': ['C(C)O', 'CO'], 'Groups': ['A', 'A']})
        distmat, N = _sum_pairwise_distances(df1['Standard_SMILES'])
        assert distmat > 0

        FADs = calculate_FAD_measures(df1, 'Groups')
        assert FADs['FAD'].iloc[0] == distmat * 2
        assert FADs['MFAD'].iloc[0] == (distmat * 2) / 2
        assert FADs['APWD'].iloc[0] == (distmat * 2) / 2

    def test_two(self):
        df = pd.DataFrame({'Standard_SMILES': ['C(C)O', 'CO', 'C(C)N'], 'Groups': ['A', 'A', 'A']})
        distmat, N = _sum_pairwise_distances(df['Standard_SMILES'])
        assert N == 3

        FADs = calculate_FAD_measures(df, 'Groups')
        assert FADs['FAD'].iloc[0] == distmat * 2
        assert FADs['MFAD'].iloc[0] == (distmat * 2) / 3
        assert FADs['APWD'].iloc[0] == (distmat * 2) / 6

    def test_multiple(self):
        df = pd.DataFrame({'Standard_SMILES': ['C(C)O', 'CO', 'C(C)N', 'C', 'CO'], 'Groups': ['A', 'A', 'A', 'B', 'B']})
        distmatA, N = _sum_pairwise_distances(df[df['Groups'] == 'A']['Standard_SMILES'])
        distmatB, NB = _sum_pairwise_distances(df[df['Groups'] == 'B']['Standard_SMILES'])
        assert N == 3

        assert NB == 2

        FADs = calculate_FAD_measures(df, 'Groups')
        AFADS = FADs[FADs['Groups'] == 'A']
        BFADS = FADs[FADs['Groups'] == 'B']
        assert AFADS['FAD'].iloc[0] == distmatA * 2
        assert BFADS['FAD'].iloc[0] == distmatB * 2

        assert AFADS['MFAD'].iloc[0] == (distmatA * 2) / 3
        assert BFADS['MFAD'].iloc[0] == (distmatB * 2) / 2

        assert AFADS['APWD'].iloc[0] == (distmatA * 2) / 6
        assert BFADS['APWD'].iloc[0] == (distmatB * 2) / 2

    def test_examples(self):
        # from Comastoma tenellum
        df = pd.DataFrame({'Standard_SMILES': ['COc1cc(O)c2c(=O)c3c(O)c(OC)ccc3oc2c1', 'COc1cc(O)c2c(=O)c3c(OC)c(OC)ccc3oc2c1'],
                           'Groups': ['Comastoma tenellum', 'Comastoma tenellum']})

        FADs = calculate_FAD_measures(df, 'Groups')
        print(FADs)

        r = _sum_pairwise_distances(df['Standard_SMILES'])
        print(r)


if __name__ == '__main__':
    unittest.main()
