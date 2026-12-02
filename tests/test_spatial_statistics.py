import importlib.util
from pathlib import Path
import unittest

path = Path(__file__).resolve().parents[1] / 'analysis/06_spatial/spatial_statistics.py'
spec = importlib.util.spec_from_file_location('stats', path)
stats = importlib.util.module_from_spec(spec)
spec.loader.exec_module(stats)

class SpatialStatisticsTests(unittest.TestCase):
    def test_bh_matches_known_values(self):
        self.assertEqual(stats.bh_adjust([0.01, 0.04, 0.03]), [0.03, 0.04, 0.04])

    def test_constant_values_have_p_one(self):
        rows = [dict(sample_id=str(i), sex='M', condition=c, score=1)
                for i,c in enumerate(['Air','Air','Hyperoxia','Hyperoxia'])]
        self.assertEqual(stats.exact_stratified_test(rows, 'score'), (0.0, 1.0, 6))

    def test_unequal_sex_sizes_use_pooled_means(self):
        rows = [dict(sample_id=str(i), sex=s, condition=c, score=v)
                for i,(s,c,v) in enumerate([('M','Air',0),('M','Hyperoxia',2),
                  ('M','Hyperoxia',4),('F','Air',10),('F','Air',12),('F','Hyperoxia',20)])]
        effect,p,n = stats.exact_stratified_test(rows,'score')
        self.assertAlmostEqual(effect, 4/3)
        self.assertEqual(n,9)
        self.assertGreaterEqual(p, 1/9)

    def test_duplicate_sample_ids_fail(self):
        rows = [dict(sample_id='same', sex='M', condition=c, score=1)
                for c in ['Air','Hyperoxia']]
        with self.assertRaises(ValueError):stats.exact_stratified_test(rows,'score')

if __name__ == '__main__':unittest.main()
