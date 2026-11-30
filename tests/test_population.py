import unittest
from fractions import Fraction as F
from dustphysics.population import pivot_weights, coagulation_step

class PopulationTests(unittest.TestCase):
    def test_remap_count_mass_and_quadratic_bias(self):
        for left in range(1, 10):
            for right in range(left+1, 12):
                for step in range(21):
                    product = F(left)+F(step, 20)*(right-left)
                    pivots = (left, right)
                    weights = pivot_weights(pivots, product)
                    self.assertTrue(all(w >= 0 for _, w in weights))
                    self.assertEqual(sum(w for _, w in weights), 1)
                    self.assertEqual(sum(pivots[i]*w for i, w in weights), product)
                    self.assertEqual(sum(pivots[i]**2*w for i, w in weights)-product**2,
                                     (product-left)*(right-product))

    def test_self_collision_preserves_mass(self):
        result = coagulation_step([1, 3], [2, 0], [[1, 0], [0, 0]], F(1, 4))
        self.assertEqual(result, (F(5, 4), F(1, 4)))
        self.assertEqual(sum(m*n for m, n in zip([1,3], result)), 2)
        self.assertEqual(sum(result), F(3, 2))

    def test_cross_collision(self):
        result = coagulation_step([1,2,3], [2,3,0], [[0,1,0],[1,0,0],[0,0,0]], F(1,6))
        self.assertEqual(result, (1,2,1))
        self.assertEqual(sum(m*n for m,n in zip([1,2,3], result)), 8)

    def test_reject_overflow(self):
        with self.assertRaisesRegex(ValueError, "outside"):
            coagulation_step([1,2], [0,1], [[0,0],[0,1]], F(1,2))

    def test_reject_excess_loss(self):
        with self.assertRaisesRegex(ValueError, "positivity"):
            coagulation_step([1,2], [2,0], [[1,0],[0,0]], 1)

    def test_zero_dt(self):
        self.assertEqual(coagulation_step([1], [2], [[1]], 0), (2,))

    def test_reject_float(self):
        with self.assertRaises(TypeError):
            pivot_weights([1,3], 2.0)
