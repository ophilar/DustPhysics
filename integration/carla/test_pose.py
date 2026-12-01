"""Native CARLA client contract checks; no mock simulator."""
import unittest

import carla
import numpy as np

from scripts.capture_carla_snapshot import right_handed_pose


class CarlaPoseTests(unittest.TestCase):
    def test_translation_and_general_rotation(self):
        transform = carla.Transform(carla.Location(3., 7., 11.),
                                   carla.Rotation(pitch=23., yaw=41., roll=-17.))
        mirror = np.diag([1., -1., 1., 1.])
        matrix = np.asarray(right_handed_pose(transform))
        np.testing.assert_allclose(matrix, mirror @ transform.get_matrix() @ mirror,
                                   atol=2e-6, rtol=2e-6)
        np.testing.assert_allclose(matrix[:3, 3], [3., -7., 11.])
        np.testing.assert_allclose(matrix[:3, :3].T @ matrix[:3, :3],
                                   np.eye(3), atol=2e-6)
        self.assertAlmostEqual(np.linalg.det(matrix[:3, :3]), 1., places=6)
