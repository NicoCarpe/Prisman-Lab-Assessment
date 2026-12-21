import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
from skimage.measure import marching_cubes

from registration.match_markers import apply


class Surface:
    """
    Organ surface extracted from the CT, without the fiducials.

    Args:
        ct: CT volume
        markers: CT fiducial centres (n, 3)
        level_hu: HU level of the surface, about halfway between air and organ
        keep_out: radius removed around each fiducial in mm
    """

    def __init__(self, ct, markers, level_hu, keep_out):
        # extract the surface in world coordinates
        points, _, normals, _ = marching_cubes(ct.hu, level_hu, spacing=tuple(ct.spacing))
        points += ct.origin

        # remove the fiducials
        organ = cKDTree(markers).query(points)[0] > keep_out
        self.points, self.normals = points[organ], normals[organ]
        self.tree = cKDTree(self.points)

    def signed_distance(self, p):
        """
        Compute the distance to the surface along its normal.

        Args:
            p: points (n, 3)

        Returns:
            distance (n,), positive outside the organ, and surface normal (n, 3)
        """
        i = self.tree.query(p)[1]
        return np.sum(self.normals[i] * (p - self.points[i]), 1), self.normals[i]


def refine_pose(T, points, surface, max_iter, tol):
    """
    Refine the alignment on the organ surface with point-to-plane ICP.

    Args:
        T: initial transform (4, 4)
        points: organ vertices of the mesh (n, 3)
        surface: organ surface from the CT
        max_iter: maximum number of iterations
        tol: stop when the update is smaller than this

    Returns:
        refined transform (4, 4)
    """
    for _ in range(max_iter):
        # pair each mesh point with the nearest surface point
        p = apply(T, points)
        d, n = surface.signed_distance(p)

        # solve for the small rotation w and translation t that reduce the distances
        c = p.mean(0)
        A = np.c_[np.cross(p - c, n), n]
        w, t = np.split(np.linalg.lstsq(A, -d, rcond=None)[0], [3])

        # update the transform, rotating about the centroid c
        R = Rotation.from_rotvec(w).as_matrix()
        step = np.eye(4)
        step[:3, :3], step[:3, 3] = R, c + t - R @ c
        T = step @ T

        if np.linalg.norm(w) + np.linalg.norm(t) < tol:
            break

    return T
