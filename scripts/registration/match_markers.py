from itertools import permutations

import numpy as np
from scipy.spatial.distance import cdist


def apply(T, X):
    """Apply a rigid transform T (4, 4) to points X (n, 3)."""
    return X @ T[:3, :3].T + T[:3, 3]


def kabsch(P, Q):
    """
    Compute the least-squares rigid transform between paired points with an SVD.

    Args:
        P: points to align (n, 3)
        Q: matching target points (n, 3)

    Returns:
        rigid transform (4, 4) that maps P onto Q
    """
    # SVD of the centred points
    p, q = P.mean(0), Q.mean(0)
    U, _, Vt = np.linalg.svd((P - p).T @ (Q - q))

    # rotation without a reflection
    D = np.diag([1, 1, np.linalg.det(Vt.T @ U.T)])
    R = Vt.T @ D @ U.T

    T = np.eye(4)
    T[:3, :3], T[:3, 3] = R, q - R @ p
    return T


def match_markers(mesh_mk, ct_mk, tol):
    """
    Match the mesh fiducials to the CT fiducials with a constrained clique search.

    Args:
        mesh_mk: mesh fiducial centres (n, 3)
        ct_mk: CT fiducial centres (m, 3)
        tol: distance tolerance in mm

    Returns:
        index of the matching CT fiducial for each mesh fiducial (n,)
    """
    d, D = cdist(mesh_mk[:3], mesh_mk[:3]), cdist(ct_mk, ct_mk)

    # compare three mesh fiducials with every ordered set of three CT fiducials
    for t in map(list, permutations(range(len(ct_mk)), 3)):
        # skip the set if the distances do not agree
        if np.abs(d - D[np.ix_(t, t)]).max() > tol:
            continue

        # align the mesh with this set and keep it if every mesh fiducial lands on a CT fiducial
        T = kabsch(mesh_mk[:3], ct_mk[t])
        gap = cdist(apply(T, mesh_mk), ct_mk)  # (n, m)
        if gap.min(1).max() < tol:
            return gap.argmin(1)

    raise ValueError("no set of CT fiducials matches all the mesh fiducials")
