import numpy as np
from scipy import ndimage
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components


def ct_markers(ct, threshold_hu):
    """
    Find the fiducial centres in the CT.

    Args:
        ct: CT volume
        threshold_hu: threshold between the organ (~40 HU) and the fiducials (~2000 HU)

    Returns:
        fiducial centres (n, 3) in world coordinates
    """
    # group the connected voxels above the threshold
    blobs, n = ndimage.label(ct.hu > threshold_hu)

    # intensity-weighted centroid of each group
    ijk = ndimage.center_of_mass(ct.hu, blobs, range(1, n + 1))
    return ct.to_world(np.array(ijk))


def fit_sphere(P):
    """
    Fit a sphere to points by linear least squares.

    Args:
        P: points (n, 3)

    Returns:
        centre (3,)
    """
    # solve |p|^2 = 2 c.p + k for the centre c and the constant k
    A = np.c_[2 * P, np.ones(len(P))]
    return np.linalg.lstsq(A, (P**2).sum(1), rcond=None)[0][:3]


def mesh_markers(vertices, faces):
    """
    Find the fiducial centres on the mesh.

    Args:
        vertices: mesh vertices (n, 3)
        faces: vertex indices of each triangle (m, 3)

    Returns:
        fiducial centres (k, 3) and the organ vertices
    """
    # split the mesh into connected pieces
    a, b = faces.ravel(), np.roll(faces, 1, axis=1).ravel()
    edges = coo_matrix((np.ones(len(a)), (a, b)))
    piece = connected_components(edges, directed=False)[1]

    # the largest piece is the organ, the others are fiducials
    organ = np.bincount(piece).argmax()
    centres = np.array([fit_sphere(vertices[piece == k]) for k in np.unique(piece) if k != organ])
    return centres, vertices[piece == organ]
