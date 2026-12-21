import json
import sys
from itertools import permutations
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from scipy.spatial.transform import Rotation

from registration.match_markers import apply, kabsch
from registration.refine_pose import refine_pose
from register import register

CT_BLUE = [0.2, 0.55, 0.93]


def pts(X, n=None):
    """Round points to 0.01 mm and keep at most n of them."""
    if n is not None and len(X) > n:
        X = X[np.random.default_rng(0).choice(len(X), n, replace=False)]
    return np.round(X, 2).tolist()


def rnd(x, n=3):
    """Round values to n decimals."""
    return np.round(np.asarray(x, float), n).tolist()


def pose(T, m):
    """Convert a transform to a quaternion (w, x, y, z) and the new position of the mesh centroid m."""
    x, y, z, w = Rotation.from_matrix(T[:3, :3]).as_quat()
    return {"q": rnd([w, x, y, z], 6), "c": rnd(apply(T, m[None])[0])}


if __name__ == "__main__":
    config = json.loads(Path(sys.argv[1]).read_text())
    out = Path(config["presentation_dir"])
    threshold, tol = config["fiducial_threshold_hu"], config["match_tolerance_mm"]

    r = register(config)
    ct = r.ct
    P, Q = r.mesh_mk, r.ct_mk[r.pair]  # matching fiducials
    m = r.points.mean(0)

    # fiducial voxels in the CT and fiducial vertices on the mesh
    voxels = ct.to_world(np.argwhere(ct.hu > threshold))
    organ = set(map(tuple, r.points))
    spheres = np.array([v for v in r.vertices if tuple(v) not in organ])

    # radius of each mesh fiducial
    gap = cdist(spheres, P)
    radii = [np.sqrt(np.mean(gap[gap.argmin(1) == i, i]**2)) for i in range(len(P))]

    # axial slice through the fiducials, with and without the threshold
    k = int((ct.hu > threshold).sum((0, 1)).argmax())
    hu = ct.hu[:, :, k].T  # (y, x)
    gray = np.clip((hu + 200) / 500, 0, 1)[..., None].repeat(3, axis=2)
    plt.imsave(out / "ct_slice.png", gray, origin="lower")
    gray[hu > threshold] = CT_BLUE
    plt.imsave(out / "ct_threshold.png", gray, origin="lower")

    # every candidate in the clique search
    d, Dm = cdist(P, P), cdist(r.ct_mk, r.ct_mk)
    triples = [list(t) for t in permutations(range(len(r.ct_mk)), 3)]
    passes, hyps = [], []
    for t in triples:
        passes.append(bool(np.abs(d[:3, :3] - Dm[np.ix_(t, t)]).max() <= tol))
        if passes[-1]:
            T = kabsch(P[:3], r.ct_mk[t])
            gap = cdist(apply(T, P), r.ct_mk).min(1)
            hyps.append({"triple": t, "pose": pose(T, m), "landed": int((gap < tol).sum())})
    winner = [h["triple"] for h in hyps].index(r.pair[:3].tolist())

    # transform after each ICP iteration
    iterates = [r.T_markers]
    while not np.allclose(iterates[-1], r.T) and len(iterates) < config["icp_max_iterations"]:
        iterates.append(refine_pose(r.T_markers, r.points, r.surface, len(iterates), config["icp_step_tolerance"]))

    # distance to the CT surface after each iteration, locally averaged
    near = cKDTree(r.points).query_ball_point(r.points, config["misfit_smoothing_mm"])
    resid, rms = [], []
    for T in iterates:
        s = r.surface.signed_distance(apply(T, r.points))[0]
        rms.append(np.sqrt(np.mean(s**2)))
        resid.append(rnd([s[n].mean() for n in near], 2))
    moved = np.linalg.norm(apply(r.T, r.points) - apply(r.T_markers, r.points), axis=1).max()

    # target registration error
    tre = np.linalg.norm(apply(r.T, P) - Q, axis=1)

    data = {
        "ct": {"threshold": threshold,
               "slice_z": round(float(ct.to_world(np.array([0, 0, k]))[2]), 1),
               "surface": pts(r.surface.points, 5000), "voxels": pts(voxels),
               "voxel_marker": cdist(voxels, r.ct_mk).argmin(1).tolist(), "markers": pts(r.ct_mk)},
        "mesh": {"organ": pts(r.points), "spheres": pts(spheres), "markers": pts(r.mesh_mk),
                 "radii": rnd(radii), "centre": rnd(m)},
        "clique": {"tol": tol, "triples": triples, "pass": passes, "hyps": hyps, "winner": winner,
                   "base": rnd([d[0, 1], d[0, 2], d[1, 2]], 1), "pair": r.pair.tolist()},
        "svd": {"centred": {"q": [1, 0, 0, 0], "c": rnd(m + Q.mean(0) - P.mean(0))},
                "markers": pose(r.T_markers, m),
                "fre": rnd(np.linalg.norm(apply(r.T_markers, P) - Q, axis=1), 2)},
        "icp": {"poses": [pose(T, m) for T in iterates], "rms": rnd(rms),
                "resid": resid, "moved": round(float(moved), 2)},
        "tre": {"final": pose(r.T, m), "T": rnd(r.T, 4), "tre": rnd(tre, 2)},
    }
    (out / "data.js").write_text("window.DATA = " + json.dumps(data, separators=(",", ":")) + ";\n")
    print(f"{sum(passes)} of {len(triples)} triples pass; winner {winner}; ICP {len(iterates) - 1} iterations, "
          f"RMS {rms[0]:.3f} -> {rms[-1]:.3f} mm")
    print(f"Wrote {out / 'data.js'}; open {out / 'index.html'} in a browser")
