import json
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from registration.find_markers import ct_markers, mesh_markers
from registration.load_data import load_ct, load_mesh
from registration.match_markers import kabsch, match_markers
from registration.refine_pose import Surface, refine_pose


def register(config):
    """
    Run the registration.

    Args:
        config: settings from configs/config.json

    Returns:
        scans, fiducials, CT surface, initial alignment (T_markers) and final transform (T)
    """
    # load the scans
    ct = load_ct(config["ct_path"])
    vertices, faces = load_mesh(config["mesh_path"])

    # find the fiducials
    ct_mk = ct_markers(ct, config["fiducial_threshold_hu"])
    mesh_mk, points = mesh_markers(vertices, faces)

    # match the fiducials and compute the initial alignment
    pair = match_markers(mesh_mk, ct_mk, config["match_tolerance_mm"])
    T_markers = kabsch(mesh_mk, ct_mk[pair])

    # refine the alignment on the organ surface
    surface = Surface(ct, ct_mk, config["surface_level_hu"], config["surface_keep_out_mm"])
    T = refine_pose(T_markers, points, surface, config["icp_max_iterations"], config["icp_step_tolerance"])

    return SimpleNamespace(ct=ct, vertices=vertices, points=points, ct_mk=ct_mk, mesh_mk=mesh_mk, pair=pair,
                           surface=surface, T_markers=T_markers, T=T)


if __name__ == "__main__":
    config = json.loads(Path(sys.argv[1]).read_text())
    r = register(config)

    # write the transform
    output = Path(config["output_dir"])
    output.mkdir(exist_ok=True)
    np.savetxt(output / "transform.txt", r.T, fmt="%.10f")
    print(f"Wrote {output / 'transform.txt'}")
