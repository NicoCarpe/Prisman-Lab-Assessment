import json
import sys
from pathlib import Path

import numpy as np

from registration.match_markers import apply
from register import register
from visualization.visualize import ct_overlay, error_map

if __name__ == "__main__":
    config = json.loads(Path(sys.argv[1]).read_text())
    output = Path(config["output_dir"])
    r = register(config)

    # target registration error at the fiducials
    tre = np.linalg.norm(apply(r.T, r.mesh_mk) - r.ct_mk[r.pair], axis=1)
    rms = np.sqrt(np.mean(tre**2))

    # write the results
    with open(output / "evaluation.txt", "w") as f:
        f.write(f"TRE at each fiducial (mm): {np.round(tre, 2)}\n")
        f.write(f"RMS (mm): {rms:.2f}\n")
        f.write(f"Maximum (mm): {tre.max():.2f}\n")

    # draw the figures
    mesh = apply(r.T, r.points)
    error_map(output / "error_map.png", mesh, r.ct_mk[r.pair], tre)
    ct_overlay(output / "ct_overlay.png", r.ct, mesh, r.ct_mk)

    print(f"TRE {rms:.2f} mm RMS, {tre.max():.2f} mm maximum")
    print(f"Wrote evaluation.txt, error_map.png and ct_overlay.png to {output}")
