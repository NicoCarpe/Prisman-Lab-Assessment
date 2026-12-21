from dataclasses import dataclass
from pathlib import Path

import nrrd
import numpy as np


@dataclass
class CT:
    """CT volume and its position in world coordinates (LPS, mm)."""

    hu: np.ndarray       # voxel values (i, j, k)
    origin: np.ndarray   # position of voxel (0, 0, 0)
    spacing: np.ndarray  # voxel size along each axis

    def to_world(self, ijk):
        """Convert voxel indices to world coordinates."""
        return self.origin + self.spacing * ijk


def load_ct(path):
    """Load the CT volume from an NRRD file."""
    hu, header = nrrd.read(path)
    return CT(hu, header["space origin"], np.diag(header["space directions"]))


def load_mesh(path):
    """
    Load the mesh from an ASCII PLY file.

    Args:
        path: PLY file

    Returns:
        vertices (n, 3) and the vertex indices of each triangle (m, 3)
    """
    lines = Path(path).read_text().splitlines()
    n = int(lines[2].split()[-1])  # "element vertex n"
    start = lines.index("end_header") + 1

    # vertices come first, then one "3 a b c" line per triangle
    vertices = np.loadtxt(lines[start:start + n])
    faces = np.loadtxt(lines[start + n:], dtype=int)[:, 1:]
    return vertices, faces
