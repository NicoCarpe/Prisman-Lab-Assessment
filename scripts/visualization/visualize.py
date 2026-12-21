import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

MESH, MARKER, SURFACE = "#f47230", "#f2a600", "#c4c4c4"
TEXT, TEXT2, GRID = "#191919", "#666666", "#d9d9d9"
SEQUENTIAL = LinearSegmentedColormap.from_list("seq", ["#cce3fd", "#6aabf1", "#2370cd", "#0e3d7e"])
plt.rcParams.update({"font.size": 9, "axes.edgecolor": GRID, "axes.labelcolor": TEXT2, "xtick.color": TEXT2,
                     "ytick.color": TEXT2, "axes.titlecolor": TEXT, "axes.titlesize": 10, "figure.dpi": 130})


def tre_panel(ax, mesh, markers, tre, size=90, fontsize=8):
    """Draw the registered mesh with the TRE at each fiducial."""
    ax.computed_zorder = False  # draw the fiducials on top of the mesh
    ax.scatter(*mesh.T, s=3, c=SURFACE, linewidths=0)
    sc = ax.scatter(*markers.T, s=size, c=tre, cmap=SEQUENTIAL, vmin=0, edgecolors=TEXT, depthshade=False)
    for p, e in zip(markers, tre):
        ax.text(*p, f"   {e:.2f}", color=TEXT, fontsize=fontsize)
    return sc


def error_map(path, mesh, markers, tre):
    """Save a 3D figure of the TRE at each fiducial."""
    fig = plt.figure(figsize=(7.5, 5.6))
    ax = fig.add_subplot(projection="3d")
    ax.view_init(elev=30, azim=-50)
    for a in (ax.xaxis, ax.yaxis, ax.zaxis):
        a.pane.fill = False
        a.pane.set_edgecolor(GRID)
    sc = tre_panel(ax, mesh, markers, tre)
    fig.colorbar(sc, ax=ax, shrink=0.6, pad=0.13).set_label("TRE (mm)")
    ax.set_xlabel("x (LPS mm)")
    ax.set_ylabel("y")
    ax.set_zlabel("z")
    ax.set_title("Target registration error at the markers (grey = registered mesh)")
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


def ct_overlay(path, ct, mesh, markers, half_width=0.6, marker_radius=2.0):
    """Save three CT slices through the mesh centre with the registered mesh on top."""
    # slice indices at the mesh centre
    c = np.round((mesh.mean(0) - ct.origin) / ct.spacing).astype(int)
    lo, hi = ct.to_world(np.zeros(3)), ct.to_world(np.array(ct.hu.shape) - 1)

    fig, axes = plt.subplots(1, 3, figsize=(13, 4.6))
    for ax, (name, n, (a0, a1)) in zip(axes, [("Axial", 2, (0, 1)), ("Coronal", 1, (0, 2)), ("Sagittal", 0, (1, 2))]):
        ax.imshow(np.take(ct.hu, c[n], axis=n).T, cmap="gray", vmin=-200, vmax=300, origin="lower",
                  extent=[lo[a0], hi[a0], lo[a1], hi[a1]])

        # mesh vertices near the slice
        plane = ct.to_world(c)[n]
        near = np.abs(mesh[:, n] - plane) < half_width
        ax.scatter(mesh[near, a0], mesh[near, a1], s=6, c=MESH, linewidths=0)

        # fiducials that the slice passes through
        cut = np.abs(markers[:, n] - plane) < marker_radius
        ax.scatter(markers[cut, a0], markers[cut, a1], s=90, facecolors="none", edgecolors=MARKER, lw=1.5)

        ax.set_title(f"{name} slice {c[n]} ({'xyz'[n]} = {plane:.1f} mm)")
        ax.set_xlabel(f"{'xyz'[a0]} (LPS mm)")
        ax.set_ylabel(f"{'xyz'[a1]} (LPS mm)")
    fig.suptitle(f"CT (-200..300 HU); orange = registered mesh vertices within ±{half_width} mm of the slice; "
                 "yellow rings = CT markers", color=TEXT)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
