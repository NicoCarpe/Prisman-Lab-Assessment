import json
import sys
from pathlib import Path

import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from scipy.spatial import cKDTree

from registration.match_markers import apply
from register import register
from visualization.visualize import MESH, TEXT, plt, tre_panel

CT_GREY = "#8c8c8c"
DIVERGING = LinearSegmentedColormap.from_list("div", ["#257de0", "#cfcfcf", "#ec4647"])  # inside, on, outside
plt.rcParams.update({"font.size": 8, "axes.titlesize": 8, "savefig.dpi": 300})


def view(ax, *clouds, zoom=1.35):
    """Set an orthographic view that fits the point clouds."""
    X = np.vstack(clouds)
    lo, hi = X.min(0), X.max(0)
    ax.set_proj_type("ortho")
    ax.view_init(elev=52, azim=-120)
    ax.set(xlim=(lo[0], hi[0]), ylim=(lo[1], hi[1]), zlim=(lo[2], hi[2]))
    ax.set_box_aspect(hi - lo, zoom=zoom)
    ax.set_axis_off()


def misfit(r, T, radius):
    """Compute the distance from the mesh to the CT surface, averaged within a radius in mm, and its RMS."""
    s = r.surface.signed_distance(apply(T, r.points))[0]
    near = cKDTree(r.points).query_ball_point(r.points, radius)
    return np.array([s[n].mean() for n in near]), np.sqrt(np.mean(s**2))


if __name__ == "__main__":
    config = json.loads(Path(sys.argv[1]).read_text())
    out = Path(config["report_figures_dir"])
    vmax = config["misfit_range_mm"]

    r = register(config)
    ct_surf = r.surface.points[np.random.default_rng(0).choice(len(r.surface.points), 6000, replace=False)]
    P, Q = r.mesh_mk, r.ct_mk[r.pair]  # matching fiducials
    fig = plt.figure(figsize=(7.0, 1.6))
    panel = lambda k: fig.add_axes([0.235 * k, 0.17, 0.235, 0.6], projection="3d")

    # (a) the two scans before registration
    ax = panel(0)
    ax.scatter(*ct_surf.T, s=0.5, c=CT_GREY, linewidths=0, rasterized=True)
    ax.scatter(*r.points.T, s=1, c=MESH, linewidths=0, rasterized=True)
    ax.scatter(*r.ct_mk.T, s=10, c=TEXT, depthshade=False)
    ax.scatter(*P.T, s=10, c=MESH, edgecolors=TEXT, linewidths=0.5, depthshade=False)
    view(ax, ct_surf, r.points, zoom=1.2)
    ax.set_title("(a) Input\nCT (grey), mesh (orange)")

    # (b, c) distance to the CT surface after each stage
    rms = []
    for k, (T, name) in enumerate([(r.T_markers, "(b) Initial alignment"), (r.T, "(c) Surface refinement")]):
        d, e = misfit(r, T, config["misfit_smoothing_mm"])
        rms.append(e)
        ax = panel(k + 1)
        mesh = apply(T, r.points)
        sc = ax.scatter(*mesh.T, s=1.6, c=d, cmap=DIVERGING, vmin=-vmax, vmax=vmax, linewidths=0, rasterized=True)
        view(ax, mesh)
        ax.set_title(f"{name}\nRMS distance {e:.2f} mm")
    cb = fig.colorbar(sc, cax=fig.add_axes([0.30, 0.14, 0.34, 0.03]), orientation="horizontal",
                      ticks=[-vmax, 0, vmax])
    cb.ax.set_xticklabels([f"{vmax} mm inside", "on the CT surface", f"{vmax} mm outside"], fontsize=7)

    # (d) TRE at each fiducial
    tre = np.linalg.norm(apply(r.T, P) - Q, axis=1)
    mesh = apply(r.T, r.points)
    ax = panel(3)
    tre_panel(ax, mesh, Q, tre, size=22, fontsize=7)
    view(ax, mesh, zoom=1.2)
    ax.set_title("(d) TRE at each fiducial\nin mm")
    fig.savefig(out / "overview.pdf")
    plt.close(fig)

    # numbers used in the report
    print(f"surface RMS {rms[0]:.2f} -> {rms[1]:.2f} mm")
    print(f"TRE {np.round(tre, 2)} RMS {np.sqrt(np.mean(tre**2)):.2f}, max {tre.max():.2f} mm")
    print(f"Wrote {out / 'overview.pdf'}")
