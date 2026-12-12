"""
Animate the SolidWorks slider-crank using the real CAD meshes (cad/meshes/*.stl).

    left         3-D view of the CAD parts, moved by the computed kinematics
    top right    side view along the joint axis (orthographic projection of the same
                 CAD) with frames N, C, R, the points A, G, B and velocity vectors
    bottom right slider velocity and acceleration versus crank angle

The animation is played in REAL TIME: one crank revolution at 20 rpm takes 3.00 s,
so 60 frames at 20 frames per second is exactly one revolution.

How the parts move (all positions from slider_crank.kinematics()):
    crank + crank pin   rotate about the pivot O by (theta - theta0)
    connecting rod      rotates about its crank-pin joint by (psi - psi0) and goes with A
    slider              translates along the rail by x_B - x_B0
    base and rail       fixed
(theta0, psi0, x_B0 describe the pose in which the STEP file was exported.)

Run:  python src/animate.py      -> results/slider_crank.gif, .mp4, frame_preview.png
"""
import os

import imageio.v2 as imageio
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import trimesh
from matplotlib.collections import PolyCollection
from matplotlib.patches import Patch
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

import slider_crank as sc

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
MESH = os.path.join(ROOT, "cad", "meshes")
OUT = os.path.join(ROOT, "results")
os.makedirs(OUT, exist_ok=True)

RPM = 20.0
FPS = 20
N_FRAMES = int(round(60.0 / RPM * FPS))        # 60 frames = one revolution in real time

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, MUTED, GRID = "#191919", "#666666", "#e6e6e6"

p = sc.load_params()
w = RPM * 2 * np.pi / 60
theta_f = 2 * np.pi * np.arange(N_FRAMES) / N_FRAMES
K = sc.kinematics(theta_f, w, 0.0, p)
A0 = p["r"] * 1e3 * np.array([np.cos(p["theta0"]), np.sin(p["theta0"])])   # mm, snapshot pose
PSI0, XB0 = p["psi0"], p["xB0"] * 1e3

# ------------------------------------------------------------------ meshes
PARTS = ["cs_wall", "cs_mechanism", "cs_holder", "cs_pin", "cs_cyl", "cs_arm"]
TRI = {n: trimesh.load(os.path.join(MESH, f"{n}.stl")).triangles.copy() for n in PARTS}   # mm
COLOR = {                         # SolidWorks-tutorial-like colours
    "cs_wall": (0.60, 0.62, 0.67), "cs_mechanism": (0.50, 0.54, 0.62),
    "cs_holder": (0.93, 0.72, 0.12), "cs_cyl": (0.93, 0.45, 0.62),
    "cs_arm": (0.145, 0.49, 0.88), "cs_pin": (0.96, 0.45, 0.19),
}
PIN_RENDER = TRI["cs_cyl"].copy()
_c = PIN_RENDER[..., :2].reshape(-1, 2).mean(axis=0)
PIN_RENDER[..., :2] = _c + 0.97 * (PIN_RENDER[..., :2] - _c)      # 3 % thinner: avoids z-fighting only
PRIORITY = {n: 0.01 * i for i, n in enumerate(PARTS)}       # tie-break for equal-height faces
LIGHT = np.array([0.35, -0.45, 0.82])
LIGHT /= np.linalg.norm(LIGHT)


def rot_about(tris, ang, c):
    """Rotate triangles by ang about the z-parallel line through (c_x, c_y)."""
    out = tris.copy()
    x, y = tris[..., 0] - c[0], tris[..., 1] - c[1]
    ca, sa = np.cos(ang), np.sin(ang)
    out[..., 0] = c[0] + ca * x - sa * y
    out[..., 1] = c[1] + sa * x + ca * y
    return out


def pose(i):
    th, psi = theta_f[i], K["psi"][i]
    A = K["pos_A"][:, i] * 1e3
    xB = K["pos_B"][0, i] * 1e3
    slider = TRI["cs_pin"].copy()
    slider[..., 0] += xB - XB0
    rod = rot_about(TRI["cs_arm"], psi - PSI0, A0)
    rod[..., :2] += A - A0
    return {
        "cs_wall": TRI["cs_wall"], "cs_mechanism": TRI["cs_mechanism"],
        "cs_holder": rot_about(TRI["cs_holder"], th - p["theta0"], (0, 0)),
        "cs_cyl": rot_about(PIN_RENDER, th - p["theta0"], (0, 0)),
        "cs_arm": rod, "cs_pin": slider,
    }


def shade(tris, rgb):
    n = np.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0])
    n /= np.linalg.norm(n, axis=1, keepdims=True) + 1e-12
    lam = 0.38 + 0.62 * np.abs(n @ LIGHT)                 # two-sided lighting
    col = np.ones((len(tris), 4))
    col[:, :3] = np.array(rgb) * lam[:, None]
    return col


def scene3d(i):
    parts = pose(i)
    tris = np.concatenate([parts[n] for n in PARTS])
    cols = np.concatenate([shade(parts[n], COLOR[n]) for n in PARTS])
    return tris, cols


def side_view(parts):
    """Orthographic view along -z (viewer at +z): upward-facing triangles, far ones first."""
    polys, cols, key = [], [], []
    for n in PARTS:
        t = parts[n]
        nz = np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0])[:, 2]
        t = t[nz > 1e-6]
        polys.append(t[:, :, :2])
        key.append(t[:, :, 2].mean(axis=1) + PRIORITY[n])
        cols.append(np.tile(np.array(COLOR[n]) * (0.38 + 0.62 * LIGHT[2]), (len(t), 1)))
    polys, cols, key = np.concatenate(polys), np.concatenate(cols), np.concatenate(key)
    order = np.argsort(key, kind="stable")
    return polys[order], cols[order]


# ------------------------------------------------------------------ figure
fig = plt.figure(figsize=(11, 6.2), dpi=90)
gs = fig.add_gridspec(2, 2, width_ratios=[1.08, 1], height_ratios=[1.05, 1],
                      left=0.012, right=0.965, top=0.885, bottom=0.075,
                      wspace=0.10, hspace=0.30)
ax3 = fig.add_subplot(gs[:, 0], projection="3d")
ax2 = fig.add_subplot(gs[0, 1])
sub = gs[1, 1].subgridspec(2, 1, hspace=0.62)
axv, axa = fig.add_subplot(sub[0]), fig.add_subplot(sub[1])

tris0, cols0 = scene3d(0)
coll = Poly3DCollection(tris0, facecolors=cols0, edgecolors=cols0, linewidths=0.2)
ax3.add_collection3d(coll)
ax3.set_xlim(-80, 295)
ax3.set_ylim(-60, 70)
ax3.set_zlim(-30, 30)
ax3.set_box_aspect((375, 130, 60), zoom=1.05)
ax3.view_init(elev=50, azim=-78)
ax3.set_axis_off()
fig.text(0.29, 0.905, "CAD model (SolidWorks parts)", fontsize=10, color=INK, ha="center")
fig.legend(handles=[Patch(color=COLOR["cs_holder"], label="crank"),
                    Patch(color=COLOR["cs_arm"], label="connecting rod"),
                    Patch(color=COLOR["cs_pin"], label="slider"),
                    Patch(color=COLOR["cs_cyl"], label="crank pin"),
                    Patch(color=COLOR["cs_mechanism"], label="fixed base / rail")],
           loc="lower left", bbox_to_anchor=(0.01, 0.0), ncol=5, fontsize=8,
           frameon=False, handlelength=1.0, columnspacing=1.2)

# strip charts: slider velocity and acceleration (one revolution)
deg = np.linspace(0, 360, 721)
Kf = sc.kinematics(np.radians(deg), w, 0.0, p)
vB, aB = Kf["vel_B"][0] * 1e3, Kf["acc_B"][0] * 1e3
for ax_, y_, lab in ((axv, vB, "Slider velocity ẋ_B (mm/s)"),
                     (axa, aB, "Slider acceleration ẍ_B (mm/s²)")):
    ax_.plot(deg, y_, color=BLUE, lw=2)
    ax_.axhline(0, color=MUTED, lw=0.8)
    ax_.set_xlim(0, 360)
    ax_.set_xticks([0, 90, 180, 270, 360])
    ax_.set_title(lab, fontsize=9, color=INK, loc="left", pad=3)
    ax_.tick_params(labelsize=8, colors=MUTED)
    ax_.grid(color=GRID, lw=0.8)
    for s_ in ("top", "right"):
        ax_.spines[s_].set_visible(False)
    ax_.set_ylim(1.2 * y_.min(), 1.2 * y_.max())
axv.set_xticklabels([])
axa.set_xlabel("crank angle θ (deg)", fontsize=9)
vline_v = axv.axvline(0, color=INK, lw=1)
vline_a = axa.axvline(0, color=INK, lw=1)
dot_v, = axv.plot([0], [vB[0]], "o", color=BLUE, ms=7, mec="white", mew=1.5, zorder=5)
dot_a, = axa.plot([0], [aB[0]], "o", color=BLUE, ms=7, mec="white", mew=1.5, zorder=5)
fig.suptitle(f"Slider-crank (SolidWorks cs_assem): real-time motion at {RPM:.0f} rpm "
             f"(r = {p['r']*1e3:.0f} mm, l = {p['l']*1e3:.0f} mm)", fontsize=11, color=INK, y=0.99)

VSC = 0.36       # mm of arrow per (mm/s) of speed in the side view


def arrow(ax, x0, y0, x1, y1, color, lw=1.6, z=8):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0), zorder=z,
                arrowprops=dict(arrowstyle="-|>", color=color, lw=lw, shrinkA=0, shrinkB=0,
                                mutation_scale=9))


def draw_frame(ax, o, ang, L, color, labels):
    for k_, lab in enumerate(labels):
        a = ang + k_ * np.pi / 2
        e = np.array([np.cos(a), np.sin(a)])
        arrow(ax, o[0], o[1], o[0] + L * e[0], o[1] + L * e[1], color)
        ax.text(o[0] + (L + 6) * e[0], o[1] + (L + 6) * e[1], lab, color=color, fontsize=8.5,
                ha="center", va="center", zorder=9)


def update(i):
    parts = pose(i)
    tris, cols = scene3d(i)
    coll.set_verts(tris)
    coll.set_facecolors(cols)
    coll.set_edgecolors(cols)

    ax2.cla()
    polys, pc = side_view(parts)
    ax2.add_collection(PolyCollection(polys, facecolors=pc, edgecolors=pc, linewidths=0.6))
    ax2.set_xlim(-80, 292)
    ax2.set_ylim(-62, 82)
    ax2.set_aspect("equal")
    ax2.axis("off")
    th, psi = theta_f[i], K["psi"][i]
    A, G, B = (K[f"pos_{k}"][:, i] * 1e3 for k in "AGB")
    ax2.plot([A[0], G[0], B[0]], [A[1], G[1], B[1]], "o", color=INK, ms=5, mec="white", mew=1.2,
             zorder=7, ls="none")
    for lab, P_, off in (("A", A, (-9, 8)), ("G", G, (0, -10)), ("B", B, (9, 9))):
        ax2.text(P_[0] + off[0], P_[1] + off[1], lab, fontsize=10, fontweight="bold", color=INK,
                 ha="center", va="center", zorder=9,
                 bbox=dict(boxstyle="square,pad=0.08", fc="white", ec="none", alpha=0.85))
    draw_frame(ax2, (-70, -52), 0.0, 13, "#444444", ("n1", "n2"))
    draw_frame(ax2, (0, 0), th, 20, "#8a6500", ("c1", "c2"))
    draw_frame(ax2, A, psi, 20, "#0b4f99", ("r1", "r2"))
    for P_, v_ in ((A, K["vel_A"][:, i]), (G, K["vel_G"][:, i]), (B, K["vel_B"][:, i])):
        arrow(ax2, P_[0], P_[1], P_[0] + VSC * v_[0] * 1e3, P_[1] + VSC * v_[1] * 1e3, "#c2185b", 2.2)
    ax2.set_title("Side view with frames N, C, R and velocities of A, G, B (pink arrows)",
                  fontsize=9.5, color=INK, pad=2)
    z0 = lambda v, nd: float(np.round(v, nd)) + 0.0          # avoid printing -0.0
    ax2.text(0.5, -0.02, f"t={theta_f[i] / w:4.2f} s  θ={np.degrees(th):5.1f}°  "
             f"ψ={z0(np.degrees(psi), 1):+5.1f}°  ẋ_B={z0(K['vel_B'][0, i] * 1e3, 1):+6.1f} mm/s  "
             f"ψ̇={z0(K['psi_d'][i], 3):+.3f} rad/s", transform=ax2.transAxes, fontsize=7.6,
             ha="center", va="top", color=INK, family="monospace")

    for ln, dt_, y_ in ((vline_v, dot_v, K["vel_B"][0, i] * 1e3), (vline_a, dot_a, K["acc_B"][0, i] * 1e3)):
        ln.set_xdata([np.degrees(th)])
        dt_.set_data([np.degrees(th)], [y_])


frames = []
for i in range(N_FRAMES):
    update(i)
    fig.canvas.draw()
    frames.append(np.asarray(fig.canvas.buffer_rgba())[:, :, :3].copy())
    if i % 15 == 0:
        print(f"rendered {i + 1}/{N_FRAMES}")

imageio.mimsave(os.path.join(OUT, "slider_crank.gif"), frames, duration=1000 / FPS, loop=0)
imageio.mimsave(os.path.join(OUT, "slider_crank.mp4"), frames, fps=FPS, macro_block_size=1)
imageio.imwrite(os.path.join(OUT, "frame_preview.png"), frames[N_FRAMES // 8])
print(f"wrote results/slider_crank.gif/.mp4 ({N_FRAMES} frames at {FPS} fps = {N_FRAMES / FPS:.2f} s, "
      f"one revolution at {RPM:.0f} rpm)")
