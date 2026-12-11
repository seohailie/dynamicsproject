"""
Animate the slider-crank using the real CAD meshes (cad/*.stl).

Left   : 3-D render of the CAD parts (cylinder shown as a cutaway)
Top-right : 2-D side view (looking down the crank axis) with frames N, C, R,
            the points A, G, B and their velocity vectors
Bottom-right : piston velocity and acceleration versus crank angle

The motion comes directly from slider_crank.kinematics(); the animation is
one full crank revolution played in slow motion (3000 rpm = 20 ms / rev).

Run:  python src/animate.py        -> results/slider_crank.gif and .mp4
"""
import os

import imageio.v2 as imageio
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import trimesh
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

import slider_crank as sc

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
CAD = os.path.join(ROOT, "cad")
OUT = os.path.join(ROOT, "results")
os.makedirs(OUT, exist_ok=True)

RPM = 3000.0
N_FRAMES = 90
FPS = 20

BLUE, ORANGE, AQUA, MAGENTA = "#257de0", "#f47230", "#00b894", "#ee7fac"
INK, MUTED, GRID = "#191919", "#666666", "#e6e6e6"

p = sc.load_params()
w = RPM * 2 * np.pi / 60
theta_f = np.linspace(0, 2 * np.pi, N_FRAMES, endpoint=False)
K = sc.kinematics(theta_f, w, 0.0, p)

# ---------------------------------------------------------------- meshes
def load(name):
    return trimesh.load(os.path.join(CAD, f"{name}.stl")).triangles.copy()   # (n,3,3) mm

TRI = {n: load(n) for n in ["crankshaft", "conrod", "piston", "wristpin", "cylinder"]}

# cutaway: drop the half of the liner nearest the camera (z > 0)
cyl = TRI["cylinder"]
TRI["cylinder"] = cyl[cyl[:, :, 2].mean(axis=1) < 0]
N_CYL = len(TRI["cylinder"])

BASE = {
    "crankshaft": (0.50, 0.54, 0.62, 1.0),
    "conrod":     (0.145, 0.49, 0.88, 1.0),
    "piston":     (0.82, 0.84, 0.88, 1.0),
    "wristpin":   (0.95, 0.65, 0.02, 1.0),
    "cylinder":   (0.55, 0.55, 0.58, 0.18),
}
ORDER = ["cylinder", "crankshaft", "conrod", "piston", "wristpin"]
LIGHT = np.array([0.35, -0.45, 0.82])
LIGHT /= np.linalg.norm(LIGHT)


def rotz(a):
    c, s = np.cos(a), np.sin(a)
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1.0]])


def pose(i):
    """Triangles of every part (mm) at animation frame i."""
    th, psi = theta_f[i], K["psi"][i]
    A = K["pos_A"][:, i] * 1e3
    B = K["pos_B"][:, i] * 1e3
    out = {
        "cylinder": TRI["cylinder"],
        "crankshaft": TRI["crankshaft"] @ rotz(th).T,
        "conrod": TRI["conrod"] @ rotz(psi).T + np.array([A[0], A[1], 0.0]),
        "piston": TRI["piston"] + np.array([B[0], 0.0, 0.0]),
        "wristpin": TRI["wristpin"] + np.array([B[0], 0.0, 0.0]),
    }
    return out


def shade(tris, rgba):
    n = np.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0])
    n /= np.linalg.norm(n, axis=1, keepdims=True) + 1e-12
    lam = 0.38 + 0.62 * np.abs(n @ LIGHT)        # two-sided lighting
    col = np.tile(np.array(rgba), (len(tris), 1))
    col[:, :3] *= lam[:, None]
    return col


def scene(i):
    parts = pose(i)
    tris = np.concatenate([parts[k] for k in ORDER])
    cols = np.concatenate([shade(parts[k], BASE[k]) for k in ORDER])
    return tris, cols


def edge_colors(cols):
    e = cols.copy()
    e[:N_CYL, 3] = 0.0
    return e


# ---------------------------------------------------------------- figure
fig = plt.figure(figsize=(11, 6.2), dpi=90)
gs = fig.add_gridspec(2, 2, width_ratios=[1.1, 1], height_ratios=[1.15, 1],
                      left=0.01, right=0.93, top=0.92, bottom=0.09,
                      wspace=0.14, hspace=0.62)
ax3 = fig.add_subplot(gs[:, 0], projection="3d")
ax2 = fig.add_subplot(gs[0, 1])
axv = fig.add_subplot(gs[1, 1])

tris0, cols0 = scene(0)
coll = Poly3DCollection(tris0, facecolors=cols0, edgecolors=edge_colors(cols0), linewidths=0.25)
ax3.add_collection3d(coll)
ax3.set_xlim(-60, 230)
ax3.set_ylim(-70, 70)
ax3.set_zlim(-70, 70)
ax3.set_box_aspect((290, 140, 140), zoom=1.45)
ax3.view_init(elev=58, azim=-90)
ax3.set_axis_off()
fig.text(0.28, 0.885, "CAD model (cylinder cut away)", fontsize=10, color=INK, ha="center")

# --- 2-D schematic ---
ax2.set_aspect("equal")
ax2.set_xlim(-60, 225)
ax2.set_ylim(-62, 62)
ax2.set_xticks([]); ax2.set_yticks([])
for s in ax2.spines.values():
    s.set_visible(False)
R_B = p["bore"] / 2 * 1e3
x_head = 198.9
ax2.plot([-35, x_head, x_head, -35], [R_B, R_B, -R_B, -R_B], color=MUTED, lw=1.4)
ax2.plot([-60, 225], [0, 0], color=GRID, lw=1, zorder=0)
circ = plt.Circle((0, 0), p["r"] * 1e3, fill=False, ec=GRID, lw=1)
ax2.add_patch(circ)
crank_ln, = ax2.plot([], [], color=MUTED, lw=5, solid_capstyle="round")
rod_ln, = ax2.plot([], [], color=BLUE, lw=5, solid_capstyle="round")
pist_rect = plt.Rectangle((0, -R_B + 0.2), 58, 2 * R_B - 0.4, fc="#d9dde3",
                          ec=MUTED, lw=1.2, zorder=3)
ax2.add_patch(pist_rect)
pts, = ax2.plot([], [], "o", color=INK, ms=6, mec="white", mew=1.5, zorder=6)
for nm, key in [("A", "pos_A"), ("G", "pos_G"), ("B", "pos_B")]:
    pass
txt_pts = [ax2.text(0, 0, nm, fontsize=10, fontweight="bold", color=INK, zorder=7,
                    bbox=dict(boxstyle="square,pad=0.08", fc="white", ec="none"))
           for nm in "AGB"]
VSC = 3.2      # mm of arrow per (m/s)
quivers = []


def draw_frame(ax, o, e1, e2, L, c1, c2, labels):
    for e, c, lab in [(e1, c1, labels[0]), (e2, c2, labels[1])]:
        ax.annotate("", xy=(o[0] + L * e[0], o[1] + L * e[1]), xytext=(o[0], o[1]),
                    arrowprops=dict(arrowstyle="-|>", color=c, lw=1.6, shrinkA=0, shrinkB=0),
                    zorder=5)
        ax.text(o[0] + (L + 4) * e[0], o[1] + (L + 4) * e[1], lab, color=c,
                fontsize=9, ha="center", va="center", zorder=7)


info = ax2.text(0.5, -0.04, "", transform=ax2.transAxes, fontsize=9, va="top",
                ha="center", color=INK, family="monospace")
ax2.set_title("Side view: frames N (grey), C (blue), R (orange); velocities (pink)", fontsize=10,
              color=INK, pad=2)
dyn_artists = []

# --- strip charts ---
deg = np.degrees(np.linspace(0, 2 * np.pi, 721))
Kf = sc.kinematics(np.radians(deg), w, 0.0, p)
vB = Kf["vel_B"][0]
aB = Kf["acc_B"][0] / 1e3
axv.plot(deg, vB, color=BLUE, lw=2)
axv.set_ylabel("ẋ_B (m/s)", color=BLUE, fontsize=9)
axv.tick_params(labelsize=8, colors=MUTED)
axv.set_xlim(0, 360); axv.set_xticks([0, 90, 180, 270, 360])
axv.set_xlabel("crank angle θ (deg)", fontsize=9)
axv.grid(color=GRID, lw=0.8)
for s in ("top",):
    axv.spines[s].set_visible(False)
axa = axv.twinx()                      # same angle axis, second *measure* shown as a separate trace
axa.plot(deg, aB, color=ORANGE, lw=2)
axa.set_ylabel("ẍ_B (km/s²)", color=ORANGE, fontsize=9)
axa.tick_params(labelsize=8, colors=MUTED)
axa.spines["top"].set_visible(False)
vline = axv.axvline(0, color=INK, lw=1)
dot_v, = axv.plot([0], [vB[0]], "o", color=BLUE, ms=7, mec="white", mew=1.5, zorder=5)
dot_a, = axa.plot([0], [aB[0]], "o", color=ORANGE, ms=7, mec="white", mew=1.5, zorder=5)
axv.set_title("Piston velocity (blue) and acceleration (orange)", fontsize=10, color=INK, pad=3)

fig.suptitle("Slider-crank (single-cylinder engine) – rigid-body motion at 3000 rpm "
             "(slow motion)", fontsize=11, color=INK, y=0.985)


def update(i):
    tris, cols = scene(i)
    coll.set_verts(tris)
    coll.set_facecolors(cols)
    coll.set_edgecolors(edge_colors(cols))

    A = K["pos_A"][:, i] * 1e3
    G = K["pos_G"][:, i] * 1e3
    B = K["pos_B"][:, i] * 1e3
    th, psi = theta_f[i], K["psi"][i]
    crank_ln.set_data([0, A[0]], [0, A[1]])
    rod_ln.set_data([A[0], B[0]], [A[1], B[1]])
    pist_rect.set_xy((B[0] - 38, -R_B + 0.2))
    pist_rect.set_width(58)
    pts.set_data([A[0], G[0], B[0]], [A[1], G[1], B[1]])
    for t, P_, off in zip(txt_pts, [A, G, B], [(12, 2), (4, -12), (8, 9)]):
        t.set_position((P_[0] + off[0], P_[1] + off[1]))

    for art in dyn_artists:
        art.remove()
    dyn_artists.clear()
    n0 = len(ax2.texts) + len(ax2.patches)
    before = set(map(id, ax2.texts)) | set(map(id, ax2.patches))
    # frames
    draw_frame(ax2, (-42, -40), (1, 0), (0, 1), 12, MUTED, MUTED, ("n1", "n2"))
    draw_frame(ax2, (0, 0), (np.cos(th), np.sin(th)), (-np.sin(th), np.cos(th)), 16,
               BLUE, BLUE, ("c1", "c2"))
    draw_frame(ax2, (A[0], A[1]), (np.cos(psi), np.sin(psi)), (-np.sin(psi), np.cos(psi)),
               16, ORANGE, ORANGE, ("r1", "r2"))
    # velocity vectors (magenta, scaled)
    for P_, v_ in [(A, K["vel_A"][:, i]), (G, K["vel_G"][:, i]), (B, K["vel_B"][:, i])]:
        ax2.annotate("", xy=(P_[0] + VSC * v_[0], P_[1] + VSC * v_[1]), xytext=(P_[0], P_[1]),
                     arrowprops=dict(arrowstyle="-|>", color=MAGENTA, lw=2.0,
                                     shrinkA=0, shrinkB=0), zorder=8)
    after = (set(map(id, ax2.texts)) | set(map(id, ax2.patches))) - before
    dyn_artists.extend([a for a in list(ax2.texts) + list(ax2.patches) if id(a) in after])
    info.set_text(f"θ = {np.degrees(th):5.1f}°   ψ = {np.degrees(psi):+5.1f}°   "
                  f"ẋ_B = {K['vel_B'][0, i]:+6.2f} m/s   ψ̇ = {K['psi_d'][i]:+6.1f} rad/s")

    vline.set_xdata([np.degrees(th)])
    dot_v.set_data([np.degrees(th)], [K["vel_B"][0, i]])
    dot_a.set_data([np.degrees(th)], [K["acc_B"][0, i] / 1e3])


frames = []
for i in range(N_FRAMES):
    update(i)
    fig.canvas.draw()
    frames.append(np.asarray(fig.canvas.buffer_rgba())[:, :, :3].copy())
    if i % 15 == 0:
        print(f"rendered {i + 1}/{N_FRAMES}")

imageio.mimsave(os.path.join(OUT, "slider_crank.gif"), frames, duration=1000 / FPS, loop=0)
imageio.mimsave(os.path.join(OUT, "slider_crank.mp4"), frames, fps=FPS, macro_block_size=1)
imageio.imwrite(os.path.join(OUT, "frame_preview.png"), frames[N_FRAMES // 5])
print("wrote results/slider_crank.gif, .mp4, frame_preview.png")
