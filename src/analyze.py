"""
Generate the result figures in results/ for the slider-crank study.

Run:  python src/analyze.py
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import slider_crank as sc

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
os.makedirs(OUT, exist_ok=True)

# Categorical slots 1-3 of the reference palette (validated all-pairs)
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, MUTED, GRID = "#191919", "#666666", "#e6e6e6"

plt.rcParams.update({
    "font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "axes.spines.top": False, "axes.spines.right": False,
    "lines.linewidth": 2.0, "figure.dpi": 130, "savefig.bbox": "tight",
})

RPM = 3000.0
d = sc.run_cycle(rpm=RPM, n=7201)
p, w = d["params"], d["omega"]
deg = np.degrees(d["theta"])
one_rev = deg <= 360.0


def label_end(ax, x, y, text, color, dy=0, dx=4):
    ax.annotate(text, (x, y), xytext=(dx, dy), textcoords="offset points",
                color=INK, fontsize=9, va="center",
                bbox=dict(boxstyle="square,pad=0.1", fc="white", ec="none"))
    ax.plot([x], [y], "o", ms=5, color=color, mec="white", mew=1.5)


def xticks(ax, top):
    ax.set_xticks(np.arange(0, top + 1, 90 if top <= 360 else 180))
    ax.set_xlim(0, top)
    ax.set_xlabel("crank angle θ (deg)")


# ---------------- 1. Piston kinematics ---------------------------------
fig, ax = plt.subplots(3, 1, figsize=(7.5, 8), sharex=True)
xs, vs, acc = d["pos_B"][0] * 1e3, d["vel_B"][0], d["acc_B"][0]
approx = sc.piston_second_order_approx(d["theta"], w, p)
ax[0].plot(deg[one_rev], xs[one_rev], color=BLUE)
ax[0].set_ylabel("position x_B (mm)")
ax[1].plot(deg[one_rev], vs[one_rev], color=BLUE)
ax[1].set_ylabel("velocity ẋ_B (m/s)")
ax[2].plot(deg[one_rev], acc[one_rev] / 1e3, color=BLUE, label="exact")
ax[2].plot(deg[one_rev], approx[one_rev] / 1e3, color=ORANGE, ls="--",
           lw=1.5, label="2nd-order approx.")
ax[2].set_ylabel("acceleration ẍ_B (km/s²)")
ax[2].legend(frameon=False, loc="lower center", ncol=2)
for a in ax:
    a.axhline(0, color=MUTED, lw=0.8)
xticks(ax[2], 360)
fig.suptitle(f"Piston (point B) kinematics at {RPM:.0f} rpm, r = {p['r']*1e3:.0f} mm, "
             f"l = {p['l']*1e3:.0f} mm", y=0.995)
fig.savefig(os.path.join(OUT, "01_piston_kinematics.png"))
plt.close(fig)

# ---------------- 2. Conrod angular motion ---------------------------------
fig, ax = plt.subplots(3, 1, figsize=(7.5, 8), sharex=True)
ax[0].plot(deg[one_rev], np.degrees(d["psi"][one_rev]), color=BLUE)
ax[0].set_ylabel("rod angle ψ (deg)")
ax[1].plot(deg[one_rev], d["psi_d"][one_rev], color=BLUE)
ax[1].set_ylabel("rod angular velocity ψ̇ (rad/s)")
ax[2].plot(deg[one_rev], d["psi_dd"][one_rev] / 1e3, color=BLUE)
ax[2].set_ylabel("rod angular accel. ψ̈ (krad/s²)")
for a in ax:
    a.axhline(0, color=MUTED, lw=0.8)
xticks(ax[2], 360)
fig.suptitle("Connecting-rod rotation (frame R relative to N)", y=0.995)
fig.savefig(os.path.join(OUT, "02_rod_angular_motion.png"))
plt.close(fig)

# ---------------- 3. Velocity of points A, G, B ----------------------------
fig, ax = plt.subplots(figsize=(7.5, 3.8))
speed = lambda v: np.hypot(v[0], v[1])
ax.plot(deg[one_rev], speed(d["vel_A"])[one_rev], color=BLUE)
ax.plot(deg[one_rev], speed(d["vel_G"])[one_rev], color=ORANGE)
ax.plot(deg[one_rev], speed(d["vel_B"])[one_rev], color=AQUA)
xticks(ax, 360)
ax.set_xlim(0, 400)
ax.set_xticks([0, 90, 180, 270, 360])
label_end(ax, 360, speed(d["vel_A"])[one_rev][-1], "A (crankpin)", BLUE, dy=8)
label_end(ax, 360, speed(d["vel_G"])[one_rev][-1], "G (rod COM)", ORANGE, dy=0)
label_end(ax, 360, speed(d["vel_B"])[one_rev][-1], "B (wrist pin)", AQUA, dy=-9)
ax.set_ylabel("speed (m/s)")
ax.set_title("Speed of the three points of interest")
fig.savefig(os.path.join(OUT, "03_point_speeds.png"))
plt.close(fig)

# ---------------- 4. Momentum ---------------------------------------------
fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
ax[0].plot(deg[one_rev], d["P_pist"][0][one_rev], color=BLUE)
ax[0].plot(deg[one_rev], d["P_rod"][0][one_rev], color=ORANGE)
ax[0].plot(deg[one_rev], d["P_rod"][1][one_rev], color=AQUA)
xticks(ax[0], 360)
ax[0].set_xlim(0, 420)
ax[0].set_xticks([0, 90, 180, 270, 360])
for ln, nm in zip(ax[0].lines, ["piston p_x", "rod p_x", "rod p_y"]):
    ln.set_label(nm)
ax[0].legend(frameon=False, loc="upper center", ncol=3, fontsize=9)
ax[0].set_ylim(-8, 9)
ax[0].set_ylabel("linear momentum (kg m/s)")
ax[0].set_title("Linear momentum")
ax[1].plot(deg[one_rev], d["H_rod"][one_rev] * 1e3, color=BLUE)
ax[1].plot(deg[one_rev], d["H_total"][one_rev] * 1e3, color=ORANGE)
xticks(ax[1], 360)
ax[1].set_xlim(0, 420)
ax[1].set_xticks([0, 90, 180, 270, 360])
label_end(ax[1], 360, d["H_rod"][one_rev][-1] * 1e3, "rod H_O", BLUE, dy=-10)
label_end(ax[1], 360, d["H_total"][one_rev][-1] * 1e3, "total H_O", ORANGE, dy=10)
ax[1].set_ylabel("angular momentum about O (g m²/s ×10⁻³·10³)")
ax[1].set_ylabel("angular momentum about O (10⁻³ kg m²/s)")
ax[1].set_title("Angular momentum about the crank axis")
fig.savefig(os.path.join(OUT, "04_momentum.png"))
plt.close(fig)

# ---------------- 5. Kinetics over one 4-stroke cycle ------------------------
d0 = sc.run_cycle(rpm=RPM, n=7201, with_gas=False)
fig, ax = plt.subplots(3, 1, figsize=(8, 9), sharex=True)
ax[0].plot(deg, d["p_cyl"] / 1e5, color=BLUE)
ax[0].set_ylabel("cylinder pressure (bar)")
for x0, name in [(90, "intake"), (270, "compression"), (450, "power"), (630, "exhaust")]:
    ax[0].text(x0, 0.97, name, transform=ax[0].get_xaxis_transform(),
               ha="center", va="top", color=MUTED, fontsize=9)
for x0 in (180, 360, 540):
    ax[0].axvline(x0, color=GRID, lw=1)
ax[1].plot(deg, d["Fgas"] / 1e3, color=BLUE, label="gas force")
ax[1].plot(deg, (d0["B"][0]) / 1e3, color=ORANGE,
           label="piston-pin force, inertia only")
ax[1].set_ylabel("force along cylinder (kN)")
ax[1].legend(frameon=False, loc="lower right")
ax[2].plot(deg, d["T_out"], color=BLUE, label="with combustion")
ax[2].plot(deg, d0["T_out"], color=ORANGE, label="inertia only")
ax[2].axhline(np.mean(d["T_out"]), color=MUTED, ls=":", lw=1.2)
ax[2].text(185, np.mean(d["T_out"]) + 8, f"mean {np.mean(d['T_out']):.1f} N m",
           color=MUTED, fontsize=9)
ax[2].set_ylabel("crankshaft output torque (N m)")
ax[2].legend(frameon=False, loc="upper right")
xticks(ax[2], 720)
fig.suptitle("Kinetics over one four-stroke cycle (720°)", y=0.995)
fig.savefig(os.path.join(OUT, "05_kinetics_cycle.png"))
plt.close(fig)

# ---------------- 6. Reaction forces ---------------------------------------
fig, ax = plt.subplots(figsize=(8, 4))
ax.plot(deg, np.hypot(d["A"][0], d["A"][1]) / 1e3, color=BLUE)
ax.plot(deg, np.abs(d["N"]) / 1e3, color=ORANGE)
xticks(ax, 720)
ax.set_xlim(0, 800)
ax.set_xticks(np.arange(0, 721, 180))
label_end(ax, 720, (np.hypot(d["A"][0], d["A"][1]) / 1e3)[-1], "crankpin load |A|", BLUE, dy=8)
label_end(ax, 720, (np.abs(d["N"]) / 1e3)[-1], "wall side thrust |N|", ORANGE, dy=-8)
ax.set_ylabel("force (kN)")
ax.set_title("Bearing and cylinder-wall reaction forces")
fig.savefig(os.path.join(OUT, "06_reaction_forces.png"))
plt.close(fig)

# ---------------- 7. Effect of the rod ratio n = l/r -------------------------
fig, ax = plt.subplots(figsize=(7.5, 4))
th = np.radians(np.linspace(0, 360, 721))
cols = {2.5: AQUA, 3.25: BLUE, 4.5: ORANGE}
for n_, c in cols.items():
    q = dict(p)
    q["lam"] = 1 / n_
    q["l"] = n_ * p["r"]
    _, _, a_ = sc.piston_closed_form(th, w, q)
    ax.plot(np.degrees(th), a_ / 1e3, color=c)
ax.axhline(0, color=MUTED, lw=0.8)
ax.set_xlim(0, 440)
ax.set_xticks([0, 90, 180, 270, 360])
ax.set_xlabel("crank angle θ (deg)")
ax.set_ylabel("piston acceleration (km/s²)")
ax.set_ylim(-7.2, 3.6)
for n_, c, dy in [(4.5, ORANGE, 16), (3.25, BLUE, 0), (2.5, AQUA, -16)]:
    q = dict(p); q["lam"] = 1 / n_; q["l"] = n_ * p["r"]
    _, _, a_ = sc.piston_closed_form(th, w, q)
    label_end(ax, 360, a_[-1] / 1e3, f"l/r = {n_}" + (" (CAD)" if n_ == 3.25 else ""), c, dy=dy)
ax.set_title("Longer rod → smoother piston motion (less 2nd-order content)")
fig.savefig(os.path.join(OUT, "07_rod_ratio_study.png"))
plt.close(fig)

print("Figures written to", os.path.abspath(OUT))
print(f"Peak piston acceleration: {np.max(np.abs(acc)):.0f} m/s^2 "
      f"({np.max(np.abs(acc))/9.81:.0f} g)")
print(f"Max piston speed: {np.max(np.abs(vs)):.2f} m/s; mean piston speed 2*s*n = "
      f"{2*2*p['r']*RPM/60:.2f} m/s")
print(f"Max rod angle: {np.degrees(np.max(np.abs(d['psi']))):.2f} deg; "
      f"max rod omega: {np.max(np.abs(d['psi_d'])):.1f} rad/s")
print(f"Mean torque {np.mean(d['T_out']):.1f} N m; peak pressure {d['p_cyl'].max()/1e5:.1f} bar; "
      f"peak crankpin load {np.max(np.hypot(d['A'][0], d['A'][1]))/1e3:.1f} kN")
