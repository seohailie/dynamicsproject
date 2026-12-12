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

# categorical slots 1-3 of the validated reference palette
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, MUTED, GRID = "#191919", "#666666", "#e6e6e6"

plt.rcParams.update({
    "font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "axes.spines.top": False, "axes.spines.right": False,
    "lines.linewidth": 2.0, "figure.dpi": 130, "savefig.bbox": "tight",
})

RPM, RPM_HI = 20.0, 600.0
d = sc.run_revolution(RPM, n=3601)
hi = sc.run_revolution(RPM_HI, n=3601)
p, w = d["params"], d["omega"]
deg = np.degrees(d["theta"])


def xaxis(ax, top=360):
    ax.set_xlim(0, top)
    ax.set_xticks(np.arange(0, top + 1, 90))
    ax.set_xlabel("crank angle θ (deg)")


def zero(ax):
    ax.axhline(0, color=MUTED, lw=0.8)


# ---------------- 1. Slider kinematics --------------------------------------
xs, vs, acc = d["pos_B"][0] * 1e3, d["vel_B"][0] * 1e3, d["acc_B"][0]
approx = sc.slider_second_order_approx(d["theta"], w, p)
fig, ax = plt.subplots(3, 1, figsize=(7.5, 8), sharex=True)
ax[0].plot(deg, xs, color=BLUE)
ax[0].set_ylabel("position x_B (mm)")
ax[1].plot(deg, vs, color=BLUE)
ax[1].set_ylabel("velocity ẋ_B (mm/s)")
ax[2].plot(deg, acc, color=BLUE, label="exact")
ax[2].plot(deg, approx, color=ORANGE, ls="--", lw=1.5, label="2nd-order approximation")
ax[2].set_ylabel("acceleration ẍ_B (m/s²)")
ax[2].legend(frameon=False, loc="lower center", ncol=2)
for a in ax[1:]:
    zero(a)
xaxis(ax[2])
fig.suptitle(f"Slider (point B) kinematics at {RPM:.0f} rpm: r = {p['r']*1e3:.0f} mm, "
             f"l = {p['l']*1e3:.0f} mm", y=0.995)
fig.savefig(os.path.join(OUT, "01_slider_kinematics.png"))
plt.close(fig)

# ---------------- 2. Rod angular motion --------------------------------------
fig, ax = plt.subplots(3, 1, figsize=(7.5, 8), sharex=True)
ax[0].plot(deg, np.degrees(d["psi"]), color=BLUE)
ax[0].set_ylabel("rod angle ψ (deg)")
ax[1].plot(deg, d["psi_d"], color=BLUE)
ax[1].set_ylabel("rod angular velocity ψ̇ (rad/s)")
ax[2].plot(deg, d["psi_dd"], color=BLUE)
ax[2].set_ylabel("rod angular accel. ψ̈ (rad/s²)")
for a in ax:
    zero(a)
xaxis(ax[2])
fig.suptitle("Connecting-rod rotation (frame R relative to N)", y=0.995)
fig.savefig(os.path.join(OUT, "02_rod_angular_motion.png"))
plt.close(fig)

# ---------------- 3. Speeds of A, G, B ----------------------------------------
speed = lambda v: np.hypot(v[0], v[1]) * 1e3
fig, ax = plt.subplots(figsize=(7.5, 3.8))
for key, col, lab in [("A", BLUE, "A (crank pin)"), ("G", ORANGE, "G (rod COM)"), ("B", AQUA, "B (slider pin)")]:
    ax.plot(deg, speed(d[f"vel_{key}"]), color=col, label=lab)
ax.legend(frameon=False, loc="upper right", ncol=3, fontsize=9)
ax.set_ylim(0, 1.25 * speed(d["vel_A"]).max())
ax.set_ylabel("speed (mm/s)")
ax.set_title("Speed of the three points of interest")
xaxis(ax)
fig.savefig(os.path.join(OUT, "03_point_speeds.png"))
plt.close(fig)

# ---------------- 4. Momentum -----------------------------------------------------
fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
ax[0].plot(deg, d["P_slider"][0] * 1e3, color=BLUE, label="slider p_x")
ax[0].plot(deg, d["P_rod"][0] * 1e3, color=ORANGE, label="rod p_x")
ax[0].plot(deg, d["P_rod"][1] * 1e3, color=AQUA, label="rod p_y")
zero(ax[0])
ax[0].set_ylabel("linear momentum (10⁻³ kg m/s)")
ax[0].set_title("Linear momentum")
ax[0].legend(frameon=False, loc="lower center", ncol=3, fontsize=9)
ax[1].plot(deg, d["H_crank"] * 1e3, color=BLUE, label="crank body")
ax[1].plot(deg, d["H_rod"] * 1e3, color=ORANGE, label="rod")
ax[1].plot(deg, d["H_total"] * 1e3, color=AQUA, label="total")
zero(ax[1])
ax[1].set_ylabel("angular momentum about O (10⁻³ kg m²/s)")
ax[1].set_title("Angular momentum about the crank pivot")
ax[1].legend(frameon=False, loc="upper center", ncol=3, fontsize=9)
ax[1].set_ylim(top=1.25 * d["H_total"].max() * 1e3)
for a in ax:
    xaxis(a)
fig.savefig(os.path.join(OUT, "04_momentum.png"))
plt.close(fig)

# ---------------- 5. Motor torque: gravity vs inertia -----------------------------
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
for a, dat, rpm in ((ax[0], d, RPM), (ax[1], hi, RPM_HI)):
    a.plot(deg, dat["T_motor"], color=BLUE, label="total")
    a.plot(deg, dat["T_grav"], color=ORANGE, ls="--", lw=1.6, label="gravity part")
    a.plot(deg, dat["T_inertia"], color=AQUA, lw=1.6, label="inertia part")
    zero(a)
    a.set_ylabel("motor torque on the crank (N m)")
    a.set_title(f"{rpm:.0f} rpm")
    a.legend(frameon=False, loc="upper center", ncol=3, fontsize=9)
    lim = 1.35 * np.abs(dat["T_motor"]).max()
    a.set_ylim(-lim, lim)
    xaxis(a)
fig.suptitle("Torque needed to turn the crank at constant speed (rail horizontal, no extra load)", y=1.0)
fig.savefig(os.path.join(OUT, "05_motor_torque.png"))
plt.close(fig)

# ---------------- 6. Reaction forces -------------------------------------------------
fig, ax = plt.subplots(figsize=(8, 4))
Apin = np.hypot(d["A_f"][0], d["A_f"][1])
ax.plot(deg, Apin, color=BLUE, label="crank-pin load |A|")
ax.plot(deg, np.abs(d["N"]), color=ORANGE, label="rail normal force |N|")
ax.set_ylabel("force (N)")
ax.set_title(f"Joint and guide forces at {RPM:.0f} rpm (mostly weight)")
ax.legend(frameon=False, loc="upper center", ncol=2, fontsize=9)
ax.set_ylim(0, 1.3 * max(Apin.max(), np.abs(d["N"]).max()))
xaxis(ax)
fig.savefig(os.path.join(OUT, "06_reaction_forces.png"))
plt.close(fig)

# ---------------- 7. Speed sweep: where does inertia start to matter? -----------------
rpms = np.logspace(0, 3.2, 60)
Tg, Ti = [], []
for r_ in rpms:
    s = sc.run_revolution(r_, n=721)
    Tg.append(np.abs(s["T_grav"]).max())
    Ti.append(np.abs(s["T_inertia"]).max())
Tg, Ti = np.array(Tg), np.array(Ti)
cross_rpm = float(np.exp(np.interp(0.0, np.log(Ti) - np.log(Tg), np.log(rpms))))
fig, ax = plt.subplots(figsize=(7.5, 4.2))
ax.loglog(rpms, Tg, color=ORANGE, label="peak gravity torque")
ax.loglog(rpms, Ti, color=AQUA, label="peak inertia torque")
ax.axvline(cross_rpm, color=MUTED, lw=1, ls=":")
ax.text(cross_rpm * 1.06, Ti.min() * 1.6, f"equal at ≈ {cross_rpm:.0f} rpm", color=MUTED, fontsize=9)
ax.axvline(RPM, color=GRID, lw=1.5)
ax.text(RPM * 1.06, Tg.max() * 3, "20 rpm (this project)", color=MUTED, fontsize=9)
ax.set_xlabel("crank speed (rpm)")
ax.set_ylabel("peak torque (N m)")
ax.set_title("Inertia torque grows with speed squared; gravity torque does not")
ax.legend(frameon=False, loc="upper left")
fig.savefig(os.path.join(OUT, "07_speed_sweep.png"))
plt.close(fig)

# ---------------- summary numbers for the README -----------------------------------------
vmag = lambda v: np.hypot(v[0], v[1])
print("Figures written to", os.path.abspath(OUT))
print(f"stroke: {xs.max()-xs.min():.2f} mm  (x_B from {xs.min():.1f} to {xs.max():.1f} mm)")
print(f"peak slider speed: {np.abs(vs).max():.2f} mm/s ; peak slider accel: {np.abs(acc).max():.4f} m/s^2")
print(f"2nd-order approx. max error: {np.abs(approx-acc).max():.2e} m/s^2 = "
      f"{100*np.abs(approx-acc).max()/np.abs(acc).max():.2f} % of peak")
print(f"max rod angle: {np.degrees(np.abs(d['psi']).max()):.2f} deg; max rod omega: {np.abs(d['psi_d']).max():.4f} rad/s; "
      f"max rod alpha: {np.abs(d['psi_dd']).max():.4f} rad/s^2")
print(f"peak speeds A,G,B (mm/s): {vmag(d['vel_A']).max()*1e3:.1f}, {vmag(d['vel_G']).max()*1e3:.1f}, {vmag(d['vel_B']).max()*1e3:.1f}")
print(f"torque @20rpm: peak {np.abs(d['T_motor']).max():.4f} N m, mean {d['T_motor'].mean():.2e}; "
      f"gravity peak {np.abs(d['T_grav']).max():.4f}; inertia peak {np.abs(d['T_inertia']).max():.5f}")
print(f"torque @{RPM_HI:.0f}rpm: peak {np.abs(hi['T_motor']).max():.3f} N m; gravity peak {np.abs(hi['T_grav']).max():.4f}; "
      f"inertia peak {np.abs(hi['T_inertia']).max():.3f}")
print(f"gravity = inertia torque at ~{cross_rpm:.1f} rpm")
print(f"peak crank-pin load @20: {Apin.max():.3f} N ; peak rail normal: {np.abs(d['N']).max():.3f} N; "
      f"(@600 rpm: {np.hypot(*hi['A_f']).max():.2f} N, {np.abs(hi['N']).max():.2f} N)")
print(f"angular momentum about O @20: max |H_total| = {np.abs(d['H_total']).max():.3e}, crank = {d['H_crank'][0]:.3e}")
print(f"KE range @20 rpm: {d['T_total'].min():.3e} .. {d['T_total'].max():.3e} J")
print(f"masses: crank body {p['m_c']*1e3:.2f} g, rod {p['m_r']*1e3:.2f} g, slider {p['m_s']*1e3:.2f} g")
