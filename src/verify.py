"""
Independent checks that the slider-crank model is self-consistent and agrees
with the SolidWorks model.

  A. CAD agreement
     1. The rail passes through the crank pivot (in-line slider-crank, offset = 0).
     2. The assembly snapshot (rod angle, slider position) satisfies the loop constraint.
     3. Mass and principal moments of inertia computed from the STEP geometry equal the
        values reported by SolidWorks (Evaluate > Mass Properties) for all six parts.
  B. Kinematics
     4. SymPy symbolic derivation of every point's position, velocity, acceleration and the
        rod's angular velocity / acceleration vs. the numerical code (also with a made-up
        rail offset, to test the general formulas).
     5. Hand-derived closed forms for the slider.
     6. Slider stays on the rail; velocity/acceleration equal finite differences of position.
  C. Kinetics (the force solution is tested independently of the kinematics)
     7. Work-energy:   T_motor*w + F_load*v_B = d(KE + PE)/dt
     8. Angular momentum about O:   dH_O/dt = sum of external moments about O
     9. Net work over a revolution is zero (conservative loading).
    10. Torque decomposition (gravity + inertia + load) adds up.

Run:  python src/verify.py        (exits non-zero if any check fails)
"""
import json
import os
import sys

import numpy as np
import sympy as sp

import slider_crank as sc

HERE = os.path.dirname(os.path.abspath(__file__))
CAD = os.path.join(HERE, "..", "cad")
failures = []


def check(name, err, tol):
    ok = bool(err < tol)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: error = {err:.3e} (tol {tol:.0e})")
    if not ok:
        failures.append(name)


p = sc.load_params()
w = 20.0 * 2 * np.pi / 60

# ============================== A. CAD agreement ==============================
print("--- A. agreement with the SolidWorks model")
check("rail passes through crank pivot (|offset| [m])", abs(p["e"]), 1e-9)
psi_c = sc.rod_angle(p["theta0"], p)
xB_c = p["r"] * np.cos(p["theta0"]) + p["l"] * np.cos(psi_c)
check("CAD snapshot: rod angle vs loop constraint [rad]", abs(psi_c - p["psi0"]), 1e-9)
check("CAD snapshot: slider x vs loop constraint [m]", abs(xB_c - p["xB0"]), 1e-9)

model = json.load(open(os.path.join(CAD, "model_parameters.json")))
sw = json.load(open(os.path.join(CAD, "solidworks_mass_properties.json")))["parts"]
worst_m, worst_I = 0.0, 0.0
for name, rec in sw.items():
    mine = model["parts"][name]
    worst_m = max(worst_m, abs(mine["mass_kg"] - rec["mass_g"] * 1e-3) / (rec["mass_g"] * 1e-3))
    T = np.array([[rec["Lxx"], 0, rec.get("Lxz", 0.0)], [0, rec["Lyy"], 0],
                  [rec.get("Lxz", 0.0), 0, rec["Lzz"]]]) * 1e-9
    ev_sw = np.linalg.eigvalsh(T)
    ev_me = np.linalg.eigvalsh(np.array(mine["inertia_com_kg_m2"]))
    worst_I = max(worst_I, float(np.max(np.abs(ev_me - ev_sw) / ev_sw)))
check("mass of all 6 parts: STEP vs SolidWorks (relative)", worst_m, 5e-4)
check("principal inertia of all 6 parts: STEP vs SolidWorks (relative)", worst_I, 1e-3)
check("rod COM at its midpoint (a_G - l/2) [m]", abs(p["a_G"] - p["l"] / 2), 1e-9)

# ============================== B. Kinematics ================================
print("--- B. kinematics")
th = np.linspace(0, 2 * np.pi, 2001)
t = sp.symbols("t")
sr, sl, som, sa, sc_, se = sp.symbols("r l omega a s_c e", positive=True)
ang = som * t
psi_s = sp.asin((se - sr * sp.sin(ang)) / sl)
posA = sp.Matrix([sr * sp.cos(ang), sr * sp.sin(ang)])
posC = sp.Matrix([sc_ * sp.cos(ang), sc_ * sp.sin(ang)])
e1 = sp.Matrix([sp.cos(psi_s), sp.sin(psi_s)])
posG, posB = posA + sa * e1, posA + sl * e1
labels, scal = [], []
for nm, P in zip("CAGB", (posC, posA, posG, posB)):
    v = P.diff(t)
    for key, vec in (("pos", P), ("vel", v), ("acc", v.diff(t))):
        labels.append(f"{key}_{nm}")
        scal += [vec[0], vec[1]]
psid = psi_s.diff(t)
labels += ["psi", "psi_d", "psi_dd"]
scal += [psi_s, psid, psid.diff(t)]
f = sp.lambdify((t, sr, sl, som, sa, sc_, se), scal, "numpy")

for tag, e_val in (("CAD (in-line)", 0.0), ("made-up 20 mm offset", 0.02)):
    q = dict(p, e=e_val)
    flat = [np.broadcast_to(np.asarray(x, float), th.shape)
            for x in f(th / w, q["r"], q["l"], w, q["a_G"], q["s_c"], e_val)]
    k = sc.kinematics(th, w, 0.0, q)
    err, i = 0.0, 0
    for lab in labels[:12]:
        ref = np.stack([flat[i], flat[i + 1]])
        i += 2
        scale = max(np.max(np.abs(ref)), 1e-12)
        err = max(err, np.max(np.abs(ref - k[lab])) / scale)
    check(f"SymPy points C, A, G, B (pos, vel, acc), {tag}", err, 1e-9)
    ref = flat[i:i + 3]
    err = max(np.max(np.abs(ref[0] - k["psi"])),
              np.max(np.abs(ref[1] - k["psi_d"])) / w,
              np.max(np.abs(ref[2] - k["psi_dd"])) / w ** 2)
    check(f"SymPy rod angle, omega, alpha, {tag}", err, 1e-9)

xc, vc, ac = sc.slider_closed_form(th, w, p)
k = sc.kinematics(th, w, 0.0, p)
check("closed form x_B", np.max(np.abs(xc - k["pos_B"][0])), 1e-12)
check("closed form v_B (relative)", np.max(np.abs(vc - k["vel_B"][0])) / (p["r"] * w), 1e-9)
check("closed form a_B (relative)", np.max(np.abs(ac - k["acc_B"][0])) / (p["r"] * w ** 2), 1e-9)
check("slider stays on rail: y_B, v_By, a_By", max(np.max(np.abs(k["pos_B"][1] - p["e"])),
      np.max(np.abs(k["vel_B"][1])), np.max(np.abs(k["acc_B"][1]))), 1e-9)

fine = np.linspace(0, 2 * np.pi, 200001)
dt = (fine[1] - fine[0]) / w
kf = sc.kinematics(fine, w, 0.0, p)
for lab in "CGB":
    pos, vel, acc = kf[f"pos_{lab}"], kf[f"vel_{lab}"], kf[f"acc_{lab}"]
    v_fd, a_fd = np.gradient(pos, dt, axis=1), np.gradient(vel, dt, axis=1)
    check(f"point {lab}: velocity vs d(pos)/dt (relative)",
          np.max(np.abs(v_fd - vel)[:, 5:-5]) / (p["r"] * w), 1e-6)
    check(f"point {lab}: acceleration vs d(vel)/dt (relative)",
          np.max(np.abs(a_fd - acc)[:, 5:-5]) / (p["r"] * w ** 2), 1e-6)

# ============================== C. Kinetics ==================================
print("--- C. kinetics (gravity, inertia and an extra 5 N load on the slider)")
for rpm in (20.0, 600.0):
    pp = sc.load_params()
    pp["F_load"] = 5.0
    om = rpm * 2 * np.pi / 60
    n = 200001
    thf = np.linspace(0, 2 * np.pi, n)
    dtf = (thf[1] - thf[0]) / om
    d = sc.kinetics(thf, om, pp)
    d.update(sc.momentum_energy(thf, om, pp))

    # (7) work-energy
    P_in = d["T_motor"] * om + pp["F_load"] * d["vel_B"][0]
    dE = np.gradient(d["T_total"] + d["PE"], dtf)
    scale = max(np.max(np.abs(P_in)), np.max(np.abs(dE)))
    check(f"work-energy at {rpm:.0f} rpm: P_in = d(KE+PE)/dt (relative)",
          np.max(np.abs(P_in - dE)[5:-5]) / scale, 1e-6)

    # (8) angular momentum about O
    m_c, m_r, m_s = pp["m_c"], pp["m_r"], pp["m_s"]
    g = pp["g"]
    gcol = g.reshape(2, 1)
    F_slider = np.stack([m_s * g[0] + pp["F_load"] + 0 * d["N"], m_s * g[1] + d["N"]])
    M_ext = (d["T_motor"]
             + sc.cross2(d["pos_C"], m_c * gcol)
             + sc.cross2(d["pos_G"], m_r * gcol)
             + sc.cross2(d["pos_B"], F_slider))
    dH = np.gradient(d["H_total"], dtf)
    scaleH = max(np.max(np.abs(M_ext)), np.max(np.abs(dH)))
    check(f"angular momentum at {rpm:.0f} rpm: dH_O/dt = sum M_O (relative)",
          np.max(np.abs(dH - M_ext)[5:-5]) / scaleH, 1e-6)

    # (9) net work over one revolution
    W = np.trapezoid(d["T_motor"], thf)
    check(f"net motor work per revolution at {rpm:.0f} rpm [J, relative to peak torque x 2 pi]",
          abs(W) / (np.max(np.abs(d["T_motor"])) * 2 * np.pi), 1e-8)

    # (10) decomposition
    check(f"torque = gravity + inertia + load at {rpm:.0f} rpm [N m]",
          np.max(np.abs(d["T_motor"] - (d["T_grav"] + d["T_inertia"] + d["T_load"]))), 1e-10)

print()
if failures:
    print("FAILED:", failures)
    sys.exit(1)
print("All checks passed.")
