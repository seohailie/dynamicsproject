"""
Independent checks that the slider-crank dynamics are self-consistent.

    1. Symbolic (SymPy) derivation of x_B, v_B, a_B and the rod rates, compared
       to the numerical kinematics in slider_crank.py.
    2. Rod-end point B always stays on the cylinder axis (y_B = 0).
    3. Velocity/acceleration versus finite differences of position.
    4. Work-energy:  T_out * omega = F_gas * xdot_B - d(KE)/dt.
    5. Angular momentum about O:  dH_O/dt = T_ext + x_B * N.
    6. Indicated work per cycle (integral of p dV) = integral of T_out dtheta.

Run:  python src/verify.py        (exits non-zero if any check fails)
"""
import sys

import numpy as np
import sympy as sp

import slider_crank as sc

failures = []


def check(name, err, tol):
    ok = err < tol
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: max error = {err:.3e} (tol {tol:.0e})")
    if not ok:
        failures.append(name)


p = sc.load_params()
rpm = 3000.0
w = rpm * 2 * np.pi / 60
th = np.linspace(0, 4 * np.pi, 4001)

# --- 1. SymPy derivation ------------------------------------------------
t = sp.symbols("t")
r, l, om = sp.symbols("r l omega", positive=True)
theta_s = om * t
phi_s = sp.asin(r / l * sp.sin(theta_s))
xB = r * sp.cos(theta_s) + l * sp.cos(phi_s)
vB = sp.diff(xB, t)
aB = sp.diff(vB, t)
psi_d = sp.diff(-phi_s, t)
psi_dd = sp.diff(psi_d, t)
f = sp.lambdify((t, r, l, om), [xB, vB, aB, psi_d, psi_dd], "numpy")
tt = th / w
xs, vs, as_, psid_s, psidd_s = f(tt, p["r"], p["l"], w)
k = sc.kinematics(th, w, 0.0, p)
check("SymPy x_B", np.max(np.abs(xs - k["pos_B"][0])), 1e-10)
check("SymPy v_B", np.max(np.abs(vs - k["vel_B"][0])), 1e-6)
check("SymPy a_B", np.max(np.abs(as_ - k["acc_B"][0])) / (p["r"] * w ** 2), 1e-9)
check("SymPy rod omega", np.max(np.abs(psid_s - k["psi_d"])) / w, 1e-10)
check("SymPy rod alpha", np.max(np.abs(psidd_s - k["psi_dd"])) / w ** 2, 1e-9)

# Hand-derived closed form used in the README
xc, vc, ac = sc.piston_closed_form(th, w, p)
check("closed-form x_B", np.max(np.abs(xc - k["pos_B"][0])), 1e-12)
check("closed-form v_B", np.max(np.abs(vc - k["vel_B"][0])), 1e-8)
check("closed-form a_B", np.max(np.abs(ac - k["acc_B"][0])) / (p["r"] * w ** 2), 1e-12)

# --- 2. B stays on the cylinder axis -----------------------------------------
check("y_B = 0", np.max(np.abs(k["pos_B"][1])), 1e-12)
check("v_B,y = 0", np.max(np.abs(k["vel_B"][1])), 1e-9)
check("a_B,y = 0", np.max(np.abs(k["acc_B"][1])) / (p["r"] * w ** 2), 1e-9)

# --- 3. Finite differences of position -----------------------------------
fine = np.linspace(0, 4 * np.pi, 200001)
dt = (fine[1] - fine[0]) / w
kf = sc.kinematics(fine, w, 0.0, p)
for lab, pos, vel, acc in [("G", kf["pos_G"], kf["vel_G"], kf["acc_G"]),
                           ("B", kf["pos_B"], kf["vel_B"], kf["acc_B"])]:
    v_fd = np.gradient(pos, dt, axis=1)
    a_fd = np.gradient(vel, dt, axis=1)
    check(f"point {lab}: velocity vs d(pos)/dt",
          np.max(np.abs(v_fd - vel)[:, 5:-5]) / (p["r"] * w), 1e-6)
    check(f"point {lab}: accel vs d(vel)/dt",
          np.max(np.abs(a_fd - acc)[:, 5:-5]) / (p["r"] * w ** 2), 1e-6)

# --- 4. Work-energy ----------------------------------------------------------
d = sc.run_cycle(rpm=rpm, n=200001)
dtf = (d["theta"][1] - d["theta"][0]) / w
dKE = np.gradient(d["T_total"], dtf)
power_balance = d["Fgas"] * d["vel_B"][0] - dKE        # = T_out * omega
scale = np.max(np.abs(d["T_out"] * w))
check("work-energy  T_out*w = Fgas*v_B - dKE/dt",
      np.max(np.abs(power_balance - d["T_out"] * w)[5:-5]) / scale, 1e-4)

# --- 5. Angular-momentum balance about O -----------------------------------
dH = np.gradient(d["H_total"], dtf)
T_ext = -d["T_out"]
rhs = T_ext + d["pos_B"][0] * d["N"]
scaleH = np.max(np.abs(rhs))
check("angular momentum  dH_O/dt = T_ext + x_B*N",
      np.max(np.abs(dH - rhs)[5:-5]) / scaleH, 1e-4)

# --- 6. Indicated work vs shaft work ---------------------------------------
W_shaft = np.trapezoid(d["T_out"], d["theta"])
W_gas = np.trapezoid(d["Fgas"] * d["vel_B"][0] / w, d["theta"])
check("cycle work  int T_out dtheta = int F_gas dx", abs(W_shaft - W_gas) / abs(W_gas), 1e-6)
print(f"       net work per cycle = {W_shaft:.1f} J ; mean torque = "
      f"{W_shaft / (4 * np.pi):.1f} N m ; mean power = "
      f"{W_shaft / (4 * np.pi) * w / 1e3:.1f} kW at {rpm:.0f} rpm")

# --- 7. Sanity of the CAD-derived parameters --------------------------------
check("conrod COM within shank", 0.0 if 0 < p["a_G"] < p["l"] else 1.0, 0.5)

print()
if failures:
    print("FAILED:", failures)
    sys.exit(1)
print("All checks passed.")
