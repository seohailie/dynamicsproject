"""
Rigid-body dynamics of a single-cylinder slider-crank (engine) mechanism.

Frames (all planar, z out of the page, along the crankshaft axis):
    N : inertial frame, origin O on the crank axis, n1 along the cylinder axis
    C : crank frame,    origin O, c1 points from O to the crankpin A
    R : conrod frame,   origin A, r1 points from A (big end) to B (small end)
    P : piston frame,   origin B, p1 = n1 (the piston only translates)

Points of interest:
    A : crankpin centre        (crank <-> conrod joint)
    G : conrod centre of mass  (needed for Newton-Euler)
    B : wrist-pin centre       (conrod <-> piston joint, moves on a line)

Angles:
    theta : crank angle, from +n1 toward +n2 (theta = 0 is top dead centre)
    phi   : conrod angle magnitude, sin(phi) = (r/l) sin(theta)
    psi   : conrod absolute angle = -phi  (the rod tilts the opposite way)

All quantities are SI (m, kg, s, rad, N, Pa).
"""
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
MASS_JSON = os.path.join(HERE, "..", "cad", "mass_properties.json")

P_ATM = 101325.0


# --------------------------------------------------------------------------
# Parameters (taken from the CAD model so that CAD and dynamics agree)
# --------------------------------------------------------------------------
def load_params():
    with open(MASS_JSON) as f:
        d = json.load(f)
    g = d["parameters_mm"]
    r = g["r_crank"] * 1e-3
    l = g["l_rod"] * 1e-3
    bore = 80.0e-3
    rod = d["conrod"]
    prm = dict(
        r=r, l=l, lam=r / l, bore=bore, A_p=np.pi * bore ** 2 / 4,
        comp_ratio=g["compression_ratio"],
        h_clear=g["clearance_height"] * 1e-3,
        # conrod (local frame: big end at origin, small end at (l, 0))
        m_rod=rod["mass_kg"],
        a_G=rod["com_m"][0],                       # A -> G distance along rod
        I_G=rod["inertia_about_com_kg_m2"][2][2],  # about z through G
        # reciprocating piston assembly (piston + wrist pin)
        m_pist=d["piston"]["mass_kg"] + d["wristpin"]["mass_kg"],
        # crankshaft spin inertia about its axis
        I_crank=d["crankshaft"]["I_zz_about_axis_kg_m2"],
        # thermodynamic model parameters (modelling choices, see README)
        gamma_c=1.35, gamma_e=1.30, p_intake=0.90 * P_ATM,
        p_exhaust=1.10 * P_ATM, pressure_ratio=3.5,
    )
    assert abs(rod["com_m"][1]) < 1e-6, "conrod COM should lie on the rod axis"
    return prm


# --------------------------------------------------------------------------
# Kinematics
# --------------------------------------------------------------------------
def rod_angle(theta, p):
    """sin(phi) = lam sin(theta);  returns (sin_phi, cos_phi)."""
    s = p["lam"] * np.sin(theta)
    return s, np.sqrt(1.0 - s ** 2)


def kinematics(theta, omega, alpha, p):
    """
    All kinematic quantities for crank angle theta, rate omega, accel alpha.
    Arrays are broadcast; returns a dict.
    """
    r, l, lam, a = p["r"], p["l"], p["lam"], p["a_G"]
    st, ct = np.sin(theta), np.cos(theta)
    sphi, cphi = rod_angle(theta, p)

    # conrod angle phi and its rates   (psi = -phi)
    phi_d = lam * omega * ct / cphi
    phi_dd = ((lam * alpha * ct - lam * omega ** 2 * st) / cphi
              + lam * omega * ct * sphi * phi_d / cphi ** 2)
    psi = -np.arcsin(sphi)
    psi_d, psi_dd = -phi_d, -phi_dd

    # direction of the rod (r1) and its perpendicular (r2)
    e1 = np.stack([np.cos(psi), np.sin(psi)])
    e2 = np.stack([-np.sin(psi), np.cos(psi)])

    # crankpin A
    pos_A = r * np.stack([ct, st])
    vel_A = r * omega * np.stack([-st, ct])
    acc_A = r * alpha * np.stack([-st, ct]) - r * omega ** 2 * np.stack([ct, st])

    def point_on_rod(d):
        pos = pos_A + d * e1
        vel = vel_A + d * psi_d * e2
        acc = acc_A + d * psi_dd * e2 - d * psi_d ** 2 * e1
        return pos, vel, acc

    pos_G, vel_G, acc_G = point_on_rod(a)
    pos_B, vel_B, acc_B = point_on_rod(l)

    return dict(theta=theta, psi=psi, psi_d=psi_d, psi_dd=psi_dd,
                pos_A=pos_A, vel_A=vel_A, acc_A=acc_A,
                pos_G=pos_G, vel_G=vel_G, acc_G=acc_G,
                pos_B=pos_B, vel_B=vel_B, acc_B=acc_B)


def piston_closed_form(theta, omega, p):
    """Exact piston x, xdot, xddot at constant omega (for cross-checking)."""
    r, l, lam = p["r"], p["l"], p["lam"]
    st, ct = np.sin(theta), np.cos(theta)
    cphi = np.sqrt(1 - (lam * st) ** 2)
    x = r * ct + l * cphi
    v = -r * omega * st * (1 + lam * ct / cphi)
    # exact second derivative
    a = -r * omega ** 2 * (ct + lam * np.cos(2 * theta) / cphi
                           + lam ** 3 * np.sin(2 * theta) ** 2 / (4 * cphi ** 3))
    return x, v, a


def piston_second_order_approx(theta, omega, p):
    """Classic textbook approximation: a ~ -r w^2 (cos t + lam cos 2t)."""
    r, lam = p["r"], p["lam"]
    return -r * omega ** 2 * (np.cos(theta) + lam * np.cos(2 * theta))


# --------------------------------------------------------------------------
# Gas-pressure model (simplified 4-stroke Otto cycle, 720 deg per cycle)
# --------------------------------------------------------------------------
def _smoothstep(x):
    x = np.clip(x, 0.0, 1.0)
    return x * x * (3 - 2 * x)


def cylinder_volume(x_B, p):
    x_tdc = p["r"] + p["l"]
    return p["A_p"] * (p["h_clear"] + (x_tdc - x_B))


def cylinder_pressure(theta, p):
    """
    Gauge-free absolute pressure [Pa] versus crank angle over the 4-stroke cycle.
    Intake 0-180, compression 180-360, power 360-540, exhaust 540-720 degrees,
    with smooth transitions (combustion, valve events) so forces are continuous.
    """
    cyc = np.mod(theta, 4 * np.pi)
    deg = np.degrees(cyc)
    _, cphi = rod_angle(cyc, p)
    x_B = p["r"] * np.cos(cyc) + p["l"] * cphi
    V = cylinder_volume(x_B, p)
    V_tdc = p["A_p"] * p["h_clear"]
    V_bdc = p["A_p"] * (p["h_clear"] + 2 * p["r"])

    p_in, p_ex = p["p_intake"], p["p_exhaust"]
    p_comp = p_in * (V_bdc / V) ** p["gamma_c"]                 # compression curve
    p_tdc = p_in * (V_bdc / V_tdc) ** p["gamma_c"]
    p_peak = p_tdc * p["pressure_ratio"]
    p_exp = p_peak * (V_tdc / V) ** p["gamma_e"]                # expansion curve

    # combustion window: starts 8 deg before TDC, done 25 deg after TDC
    w_comb = _smoothstep((deg - (360 - 8)) / (8 + 25))
    # exhaust valve opens 45 deg before BDC (540), pressure falls to p_ex by 540+15
    w_evo = _smoothstep((deg - (540 - 45)) / (45 + 15))
    # intake valve opens at 720 -> p_ex -> p_in over +/- 10 deg
    w_ivo = _smoothstep((deg - (720 - 10)) / 20.0)

    out = np.where(deg < 180, p_in, 0.0)
    out = np.where((deg >= 180) & (deg < 360 + 25), p_comp, out)
    out = np.where(deg >= 360 - 8, (1 - w_comb) * p_comp + w_comb * p_exp, out)
    out = np.where(deg >= 360 + 25, p_exp, out)
    out = np.where(deg >= 540 - 45, (1 - w_evo) * p_exp + w_evo * p_ex, out)
    out = np.where(deg >= 540 + 15, p_ex, out)
    out = np.where(deg >= 720 - 10,
                   (1 - w_ivo) * p_ex + w_ivo * p_in, out)
    # intake valve closing just after the cycle wraps: blend end of ivo window
    wrap = _smoothstep((deg + 10) / 20.0)
    out = np.where(deg < 10, (1 - wrap) * p_ex + wrap * p_in, out)
    # below ~180 deg compression has not begun yet -> intake pressure
    return out


def gas_force_x(theta, p, with_gas=True):
    """x-component of net gas force on the piston (crankcase side at P_ATM)."""
    if not with_gas:
        return np.zeros_like(np.asarray(theta, dtype=float))
    return -(cylinder_pressure(theta, p) - P_ATM) * p["A_p"]


# --------------------------------------------------------------------------
# Kinetics: Newton-Euler for piston + conrod, crank torque at constant speed
# --------------------------------------------------------------------------
def kinetics(theta, omega, p, with_gas=True):
    """
    Constant crank speed (alpha = 0).  Returns kinematics plus:
        Fgas   gas force on the piston (x)
        A      force of crankpin on conrod   (2, n)
        B      force of piston/pin on conrod (2, n)
        N      cylinder-wall normal force on piston (y)
        T_out  torque the crankshaft delivers to the load  [N m]
    Frictionless joints, gravity neglected (<< inertial/gas loads here).
    """
    theta = np.asarray(theta, dtype=float)
    k = kinematics(theta, omega, 0.0, p)
    m_p, m_r, I_G = p["m_pist"], p["m_rod"], p["I_G"]

    Fg = gas_force_x(theta, p, with_gas)

    # piston:  m_p xdd = Fg - Bx     ;   0 = N - By
    Bx = Fg - m_p * k["acc_B"][0]

    # conrod: sum F = m a_G,  sum M_G = I_G psi_dd
    uA = k["pos_A"] - k["pos_G"]
    uB = k["pos_B"] - k["pos_G"]
    Ax = m_r * k["acc_G"][0] - Bx
    rhs = (I_G * k["psi_dd"] + uA[1] * Ax + uB[1] * Bx)   # uAx*Ay + uBx*By = rhs
    By = (rhs - uA[0] * m_r * k["acc_G"][1]) / (uB[0] - uA[0])
    Ay = m_r * k["acc_G"][1] - By
    N = By

    # crank (alpha = 0): T_ext + (rA x (-A))_z = 0  ->  T_ext = (rA x A)_z
    T_ext = k["pos_A"][0] * Ay - k["pos_A"][1] * Ax
    T_out = -T_ext

    k.update(Fgas=Fg, A=np.stack([Ax, Ay]), B=np.stack([Bx, By]), N=N,
             T_out=T_out)
    return k


# --------------------------------------------------------------------------
# Momentum and energy
# --------------------------------------------------------------------------
def momentum_energy(theta, omega, p):
    k = kinematics(np.asarray(theta, dtype=float), omega, 0.0, p)
    m_p, m_r, I_G, I_c = p["m_pist"], p["m_rod"], p["I_G"], p["I_crank"]
    P_rod = m_r * k["vel_G"]                        # linear momentum (2, n)
    P_pist = m_p * k["vel_B"]
    cross = lambda r_, v_: r_[0] * v_[1] - r_[1] * v_[0]
    H_rod = cross(k["pos_G"], P_rod) + I_G * k["psi_d"]   # about O
    H_pist = cross(k["pos_B"], P_pist)                    # = 0 (on the x-axis)
    H_crank = I_c * omega * np.ones_like(H_rod)
    T_rod = 0.5 * m_r * np.sum(k["vel_G"] ** 2, axis=0) + 0.5 * I_G * k["psi_d"] ** 2
    T_pist = 0.5 * m_p * np.sum(k["vel_B"] ** 2, axis=0)
    T_crank = 0.5 * I_c * omega ** 2 * np.ones_like(T_rod)
    return dict(P_rod=P_rod, P_pist=P_pist, H_rod=H_rod, H_pist=H_pist,
                H_crank=H_crank, H_total=H_rod + H_pist + H_crank,
                T_rod=T_rod, T_pist=T_pist, T_crank=T_crank,
                T_total=T_rod + T_pist + T_crank)


def run_cycle(rpm=3000.0, n=7201, with_gas=True):
    """Simulate two revolutions (one 4-stroke cycle) at constant speed."""
    p = load_params()
    omega = rpm * 2 * np.pi / 60
    theta = np.linspace(0.0, 4 * np.pi, n)
    d = kinetics(theta, omega, p, with_gas)
    d.update(momentum_energy(theta, omega, p))
    d["p_cyl"] = cylinder_pressure(theta, p)
    d["omega"] = omega
    d["params"] = p
    return d
