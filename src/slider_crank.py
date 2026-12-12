"""
Rigid-body dynamics of the slider-crank built in SolidWorks (cad/cs_assem.*).

Planar mechanism, z along the joint axes (out of the page), frame G of
cad/extract_geometry.py:

    N : inertial frame, origin O on the crank pivot, n1 along the rail
        (pointing toward the slider), n2 = n3 x n1
    C : crank frame,   origin O, c1 points from O to the crank pin A
    R : rod frame,     origin A, r1 points from A to the slider pin B
    P : slider frame,  origin B, translation only (p1 = n1)

Points of interest:
    A : crank pin (crank <-> rod joint, on the circle of radius r about O)
    G : rod centre of mass (midpoint of the rod)
    B : slider pin (rod <-> slider joint, constrained to the rail line y = e)
    (C : centre of mass of the crank body, used for the weight and momentum)

Angles:
    theta : crank angle from n1 toward n2
    psi   : rod angle from n1 toward n2, sin(psi) = (e - r sin(theta)) / l

All quantities SI.  Frictionless joints, rigid bodies, planar motion.
"""
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PARAM_JSON = os.path.join(HERE, "..", "cad", "model_parameters.json")

G_ACC = 9.81


def load_params(g_vec=(0.0, -G_ACC)):
    """Parameters from the CAD (cad/model_parameters.json).

    g_vec is the gravity vector in frame N.  The default (0, -g) means the
    mechanism plane is vertical and the rail horizontal.
    """
    d = json.load(open(PARAM_JSON))
    g = d["geometry"]
    return dict(
        r=g["r"], l=g["l"], lam=g["r"] / g["l"], e=g["offset"],
        theta0=g["theta0_snapshot"], psi0=g["psi0_snapshot"], xB0=g["xB0_snapshot"],
        m_c=d["crank"]["mass"], s_c=d["crank"]["s_cg"],
        I_c_cg=d["crank"]["I_cg"], I_c_O=d["crank"]["I_O"],
        m_r=d["rod"]["mass"], a_G=d["rod"]["a_G"], I_G=d["rod"]["I_G"],
        m_s=d["slider"]["mass"],
        g=np.asarray(g_vec, float),
        F_load=0.0,                      # extra force on the slider along n1 [N]
        rho=d["density_kg_m3"],
    )


def cross2(a, b):
    """z-component of a x b for 2-D vectors (arrays of shape (2, ...))."""
    return a[0] * b[1] - a[1] * b[0]


# --------------------------------------------------------------------------
# Kinematics
# --------------------------------------------------------------------------
def rod_angle(theta, p):
    """psi from the loop constraint  r sin(theta) + l sin(psi) = e."""
    s = (p["e"] - p["r"] * np.sin(theta)) / p["l"]
    return np.arcsin(s)


def kinematics(theta, omega, alpha, p):
    """Position, velocity, acceleration of C, A, G, B and the rod's rotation."""
    r, l, a, sc = p["r"], p["l"], p["a_G"], p["s_c"]
    theta = np.asarray(theta, float)
    st, ct = np.sin(theta), np.cos(theta)
    psi = rod_angle(theta, p)
    sp_, cp_ = np.sin(psi), np.cos(psi)

    # rod angular velocity / acceleration (differentiate the loop constraint)
    psi_d = -r * omega * ct / (l * cp_)
    psi_dd = (-r * alpha * ct + r * omega ** 2 * st + l * sp_ * psi_d ** 2) / (l * cp_)

    e1 = np.stack([cp_, sp_])           # r1 direction (A -> B)
    e2 = np.stack([-sp_, cp_])
    u = np.stack([ct, st])              # c1
    v = np.stack([-st, ct])             # c2

    # crank centre of mass C and crank pin A (both on the crank link)
    def on_crank(dist):
        return dist * u, dist * omega * v, dist * alpha * v - dist * omega ** 2 * u

    pos_C, vel_C, acc_C = on_crank(sc)
    pos_A, vel_A, acc_A = on_crank(r)

    def on_rod(dist):
        pos = pos_A + dist * e1
        vel = vel_A + dist * psi_d * e2
        acc = acc_A + dist * psi_dd * e2 - dist * psi_d ** 2 * e1
        return pos, vel, acc

    pos_G, vel_G, acc_G = on_rod(a)
    pos_B, vel_B, acc_B = on_rod(l)
    return dict(theta=theta, psi=psi, psi_d=psi_d, psi_dd=psi_dd,
                pos_C=pos_C, vel_C=vel_C, acc_C=acc_C,
                pos_A=pos_A, vel_A=vel_A, acc_A=acc_A,
                pos_G=pos_G, vel_G=vel_G, acc_G=acc_G,
                pos_B=pos_B, vel_B=vel_B, acc_B=acc_B)


def slider_closed_form(theta, omega, p):
    """Exact slider x, xdot, xddot for the in-line case (e = 0, alpha = 0)."""
    r, l, lam = p["r"], p["l"], p["lam"]
    st, ct = np.sin(theta), np.cos(theta)
    cphi = np.sqrt(1 - (lam * st) ** 2)
    x = r * ct + l * cphi
    v = -r * omega * (st + lam * np.sin(2 * theta) / (2 * cphi))
    a = -r * omega ** 2 * (ct + lam * np.cos(2 * theta) / cphi
                           + lam ** 3 * np.sin(2 * theta) ** 2 / (4 * cphi ** 3))
    return x, v, a


def slider_second_order_approx(theta, omega, p):
    """Textbook approximation  a ~ -r w^2 (cos t + lam cos 2t)."""
    return -p["r"] * omega ** 2 * (np.cos(theta) + p["lam"] * np.cos(2 * theta))


# --------------------------------------------------------------------------
# Kinetics: Newton-Euler for the slider and the rod, motor torque on the crank
# --------------------------------------------------------------------------
def kinetics(theta, omega, p, with_gravity=True, F_load=None):
    """
    Constant crank speed (alpha = 0).  Returns the kinematics plus

        A_f   force of the crank pin on the rod                  (2, n)  [N]
        B_f   force of the slider on the rod                     (2, n)  [N]
        N     rail normal force on the slider (along n2)                 [N]
        T_motor  torque the motor must apply to the crank about O        [N m]
        T_grav, T_inertia, T_load : contributions to T_motor
    """
    theta = np.asarray(theta, float)
    k = kinematics(theta, omega, 0.0, p)
    m_c, m_r, m_s, I_G = p["m_c"], p["m_r"], p["m_s"], p["I_G"]
    g = p["g"] if with_gravity else np.zeros(2)
    FL = p["F_load"] if F_load is None else F_load

    def solve(g_vec, a_scale, FL_):
        """Joint forces for gravity g_vec, with the motion's accelerations scaled by a_scale
        (a_scale = 0 isolates the static/gravity part, 1 is the full problem)."""
        aG, aB, psi_dd = a_scale * k["acc_G"], a_scale * k["acc_B"], a_scale * k["psi_dd"]
        # slider:  m_s a_Bx = F_load + m_s g_x - B_x   ;   0 = N - B_y + m_s g_y
        Bx = FL_ + m_s * g_vec[0] - m_s * aB[0]
        # rod:  A + B + m_r g = m_r a_G ;  sum of moments about G
        uA = k["pos_A"] - k["pos_G"]
        uB = k["pos_B"] - k["pos_G"]
        Ax = m_r * aG[0] - Bx - m_r * g_vec[0]
        rhs = I_G * psi_dd + uA[1] * Ax + uB[1] * Bx - uA[0] * m_r * (aG[1] - g_vec[1])
        By = rhs / (uB[0] - uA[0])
        Ay = m_r * (aG[1] - g_vec[1]) - By
        Nn = By - m_s * g_vec[1]
        return np.stack([Ax, Ay]), np.stack([Bx, By]), Nn

    A_f, B_f, Nn = solve(g, 1.0, FL)

    # crank (alpha = 0):  T + (r_C x m_c g) - (r_A x A_f) = 0
    def torque(A_vec, g_vec):
        return cross2(k["pos_A"], A_vec) - cross2(k["pos_C"], m_c * np.reshape(g_vec, (2,) + (1,) * (k["pos_A"].ndim - 1)))

    T_motor = torque(A_f, g)

    # split into the load-free pieces (linearity of the equations in g, a, F_load)
    A_g, _, _ = solve(g, 0.0, 0.0)
    A_i, _, _ = solve(np.zeros(2), 1.0, 0.0)
    A_l, _, _ = solve(np.zeros(2), 0.0, FL)
    T_grav = torque(A_g, g)
    T_inertia = torque(A_i, np.zeros(2))
    T_load = torque(A_l, np.zeros(2))

    k.update(A_f=A_f, B_f=B_f, N=Nn, T_motor=T_motor,
             T_grav=T_grav, T_inertia=T_inertia, T_load=T_load,
             g=g, F_load=FL)
    return k


# --------------------------------------------------------------------------
# Momentum and energy
# --------------------------------------------------------------------------
def momentum_energy(theta, omega, p, with_gravity=True):
    theta = np.asarray(theta, float)
    k = kinematics(theta, omega, 0.0, p)
    m_c, m_r, m_s = p["m_c"], p["m_r"], p["m_s"]
    I_G, I_cO = p["I_G"], p["I_c_O"]
    g = p["g"] if with_gravity else np.zeros(2)

    P_crank, P_rod, P_slider = m_c * k["vel_C"], m_r * k["vel_G"], m_s * k["vel_B"]
    H_crank = I_cO * omega * np.ones_like(theta)
    H_rod = cross2(k["pos_G"], P_rod) + I_G * k["psi_d"]
    H_slider = cross2(k["pos_B"], P_slider)

    T_crank = 0.5 * I_cO * omega ** 2 * np.ones_like(theta)
    T_rod = 0.5 * m_r * np.sum(k["vel_G"] ** 2, axis=0) + 0.5 * I_G * k["psi_d"] ** 2
    T_slider = 0.5 * m_s * np.sum(k["vel_B"] ** 2, axis=0)
    PE = -(m_c * (g @ k["pos_C"]) + m_r * (g @ k["pos_G"]) + m_s * (g @ k["pos_B"]))
    return dict(P_crank=P_crank, P_rod=P_rod, P_slider=P_slider,
                H_crank=H_crank, H_rod=H_rod, H_slider=H_slider,
                H_total=H_crank + H_rod + H_slider,
                T_crank=T_crank, T_rod=T_rod, T_slider=T_slider,
                T_total=T_crank + T_rod + T_slider, PE=PE)


def run_revolution(rpm=20.0, n=3601, with_gravity=True, F_load=None, g_vec=(0.0, -G_ACC)):
    """One full crank revolution at constant speed."""
    p = load_params(g_vec)
    omega = rpm * 2 * np.pi / 60
    theta = np.linspace(0.0, 2 * np.pi, n)
    d = kinetics(theta, omega, p, with_gravity, F_load)
    d.update(momentum_energy(theta, omega, p, with_gravity))
    d["omega"], d["params"], d["rpm"] = omega, p, rpm
    return d
