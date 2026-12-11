# Slider-Crank Mechanism: Rigid-Body Dynamics of a Single-Cylinder Engine

Dynamics project (option in place of Quiz 2). The system is a single-cylinder
**slider-crank**: the crankshaft, connecting rod, and piston found in almost every
piston engine, compressor, and pump.

![Animation of the slider-crank driven by the CAD meshes](results/slider_crank.gif)

*One crank revolution at 3000 rpm, played in slow motion (a real revolution takes
20 ms; the loop above lasts 4.5 s, about 225x slower). Left: the actual CAD
parts moving according to the computed kinematics. Top right: frames N, C, R and the
velocities of points A, G, B. Bottom right: piston velocity and acceleration.*

---

## 1. Why this system

I chose the slider-crank because the problems we worked through on it in class were some of my
favorites. They turned a messy-looking linkage into clean equations, and I wanted to take that
same math off the page and apply it to a real machine: the piston, rod and crankshaft of a
single-cylinder engine.

Technical reasons it is a good dynamics example: it is a **mixed planar mechanism**.
The crank is in pure rotation, the piston is in pure translation, and the connecting rod
does general plane motion that links them. It therefore uses almost every topic in
rigid-body kinematics and kinetics: relative motion, instantaneous rotation, Newton-Euler
equations, momentum, and energy.

---

## 2. Repository contents

```
cad/
  build_cad.py                 parametric CAD (CadQuery); writes everything below
  slider_crank_assembly.step   full assembly (open in Fusion 360 / SolidWorks / FreeCAD)
  crankshaft.stl conrod.stl piston.stl wristpin.stl cylinder.stl
  mass_properties.json         mass, centre of mass, inertia of each part (from the CAD)
src/
  slider_crank.py              kinematics, gas-pressure model, Newton-Euler kinetics, momentum
  verify.py                    19 independent self-consistency checks (all pass)
  analyze.py                   generates the figures in results/
  animate.py                   renders the CAD-based animation (GIF + MP4)
results/                       figures, slider_crank.gif, slider_crank.mp4
requirements.txt
```

### Reproduce everything

```bash
pip install -r requirements.txt
python cad/build_cad.py     # CAD + mass properties
python src/verify.py        # checks (should end with "All checks passed.")
python src/analyze.py       # figures
python src/animate.py       # animation
```

---

## 3. The CAD model

Built parametrically in CadQuery (OpenCascade) so the geometry, the dynamics, and the
animation all use the same numbers. Open `cad/slider_crank_assembly.step` in any CAD tool.

| Part | Material | Mass |
|---|---|---|
| Crankshaft (single throw, 2 webs, 2 journals) | steel, 7850 kg/m³ | 1.126 kg |
| Connecting rod (I-beam style shank) | steel | 0.520 kg |
| Piston (cup-shaped) | aluminium, 2700 kg/m³ | 0.229 kg |
| Wrist pin | steel | 0.182 kg |

Key dimensions: crank radius r = 40 mm (stroke 80 mm), rod length l = 130 mm
(rod ratio l/r = 3.25, so λ = r/l = 0.3077), bore 80 mm, compression ratio 10.

**Mass properties come from the CAD**, not from guesses: OpenCascade computes the
volume, centre of mass and inertia tensor of each part. I validated those numbers two ways:
(a) the wrist pin, a solid cylinder, matches the analytic formulas to 10 digits, and
(b) all parts agree with an independent mesh-based calculation (trimesh) to within ~0.5 %.

Values used by the dynamics: rod mass m_r = 0.5197 kg, rod COM at a = 58.16 mm from
the crankpin, rod inertia about its COM I_G = 9.62 x 10⁻⁴ kg m², reciprocating mass
(piston + pin) m_p = 0.4114 kg, crank inertia about its axis I_c = 5.98 x 10⁻⁴ kg m².

---

## 4. Frames and points of interest

**Frames** (planar problem, z along the crankshaft axis, out of the page):

| Frame | Origin | Orientation | Fixed to |
|---|---|---|---|
| **N** (inertial) | O, on the crank axis | n₁ along the cylinder axis, n₂ perpendicular | the engine block |
| **C** | O | c₁ points from O to the crankpin A; angle θ from n₁ | the crankshaft |
| **R** | A | r₁ points from A toward B; angle ψ = -φ from n₁ | the connecting rod |
| **P** | B | p₁ = n₁ (no rotation) | the piston |

**Points of interest**

| Point | Where | Why it was chosen |
|---|---|---|
| **A** | crankpin centre | The hand-off between the crank (rotation about a fixed axis) and the rod. Its motion is known exactly (circle of radius r), so it is the starting point for all the rod kinematics, and the crankpin load is the force that the bearing and crank must carry. |
| **G** | connecting-rod centre of mass | Newton's 2nd law (ΣF = m a_G) and the Euler equation (ΣM_G = I_G ψ̈) must be written about the COM, and the rod's momentum and kinetic energy are defined through it. |
| **B** | wrist-pin centre | The rod/piston joint. It is constrained to the cylinder axis, so it gives the piston's position, velocity and acceleration, which is what drives engine design (inertia loads, side thrust, balancing). |

(The assignment asks for at least 2 points; three were needed to cover the crank,
the rod, and the piston.)

---

## 5. Kinematics

Let θ be the crank angle (θ = 0 at top dead centre), ω = θ̇, and λ = r/l. The rod and
the crank are tied together by the geometric constraint that B stays on the cylinder axis:

$$l\sin\phi = r\sin\theta \quad\Rightarrow\quad \sin\phi = \lambda\sin\theta,\qquad \cos\phi=\sqrt{1-\lambda^2\sin^2\theta}$$

The rod's absolute angle is ψ = -φ, so its unit vectors are
**r₁** = (cos φ, -sin φ) and **r₂** = (sin φ, cos φ) in N.

**Rod angular motion** (differentiate the constraint):

$$\dot\phi=\frac{\lambda\,\omega\cos\theta}{\cos\phi},\qquad
\omega_{rod}=\dot\psi=-\dot\phi,\qquad
\ddot\phi=\frac{\lambda(\alpha\cos\theta-\omega^2\sin\theta)}{\cos\phi}+\frac{\lambda\,\omega\cos\theta\,\sin\phi\,\dot\phi}{\cos^2\phi}$$

**Point A** (rotation about O):

$$\mathbf r_A = r(\cos\theta,\sin\theta),\quad \mathbf v_A = r\omega(-\sin\theta,\cos\theta),\quad
\mathbf a_A = r\alpha(-\sin\theta,\cos\theta)-r\omega^2(\cos\theta,\sin\theta)$$

**Any point on the rod at distance d from A** (G: d = a, B: d = l), using the rigid-body
relative-motion formulas with the rod's angular velocity ψ̇ and acceleration ψ̈:

$$\mathbf r = \mathbf r_A + d\,\mathbf r_1,\qquad
\mathbf v = \mathbf v_A + \dot\psi\,d\,\mathbf r_2,\qquad
\mathbf a = \mathbf a_A + \ddot\psi\,d\,\mathbf r_2 - \dot\psi^2 d\,\mathbf r_1$$

**Piston (point B)**, exact closed forms at constant ω:

$$x_B = r\cos\theta + l\cos\phi$$

$$\dot x_B = -r\omega\left(\sin\theta + \frac{\lambda\sin 2\theta}{2\cos\phi}\right)$$

$$\ddot x_B = -r\omega^2\left(\cos\theta + \frac{\lambda\cos2\theta}{\cos\phi} + \frac{\lambda^3\sin^2 2\theta}{4\cos^3\phi}\right)$$

The familiar textbook approximation ẍ_B ≈ -rω²(cos θ + λ cos 2θ) differs from the exact
result by at most 1.2 % of the peak acceleration for this rod ratio (see figure 1).

### Results at 3000 rpm (ω = 314.2 rad/s)

| Quantity | Value |
|---|---|
| Piston stroke | 80 mm (x_B from 90 to 170 mm) |
| Peak piston speed | 13.15 m/s (mean piston speed 8.0 m/s) |
| Peak piston acceleration | 5163 m/s² (about 526 g) at TDC |
| Max rod angle | 17.9° (= arcsin λ) |
| Max rod angular velocity | 96.7 rad/s |
| Max rod angular acceleration | 3.19 x 10⁴ rad/s² |

![Piston kinematics](results/01_piston_kinematics.png)
![Rod angular motion](results/02_rod_angular_motion.png)
![Speeds of A, G, B](results/03_point_speeds.png)

Design insight from the rod-ratio study (figure 7): a longer rod reduces the second-harmonic
content of the piston acceleration and the rod's swing angle, at the cost of a taller engine.

![Rod ratio study](results/07_rod_ratio_study.png)

---

## 6. Momentum and energy

Linear momentum: **p**_rod = m_r **v**_G and **p**_piston = m_p **v**_B. Angular momentum about the
fixed point O:

$$H_O^{rod}=\left(\mathbf r_G\times m_r\mathbf v_G\right)\cdot\hat z + I_G\dot\psi,\qquad
H_O^{piston}=0\ (\text{B stays on the axis}),\qquad H_O^{crank}=I_c\,\omega$$

Kinetic energy: T = ½ m_r v_G² + ½ I_G ψ̇² + ½ m_p v_B² + ½ I_c ω².

![Momentum](results/04_momentum.png)

---

## 7. Kinetics (Newton-Euler)

With the crank at constant speed, the piston and rod are solved by Newton-Euler using the
free-body diagrams below (frictionless joints, gravity neglected, which is small compared with the
thousands of newtons of inertia and gas load here).

* Piston (translation only): m_p ẍ_B = F_gas - B_x, and 0 = N - B_y
  (B = force of the piston/pin on the rod, N = cylinder-wall normal force).
* Rod: ΣF = m_r **a**_G gives A_x + B_x = m_r a_Gx and A_y + B_y = m_r a_Gy; ΣM_G = I_G ψ̈ gives the
  moment equation, with A = force of the crankpin on the rod. Together with the piston equations this is a
  small linear system solved in closed form for A_x, A_y, B_y at every crank angle.
* Crankshaft: the torque the crankshaft delivers to the load is
  T_out = -(**r**_A × **A**)·ẑ.

**Gas force.** The cylinder pressure is a simplified, smoothed four-stroke Otto cycle (720°):
intake at 0.9 atm, polytropic compression (γ = 1.35, compression ratio 10), combustion
raising pressure by a factor of 3.5 around TDC (smoothed from 8° before to 25° after TDC),
polytropic expansion (γ = 1.30), exhaust-valve opening 45° before BDC, exhaust at 1.1 atm. The
force on the piston is F_gas = -(p - p_atm) A_p (crankcase side at atmospheric pressure).
This is a modelling choice, not measured engine data. It gives a peak pressure of 47.6 bar
at 16° after TDC, which is realistic for a naturally aspirated petrol engine.

![Kinetics over a 4-stroke cycle](results/05_kinetics_cycle.png)
![Reaction forces](results/06_reaction_forces.png)

| Quantity (3000 rpm) | Value |
|---|---|
| Net work per cycle | 354 J |
| Mean crankshaft torque | 28.2 N m |
| Mean power | 8.8 kW |
| Peak instantaneous torque | 366 N m (power stroke) |
| Peak crankpin load \|A\| | 19.3 kN |
| Peak wall side-thrust \|N\| | 2.13 kN (0.61 kN from inertia alone) |

Observation: with **no combustion** the mean torque is exactly 0. Inertia forces store
and return energy but do no net work, while all of the useful torque comes from the gas.
The torque fluctuates by hundreds of N m within a cycle, which is the reason engines need a flywheel.

---

## 8. Verification

`python src/verify.py` runs 19 checks, all of which pass:

| Check | Max error |
|---|---|
| SymPy symbolic derivation of x_B, ẋ_B, ẍ_B, ψ̇, ψ̈ vs. the code | ~1e-14 (relative) |
| Hand-derived closed forms (section 5) vs. general code | < 1e-12 |
| B stays on the cylinder axis (y_B = 0, ẏ_B = 0, ÿ_B = 0) | ~1e-15 |
| Velocity/acceleration of G and B vs. finite differences of position | ~1e-9 |
| **Work-energy**: T_out ω = F_gas ẋ_B - dT/dt | ~8e-10 |
| **Angular momentum**: dH_O/dt = T_ext + x_B N | ~9e-10 |
| Cycle work: ∫T_out dθ = ∫F_gas dx | ~3e-16 |

The work-energy and angular-momentum checks are the important ones. They test the force
solution *independently* of the kinematics, so an error in a sign or a moment arm in the
Newton-Euler equations would show up there.

---

## 9. Assumptions and limitations

* Rigid bodies, planar motion, frictionless pin joints, constant crank speed, gravity neglected.
* The crank is treated as balanced about its axis (no counterweights modelled), so it adds
  inertia I_c but no shaking force.
* The pressure curve is an idealised model, not measured data, and there is no valve dynamics,
  blow-by, or friction.
* Piston side thrust assumes the wall reaction acts through B (frictionless piston); piston slap
  and tilt are not modelled.
* The animation shows one revolution in slow motion; the motion itself is the exact kinematic solution.

---

## 10. AI tools used

Per the assignment, the use of AI is declared here.

* **Tool:** Claude (Anthropic), Sonnet 5.5 model, used in an agentic chat session
  (it wrote and ran code in a sandbox).
* **How I prompted it:** I pasted the full project assignment text and asked it to complete the
  project. When asked, I made the following decisions myself: **the system (slider-crank / engine
  piston)** and **the tool (Python)**.
* **What the AI produced:** the parametric CAD script, the kinematics/kinetics code, the
  verification checks, the figures, the animation, and a draft of this README. It also chose
  default numerical values (dimensions, 3000 rpm, the idealised Otto-cycle pressure model),
  which are listed in sections 3 and 7.
* **How the output was checked:** the CAD mass properties were cross-checked against analytic
  formulas and a second library, and the dynamics were checked symbolically (SymPy), by finite
  differences, and by independent energy and momentum balances (section 8).

> **Student note (fill in before submitting):** *Add anything you changed or decided yourself
> (e.g. different dimensions or rpm, what you checked, what you learned from the project).*

---

## 11. Requirements

Python 3.10+; see `requirements.txt` (NumPy, SciPy, SymPy, Matplotlib, trimesh, ImageIO, CadQuery).
