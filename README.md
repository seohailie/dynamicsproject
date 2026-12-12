# Slider-Crank Mechanism: Rigid-Body Dynamics of a SolidWorks Model

Dynamics project (option in place of Quiz 2). The system is a **slider-crank**: a crank
turned by a motor, a connecting rod, and a slider that moves along a straight rail. It is
the same linkage that sits inside piston engines, compressors and pumps.

![Real-time animation of the slider-crank, driven by the SolidWorks parts](results/slider_crank.gif)

*One crank revolution at 20 rpm, played in **real time** (3.00 s). Left: the SolidWorks
parts moved by the computed kinematics. Top right: side view with frames N, C, R, the points
A, G, B and their velocity vectors. Bottom right: slider velocity and acceleration.*

---

## 1. Why this system

I chose the slider-crank because the problems we worked through on it in class were some of my
favorites. They turned a messy-looking linkage into clean equations, and I wanted to take that
same math off the page and apply it to a model I built in SolidWorks.

Technical reasons it is a good dynamics example: it is a **mixed planar mechanism**. The crank
is in pure rotation about a fixed axis, the slider is in pure translation, and the connecting
rod does general plane motion that links them. So it uses relative motion, instantaneous
rotation, Newton-Euler equations, momentum and energy.

---

## 2. Repository contents

```
cad/
  solidworks/                  my SolidWorks files (open these to see the sketches and features)
    cs_assem.SLDASM            assembly with mates and a rotary motor on the crank
    cs_holder.SLDPRT           crank
    cs_cyl.SLDPRT              crank pin
    cs_arm.SLDPRT              connecting rod
    cs_pin.SLDPRT              slider
    cs_mechanism.SLDPRT        fixed base with the crank pivot
    cs_wall.SLDPRT             fixed rail
  cs_assem.STEP                the same assembly exported as STEP (what the code reads)
  solidworks_mass_properties.json   Evaluate > Mass Properties output copied from SolidWorks
  extract_geometry.py          STEP -> joint positions, frames, masses, inertias, meshes
  model_parameters.json        the numbers the dynamics code uses (written by the script above)
  meshes/                      one STL per part for the animation
src/
  slider_crank.py              kinematics, Newton-Euler kinetics, momentum and energy
  verify.py                    28 independent checks (all pass)
  analyze.py                   generates the figures in results/
  animate.py                   renders the real-time animation from the CAD meshes
results/                       figures, slider_crank.gif and slider_crank.mp4
requirements.txt
```

### Reproduce everything

```bash
pip install -r requirements.txt
python cad/extract_geometry.py   # STEP -> model_parameters.json + meshes
python src/verify.py             # should end with "All checks passed."
python src/analyze.py            # figures
python src/animate.py            # animation
```

---

## 3. The CAD model

I modeled the mechanism in **SolidWorks** by following this tutorial:
<https://youtu.be/xOYaHNrMbHw>. The `.SLDPRT` and `.SLDASM` files are in `cad/solidworks/`, so
the sketches and features can be inspected there. The assembly is also exported as
`cad/cs_assem.STEP`, which is what the Python code reads.

> **Student note (fill in before submitting):** *Say what you changed or chose yourself while
> following the tutorial (dimensions, material, the 20 rpm motor speed, naming), or write "I followed
> the tutorial's dimensions".*

| SolidWorks part | Role | Mass | Geometry |
|---|---|---|---|
| `cs_holder` | **crank** (moving) | 121.55 g | 50 mm between hole centers, 30 mm wide, 10 mm thick, Ø20 holes |
| `cs_cyl` | crank pin (joins crank and rod) | 72.57 g | Ø20 × 30 mm |
| `cs_arm` | **connecting rod** (moving) | 468.05 g | 200 mm between hole centers, 30 mm wide, 10 mm thick, Ø20 holes |
| `cs_pin` | **slider** (moving) | 171.58 g | 40 × 40 × 10 mm plate with a Ø20 × 20 mm boss |
| `cs_mechanism` | fixed base with the crank pivot | 250.76 g | fixed |
| `cs_wall` | fixed rail (the slot the slider runs in) | 1478.40 g | 160 mm long, fixed |

All parts are **Alloy Steel** (SolidWorks library, 7700 kg/m³). The names are the ones I used in
SolidWorks, so note that the part called `cs_holder` is the crank and `cs_mechanism` is the fixed
base. The assembly has a rotary motor on the crank, and I run the model at **20 rpm**
(ω = 2.094 rad/s).

### How the CAD feeds the dynamics

`cad/extract_geometry.py` reads the STEP file and:

1. identifies each of the six solids by matching its volume to the SolidWorks Mass Properties report;
2. finds the revolute-joint axes (the Ø20 cylinders), which are all parallel, so the mechanism is
   planar, and locates the crank pivot **O**, the crank pin **A** and the slider pin **B**;
3. finds the rail direction from the long axis of `cs_wall` and builds the planar frame used by
   the code;
4. computes mass, center of mass and inertia of every part and writes `cad/model_parameters.json`.

Results read from the model: crank radius **r = 50 mm**, rod length **l = 200 mm**, rod ratio
l/r = 4. The rail passes through the crank pivot (offset = 0.0000 mm), so this is an **in-line**
slider-crank. The masses and principal moments of inertia computed from the STEP agree with the
values SolidWorks reports to better than 0.003 % (checks 4 and 5 in section 8).

---

## 4. Frames and points of interest

**Frames** (planar problem, z along the joint axes, out of the page):

| Frame | Origin | Orientation | Fixed to |
|---|---|---|---|
| **N** (inertial) | O, on the crank pivot axis | n₁ along the rail toward the slider, n₂ = n₃ × n₁ | the base and rail |
| **C** | O | c₁ points from O to the crank pin A, at angle θ from n₁ | the crank |
| **R** | A | r₁ points from A to the slider pin B, at angle ψ from n₁ | the connecting rod |
| **P** | B | p₁ = n₁ (no rotation) | the slider |

**Points of interest**

| Point | Where | Why it was chosen |
|---|---|---|
| **A** | crank pin | The hand-off between the crank (rotation about a fixed axis) and the rod. Its motion is a known circle of radius r, so it is the starting point for all the rod kinematics, and the force at A is the load on the crank pin and motor. |
| **G** | center of mass of the rod (its midpoint) | Newton's second law, ΣF = m a_G, and Euler's equation, ΣM_G = I_G ψ̈, are written about the center of mass. The rod's momentum and kinetic energy are also defined through G. |
| **B** | slider pin | The rod/slider joint, constrained to the rail. It gives the slider's position, velocity and acceleration, which is the output of the mechanism. |

I also use the center of mass of the crank body (point C, 34.3 mm from O) for its weight and
momentum. The assignment asks for at least two points; three were needed to cover the crank,
the rod and the slider.

---

## 5. Kinematics

Let θ be the crank angle (measured from n₁ toward n₂, θ = 0 with the slider farthest from the
pivot), ω = θ̇, λ = r/l, and e the rail's offset from the pivot (e = 0 here). The loop closes
because B stays on the rail:

$$r\sin\theta + l\sin\psi = e \quad\Rightarrow\quad \sin\psi=\frac{e-r\sin\theta}{l}$$

Differentiating the constraint gives the rod's angular velocity and acceleration:

$$\dot\psi=-\frac{r\,\omega\cos\theta}{l\cos\psi},\qquad
\ddot\psi=\frac{-r\alpha\cos\theta+r\omega^{2}\sin\theta+l\sin\psi\,\dot\psi^{2}}{l\cos\psi}$$

**Point A** (rotation about O) and any point at distance d from A on the rod (G: d = 100 mm,
B: d = l), using the rigid-body relative-motion formulas with **r₁** = (cos ψ, sin ψ) and
**r₂** = (-sin ψ, cos ψ):

$$\mathbf r_A=r(\cos\theta,\sin\theta),\quad \mathbf v_A=r\omega(-\sin\theta,\cos\theta),\quad
\mathbf a_A=r\alpha(-\sin\theta,\cos\theta)-r\omega^2(\cos\theta,\sin\theta)$$

$$\mathbf r=\mathbf r_A+d\,\mathbf r_1,\qquad
\mathbf v=\mathbf v_A+\dot\psi\,d\,\mathbf r_2,\qquad
\mathbf a=\mathbf a_A+\ddot\psi\,d\,\mathbf r_2-\dot\psi^2 d\,\mathbf r_1$$

**Slider (point B)**, exact closed forms for the in-line case at constant ω, with
cos φ = √(1 − λ² sin²θ):

$$x_B=r\cos\theta+l\cos\phi,\qquad
\dot x_B=-r\omega\left(\sin\theta+\frac{\lambda\sin2\theta}{2\cos\phi}\right)$$

$$\ddot x_B=-r\omega^2\left(\cos\theta+\frac{\lambda\cos2\theta}{\cos\phi}+\frac{\lambda^3\sin^22\theta}{4\cos^3\phi}\right)$$

The textbook approximation ẍ_B ≈ -rω²(cos θ + λ cos 2θ) is within 0.66 % of the peak
acceleration for this rod ratio (figure 1).

### Results at 20 rpm

| Quantity | Value |
|---|---|
| Slider stroke | 100 mm (x_B from 150 to 250 mm) |
| Peak slider speed | 107.95 mm/s (near θ = 77° and 283°) |
| Peak slider acceleration | 0.2742 m/s² at θ = 0 (+0.1645 m/s² at θ = 180°) |
| Max rod angle | 14.48° (= arcsin λ) |
| Max rod angular velocity | 0.5236 rad/s (= λω) |
| Max rod angular acceleration | 1.133 rad/s² |
| Peak speed of A, G, B | 104.7, 105.8, 108.0 mm/s |

![Slider kinematics](results/01_slider_kinematics.png)
![Rod angular motion](results/02_rod_angular_motion.png)
![Speeds of A, G, B](results/03_point_speeds.png)

---

## 6. Momentum and energy

Linear momentum is **p** = m **v** for the center of mass of each body. Angular momentum about the
fixed pivot O:

$$H_O^{crank}=I_O\,\omega,\qquad
H_O^{rod}=(\mathbf r_G\times m_r\mathbf v_G)\cdot\hat z+I_G\dot\psi,\qquad
H_O^{slider}=(\mathbf r_B\times m_s\mathbf v_B)\cdot\hat z=0\ \text{(in-line case)}$$

Kinetic energy: T = ½ I_O ω² + ½ m_r v_G² + ½ I_G ψ̇² + ½ m_s v_B². The inertial inputs are:
crank body (crank + crank pin, treated as one rigid body) m_c = 194.12 g, I_O = 3.186 × 10⁻⁴ kg m²;
rod m_r = 468.05 g, I_G = 1.708 × 10⁻³ kg m²; slider m_s = 171.58 g.

At 20 rpm the angular momentum of the crank body is constant (6.67 × 10⁻⁴ kg m²/s), the total
angular momentum about O varies between 0.34 and 3.45 × 10⁻³ kg m²/s, and the kinetic energy
varies between 1.57 and 4.33 mJ.

![Momentum](results/04_momentum.png)

---

## 7. Kinetics (Newton-Euler)

The crank is driven at constant speed by the motor, so the unknowns are the joint forces and the
motor torque. Free-body diagrams, with **A** = force of the crank pin on the rod, **B** = force of
the slider on the rod and N = rail normal force on the slider:

* **Slider:** m_s ẍ_B = F_load + m_s g_x - B_x and 0 = N - B_y + m_s g_y.
* **Rod:** **A** + **B** + m_r **g** = m_r **a**_G and I_G ψ̈ = (**r**_A - **r**_G) × **A** + (**r**_B - **r**_G) × **B**.
  Together with the slider equations this is a small linear system, solved in closed form at every θ.
* **Crank (constant speed):** T_motor + **r**_C × m_c **g** - **r**_A × **A** = 0.

Frictionless joints, rigid bodies, planar motion. **Modeling choices I made that are not in the
CAD** (the assumptions are listed in section 10 and can be changed in `load_params`):
gravity acts in the plane of motion across the rail (rail horizontal, mechanism plane vertical),
and there is no extra load on the slider.

| Quantity | 20 rpm (this project) | 600 rpm (comparison) |
|---|---|---|
| Peak motor torque | 0.180 N m | 3.02 N m |
| ...of which inertia | 0.0032 N m (1.8 %) | 2.87 N m |
| Peak crank-pin load \|A\| | 2.34 N | 146 N |
| Peak rail normal force \|N\| | 4.00 N | 24.7 N |
| Net motor work per revolution | 0 (conservative loading, verified) | 0 |

**Observation:** at 20 rpm the accelerations are tiny (peak 0.27 m/s²), so almost all of the
motor torque just holds up the weight of the links. Inertia only takes over above about
**150 rpm**, because inertia torque grows with ω² while gravity torque does not (figure 7).

![Motor torque](results/05_motor_torque.png)
![Reaction forces](results/06_reaction_forces.png)
![Speed sweep](results/07_speed_sweep.png)

---

## 8. Verification

`python src/verify.py` runs 28 checks, all of which pass:

| Check | Max error |
|---|---|
| 1. Rail passes through the crank pivot (offset) | 2 × 10⁻¹³ m |
| 2-3. The pose saved in the STEP file satisfies the loop constraint | < 10⁻¹⁶ |
| 4. Mass of all 6 parts, STEP vs. SolidWorks Mass Properties | 2 × 10⁻⁵ (relative) |
| 5. Principal inertias of all 6 parts, STEP vs. SolidWorks | 3 × 10⁻⁷ (relative) |
| 6. Rod center of mass is at its midpoint | 10⁻¹³ m |
| 7-10. SymPy symbolic derivation of position, velocity and acceleration of C, A, G, B and the rod's ψ, ψ̇, ψ̈ vs. the code (in-line, and with a made-up 20 mm offset to test the general formulas) | ~10⁻¹⁵ |
| 11-14. Hand-derived closed forms for the slider; slider stays on the rail | < 10⁻⁹ |
| 15-20. Velocity and acceleration of C, G, B vs. finite differences of position | ~10⁻¹⁰ |
| 21-28. **Work-energy**, **angular momentum about O**, net work per revolution and torque decomposition, each at 20 and 600 rpm (with a 5 N test load on the slider) | work-energy ~10⁻⁹, angular momentum ~10⁻¹⁰ |

The kinetics checks are the important ones. They test the force solution independently of the
kinematics, so a sign error or a wrong moment arm in the Newton-Euler equations would show up.

---

## 9. Changing the assumptions

The default model is in `src/slider_crank.py`. To try other conditions, change the inputs of
`run_revolution(rpm, g_vec, F_load)`:

* **Gravity along the rail** (rail vertical): `g_vec=(+9.81, 0)` or `(-9.81, 0)`, depending on which
  way n₁ points.
* **Mechanism lying flat** (gravity out of the plane): `g_vec=(0, 0)`.
* **A load on the slider**, such as a spring or a pushed object: set `F_load` in newtons along n₁.

---

## 10. Assumptions and limitations

* Rigid bodies, planar motion, frictionless pin joints, constant crank speed (the motor holds 20 rpm).
* **Gravity direction and the slider load are my assumptions**, not taken from the SolidWorks
  motion study (default: rail horizontal, plane vertical, no load). They affect the forces and the
  torque, not the kinematics or the animation.
* The crank pin (`cs_cyl`) is treated as fixed to the crank, so its mass is added to the crank body.
  If it were fixed to the rod instead, the mass would move to the rod and the torque would change
  slightly.
* Out-of-plane effects are ignored: the parts sit on different layers along the joint axis, which
  produces small tilting moments that a planar model does not capture.
* Density is 7700 kg/m³ (SolidWorks Alloy Steel); the code's masses match SolidWorks Mass Properties.
* The animation shows exactly one revolution, repeated, with parts moved by the exact kinematic
  solution. It is not a collision or contact simulation.

---

## 11. AI tools used

Per the assignment, the use of AI is declared here.

* **Tool:** Claude (Anthropic), Sonnet 5.5, used in an agentic chat session that could write and
  run code and read files.
* **What I did myself:** I picked the system (a slider-crank), chose the language for the
  simulation (Python), built the CAD in SolidWorks by following the tutorial linked in section 3,
  assigned the material, ran Mass Properties, and set the motor speed to 20 rpm.
* **How I prompted it:** I pasted the full assignment and asked it to complete the project. I then
  chose the system and the tool when asked. After seeing that the AI-generated CAD (a single-cylinder
  engine) opened as plain solid bodies without sketches in SolidWorks, I decided to model the CAD
  myself and asked it to redo the repository around my files. I sent my SolidWorks files, a STEP export
  and the Mass Properties of each part, and told it the motor speed.
* **What the AI produced:** the code that reads the STEP file and extracts the geometry, the
  kinematics and Newton-Euler code, the verification checks, the figures, the animation and a draft
  of this README. It also made some modeling choices (gravity direction, the zero slider load, the
  600 rpm comparison, lumping the crank pin into the crank), which are listed in sections 7 and 10.
* **How the output was checked:** the CAD parameters computed from the STEP file were compared with
  the Mass Properties that SolidWorks reported, and the dynamics were checked symbolically (SymPy), by
  finite differences and by independent energy and momentum balances (section 8).

> **Student note (fill in before submitting):** *Add anything you learned or found surprising, such
> as how small the inertia forces are at 20 rpm, or what you would model next.*

---

## 12. Requirements

Python 3.10+; see `requirements.txt` (NumPy, SymPy, Matplotlib, trimesh, ImageIO, CadQuery).
