"""
Parametric CAD model of a single-cylinder slider-crank (engine) mechanism.

Built with CadQuery (OpenCascade).  Running this script produces:
    cad/crankshaft.stl, conrod.stl, piston.stl, wristpin.stl, cylinder.stl
    cad/slider_crank_assembly.step   (full assembly at crank angle = 0)
    cad/mass_properties.json         (mass, COM, inertia of each moving part)

Coordinate convention (millimetres):
    * Crankshaft axis  : the z axis, passing through the origin O.
    * Cylinder axis    : the x axis (in-line engine, no offset).
    * Crank angle theta is measured from +x toward +y.
    * At theta = 0 the piston is at top dead centre (TDC).

The connecting rod is modelled in its *own* local frame, with the big-end
(crankpin) centre at the origin and the small-end (wrist-pin) centre at
(L, 0).  The dynamics code uses this local frame to place the rod.
"""
import json
import math
import os

import cadquery as cq
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps

HERE = os.path.dirname(os.path.abspath(__file__))

# --------------------------------------------------------------------------
# Geometry parameters (mm)
# --------------------------------------------------------------------------
R_CRANK = 40.0          # crank radius r  (stroke = 80 mm)
L_ROD = 130.0           # connecting-rod length l (centre to centre)
BORE = 80.0             # cylinder bore
PISTON_D = 79.6         # piston diameter (small running clearance)
COMP_RATIO = 10.0       # geometric compression ratio

CRANKPIN_D = 26.0
MAIN_JOURNAL_D = 34.0
WEB_T = 10.0            # crank web thickness (z)
ROD_T = 16.0            # connecting-rod thickness (z)
BIG_END_R = 20.0        # big-end outer radius
SMALL_END_R = 14.0      # small-end outer radius
WRIST_PIN_D = 20.0
PIN_LEN = 74.0

PISTON_PIN_TO_CROWN = 20.0   # wrist-pin axis to crown distance
PISTON_SKIRT = 38.0          # wrist-pin axis to skirt end
CROWN_T = 8.0
WALL_T = 4.0

# densities in kg/m^3
RHO_STEEL = 7850.0
RHO_ALUMINIUM = 2700.0


def stadium_plate(x0, x1, r0, r1, t, z0):
    """Plate in the XY plane: two circles (r0 at x0, r1 at x1) joined by their
    tangent lines (a hull), extruded t along z starting at z0."""
    d = x1 - x0
    # angle of the external tangent lines
    a = math.asin((r0 - r1) / d)
    p = [
        (x0 + r0 * math.sin(a), r0 * math.cos(a)),
        (x1 + r1 * math.sin(a), r1 * math.cos(a)),
        (x1 + r1 * math.sin(a), -r1 * math.cos(a)),
        (x0 + r0 * math.sin(a), -r0 * math.cos(a)),
    ]
    wp = cq.Workplane("XY").workplane(offset=z0)
    hull = wp.polyline(p).close().extrude(t)
    c0 = cq.Workplane("XY").workplane(offset=z0).center(x0, 0).circle(r0).extrude(t)
    c1 = cq.Workplane("XY").workplane(offset=z0).center(x1, 0).circle(r1).extrude(t)
    return hull.union(c0).union(c1)


# --------------------------------------------------------------------------
# Crankshaft (single throw, shown at theta = 0: crank arm along +x)
# --------------------------------------------------------------------------
def make_crankshaft():
    half = ROD_T / 2.0
    zin = half               # inner face of web
    zout = half + WEB_T      # outer face of web
    web_pos = stadium_plate(0, R_CRANK, 24.0, 18.0, WEB_T, zin)
    web_neg = stadium_plate(0, R_CRANK, 24.0, 18.0, WEB_T, -zout)
    # crankpin through both webs and the rod big end
    pin = (cq.Workplane("XY").workplane(offset=-zout).center(R_CRANK, 0)
           .circle(CRANKPIN_D / 2).extrude(2 * zout))
    # main journals along the shaft axis
    j_len = 40.0
    j_pos = (cq.Workplane("XY").workplane(offset=zout)
             .circle(MAIN_JOURNAL_D / 2).extrude(j_len))
    j_neg = (cq.Workplane("XY").workplane(offset=-zout - j_len)
             .circle(MAIN_JOURNAL_D / 2).extrude(j_len))
    return web_pos.union(web_neg).union(pin).union(j_pos).union(j_neg)


# --------------------------------------------------------------------------
# Connecting rod, local frame: big end at (0,0), small end at (L,0)
# --------------------------------------------------------------------------
def make_conrod():
    plate = stadium_plate(0, L_ROD, BIG_END_R, SMALL_END_R, ROD_T, -ROD_T / 2)
    # I-beam style pockets on both faces along the shank
    x_a = BIG_END_R + 6
    x_b = L_ROD - SMALL_END_R - 6
    pocket_depth = 4.0
    pocket_w = 9.0
    for z0 in (ROD_T / 2 - pocket_depth, -ROD_T / 2):
        pocket = (cq.Workplane("XY").workplane(offset=z0)
                  .center((x_a + x_b) / 2, 0)
                  .rect(x_b - x_a, pocket_w).extrude(pocket_depth))
        plate = plate.cut(pocket)
    # bores
    big_bore = (cq.Workplane("XY").workplane(offset=-ROD_T)
                .circle(CRANKPIN_D / 2).extrude(2 * ROD_T))
    small_bore = (cq.Workplane("XY").workplane(offset=-ROD_T)
                  .center(L_ROD, 0).circle(WRIST_PIN_D / 2).extrude(2 * ROD_T))
    return plate.cut(big_bore).cut(small_bore)


# --------------------------------------------------------------------------
# Piston (pin axis at the local origin, crown toward +x), wrist pin, cylinder
# --------------------------------------------------------------------------
def make_piston():
    x_crown = PISTON_PIN_TO_CROWN
    x_skirt = -PISTON_SKIRT
    h = x_crown - x_skirt
    body = (cq.Workplane("YZ").workplane(offset=x_skirt)
            .circle(PISTON_D / 2).extrude(h))
    cavity_r = PISTON_D / 2 - WALL_T
    cavity = (cq.Workplane("YZ").workplane(offset=x_skirt - 1)
              .circle(cavity_r).extrude(h - CROWN_T + 1))
    pin_hole = (cq.Workplane("XY").workplane(offset=-PIN_LEN / 2 - 5)
                .circle(WRIST_PIN_D / 2).extrude(PIN_LEN + 10))
    return body.cut(cavity).cut(pin_hole)


def make_wristpin():
    return (cq.Workplane("XY").workplane(offset=-PIN_LEN / 2)
            .circle(WRIST_PIN_D / 2).extrude(PIN_LEN))


def make_cylinder():
    """Static liner + head, positioned in the assembly (x along cylinder axis)."""
    x_tdc = R_CRANK + L_ROD
    x_crown_tdc = x_tdc + PISTON_PIN_TO_CROWN
    stroke = 2 * R_CRANK
    h_clear = stroke / (COMP_RATIO - 1.0)           # clearance height
    x_head = x_crown_tdc + h_clear
    x_open = x_tdc - stroke - PISTON_SKIRT - 5.0   # open end near crank
    liner_wall = 6.0
    tube = (cq.Workplane("YZ").workplane(offset=x_open)
            .circle(BORE / 2 + liner_wall).circle(BORE / 2)
            .extrude(x_head - x_open))
    head = (cq.Workplane("YZ").workplane(offset=x_head)
            .circle(BORE / 2 + liner_wall).extrude(10.0))
    return tube.union(head), x_head, h_clear


# --------------------------------------------------------------------------
# Mass properties (OpenCascade), cross-checked against trimesh later
# --------------------------------------------------------------------------
def mass_props(shape, density, origin=(0.0, 0.0, 0.0)):
    """Return mass [kg], COM [m] and inertia tensor [kg m^2] about the COM."""
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape.val().wrapped, props)
    vol_mm3 = props.Mass()
    com = props.CentreOfMass()
    I = props.MatrixOfInertia()
    mass = vol_mm3 * 1e-9 * density
    # OCC inertia (unit density) is in mm^5 about the centre of mass
    scale = density * 1e-15
    inertia = [[I.Value(i + 1, j + 1) * scale for j in range(3)] for i in range(3)]
    return {
        "mass_kg": mass,
        "volume_mm3": vol_mm3,
        "com_m": [(com.X() - origin[0]) * 1e-3,
                  (com.Y() - origin[1]) * 1e-3,
                  (com.Z() - origin[2]) * 1e-3],
        "inertia_about_com_kg_m2": inertia,
    }


def inertia_about_z_axis(shape, density, x0=0.0, y0=0.0):
    """Moment of inertia about the z-axis line through (x0,y0) [kg m^2]."""
    from OCP.gp import gp_Ax1, gp_Pnt, gp_Dir
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape.val().wrapped, props)
    axis = gp_Ax1(gp_Pnt(x0, y0, 0.0), gp_Dir(0, 0, 1))
    return props.MomentOfInertia(axis) * density * 1e-15


def main():
    crank = make_crankshaft()
    rod = make_conrod()
    piston = make_piston()
    pin = make_wristpin()
    cyl, x_head, h_clear = make_cylinder()

    props = {
        "parameters_mm": {
            "r_crank": R_CRANK, "l_rod": L_ROD, "bore": BORE,
            "compression_ratio": COMP_RATIO,
            "clearance_height": h_clear, "x_head": x_head,
            "piston_pin_to_crown": PISTON_PIN_TO_CROWN,
        },
        "crankshaft": mass_props(crank, RHO_STEEL),
        "conrod": mass_props(rod, RHO_STEEL),   # local frame: big end at origin
        "piston": mass_props(piston, RHO_ALUMINIUM),
        "wristpin": mass_props(pin, RHO_STEEL),
    }
    props["crankshaft"]["I_zz_about_axis_kg_m2"] = inertia_about_z_axis(crank, RHO_STEEL)

    with open(os.path.join(HERE, "mass_properties.json"), "w") as f:
        json.dump(props, f, indent=2)

    # ---- STL meshes (each part in its own local frame) -------------------
    for name, shp in [("crankshaft", crank), ("conrod", rod), ("piston", piston),
                      ("wristpin", pin), ("cylinder", cyl)]:
        cq.exporters.export(shp, os.path.join(HERE, f"{name}.stl"),
                            tolerance=0.1, angularTolerance=0.2)

    # ---- STEP assembly at theta = 0 --------------------------------------
    x_b = R_CRANK + L_ROD
    asm = cq.Assembly(name="slider_crank")
    asm.add(crank, name="crankshaft", color=cq.Color(0.45, 0.45, 0.50))
    asm.add(rod, name="conrod", loc=cq.Location(cq.Vector(R_CRANK, 0, 0)),
            color=cq.Color(0.20, 0.45, 0.80))
    asm.add(piston, name="piston", loc=cq.Location(cq.Vector(x_b, 0, 0)),
            color=cq.Color(0.80, 0.80, 0.85))
    asm.add(pin, name="wristpin", loc=cq.Location(cq.Vector(x_b, 0, 0)),
            color=cq.Color(0.9, 0.7, 0.2))
    asm.add(cyl, name="cylinder", color=cq.Color(0.6, 0.3, 0.3, 0.4))
    asm.save(os.path.join(HERE, "slider_crank_assembly.step"))

    print(json.dumps({k: (v["mass_kg"] if isinstance(v, dict) and "mass_kg" in v else v)
                      for k, v in props.items()}, indent=2))


if __name__ == "__main__":
    main()
