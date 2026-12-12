"""
Extract the slider-crank geometry and mass properties from the SolidWorks
assembly export (cad/cs_assem.STEP).

What it does
------------
1. Reads the six solids in the STEP file and identifies each one by matching its
   volume to the SolidWorks Mass Properties report (cad/solidworks_mass_properties.json).
2. Finds the revolute-joint axes (the R = 10 mm cylinders) and works out
       O  crank pivot (crank <-> fixed base)
       A  crank pin   (crank <-> connecting rod)
       B  slider pin  (connecting rod <-> slider)
   and the rail direction from the long axis of the fixed rail part.
3. Builds a planar frame G used by all the dynamics code:
       origin   = O, on the crank pivot axis, at the mid-plane of the crank
       e1 (x)   = along the rail, pointing from O toward the slider
       e3 (z)   = along the joint axes (the mechanism is planar about this axis)
       e2 (y)   = e3 x e1
4. Computes mass, centre of mass and inertia of every part (density of Alloy
   Steel, 7700 kg/m^3) with OpenCascade, directly in frame G.
5. Writes cad/model_parameters.json (SI units) and one STL mesh per part in
   frame G (the assembly pose in the STEP file) for the animation.

Run:  python cad/extract_geometry.py
"""
import json
import os

import cadquery as cq
import numpy as np
from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.BRepGProp import BRepGProp
from OCP.GeomAbs import GeomAbs_Cylinder
from OCP.GProp import GProp_GProps
from OCP.gp import gp_Trsf

HERE = os.path.dirname(os.path.abspath(__file__))
STEP = os.path.join(HERE, "cs_assem.STEP")
SW_JSON = os.path.join(HERE, "solidworks_mass_properties.json")
OUT_JSON = os.path.join(HERE, "model_parameters.json")
MESH_DIR = os.path.join(HERE, "meshes")

RHO = 7700.0  # kg/m^3, SolidWorks "Alloy Steel"
TOL = 1e-3    # mm, joint-coincidence tolerance

ROLE = {  # SolidWorks part name -> role in the mechanism
    "cs_holder": "crank",
    "cs_arm": "rod",
    "cs_pin": "slider",
    "cs_cyl": "crank_pin",
    "cs_mechanism": "base",
    "cs_wall": "rail",
}


def unit(v):
    v = np.asarray(v, float)
    return v / np.linalg.norm(v)


def cross2(a, b):
    return float(a[0] * b[1] - a[1] * b[0])


def volume(shape):
    p = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape.wrapped, p)
    return p.Mass()


def mass_props(shape, rho=RHO):
    """mass [kg], COM [mm], inertia tensor about COM [kg m^2] (axes of the shape's frame)."""
    p = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape.wrapped, p)
    c = p.CentreOfMass()
    M = p.MatrixOfInertia()
    inertia = np.array([[M.Value(i + 1, j + 1) for j in range(3)] for i in range(3)])
    return p.Mass() * 1e-9 * rho, np.array([c.X(), c.Y(), c.Z()]), inertia * rho * 1e-15


def cylinder_axes(shape, radius=10.0):
    """(point, direction) of every cylindrical face of the given radius."""
    out = []
    for f in shape.Faces():
        a = BRepAdaptor_Surface(f.wrapped)
        if a.GetType() == GeomAbs_Cylinder and abs(a.Cylinder().Radius() - radius) < 1e-6:
            ax = a.Cylinder().Axis()
            l, d = ax.Location(), ax.Direction()
            out.append((np.array([l.X(), l.Y(), l.Z()]), np.array([d.X(), d.Y(), d.Z()])))
    return out


def main():
    sw = json.load(open(SW_JSON))["parts"]
    solids = cq.importers.importStep(STEP).solids().vals()
    assert len(solids) == 6, f"expected 6 solids, found {len(solids)}"

    # ---- 1. identify solids by volume -----------------------------------------
    parts = {}
    for name, rec in sw.items():
        match = [s for s in solids if abs(volume(s) - rec["volume_mm3"]) / rec["volume_mm3"] < 1e-4]
        assert len(match) == 1, f"could not uniquely identify {name}"
        parts[name] = match[0]

    # ---- 2. joint axes -----------------------------------------------------------
    d = unit(cylinder_axes(parts["cs_arm"])[0][1])           # common joint-axis direction
    for nm in ("cs_holder", "cs_pin", "cs_mechanism", "cs_cyl"):
        for _, dd in cylinder_axes(parts[nm]):
            assert abs(abs(np.dot(unit(dd), d)) - 1) < 1e-9, f"{nm}: joint axis not parallel"

    def plane_pts(nm):
        """distinct in-plane positions (projection along d) of the R=10 axes of a part"""
        pts = []
        for p, _ in cylinder_axes(parts[nm]):
            q = p - np.dot(p, d) * d
            if not any(np.linalg.norm(q - r) < TOL for r in pts):
                pts.append(q)
        return pts

    crank_ends, rod_ends = plane_pts("cs_holder"), plane_pts("cs_arm")
    base_axis, slider_axis = plane_pts("cs_mechanism"), plane_pts("cs_pin")
    assert len(crank_ends) == len(rod_ends) == 2 and len(base_axis) == len(slider_axis) == 1

    near = lambda a, b: np.linalg.norm(a - b) < TOL
    O_pl = next(p for p in crank_ends if near(p, base_axis[0]))
    A_pl = next(p for p in crank_ends if not near(p, O_pl))
    assert any(near(A_pl, p) for p in rod_ends), "rod does not meet the crank pin"
    B_pl = next(p for p in rod_ends if not near(p, A_pl))
    assert near(B_pl, slider_axis[0]), "slider pin does not meet the rod end"

    # rail direction: the long (160 mm) direction of the fixed rail part
    V = np.array([[v.X, v.Y, v.Z] for v in parts["cs_wall"].Vertices()])
    Vc = V - V.mean(0)
    vt = np.linalg.svd(Vc, full_matrices=False)[2]
    ext = [np.ptp(Vc @ vt[k]) for k in range(3)]
    rail = unit(vt[int(np.argmax(ext))])
    assert abs(np.dot(rail, d)) < 1e-6, "rail direction is not perpendicular to the joint axes"
    if np.dot(B_pl - O_pl, rail) < 0:
        rail = -rail

    # ---- 3. planar frame G -------------------------------------------------------
    e3 = unit(-d)
    e1 = unit(rail - np.dot(rail, e3) * e3)      # exact Gram-Schmidt (rail is already ~perpendicular)
    e2 = unit(np.cross(e3, e1))
    R = np.vstack([e1, e2, e3])
    assert np.allclose(R @ R.T, np.eye(3), atol=1e-9) and np.linalg.det(R) > 0

    # origin on the pivot axis, at the crank's mid-plane
    crank_com = np.array(mass_props(parts["cs_holder"])[1])
    O3 = O_pl + np.dot(crank_com - O_pl, d) * d
    t = -R @ O3                                   # p' = R (p - O3)
    trsf = gp_Trsf()
    trsf.SetValues(*[float(x) for i in range(3) for x in (*R[i], t[i])])
    G = {nm: s.moved(cq.Location(trsf)) for nm, s in parts.items()}

    # ---- 4. properties in frame G -----------------------------------------------
    props = {}
    for nm, s in G.items():
        m, com, I = mass_props(s)
        props[nm] = dict(role=ROLE[nm], mass_kg=m, com_mm=com.tolist(),
                         inertia_com_kg_m2=I.tolist(), Izz_com_kg_m2=I[2, 2])

    def loc(p3):                      # global 3-D point -> frame G (mm)
        return R @ (p3 - O3)

    O, A, B = loc(O_pl), loc(A_pl), loc(B_pl)
    assert abs(O[0]) < 1e-6 and abs(O[1]) < 1e-6
    r = float(np.hypot(*(A - O)[:2]))
    l = float(np.hypot(*(B - A)[:2]))
    offset = float(B[1])               # rail centre line y-coordinate (0 = in-line)
    th0 = float(np.arctan2(A[1], A[0]))
    psi0 = float(np.arctan2(B[1] - A[1], B[0] - A[0]))

    # ---- composite crank body (crank link + crank pin), pivoted at O ------------
    mc, mp_ = props["cs_holder"], props["cs_cyl"]
    m_cr = mc["mass_kg"] + mp_["mass_kg"]
    com_cr = (mc["mass_kg"] * np.array(mc["com_mm"]) + mp_["mass_kg"] * np.array(mp_["com_mm"])) / m_cr
    I_cr_com = 0.0
    for q in (mc, mp_):
        dd = (np.array(q["com_mm"]) - com_cr)[:2] * 1e-3
        I_cr_com += q["Izz_com_kg_m2"] + q["mass_kg"] * float(dd @ dd)
    crank_dir = (A - O)[:2] / r
    s_cr = float(np.dot(com_cr[:2] - O[:2], crank_dir))
    perp = cross2(crank_dir, com_cr[:2] - O[:2])
    assert abs(perp) < 1e-6, "crank COM is not on the line O-A"

    # ---- rod: COM must be on the line A-B ----------------------------------------
    rod = props["cs_arm"]
    rod_dir = (B - A)[:2] / l
    a_G = float(np.dot(np.array(rod["com_mm"])[:2] - A[:2], rod_dir))
    assert abs(cross2(rod_dir, np.array(rod["com_mm"])[:2] - A[:2])) < 1e-6

    out = dict(
        units="SI (m, kg, s, rad); lengths in the 'mm' fields are millimetres",
        density_kg_m3=RHO,
        source="cad/cs_assem.STEP (SolidWorks 2026 export), frame G defined in extract_geometry.py",
        frame_G_in_step_coordinates=dict(origin_mm=O3.tolist(), e1_rail=e1.tolist(),
                                         e2=e2.tolist(), e3_joint_axis=e3.tolist()),
        joints_mm=dict(O=O.tolist(), A=A.tolist(), B=B.tolist()),
        geometry=dict(r=r * 1e-3, l=l * 1e-3, offset=offset * 1e-3, rod_ratio=l / r,
                      theta0_snapshot=th0, psi0_snapshot=psi0, xB0_snapshot=B[0] * 1e-3),
        crank=dict(mass=m_cr, s_cg=s_cr * 1e-3, I_cg=I_cr_com,
                   I_O=I_cr_com + m_cr * (s_cr * 1e-3) ** 2,
                   parts=["cs_holder", "cs_cyl"]),
        rod=dict(mass=rod["mass_kg"], a_G=a_G * 1e-3, I_G=rod["Izz_com_kg_m2"], part="cs_arm"),
        slider=dict(mass=props["cs_pin"]["mass_kg"], part="cs_pin"),
        parts=props,
    )
    json.dump(out, open(OUT_JSON, "w"), indent=2)

    # ---- 5. meshes in frame G (assembly snapshot pose), mm ---------------------
    os.makedirs(MESH_DIR, exist_ok=True)
    for nm, s in G.items():
        cq.exporters.export(s, os.path.join(MESH_DIR, f"{nm}.stl"),
                            tolerance=0.02, angularTolerance=0.1)

    g = out["geometry"]
    print(f"crank radius r = {g['r']*1e3:.3f} mm, rod length l = {g['l']*1e3:.3f} mm, "
          f"rod ratio l/r = {g['rod_ratio']:.3f}")
    print(f"rail offset (slider line relative to crank pivot) = {offset:.4f} mm")
    print(f"snapshot pose: theta0 = {np.degrees(th0):.2f} deg, psi0 = {np.degrees(psi0):.2f} deg, "
          f"x_B0 = {B[0]:.2f} mm")
    print(f"crank body: m = {m_cr*1e3:.2f} g, COM at {s_cr:.2f} mm from O, I_O = {out['crank']['I_O']:.4e} kg m^2")
    print(f"rod: m = {rod['mass_kg']*1e3:.2f} g, a_G = {a_G:.2f} mm from A, I_G = {rod['Izz_com_kg_m2']:.4e} kg m^2")
    print(f"slider: m = {out['slider']['mass']*1e3:.2f} g")
    print("wrote", os.path.relpath(OUT_JSON), "and", len(G), "meshes")


if __name__ == "__main__":
    main()
