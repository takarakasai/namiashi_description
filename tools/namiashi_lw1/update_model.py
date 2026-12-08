# namiashi_lw1 model update 2026-12-08: current build (thigh k1 rev2 ASA, calf c12.1 s4, hip connectors inf10_top4,
# knee gear v13bt05g, pinion v15i hub + v15p plate (CNC), measured 6704 / thigh / calf masses).
# Delta update on top of the 2026-11-22 model (gen_namiashi_lw1.cs, SolidWorks v7 data): old parts removed, new parts added.
# usage: python update_model.py <old_model_dir> <thigh_R_3mf_dir(unzipped)> <cnc_step_dir> <out_dir>
import sys, os, re, math, json, shutil, numpy as np, trimesh
import cadquery as cq
from OCP.GProp import GProp_GProps
from OCP.BRepGProp import BRepGProp
OLD, T3MF, STEPD, OUT = sys.argv[1:5]
mm = lambda *v: np.array(v, float) / 1000
ZT0, KS, CD, CR, ZCOFF = 14.13, 152.26, 31.875, 20.0, 5.2
A = np.array([[0, 1, 0], [0, 0, -1], [-1, 0, 0]], float)   # thigh STEP (s,n,z) -> thigh link
B = np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0]], float)    # calf STEP -> calf link
Th = lambda s, n, z: mm(n, -(z - ZT0), -s)
Cf = lambda x, y, z: mm(x, -(z + ZCOFF - ZT0), y)
T6 = lambda xx, yy, zz, xy, xz, yz: np.array([[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]], float)
def Ring(m, ri, ro, h, ax):
    a = m / 2 * (ri * ri + ro * ro); p = m / 12 * (3 * (ri * ri + ro * ro) + h * h)
    d = [p, p, p]; d[ax] = a; return np.diag(d)
class Part:
    def __init__(s, name, m, c, I, note=""): s.name, s.m, s.c, s.I, s.note = name, m, np.asarray(c, float), np.asarray(I, float), note
def J(p): return p.I + p.m * (p.c @ p.c * np.eye(3) - np.outer(p.c, p.c))  # 2nd moment about link origin
class Link:
    def __init__(s, m, c, I): s.m, s.S, s.J = m, m * np.asarray(c, float), J(Part("", m, c, I))
    def add(s, p, sign=1): s.m += sign * p.m; s.S += sign * p.m * p.c; s.J += sign * J(p)
    def get(s):
        c = s.S / s.m; I = s.J - s.m * (c @ c * np.eye(3) - np.outer(c, c)); return s.m, c, I
def step_props(f, rho=2.81e-3):  # g/mm3 -> (kg, com mm, I kg m2 about com in STEP axes)
    sh = cq.importers.importStep(f).val(); p = GProp_GProps(); BRepGProp.VolumeProperties_s(sh.wrapped, p)
    M = p.MatrixOfInertia(); c = p.CentreOfMass()
    I = np.array([[M.Value(i, j) for j in (1, 2, 3)] for i in (1, 2, 3)])
    return p.Mass() * rho / 1000, np.array([c.X(), c.Y(), c.Z()]), I * rho * 1e-9
def load3mf(p):
    t = open(p).read()
    v = np.array(re.findall(r'<vertex x="([^"]+)" y="([^"]+)" z="([^"]+)"', t), float)
    f = np.array(re.findall(r'<triangle v1="(\d+)" v2="(\d+)" v3="(\d+)"', t), int)
    return trimesh.Trimesh(v, f, process=False)

# ---------- read old FR link inertials from the old .misa ----------
misa_old = open(os.path.join(OLD, "namiashi_lw1.misa"), encoding="utf-8").read()
def misa_inertial(name):
    m = re.search(r'name = "%s"\ninertial = \{ mass = ([^,]+), ixx = ([^,]+), iyy = ([^,]+), izz = ([^,]+), ixy = ([^,]+), ixz = ([^,]+), iyz = ([^,]+), origin = \{ xyz = \[([^\]]+)\] \} \}' % name, misa_old)
    v = [float(x) for x in m.groups()[:7]]; c = [float(x) for x in m.group(8).split(",")]
    return v[0], np.array(c), T6(v[1], v[2], v[3], v[4], v[5], v[6])
log = []
# ---------- hip ----------
hip = Link(*misa_inertial("FR_hip"))
rpc_old = Part("roll_pitch_connector_v1_5 (old: CAD x1.5)", 0.0188, mm(-22.74, -2.02, 0.0), np.zeros((3, 3)))
rpc_new = Part("roll_pitch_connector_v1_5 PA-GF inf10 top4", 0.0175, rpc_old.c, np.zeros((3, 3)), "PrusaSlicer 17.5 g (hip_connector_print README)")
hip.add(rpc_old, -1); hip.add(rpc_new)
log.append(("FR_hip", [(rpc_old, -1), (rpc_new, 1)]))
# ---------- thigh ----------
th = Link(*misa_inertial("FR_thigh"))
rem, add = [], []
vin, vout, mth = 34.1658, 18.0218, 0.0446
min_, mout = mth * vin / (vin + vout), mth * vout / (vin + vout)
Iin = T6(1.19454E-005, 1.31358E-004, 1.42366E-004, 4.88694E-006, -6.72807E-007, 1.81656E-007)
Iout = T6(5.49651E-006, 4.45879E-005, 4.94180E-005, 3.02470E-006, -1.26989E-007, -1.23264E-007)
rem.append(Part("lw_thigh_inner_k_R (11/22, 52.2 cm3 tess)", min_, Th(51.774, -5.628, 3.529), A @ (Iin * min_ / (vin * 1e-3)) @ A.T))
rem.append(Part("lw_thigh_outer_k_R (11/22)", mout, Th(92.976, -5.096, 23.483), A @ (Iout * mout / (vout * 1e-3)) @ A.T))
mg = 4.0232 * 2.81e-3
rem.append(Part("gear v13b (old)", mg, Th(CD, 0, 12.004), A @ (T6(2.27046E-007, 4.85531E-007, 6.46136E-007, -7.29895E-008, -8.00611E-009, -9.73365E-009) * mg / 4.0232e-3) @ A.T))
mp = 3.5710 * 2.81e-3
rem.append(Part("pinion v14c (old)", mp, Th(0, 0, 6.865), A @ (T6(2.81120E-007, 2.81123E-007, 3.83369E-007, 0, 0, 0) * mp / 3.5710e-3) @ A.T))
rem.append(Part("6704ZZ x2 (old CAD 7.2 g)", 0.0144, Th(KS, 0, 13.5), Ring(0.0144, 0.010, 0.0135, 0.0218, 1)))
rem.append(Part("pitch_pitch_connector (old: CAD x1.5)", 0.01573, mm(0.06, 50.54, 0.04), np.zeros((3, 3))))
# new thigh plastic: k1 rev2 print mesh (3MF object frame -> thigh STEP frame), scaled to measured mass
M_THIGH = 0.0421  # takara 11/22: k1 42 g w/o bearings/inserts; rev2 +0.1 g CAD (44.8 -> 44.9)
mi = load3mf(os.path.join(T3MF, "3D/Objects/object_1.model")); mo = load3mf(os.path.join(T3MF, "3D/Objects/object_2.model"))
mi.apply_translation([76.143, -3.0, 6.6])
mo.apply_transform(np.diag([-1, 1, -1, 1.0])); mo.apply_translation([96.6015, -3.0, 20.6])
vi, vo = mi.volume, mo.volume
thigh_meshes = (mi, mo)
for nm, me, vol in (("lw1k_thigh_inner_R rev2 (ASA)", mi, vi), ("lw1k_thigh_outer_R rev2 (ASA)", mo, vo)):
    m = M_THIGH * vol / (vi + vo); c = me.center_mass; I = me.moment_inertia * (m * 1000 / vol) * 1e-9
    add.append(Part(nm, m, Th(*c), A @ I @ A.T, "print 3MF mesh %.2f cm3; total scaled to measured 42.1 g" % (vol / 1000)))
gm, gc, gI = step_props(os.path.join(STEPD, "knee_gear_33T_integrated_shaft_v13bt05g_bl016_R.step"))
add.append(Part("knee_gear_33T v13bt05g R (A7075)", gm, Th(CD, 0, gc[2]), A @ gI @ A.T, "STEP; COM on gear axis (crank offset %.1f mm ignored, gear turns with knee)" % math.hypot(gc[0], gc[1])))
for f, nm in (("knee_pinion_hub_motor_v15i.step", "pinion hub v15i (A7075)"), ("knee_pinion_18T_plate_v15p_bl016.step", "pinion plate v15p (A7075)")):
    pm, pc, pI = step_props(os.path.join(STEPD, f)); add.append(Part(nm, pm, Th(0, 0, pc[2]), A @ pI @ A.T, "STEP"))
add.append(Part("M3x10 low head x3 (pinion)", 0.0018, Th(0, 0, 10.0), Ring(0.0018, 0.0, 0.0055, 0.01, 1), "ESTIMATE 0.6 g each, PCD 11"))
add.append(Part("6704ZZ x2 (measured 5.7 g each)", 0.0114, Th(KS, 0, 13.5), Ring(0.0114, 0.010, 0.0135, 0.0218, 1), "takara 11/22"))
add.append(Part("pitch_pitch_connector_v1_5 PA-GF inf10 top4", 0.0139, mm(0.06, 50.54, 0.04), np.zeros((3, 3)), "PrusaSlicer 13.9 g"))
for p in rem: th.add(p, -1)
for p in add: th.add(p)
log.append(("FR_thigh", [(p, -1) for p in rem] + [(p, 1) for p in add]))
# ---------- calf ----------
cf = Link(*misa_inertial("FR_calf"))
Ic = T6(1.45062E-004, 5.32251E-006, 1.46599E-004, -2.18743E-007, 5.61780E-009, 6.66813E-007)
co = Part("calf c12.1 (old slicer 25.4 g)", 0.0254, Cf(0.041, -62.540, 8.149), B @ (Ic * 0.0254 / 65.9504e-3) @ B.T)
cn = Part("calf c12.1 s4 (measured 24.2 g)", 0.0242, co.c, B @ (Ic * 0.0242 / 65.9504e-3) @ B.T, "takara 11/22 (s4 = print setting only, same shape)")
cf.add(co, -1); cf.add(cn); log.append(("FR_calf", [(co, -1), (cn, 1)]))
FR = {"hip": hip.get(), "thigh": th.get(), "calf": cf.get()}

# ---------- mirror to 4 legs (same rule as gen_namiashi_lw1.cs) ----------
def mir(m, c, I, ax):
    d = np.ones(3); d[ax] = -1; return m, c * d, I * np.outer(d, d)
links = {}
for L in ("FR", "FL", "RR", "RL"):
    left, rear = L[1] == "L", L[0] == "R"
    for k, v in FR.items():
        x = v
        if k == "hip" and rear: x = mir(*x, 0)
        if left: x = mir(*x, 1)
        links[L + "_" + k] = x
# ---------- write files ----------
os.makedirs(OUT, exist_ok=True)
for d in ("urdf", "mjcf", "meshes"): os.makedirs(os.path.join(OUT, d), exist_ok=True)
fmt = lambda v: ("%.9f" % (0.0 if abs(v) < 1e-15 else v)).rstrip("0").rstrip(".") if "." in "%.9f" % v else "%g" % v
def f(v):
    s = "%.9f" % (0.0 if abs(v) < 5e-13 else v); s = s.rstrip("0")
    return s + "0" if s.endswith(".") else s
txt = misa_old
for n, (m, c, I) in links.items():
    new = 'name = "%s"\ninertial = { mass = %s, ixx = %s, iyy = %s, izz = %s, ixy = %s, ixz = %s, iyz = %s, origin = { xyz = [%s, %s, %s] } }' % (
        n, f(m), f(I[0, 0]), f(I[1, 1]), f(I[2, 2]), f(I[0, 1]), f(I[0, 2]), f(I[1, 2]), f(c[0]), f(c[1]), f(c[2]))
    txt, k = re.subn(r'name = "%s"\ninertial = \{[^\n]*\}' % n, new, txt); assert k == 1, n
txt = txt.replace("# namiashi with LW1 legs (thigh k1_6704 + calf c12.1, knee 18T/33T gear + parallel link). Generated 2026-11-22.",
    "# namiashi with LW1 legs, build of 2026-12-08: thigh k1 rev2 (ASA) + calf c12.1 s4, knee 18T/33T gear (v13bt05g, pinion v15i+v15p) + parallel link,\n# hip connectors PA-GF infill 10 % top 4. Generated 2026-11-22, legs updated 2026-12-08 (update_model.py).")
open(os.path.join(OUT, "namiashi_lw1.misa"), "w", encoding="utf-8", newline="\n").write(txt)
u = open(os.path.join(OLD, "urdf/namiashi_lw1.urdf"), encoding="utf-8").read()
for n, (m, c, I) in links.items():
    new = '<link name="%s">\n    <inertial><origin xyz="%s %s %s" rpy="0 0 0"/><mass value="%s"/><inertia ixx="%s" ixy="%s" ixz="%s" iyy="%s" iyz="%s" izz="%s"/></inertial>' % (
        n, f(c[0]), f(c[1]), f(c[2]), f(m), f(I[0, 0]), f(I[0, 1]), f(I[0, 2]), f(I[1, 1]), f(I[1, 2]), f(I[2, 2]))
    u, k = re.subn(r'<link name="%s">\n    <inertial>.*?</inertial>' % n, new, u); assert k == 1, n
open(os.path.join(OUT, "urdf/namiashi_lw1.urdf"), "w", encoding="utf-8", newline="\n").write(u)
x = open(os.path.join(OLD, "mjcf/namiashi_lw1.xml"), encoding="utf-8").read()
for n, (m, c, I) in links.items():
    x, k = re.subn(r'(<body name="%s"[^>]*>\n\s*)<inertial [^>]*/>' % n,
        lambda mo: mo.group(1) + '<inertial pos="%s %s %s" mass="%s" fullinertia="%s %s %s %s %s %s"/>' % (
            f(c[0]), f(c[1]), f(c[2]), f(m), f(I[0, 0]), f(I[1, 1]), f(I[2, 2]), f(I[0, 1]), f(I[0, 2]), f(I[1, 2])), x)
    assert k == 1, n
open(os.path.join(OUT, "mjcf/namiashi_lw1.xml"), "w", encoding="utf-8", newline="\n").write(x)
# thigh mesh (rev2): STEP frame -> link frame, metres; L = y mirror
tm = trimesh.util.concatenate([m.copy() for m in thigh_meshes])
V = np.stack([tm.vertices[:, 1], -(tm.vertices[:, 2] - ZT0), -tm.vertices[:, 0]], 1) / 1000
R = trimesh.Trimesh(V, tm.faces.copy(), process=False); R.export(os.path.join(OUT, "meshes/thigh_lw1k_R.stl"))
Lm = trimesh.Trimesh(V * [1, -1, 1], tm.faces[:, ::-1].copy(), process=False); Lm.export(os.path.join(OUT, "meshes/thigh_lw1k_L.stl"))
# mass budget
tot_old = 3.3380
legsum = sum(links["FR_" + k][0] for k in ("hip", "thigh", "calf")) + 0.0052769
trunk_m = 1.23795; arm = 0.04805
total = trunk_m + arm + 4 * legsum
out = ["namiashi_lw1 mass budget, legs updated 2026-12-08 (build: thigh k1 rev2 ASA, calf c12.1 s4, hip conn inf10_top4, gear v13bt05g, pinion v15i+v15p)",
       "Trunk / arm / foot / motors / cables unchanged from 2026-11-22 (see mass_budget_20261122.txt).",
       "robot total = %.4f kg (11/22 model 3.3380 kg, %+.1f g); per leg incl. roll stator %.4f kg" % (total, (total - tot_old) * 1000, legsum + 0.133), ""]
for n, (m, c, I) in FR.items():
    out.append("FR_%s: m=%.6f kg com=[%.6f, %.6f, %.6f] I=[%.4e %.4e %.4e %.4e %.4e %.4e]" % (n, m, *c, I[0, 0], I[1, 1], I[2, 2], I[0, 1], I[0, 2], I[1, 2]))
for ln, ps in log:
    out.append("  changes in %s:" % ln)
    for p, s in ps:
        out.append("    %s %-48s %7.2f g  c=[%s] mm  %s" % ("-" if s < 0 else "+", p.name, p.m * 1000, ", ".join("%.2f" % (v * 1000) for v in p.c), p.note))
open(os.path.join(OUT, "mass_budget.txt"), "w", encoding="utf-8", newline="\n").write("\n".join(out) + "\n")
print("\n".join(out))
