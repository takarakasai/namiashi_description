# namiashi_lw1 2026-12-09: thigh k1 rev2 -> k1 rev4 (hip side boxed by the outer thigh, +2 M2.5 posts).
# Delta update on the current model: remove rev2 print-mesh parts, add rev4 print-mesh parts (same 3MF placement), 4 legs.
# usage: python update_thigh_rev4.py <model_dir (edited in place)> <rev2 R 3MF dir (unzipped)> <rev4 R 3MF dir (unzipped)>
import sys, os, re, numpy as np, trimesh
D, R2, R4 = sys.argv[1:4]
mm = lambda *v: np.array(v, float) / 1000
ZT0 = 14.13
A = np.array([[0, 1, 0], [0, 0, -1], [-1, 0, 0]], float)   # thigh STEP (s,n,z) -> thigh link
Th = lambda s, n, z: mm(n, -(z - ZT0), -s)
T6 = lambda xx, yy, zz, xy, xz, yz: np.array([[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]], float)
class Part:
    def __init__(s, name, m, c, I, note=""): s.name, s.m, s.c, s.I, s.note = name, m, np.asarray(c, float), np.asarray(I, float), note
def J(p): return p.I + p.m * (p.c @ p.c * np.eye(3) - np.outer(p.c, p.c))
class Link:
    def __init__(s, m, c, I): s.m, s.S, s.J = m, m * np.asarray(c, float), J(Part("", m, c, I))
    def add(s, p, sign=1): s.m += sign * p.m; s.S += sign * p.m * p.c; s.J += sign * J(p)
    def get(s):
        c = s.S / s.m; I = s.J - s.m * (c @ c * np.eye(3) - np.outer(c, c)); return s.m, c, I
def load3mf(p):
    t = open(p).read()
    v = np.array(re.findall(r'<vertex x="([^"]+)" y="([^"]+)" z="([^"]+)"', t), float)
    f = np.array(re.findall(r'<triangle v1="(\d+)" v2="(\d+)" v3="(\d+)"', t), int)
    return trimesh.Trimesh(v, f, process=False)
def thigh(d):
    mi = load3mf(os.path.join(d, "3D/Objects/object_1.model")); mo = load3mf(os.path.join(d, "3D/Objects/object_2.model"))
    mi.apply_translation([76.143, -3.0, 6.6]); mo.apply_transform(np.diag([-1, 1, -1, 1.0])); mo.apply_translation([96.6015, -3.0, 20.6])
    return mi, mo
def parts(meshes, M, tag):
    vi, vo = (m.volume for m in meshes); out = []
    for nm, me, vol in (("inner", meshes[0], vi), ("outer", meshes[1], vo)):
        m = M * vol / (vi + vo); I = me.moment_inertia * (m * 1000 / vol) * 1e-9
        out.append(Part("lw1k_thigh_%s_R %s (ASA)" % (nm, tag), m, Th(*me.center_mass), A @ I @ A.T, "print 3MF mesh %.2f cm3" % (vol / 1000)))
    return out
misa = open(os.path.join(D, "namiashi_lw1.misa"), encoding="utf-8").read()
m_ = re.search(r'name = "FR_thigh"\ninertial = \{ mass = ([^,]+), ixx = ([^,]+), iyy = ([^,]+), izz = ([^,]+), ixy = ([^,]+), ixz = ([^,]+), iyz = ([^,]+), origin = \{ xyz = \[([^\]]+)\] \} \}', misa)
v = [float(x) for x in m_.groups()[:7]]; c0 = np.array([float(x) for x in m_.group(8).split(",")])
th = Link(v[0], c0, T6(*v[1:7]))
r2, r4 = thigh(R2), thigh(R4)
V2, V4 = sum(m.volume for m in r2), sum(m.volume for m in r4)
M2 = 0.0421                       # rev2 as built in the 12/08 model (takara measured k1 42 g + rev2 0.1 g)
M4 = M2 * V4 / V2                 # same print density as the measured rev2
rem = parts(r2, M2, "rev2"); add = parts(r4, M4, "rev4")
add.append(Part("M2.5 insert x2 + M2.5x8 x2 (hip-side posts, rev4)", 0.0013, Th(-18.6, 0.0, 14.2), np.zeros((3, 3)), "ESTIMATE; posts at (-18.6, +-18.6)"))
for p in rem: th.add(p, -1)
for p in add: th.add(p)
FRt = th.get()
def mir(m, c, I, ax):
    d = np.ones(3); d[ax] = -1; return m, c * d, I * np.outer(d, d)
links = {L + "_thigh": (mir(*FRt, 1) if L[1] == "L" else FRt) for L in ("FR", "FL", "RR", "RL")}
def f(v):
    s = "%.9f" % (0.0 if abs(v) < 5e-13 else v); s = s.rstrip("0")
    return s + "0" if s.endswith(".") else s
for n, (m, c, I) in links.items():
    new = 'name = "%s"\ninertial = { mass = %s, ixx = %s, iyy = %s, izz = %s, ixy = %s, ixz = %s, iyz = %s, origin = { xyz = [%s, %s, %s] } }' % (
        n, f(m), f(I[0, 0]), f(I[1, 1]), f(I[2, 2]), f(I[0, 1]), f(I[0, 2]), f(I[1, 2]), f(c[0]), f(c[1]), f(c[2]))
    misa, k = re.subn(r'name = "%s"\ninertial = \{[^\n]*\}' % n, lambda _: new, misa); assert k == 1, n
misa = misa.replace("thigh k1 rev2 (ASA)", "thigh k1 rev4 (ASA)", 1)
open(os.path.join(D, "namiashi_lw1.misa"), "w", encoding="utf-8", newline="\n").write(misa)
u = open(os.path.join(D, "urdf/namiashi_lw1.urdf"), encoding="utf-8").read()
for n, (m, c, I) in links.items():
    new = '<link name="%s">\n    <inertial><origin xyz="%s %s %s" rpy="0 0 0"/><mass value="%s"/><inertia ixx="%s" ixy="%s" ixz="%s" iyy="%s" iyz="%s" izz="%s"/></inertial>' % (
        n, f(c[0]), f(c[1]), f(c[2]), f(m), f(I[0, 0]), f(I[0, 1]), f(I[0, 2]), f(I[1, 1]), f(I[1, 2]), f(I[2, 2]))
    u, k = re.subn(r'<link name="%s">\n    <inertial>.*?</inertial>' % n, lambda _: new, u); assert k == 1, n
open(os.path.join(D, "urdf/namiashi_lw1.urdf"), "w", encoding="utf-8", newline="\n").write(u)
x = open(os.path.join(D, "mjcf/namiashi_lw1.xml"), encoding="utf-8").read()
for n, (m, c, I) in links.items():
    x, k = re.subn(r'(<body name="%s"[^>]*>\n\s*)<inertial [^>]*/>' % n,
        lambda mo: mo.group(1) + '<inertial pos="%s %s %s" mass="%s" fullinertia="%s %s %s %s %s %s"/>' % (
            f(c[0]), f(c[1]), f(c[2]), f(m), f(I[0, 0]), f(I[1, 1]), f(I[2, 2]), f(I[0, 1]), f(I[0, 2]), f(I[1, 2])), x)
    assert k == 1, n
open(os.path.join(D, "mjcf/namiashi_lw1.xml"), "w", encoding="utf-8", newline="\n").write(x)
tm = trimesh.util.concatenate([m.copy() for m in r4])
Vt = np.stack([tm.vertices[:, 1], -(tm.vertices[:, 2] - ZT0), -tm.vertices[:, 0]], 1) / 1000
trimesh.Trimesh(Vt, tm.faces.copy(), process=False).export(os.path.join(D, "meshes/thigh_lw1k_R.stl"))
trimesh.Trimesh(Vt * [1, -1, 1], tm.faces[:, ::-1].copy(), process=False).export(os.path.join(D, "meshes/thigh_lw1k_L.stl"))
dm = FRt[0] - v[0]
lines = ["2026-12-09 thigh k1 rev2 -> rev4: FR_thigh %.6f -> %.6f kg (%+.2f g per thigh, %+.1f g robot), com [%s] -> [%s] mm" % (
    v[0], FRt[0], dm * 1000, 4 * dm * 1000, ", ".join("%.2f" % (q * 1000) for q in c0), ", ".join("%.2f" % (q * 1000) for q in FRt[1])),
    "  thigh plastic scaled with mesh volume: rev2 %.2f cm3 = 42.1 g (measured) -> rev4 %.2f cm3 = %.1f g" % (V2 / 1000, V4 / 1000, M4 * 1000)]
for p in rem: lines.append("    - %-50s %6.2f g  c=[%s] mm  %s" % (p.name, p.m * 1000, ", ".join("%.2f" % (q * 1000) for q in p.c), p.note))
for p in add: lines.append("    + %-50s %6.2f g  c=[%s] mm  %s" % (p.name, p.m * 1000, ", ".join("%.2f" % (q * 1000) for q in p.c), p.note))
print("\n".join(lines)); open(os.path.join(D, "thigh_rev4_delta.txt"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
