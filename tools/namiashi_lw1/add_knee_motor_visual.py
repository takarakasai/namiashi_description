# Add knee motor (MG4005-i10) + pitch_pitch_connector visual to the thigh links.
# Geometry taken from articara tests/fixtures/namiashi/meshes/thigh.stl (old belt-leg thigh, same link frame):
# the components with y >= 13.5 mm are the knee motor and its holder (pitch_pitch_connector); the rest is the old belt thigh.
# usage: python add_knee_motor_visual.py <old thigh.stl> <model_dir>
import sys, os, re, numpy as np, trimesh
src, D = sys.argv[1:3]
m = trimesh.load(src)
parts = [p for p in m.split(only_watertight=False) if p.bounds[0][1] >= 0.0135 and len(p.faces) > 100]
R = trimesh.util.concatenate(parts)
print("parts", len(parts), "faces", len(R.faces), "bounds", R.bounds.round(4).tolist())
R.export(os.path.join(D, "meshes/knee_motor_R.stl"))
L = trimesh.Trimesh(R.vertices * [1, -1, 1], R.faces[:, ::-1], process=False); L.export(os.path.join(D, "meshes/knee_motor_L.stl"))
p = os.path.join(D, "namiashi_lw1.misa"); t = open(p, encoding="utf-8").read()
for leg in ("FL", "FR", "RL", "RR"):
    s = leg[1]
    old = 'geom = { mesh = { file = "meshes/thigh_lw1k_%s.stl" } }\n' % s
    blk = re.search(r'name = "%s_thigh"\n.*?\n\n' % leg, t, re.S)
    seg = blk.group(0)
    if "knee_motor" in seg: continue
    seg2 = seg.replace(old, old + '[[link.visual]]\nmaterial = "gold"\ngeom = { mesh = { file = "meshes/knee_motor_%s.stl" } }\n' % s)
    assert seg2 != seg; t = t.replace(seg, seg2)
open(p, "w", encoding="utf-8", newline="\n").write(t)
p = os.path.join(D, "urdf/namiashi_lw1.urdf"); u = open(p, encoding="utf-8").read()
for s in ("R", "L"):
    vis = re.findall(r'    <visual><origin xyz="0 0 0" rpy="0 0 0"/><geometry><mesh filename="package://namiashi_lw1_description/meshes/thigh_lw1k_%s.stl"/></geometry>.*?</visual>\n' % s, u)
    assert len(vis) == 2, vis
    v = vis[0]
    if "knee_motor_%s" % s in u: continue
    add = '    <visual><origin xyz="0 0 0" rpy="0 0 0"/><geometry><mesh filename="package://namiashi_lw1_description/meshes/knee_motor_%s.stl"/></geometry><material name="gold"><color rgba="0.8118 0.6784 0.302 1"/></material></visual>\n' % s
    u = u.replace(v, v + add)
open(p, "w", encoding="utf-8", newline="\n").write(u)
p = os.path.join(D, "mjcf/namiashi_lw1.xml"); x = open(p, encoding="utf-8").read()
if "knee_motor" not in x:
    x = x.replace('    <mesh name="thigh_lw1k_L" file="thigh_lw1k_L.stl"/>\n', '    <mesh name="thigh_lw1k_L" file="thigh_lw1k_L.stl"/>\n    <mesh name="knee_motor_R" file="knee_motor_R.stl"/>\n    <mesh name="knee_motor_L" file="knee_motor_L.stl"/>\n')
    for s in ("R", "L"):
        x, k = re.subn(r'(\n(\s*)<geom type="mesh" mesh="thigh_lw1k_%s" rgba="[^"]*"/>)' % s, r'\1\n\2<geom type="mesh" mesh="knee_motor_%s" rgba="0.81 0.68 0.3 1"/>' % s, x)
        assert k == 2, k
open(p, "w", encoding="utf-8", newline="\n").write(x)
