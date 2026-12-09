# Add MaixSense A010 to namiashi_lw1 as fixed links on trunk. Units: m, kg.
# v2 (2026-12-09): cradle integrated into the front bulkhead (base_body_front_v1_3_a010), sensor 3 mm higher, no plate/screws.
# The mount link carries only the added cradle/gussets (the bulkhead itself stays in trunk), sensor and cable.
import trimesh, numpy as np, math, sys, re, os
D=sys.argv[1]; BR=sys.argv[2]   # model dir, bracket STL (trunk frame, mm)
P=math.radians(25.0); ZS=-0.0444; MESH='a010_cradle_on_bulkhead.stl'
def box_I(m,a,b,c): return np.diag([m*(b*b+c*c)/12,m*(a*a+c*c)/12,m*(a*a+b*b)/12])
def Ry(t): c,s=math.cos(t),math.sin(t); return np.array([[c,0,s],[0,1,0],[-s,0,c]])
parts=[]
# bracket: ASA 1.07 g/cm3 solid (thin walls -> printed ~ solid)
b=trimesh.load(BR); b.apply_scale(0.001)
mb=b.volume*1070.0
mp=b.mass_properties  # density 1 -> scale
Ib=np.array(b.moment_inertia)/b.volume*mb if False else None
b.density=1070.0
parts.append(('cradle+gussets on bulkhead (ASA)',b.mass,np.array(b.center_mass),np.array(b.moment_inertia)))
parts.append(('cable slot 16x9x3 cut in bulkhead floor',-0.000462,np.array([0.086,0,-0.0275]),np.zeros((3,3))))
# sensor: 10 g box 10.5x40.7x23.25 mm, rotated 25 deg about Y, centre (100,0,-47.4) mm
R=Ry(P); parts.append(('A010 sensor',0.010,np.array([0.100,0,ZS]),R@box_I(0.010,0.0105,0.0407,0.02325)@R.T))
parts.append(('USB-C cable (L plug, est.)',0.007,np.array([0.090,0,-0.034]),box_I(0.007,0.03,0.005,0.005)))
M=sum(p[1] for p in parts); C=sum(p[1]*p[2] for p in parts)/M
I=np.zeros((3,3))
for n,m,c,Ic in parts:
    d=c-C; I+=Ic+m*(d@d*np.eye(3)-np.outer(d,d))
for n,m,c,Ic in parts: print(f"{n:30s} {m*1000:6.2f} g  c={np.round(c*1000,1)} mm")
print('total',M*1000,'g com',C*1000)
OC=np.array([0.104758,0,-0.046619])  # optical centre (front face centre)
f=lambda v:f"{v:.9g}"
Ivals=[I[0,0],I[1,1],I[2,2],I[0,1],I[0,2],I[1,2]]
# mesh: bracket in metres in trunk frame
b2=trimesh.load(BR); b2.apply_scale(0.001); b2.export(os.path.join(D,'meshes',MESH))
pitch=f(P)
# ---------- URDF
u=open(os.path.join(D,'urdf/namiashi_lw1.urdf'),encoding='utf-8').read()
assert 'depth_sensor' not in u
links=f'''  <link name="depth_sensor_mount">
    <!-- MaixSense A010 (10 g) + cradle integrated in front bulkhead v1_3_a010 (ASA) + USB-C cable (est.), trunk frame -->
    <inertial><origin xyz="{f(C[0])} {f(C[1])} {f(C[2])}" rpy="0 0 0"/><mass value="{f(M)}"/><inertia ixx="{f(I[0,0])}" ixy="{f(I[0,1])}" ixz="{f(I[0,2])}" iyy="{f(I[1,1])}" iyz="{f(I[1,2])}" izz="{f(I[2,2])}"/></inertial>
    <visual><origin xyz="0 0 0" rpy="0 0 0"/><geometry><mesh filename="package://namiashi_lw1_description/meshes/{MESH}"/></geometry><material name="orange"><color rgba="1.0 0.4235 0.0392 1"/></material></visual>
    <visual><origin xyz="0.1 0 {f(ZS)}" rpy="0 {pitch} 0"/><geometry><box size="0.0105 0.0407 0.02325"/></geometry><material name="black"><color rgba="0.13 0.13 0.13 1"/></material></visual>
    <collision><origin xyz="0.1 0 {f(ZS)}" rpy="0 {pitch} 0"/><geometry><box size="0.0157 0.0451 0.0277"/></geometry></collision>
  </link>
  <link name="depth_camera"/>
  <link name="depth_camera_optical"/>
'''
joints=f'''  <joint name="depth_sensor_mount_fixed" type="fixed">
    <origin xyz="0 0 0" rpy="0 0 0"/>
    <parent link="trunk"/>
    <child link="depth_sensor_mount"/>
  </joint>
  <!-- A010 optical centre; x = optical axis (25 deg below horizontal), y left, z up. FOV 70 x 60 deg, 0.15-1.5 m, 100x100 -->
  <joint name="depth_camera_fixed" type="fixed">
    <origin xyz="{f(OC[0])} 0 {f(OC[2])}" rpy="0 {pitch} 0"/>
    <parent link="depth_sensor_mount"/>
    <child link="depth_camera"/>
  </joint>
  <!-- ROS optical convention: z forward, x right, y down -->
  <joint name="depth_camera_optical_fixed" type="fixed">
    <origin xyz="0 0 0" rpy="-1.570796327 0 -1.570796327"/>
    <parent link="depth_camera"/>
    <child link="depth_camera_optical"/>
  </joint>
'''
i=u.index('  <joint '); u=u[:i]+links+u[i:]
u=u.replace('</robot>',joints+'</robot>')
open(os.path.join(D,'urdf/namiashi_lw1.urdf'),'w',encoding='utf-8',newline='\n').write(u)
# ---------- MJCF
x=open(os.path.join(D,'mjcf/namiashi_lw1.xml'),encoding='utf-8').read()
x=x.replace('    <mesh name="trunk" file="trunk.stl"/>','    <mesh name="trunk" file="trunk.stl"/>\n    <mesh name="a010_cradle" file="'+MESH+'"/>')
s,c=math.sin(P),math.cos(P)
body=f'''      <body name="depth_sensor_mount" pos="0 0 0">
        <!-- MaixSense A010 + cradle on front bulkhead v1_3_a010 + USB-C cable (est.): {M*1000:.1f} g -->
        <inertial pos="{f(C[0])} {f(C[1])} {f(C[2])}" mass="{f(M)}" fullinertia="{' '.join(f(v) for v in Ivals)}"/>
        <geom type="mesh" mesh="a010_cradle" contype="0" conaffinity="0" group="1" rgba="1 0.42 0.04 1"/>
        <geom type="box" pos="0.1 0 {f(ZS)}" euler="0 {pitch} 0" size="0.00525 0.02035 0.011625" contype="0" conaffinity="0" group="1" rgba="0.13 0.13 0.13 1"/>
        <geom class="col" type="box" pos="0.1 0 {f(ZS)}" euler="0 {pitch} 0" size="0.00785 0.02255 0.01385"/>
        <!-- MuJoCo camera looks along -z with +y up. fovy 60; render 121x100 to get the 70 deg horizontal FOV -->
        <camera name="depth_cam" pos="{f(OC[0])} 0 {f(OC[2])}" xyaxes="0 -1 0 {f(s)} 0 {f(c)}" fovy="60"/>
        <site name="depth_cam" pos="{f(OC[0])} 0 {f(OC[2])}" euler="0 {pitch} 0" size="0.003"/>
      </body>
'''
k='      <body name="arm"'; assert k in x; x=x.replace(k,body+k,1)
open(os.path.join(D,'mjcf/namiashi_lw1.xml'),'w',encoding='utf-8',newline='\n').write(x)
# ---------- .misa
t=open(os.path.join(D,'namiashi_lw1.misa'),encoding='utf-8').read()
if '[[material]]\nname = "black"' not in t:
    t=t.replace('[[link]]\nname = "trunk"\n','[[material]]\nname = "black"\ncolor = [0.13, 0.13, 0.13, 1.0]\n\n[[link]]\nname = "trunk"\n',1)
ml=f'''[[link]]
name = "depth_sensor_mount"
description = "MaixSense A010 (10 g) + cradle on front bulkhead v1_3_a010 (ASA) + USB-C cable (est. 7 g), trunk frame (2026-12-09 v2)"
inertial = {{ mass = {f(M)}, ixx = {f(I[0,0])}, iyy = {f(I[1,1])}, izz = {f(I[2,2])}, ixy = {f(I[0,1])}, ixz = {f(I[0,2])}, iyz = {f(I[1,2])}, origin = {{ xyz = [{f(C[0])}, {f(C[1])}, {f(C[2])}] }} }}
[[link.visual]]
material = "orange"
geom = {{ mesh = {{ file = "meshes/{MESH}" }} }}
[[link.visual]]
material = "black"
origin = {{ xyz = [0.1, 0.0, {f(ZS)}], rpy = [0.0, {pitch}, 0.0] }}
geom = {{ box = {{ size = [0.0105, 0.0407, 0.02325] }} }}
[[link.collision]]
origin = {{ xyz = [0.1, 0.0, {f(ZS)}], rpy = [0.0, {pitch}, 0.0] }}
geom = {{ box = {{ size = [0.0157, 0.0451, 0.0277] }} }}

[[link]]
name = "depth_camera"
description = "A010 optical centre; x = optical axis 25 deg below horizontal. FOV 70 x 60 deg, 0.15-1.5 m, 100x100"
inertial = {{ mass = 0.0 }}

'''
k='[[link]]\nname = "arm"'; assert k in t; t=t.replace(k,ml+k,1)
mj=f'''[[joint]]
name = "depth_sensor_mount_fixed"
type = "fixed"
parent = "trunk"
child = "depth_sensor_mount"
axis = [1.0, 0.0, 0.0]

[[joint]]
name = "depth_camera_fixed"
type = "fixed"
parent = "depth_sensor_mount"
child = "depth_camera"
axis = [1.0, 0.0, 0.0]
origin = {{ xyz = [{f(OC[0])}, 0.0, {f(OC[2])}], rpy = [0.0, {pitch}, 0.0] }}

'''
k='[[joint]]\nname = "arm_pitch_joint"'; assert k in t; t=t.replace(k,mj+k,1)
open(os.path.join(D,'namiashi_lw1.misa'),'w',encoding='utf-8',newline='\n').write(t)
print('I',Ivals)
