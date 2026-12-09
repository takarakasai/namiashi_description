"""A010 depth image in MuJoCo without OpenGL: cast 100x100 rays from the 'depth_cam' camera (FOV 70 x 60 deg).
Usage: python depth_raycast_example.py [out.png]   (needs mujoco, numpy; matplotlib only for the picture)"""
import mujoco, numpy as np, sys, math
HFOV, VFOV, W, H, RMIN, RMAX = math.radians(70), math.radians(60), 100, 100, 0.15, 1.5
def depth_image(m, d, cam="depth_cam"):
    c = mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_CAMERA, cam)
    p, R = d.cam_xpos[c].copy(), d.cam_xmat[c].reshape(3, 3)        # camera: -z forward, +y up, +x right
    mount = mujoco.mj_name2id(m, mujoco.mjtObj.mjOBJ_BODY, "depth_sensor_mount")  # skip the sensor's own box
    u = np.tan(np.linspace(-HFOV / 2, HFOV / 2, W)); v = np.tan(np.linspace(VFOV / 2, -VFOV / 2, H))
    img = np.full((H, W), np.nan); gid = np.zeros(1, np.int32)
    for i, vv in enumerate(v):
        for j, uu in enumerate(u):
            dl = np.array([uu, vv, -1.0]); dw = R @ (dl / np.linalg.norm(dl))
            r = mujoco.mj_ray(m, d, p, dw, None, 1, mount, gid)    # flg_static=1
            if 0 < r:
                z = r / np.linalg.norm(dl)                         # range along the optical axis (depth)
                if RMIN <= r <= RMAX: img[i, j] = z
    return img
if __name__ == "__main__":
    m = mujoco.MjModel.from_xml_path("mjcf/namiashi_lw1.xml"); d = mujoco.MjData(m)
    for i in range(m.njnt):
        n = mujoco.mj_id2name(m, mujoco.mjtObj.mjOBJ_JOINT, i) or ""
        if "thigh" in n: d.qpos[m.jnt_qposadr[i]] = 0.8
        if "calf" in n: d.qpos[m.jnt_qposadr[i]] = -1.6
    d.qpos[2] = 0.2212; mujoco.mj_forward(m, d)
    img = depth_image(m, d)
    print("valid pixels %.0f %%, depth %.3f-%.3f m" % (100 * np.isfinite(img).mean(), np.nanmin(img), np.nanmax(img)))
    if len(sys.argv) > 1:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        plt.imshow(img, cmap="viridis"); plt.colorbar(label="depth [m]"); plt.title("A010 depth (stand pose, flat floor)")
        plt.savefig(sys.argv[1], dpi=90)
