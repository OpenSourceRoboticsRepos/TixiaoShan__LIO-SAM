"""Pose of the last scans of the bag in the frame of the first scan, by scan registration only
(point-to-plane ICP, gyro + constant-velocity deskew). Independent of LIO-SAM."""
import sys
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation as R
d = np.load(sys.argv[1]); st = d['stamps']; imu = d['imu']; N = len(st)
gt = imu[:, 0]
def scan(i, vel):
    a = d['s%d' % i][:, [0, 1, 2, 4, 3]]  # read_points returns the message's field order: ring, time
    a = a[np.isfinite(a).all(1)]
    r = np.linalg.norm(a[:, :3], axis=1); a = a[(r > 1.5) & (r < 80)]
    k = (gt >= st[i] - 1e-3) & (gt <= st[i] + 0.105); t = gt[k] - st[i]; w = imu[k, 1:4]
    ang = np.concatenate([[np.zeros(3)], np.cumsum((w[1:] + w[:-1]) / 2 * np.diff(t)[:, None], 0)])  # small angles
    rv = np.stack([np.interp(a[:, 3], t, ang[:, c]) for c in range(3)], 1)
    p = R.from_rotvec(rv).apply(a[:, :3]) + vel * a[:, 3:4]
    # normals from the ring structure: neighbours on the same ring and on the next ring
    n = np.zeros_like(p); ok = np.zeros(len(p), bool); az = np.arctan2(a[:, 1], a[:, 0]); rg = np.linalg.norm(p, axis=1); ring = a[:, 4].astype(int)
    rings = {}
    for g in range(16):
        q = np.where(ring == g)[0]; q = q[np.argsort(az[q])]; rings[g] = (q, az[q])
    for g in range(16):
        q, z = rings[g]
        if len(q) < 50: continue
        l, h = np.roll(q, 3), np.roll(q, -3); th = p[h] - p[l]
        for g2 in (g + 1, g - 1):
            if g2 not in rings or len(rings[g2][0]) < 50: continue
            q2, z2 = rings[g2]; j = np.clip(np.searchsorted(z2, z), 0, len(q2) - 1); tv = p[q2[j]] - p[q]
            m = np.cross(th, tv); L = np.linalg.norm(m, axis=1) + 1e-12; m = m / L[:, None]
            good = (np.linalg.norm(th, axis=1) < .1 * rg[q] + .1) & (np.linalg.norm(tv, axis=1) < .2 * rg[q]) & (abs(z2[j] - z) < .01) & (abs(((p[l] + p[h]) / 2 - p[q]) * m).sum(1) < .05) & (np.linalg.norm((p[l] + p[h]) / 2 - p[q], axis=1) < .05 + .005 * rg[q]) & ~ok[q]
            n[q[good]] = m[good]; ok[q[good]] = True
    return np.hstack([p, n])[ok]
def vox(p, s=0.2):
    _, i = np.unique(np.floor(p[:, :3] / s).astype(int), axis=0, return_index=True); return p[i]
def icp(src, tgt, T, dists=(3, 2, 1, .6, .4, .3), it=12):
    n = tgt[:, 3:]; tgt = tgt[:, :3]; ns = src[:, 3:]; src = src[:, :3]; tree = cKDTree(tgt); T = T.copy()
    for dm in dists:
        for _ in range(it):
            p = src @ T[:3, :3].T + T[:3, 3]; dd, j = tree.query(p); m = (dd < dm) & (abs(((ns @ T[:3, :3].T) * n[j]).sum(1)) > .8)
            if m.sum() < 100: return T, 0., 9., 0.
            nn = n[j[m]]; e = ((p[m] - tgt[j[m]]) * nn).sum(1); w = 1 / (1 + (e / max(.05, dm / 6)) ** 2)
            A = np.hstack([np.cross(p[m], nn), nn]); H = (A * w[:, None]).T @ A; x = -np.linalg.solve(H, A.T @ (w * e))
            D = np.eye(4); D[:3, :3] = R.from_rotvec(x[:3]).as_matrix(); D[:3, 3] = x[3:]; T = D @ T
            if np.abs(x).max() < 1e-6: break
    return T, m.mean(), np.sqrt(np.average(e ** 2, weights=w)), np.sqrt(np.linalg.eigvalsh(H)[0])
def rel(i, j, vi, vj, T0): return icp(vox(scan(j, vj)), vox(scan(i, vi), .1), T0)
def q(i): k = np.argmin(abs(gt - st[i])); return R.from_quat(imu[k, 4:8])
def velocity(i):  # body velocity at scan i from scan i+1
    v = np.zeros(3)
    for _ in range(3):
        T0 = np.eye(4); T0[:3, 3] = v * .1; T, *_ = rel(i, i + 1, v, v, T0); v = T[:3, 3] / (st[i + 1] - st[i])
    return v
v0 = velocity(0); print('velocity first scan', v0)
out = []; ends = list(range(N - 2, N - 62, -1)); T = None
for j in ends:
    vj = velocity(j)
    cands = []
    if T is None:
        base = (q(0).inv() * q(j)).as_matrix()
        for gx in np.arange(-12, 13, 4.):
            for gy in np.arange(-12, 13, 4.):
                T0 = np.eye(4); T0[:3, :3] = base; T0[:3, 3] = [gx, gy, 0]
                try: cands.append(icp(vox(scan(j, vj), .8), vox(scan(0, v0), .4), T0, (4, 2, 1), 10))
                except np.linalg.LinAlgError: pass
        cands.sort(key=lambda c: -c[1]); print('grid best inliers', [round(c[1], 3) for c in cands[:5]], [np.round(c[0][:3, 3], 2).tolist() for c in cands[:5]])
        T = cands[0][0]
    T, inl, rms, cond = rel(0, j, v0, vj, T); A, *_ = rel(0, j, 0 * v0, 0 * vj, T)
    e = R.from_matrix(T[:3, :3]).as_euler('zyx', degrees=True)
    B = np.linalg.inv(icp(vox(scan(0, v0)), vox(scan(j, vj), .1), np.linalg.inv(T))[0])   # reverse direction
    rd = np.linalg.norm(B[:3, 3] - T[:3, 3]); out.append([st[j], *T[:3, 3], *R.from_matrix(T[:3, :3]).as_quat(), rd])
    if j % 6 == 0: print(j, 't-%.2f' % (st[-1] - st[j]), 'xyz', np.round(T[:3, 3], 3), 'ypr', np.round(e, 2), 'inl %.2f rms %.3f' % (inl, rms), 'speed %.2f' % np.linalg.norm(vj), 'reverse diff %.3f' % np.linalg.norm(B[:3, 3] - T[:3, 3]), 'no-transl-deskew diff %.3f' % np.linalg.norm(A[:3, 3] - T[:3, 3]))
T = np.eye(4)
for j in range(1, 11):
    vj = velocity(j); T, inl, rms, _ = rel(0, j, v0, vj, T)
    B = np.linalg.inv(icp(vox(scan(0, v0)), vox(scan(j, vj), .1), np.linalg.inv(T))[0]); rd = np.linalg.norm(B[:3, 3] - T[:3, 3])
    out.append([st[j], *T[:3, 3], *R.from_matrix(T[:3, :3]).as_quat(), rd])
    print(j, np.round(T[:3, 3], 3), 'inl %.2f rev %.3f' % (inl, rd))
out.append([st[0], 0, 0, 0, 0, 0, 0, 1, 0]); out.sort()
a = np.array([o for o in out if o[0] > st[-1] - 7]); g = a[a[:, 8] < .1]
c = [np.polyfit(g[:, 0] - st[-1], g[:, k], 3) for k in (1, 2, 3)]
res = np.stack([g[:, k + 1] - np.polyval(c[k], g[:, 0] - st[-1]) for k in range(3)], 1)
print('late scans', len(a), 'kept', len(g), 'residual std about a cubic (m)', res.std(0), 'end position', [np.polyval(q, 0) for q in c])
np.savetxt(sys.argv[2], out, fmt='%.9f', header='first_scan_stamp %.9f; stamp x y z qx qy qz qw reverse_difference of early and late scans in the frame of the first scan' % st[0])
