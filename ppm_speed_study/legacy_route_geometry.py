"""Unchanged fillet/length helpers from the earlier presentation route.py."""
import numpy as np
FILLET_KM=.3

def fillet_path(v, R=FILLET_KM, step=0.005):
    """Straight legs through vertices v (n x 2, km) with circular arcs of radius R at the
    corners. Returns x, y and cumulative length, sampled about every `step` km."""
    v = np.asarray(v, float)
    pts = [v[0]]
    for i in range(1, len(v) - 1):
        a, b, c = v[i - 1], v[i], v[i + 1]
        u1 = (b - a) / np.linalg.norm(b - a)
        u2 = (c - b) / np.linalg.norm(c - b)
        th = np.arccos(np.clip(u1 @ u2, -1, 1))
        if th < 1e-6:
            pts.append(b)
            continue
        t = R * np.tan(th / 2)
        p1, p2 = b - u1 * t, b + u2 * t
        left = (u1[0] * u2[1] - u1[1] * u2[0]) > 0
        n1 = np.array([-u1[1], u1[0]]) if left else np.array([u1[1], -u1[0]])
        cen = p1 + R * n1
        a1 = np.arctan2(*(p1 - cen)[::-1])
        a2 = np.arctan2(*(p2 - cen)[::-1])
        da = (a2 - a1 + np.pi) % (2 * np.pi) - np.pi
        k = max(2, int(abs(da) * R / step))
        ang = a1 + da * np.linspace(0, 1, k)
        pts.append(p1)
        pts.extend(np.c_[cen[0] + R * np.cos(ang), cen[1] + R * np.sin(ang)][1:-1])
        pts.append(p2)
    pts.append(v[-1])
    p = np.array(pts)
    # resample evenly
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(p, axis=0).T))]
    keep = np.r_[True, np.diff(s) > 1e-9]
    p, s = p[keep], s[keep]
    u = np.arange(0, s[-1], step)
    u = np.r_[u, s[-1]] if s[-1] - u[-1] > 1e-9 else u
    x, y = np.interp(u, s, p[:, 0]), np.interp(u, s, p[:, 1])
    return x, y, u

def correct_length(v, target=50.0):
    # rounding the corners shortens the path a little; stretch the last leg to make it 50 km
    x, y, s = fillet_path(v)
    v = v.copy()
    d = v[-1] - v[-2]
    v[-1] = v[-2] + d * (1 + (target - s[-1]) / np.linalg.norm(d))
    return v
