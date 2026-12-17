"""Camera maths: building views, projecting 3D points to pixels, interpolating views.

PyMOL view (18 floats): v[0:9] rotation (camera axes stored so that
cam = R.T @ (p - origin) + v[9:12] with R = reshape(v[0:9], 3x3)),
v[12:15] origin, v[15:17] front/rear slab, v[17] orthoscopic flag.
"""
import numpy as np
from pymol import cmd


def coords(sel):
    m = cmd.get_coords(sel)
    return np.zeros((0, 3)) if m is None else np.asarray(m)


def _normalize(v):
    n = np.linalg.norm(v)
    return v / n if n > 1e-9 else v


def frame_from_axes(z_toward_viewer, up_hint):
    """Rows = camera x, y, z axes expressed in model coordinates."""
    ez = _normalize(np.asarray(z_toward_viewer, float))
    up = np.asarray(up_hint, float)
    up = up - np.dot(up, ez) * ez
    if np.linalg.norm(up) < 1e-6:
        up = np.cross(ez, [1, 0, 0]) if abs(ez[0]) < 0.9 else np.cross(ez, [0, 1, 0])
    ey = _normalize(up)
    ex = np.cross(ey, ez)
    return np.vstack([ex, ey, ez])


def set_rotation(M):
    v = list(cmd.get_view())
    v[0:9] = list(np.asarray(M).T.flatten())
    cmd.set_view(v)


def principal_axes(xyz):
    c = xyz.mean(0)
    _, _, vt = np.linalg.svd(xyz - c)
    return c, vt  # vt[0] = longest axis


def membrane_normal(obj):
    """Average direction of long helices (TM bundle axis) for membrane proteins."""
    segs = []
    cur = []
    model = cmd.get_model(f"{obj} and polymer and name CA")
    for a in model.atom:
        if a.ss == "H":
            if cur and (int(''.join(c for c in a.resi if c.isdigit() or c == '-') or 0) -
                        int(''.join(c for c in cur[-1][0] if c.isdigit() or c == '-') or 0) > 1):
                segs.append(cur)
                cur = []
            cur.append((a.resi, np.array(a.coord)))
        elif cur:
            segs.append(cur)
            cur = []
    if cur:
        segs.append(cur)
    vecs = []
    for s in segs:
        if len(s) >= 16:
            p = np.array([x[1] for x in s])
            vecs.append(p[-4:].mean(0) - p[:4].mean(0))
    if len(vecs) < 3:
        return None
    ref = _normalize(vecs[0])
    acc = np.zeros(3)
    for v in vecs:
        acc += v if np.dot(v, ref) >= 0 else -v
    return _normalize(acc)


def fibonacci_sphere(n=240):
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    th = np.pi * (1 + 5 ** 0.5) * i
    return np.stack([np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)], 1)


def visibility(direction, target, occluders, radius=2.6, depth_gap=1.5, max_depth=None):
    """Fraction of target points not hidden by occluders when viewed from `direction`
    (unit vector pointing from the scene toward the camera)."""
    d = _normalize(direction)
    ref = np.array([1.0, 0, 0]) if abs(d[0]) < 0.9 else np.array([0, 1.0, 0])
    u = _normalize(np.cross(d, ref))
    w = np.cross(d, u)
    tp = np.stack([target @ u, target @ w], 1)
    op = np.stack([occluders @ u, occluders @ w], 1)
    tz, oz = target @ d, occluders @ d
    lat = np.linalg.norm(tp[:, None, :] - op[None, :, :], axis=2)
    front = oz[None, :] > tz[:, None] + depth_gap
    if max_depth is not None:
        front &= oz[None, :] < tz[:, None] + max_depth
    hidden = ((lat < radius) & front).any(1)
    return 1.0 - hidden.mean()


def best_direction(target, occluders, candidates, prefer=None, tol=0.04, **kw):
    scores = np.array([visibility(c, target, occluders, **kw) for c in candidates])
    ok = scores >= scores.max() - tol
    if prefer is not None:
        pref = candidates @ _normalize(prefer)
        idx = np.where(ok)[0][np.argmax(pref[ok])]
    else:
        idx = int(np.argmax(scores))
    return candidates[idx], float(scores[idx])


def _perp_basis(n):
    ref = np.array([1.0, 0, 0]) if abs(n[0]) < 0.9 else np.array([0, 1.0, 0])
    p1 = _normalize(np.cross(n, ref))
    return p1, np.cross(n, p1)


def overview_view(obj, lig_sel=None, mode="auto", buffer=2.0):
    """Orient the whole protein so that the ligand is visible.
    mode: auto | membrane (TM bundle vertical, extracellular up)"""
    xyz = coords(f"{obj} and polymer")
    c, ax = principal_axes(xyz)
    bb = coords(f"{obj} and polymer and name N+CA+C+O")
    lig = coords(lig_sel) if lig_sel and cmd.count_atoms(lig_sel) else None
    lc = lig.mean(0) if lig is not None else None
    if mode == "membrane":
        n = membrane_normal(obj)
        if n is None:
            n = ax[0]
        if lc is not None and np.dot(lc - c, n) < 0:
            n = -n  # ligand (extracellular pocket) up
        p1, p2 = _perp_basis(n)
        angs = np.radians(np.arange(0, 360, 5))
        cands = np.array([np.cos(a) * p1 + np.sin(a) * p2 for a in angs])
        if lig is not None:
            t = (lc - c) - np.dot(lc - c, n) * n
            d, _ = best_direction(lig, bb, cands, prefer=t if np.linalg.norm(t) > 1 else None,
                                  radius=2.4)
        else:
            d = p1
        M = frame_from_axes(d, n)
    else:
        if lig is not None:
            off = lc - c
            pref = _normalize(off) if np.linalg.norm(off) > 3 else ax[2]
            pref = _normalize(pref + 0.6 * ax[2] * (np.sign(np.dot(ax[2], pref)) or 1))
            d, _ = best_direction(lig, bb, fibonacci_sphere(300), prefer=pref, tol=0.06,
                                  radius=2.4)
        else:
            d = ax[2]
        M = frame_from_axes(d, ax[0])
        proj = (xyz - c) @ M.T
        if np.ptp(proj[:, 1]) > np.ptp(proj[:, 0]):  # landscape
            M = frame_from_axes(M[2], M[0])
    set_rotation(M)
    cmd.zoom(f"{obj} and polymer", buffer, complete=1)
    return cmd.get_view()


def pocket_view(obj, lig_sel, pocket_sel, pairs=None, clip_front=4.0, tol=0.025):
    """Camera onto the binding pocket. Scores candidate directions by
    (a) visibility of ligand + interacting atoms, (b) how un-foreshortened and
    unobstructed the interaction dashes are; ties go to the pocket opening."""
    lxyz = coords(lig_sel)
    lc = lxyz.mean(0)
    env = coords(f"({obj} and polymer) within 12 of ({lig_sel})")
    opening = lc - env.mean(0) if len(env) else np.array([0, 0, 1.0])
    occ = coords(f"({obj} and polymer and name N+CA+C+O) within 25 of ({lig_sel})")
    ext = float(np.linalg.norm(lxyz - lc, axis=1).max())
    pairs = pairs or []
    tgt = lxyz if not pairs else np.vstack([lxyz] + [np.array([b]) for _, b in pairs])
    mids = np.array([(a + b) / 2 for a, b in pairs]) if pairs else None
    vec = np.array([b - a for a, b in pairs]) if pairs else None
    cands = fibonacci_sphere(400)
    lig_normal = principal_axes(lxyz)[1][2] if len(lxyz) > 3 else None
    scores = []
    for c in cands:
        sc = visibility(c, tgt, occ, radius=2.6, max_depth=ext + clip_front + 1)
        if lig_normal is not None:  # see the ligand face-on rather than edge-on
            sc += 0.45 * abs(float(np.dot(c, lig_normal)))
        if pairs:
            along = np.abs(vec @ c) / np.linalg.norm(vec, axis=1)
            sc += 0.5 * float(np.sqrt(1 - np.clip(along, 0, 1) ** 2).mean())
            # dashes should not be hidden behind the ligand itself
            sc += 0.4 * visibility(c, mids, lxyz, radius=1.6, depth_gap=0.8)
        scores.append(sc)
    scores = np.array(scores)
    ok = scores >= scores.max() - tol
    pref = cands @ _normalize(opening)
    ez = cands[np.where(ok)[0][np.argmax(pref[ok])]]
    if len(lxyz) > 2:
        _, lax = principal_axes(lxyz)
        right = lax[0] - np.dot(lax[0], ez) * ez
    else:
        right = _perp_basis(ez)[0]
    up = np.cross(ez, _normalize(right))
    M = frame_from_axes(ez, up)
    set_rotation(M)
    cmd.zoom(f"({lig_sel}) or ({pocket_sel})", 1.0, complete=1)
    return cmd.get_view()


def extents(sel, view=None):
    """Camera-space bounding box (xmin, xmax, ymin, ymax, zmin, zmax) of a selection."""
    v = np.asarray(view if view is not None else cmd.get_view())
    R = v[0:9].reshape(3, 3)
    cam = (coords(sel) - v[12:15]) @ R
    return cam[:, 0].min(), cam[:, 0].max(), cam[:, 1].min(), cam[:, 1].max(), \
        cam[:, 2].min(), cam[:, 2].max()


def fit_view(sel, aspect, margin=0.06, slab_pad=8.0):
    """Centre and scale the current orientation so `sel` exactly fills a canvas of
    width/height = aspect (orthoscopic), with a fractional margin on each side."""
    v = np.array(cmd.get_view(), float)
    R = v[0:9].reshape(3, 3)
    x0, x1, y0, y1, z0, z1 = extents(sel, v)
    cx, cy, cz = (x0 + x1) / 2, (y0 + y1) / 2, (z0 + z1) / 2
    v[12:15] = v[12:15] + R[:, 0] * cx + R[:, 1] * cy + R[:, 2] * cz
    hx, hy = (x1 - x0) / 2, (y1 - y0) / 2
    hh = max(hy, hx / aspect) / (1 - 2 * margin)
    dist = hh / np.tan(np.radians(cmd.get_setting_float("field_of_view") / 2))
    dz = (z1 - z0) / 2
    v[9], v[10], v[11] = 0.0, 0.0, -dist
    v[15], v[16] = max(1.0, dist - dz - slab_pad), dist + dz + slab_pad
    cmd.set_view(list(v))
    return list(v)


def natural_aspect(sel, lo=0.8, hi=1.6):
    x0, x1, y0, y1, _, _ = extents(sel)
    return float(np.clip((x1 - x0) / max(y1 - y0, 1e-6), lo, hi))


def project(points, view, width, height):
    """Project model-space points (N,3) to pixel coordinates for an orthoscopic view."""
    v = np.asarray(view)
    R = v[0:9].reshape(3, 3)
    cam = (np.asarray(points) - v[12:15]) @ R + v[9:12]
    hh = np.tan(np.radians(cmd.get_setting_float("field_of_view") / 2)) * (-v[11])
    sx = height / 2 / hh
    px = width / 2 + cam[:, 0] * sx
    py = height / 2 - cam[:, 1] * sx
    return np.stack([px, py], 1), cam[:, 2]


# ---------------- interpolation ----------------
def _mat_to_quat(M):
    m = M
    t = np.trace(m)
    if t > 0:
        s = np.sqrt(t + 1.0) * 2
        q = [0.25 * s, (m[2, 1] - m[1, 2]) / s, (m[0, 2] - m[2, 0]) / s, (m[1, 0] - m[0, 1]) / s]
    elif m[0, 0] > m[1, 1] and m[0, 0] > m[2, 2]:
        s = np.sqrt(1.0 + m[0, 0] - m[1, 1] - m[2, 2]) * 2
        q = [(m[2, 1] - m[1, 2]) / s, 0.25 * s, (m[0, 1] + m[1, 0]) / s, (m[0, 2] + m[2, 0]) / s]
    elif m[1, 1] > m[2, 2]:
        s = np.sqrt(1.0 + m[1, 1] - m[0, 0] - m[2, 2]) * 2
        q = [(m[0, 2] - m[2, 0]) / s, (m[0, 1] + m[1, 0]) / s, 0.25 * s, (m[1, 2] + m[2, 1]) / s]
    else:
        s = np.sqrt(1.0 + m[2, 2] - m[0, 0] - m[1, 1]) * 2
        q = [(m[1, 0] - m[0, 1]) / s, (m[0, 2] + m[2, 0]) / s, (m[1, 2] + m[2, 1]) / s, 0.25 * s]
    return _normalize(np.array(q))


def _quat_to_mat(q):
    w, x, y, z = q
    return np.array([
        [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
        [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
        [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)],
    ])


def _slerp(q0, q1, t):
    d = np.dot(q0, q1)
    if d < 0:
        q1, d = -q1, -d
    if d > 0.9995:
        return _normalize(q0 + t * (q1 - q0))
    th = np.arccos(d)
    return (np.sin((1 - t) * th) * q0 + np.sin(t * th) * q1) / np.sin(th)


def ease(t):
    return t * t * (3 - 2 * t)


def interpolate(v0, v1, t):
    v0, v1 = np.asarray(v0, float), np.asarray(v1, float)
    q = _slerp(_mat_to_quat(v0[0:9].reshape(3, 3)), _mat_to_quat(v1[0:9].reshape(3, 3)), t)
    out = v0 + (v1 - v0) * t
    out[0:9] = _quat_to_mat(q).flatten()
    # zoom (camera distance) interpolated geometrically feels smoother
    if v0[11] < 0 and v1[11] < 0:
        out[11] = -np.exp(np.log(-v0[11]) * (1 - t) + np.log(-v1[11]) * t)
        # clipping planes: interpolate their offsets from the origin, not absolute distances
        f0, f1 = v0[15] + v0[11], v1[15] + v1[11]
        r0, r1 = v0[16] + v0[11], v1[16] + v1[11]
        out[15] = max(1.0, -out[11] + f0 + (f1 - f0) * t)
        out[16] = -out[11] + r0 + (r1 - r0) * t
    out[17] = v0[17]
    return list(out)


def rotated(view, axis, degrees):
    """Return view rotated about a camera axis ('x' or 'y') around the origin."""
    cmd.set_view(view)
    cmd.turn(axis, degrees)
    return cmd.get_view()
