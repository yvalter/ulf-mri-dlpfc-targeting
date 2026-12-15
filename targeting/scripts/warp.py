import numpy as np
def trilinear(vol, ijk):
    """vol: (X,Y,Z) or (X,Y,Z,C); ijk: (N,3) float voxel coords. Returns (N,) or (N,C); NaN outside."""
    ijk = np.asarray(ijk, float); sh = np.array(vol.shape[:3])
    out_of = np.any((ijk < 0) | (ijk > sh - 1), axis=1)
    f = np.clip(np.floor(ijk).astype(int), 0, sh - 2); t = np.clip(ijk - f, 0, 1)
    res = 0
    for dx in (0, 1):
        for dy in (0, 1):
            for dz in (0, 1):
                w = (t[:, 0] if dx else 1 - t[:, 0]) * (t[:, 1] if dy else 1 - t[:, 1]) * (t[:, 2] if dz else 1 - t[:, 2])
                v = vol[f[:, 0] + dx, f[:, 1] + dy, f[:, 2] + dz]
                res = res + (w[:, None] * v if v.ndim == 2 else w * v)
    res = np.asarray(res, float)
    res[out_of] = np.nan
    return res
def world2vox(aff, xyz): return (np.linalg.inv(aff) @ np.c_[xyz, np.ones(len(xyz))].T).T[:, :3]
def vox2world(aff, ijk): return (aff @ np.c_[ijk, np.ones(len(ijk))].T).T[:, :3]
def phi(warp, waff, xyz):
    """SynthMorph field: fixed RAS x -> moving RAS x + d(x)."""
    return xyz + trilinear(warp, world2vox(waff, xyz))
def invert_points(warp, waff, p, iters=50, tol=1e-4):
    """Find x in fixed space with phi(x) = p (moving-space points p), by fixed-point iteration x <- p - d(x)."""
    p = np.asarray(p, float)
    # initialise: nearest grid voxel whose phi is closest to p (coarse search on a 3-voxel lattice)
    sh = warp.shape[:3]; g = np.stack(np.meshgrid(*[np.arange(0, s, 3) for s in sh], indexing='ij'), -1).reshape(-1, 3)
    gw = vox2world(waff, g); gp = gw + warp[g[:, 0], g[:, 1], g[:, 2]]
    x = np.array([gw[np.argmin(((gp - q) ** 2).sum(1))] for q in p])
    for _ in range(iters):
        d = trilinear(warp, world2vox(waff, x))
        xn = p - d
        step = np.abs(xn - x).max(); x = xn
        if step < tol: break
    # damped fallback for points where the plain fixed-point iteration did not converge
    for _ in range(2000):
        r = phi(warp, waff, x) - p
        bad = np.linalg.norm(r, axis=1) > 1e-3
        if not bad.any(): break
        x[bad] = x[bad] - 0.3 * r[bad]
    resid = np.linalg.norm(phi(warp, waff, x) - p, axis=1)
    return x, resid
