"""Locate the parcel-guided rTMS target: the junction of HCP-MMP1.0 parcels 46, 9-46d and a9-46v (left hemisphere).

Definition (chosen by the authors):
  junction vertices = native-mesh vertices whose closed 1-ring (the vertex and its edge neighbours) carries all three
                      labels; target = centroid of those vertices on the MIDTHICKNESS surface.
  fallback (the three parcels do not meet) = midthickness vertex with the smallest summed geodesic distance to the
                      three parcels.
Coordinates are scanner RAS (mm) of the scan that was reconstructed.
Usage: python3 junction.py <surf_out_dir> <REG>   -> writes junction_<REG>.json
"""
import os, sys, json
import numpy as np
import nibabel as nib

OUT, REG = sys.argv[1], sys.argv[2]
IDS = {'46': 84, 'a9-46v': 85, '9-46d': 86}
mid = nib.load(os.path.join(OUT, 'L.midthickness.native.surf.gii'))
X, F = mid.darrays[0].data.astype(float), mid.darrays[1].data.astype(np.int64)
lab = nib.load(os.path.join(OUT, f'L.HCP-MMP1.{REG}.native.label.gii')).darrays[0].data.astype(int)
n = len(X)
# vertex -> set of labels in its closed 1-ring
nb = [set() for _ in range(n)]
for a, b in ((0, 1), (1, 2), (2, 0)):
    for u, v in zip(F[:, a], F[:, b]):
        nb[u].add(v); nb[v].add(u)
want = set(IDS.values())
J = np.array([v for v in range(n) if want <= ({lab[v]} | {lab[u] for u in nb[v]})], dtype=int)
res = {'reg': REG, 'n_vertices': int(n), 'parcel_sizes_vertices': {k: int((lab == i).sum()) for k, i in IDS.items()}}
if len(J):
    c = X[J].mean(0)
    res.update(method='triple_point_centroid', n_junction_vertices=int(len(J)),
               junction_spread_mm=float(np.linalg.norm(X[J] - c, axis=1).max()))
else:
    import gdist
    d = np.zeros(n)
    for k, i in IDS.items():
        src = np.where(lab == i)[0].astype(np.int32)
        if not len(src):
            raise SystemExit(f'parcel {k} missing on native mesh')
        d += gdist.compute_gdist(X, F.astype(np.int32), source_indices=src, max_distance=60.0)
    v = int(np.argmin(d)); c = X[v]
    res.update(method='min_summed_geodesic', n_junction_vertices=0, summed_geodesic_mm=float(d[v]))
near = int(np.argmin(np.linalg.norm(X - c, axis=1)))
res.update(target_scanner_ras=[round(float(x), 4) for x in c], nearest_vertex=near,
           centroid_to_surface_mm=float(np.linalg.norm(X[near] - c)),
           junction_vertices=[int(v) for v in J])
json.dump(res, open(os.path.join(OUT, f'junction_{REG}.json'), 'w'), indent=1)
print(json.dumps({k: v for k, v in res.items() if k != 'junction_vertices'}))
