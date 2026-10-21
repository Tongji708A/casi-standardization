#!/usr/bin/env python3
"""CASI on Koutsoudis 3D Pottery Native American subset (Virtual Hampson substitute).

Hao 2026-10-16: use 3D Pottery as A-1 substitute for undelivered Virtual Hampson.
Native American categories in the benchmark ARE the Hampson Museum models (CC BY-NC-SA 3.0).

Pipeline mirrors casi_sue.py (CeramicNet text clouds) but loads Wavefront OBJ meshes:
  vertices -> least-variance axis -> (r,h) MST mid-line -> arc-length segments -> GPA CASI.

This is a COPY-side script under code/alt_data_20261016/; does NOT edit original manuscripts.
Limitations: decimated OBJs (not raw tDAR scans); handmade/asymmetric vessels may violate
rotational-projection assumptions — report failure rates.

    python casi_pottery3d.py --data-dir <NativeAmerican OBJs> --out results [--smoke] [--workers N]
"""
from __future__ import annotations
import argparse, json, os, re, sys, time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from scipy.sparse.csgraph import minimum_spanning_tree, shortest_path
from scipy.spatial.distance import pdist, squareform

K_PROF, K_SEG = 60, 20
SEGS = {"rim": (0.0, 0.2), "wall": (0.2, 0.6), "base": (0.6, 1.0)}
CURVES = ["profile", "rim", "wall", "base"]
MIN_N = 5

def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)

def parse_obj(path, max_verts=8000):
    V = []
    with open(path, "r", errors="replace") as f:
        for line in f:
            if line.startswith("v "):
                p = line.split()
                V.append((float(p[1]), float(p[2]), float(p[3])))
    if not V:
        return None
    V = np.asarray(V, float)
    if len(V) > max_verts:
        rng = np.random.default_rng(abs(hash(Path(path).name)) % (2**31))
        V = V[rng.choice(len(V), max_verts, replace=False)]
    return V

def group_from_name(path):
    # filenames like 3D_Models_Native_American_-_Bottle_xxx.obj
    s = Path(path).name
    m = re.search(r"Native_American_-_([A-Za-z]+)", s)
    if m:
        return "NativeAmerican-" + m.group(1)
    m = re.search(r"Native American - ([A-Za-z]+)", s)
    if m:
        return "NativeAmerican-" + m.group(1)
    # fallback: parent or stem token
    return "NativeAmerican-Other"

def load_dir(data_dir, smoke=False):
    paths = sorted(Path(data_dir).glob("*.obj"))
    if not paths:
        # nested
        paths = sorted(Path(data_dir).rglob("*.obj"))
    out = []
    for p in paths:
        pts = parse_obj(p)
        if pts is None or len(pts) < 50:
            continue
        out.append({"name": p.stem[-80:], "path": str(p), "cls": group_from_name(p), "pts": pts})
    if smoke:
        out = out[: max(12, min(24, len(out)))]
    return out

def frame(pts):
    c = pts.mean(0)
    X = pts - c
    w, V = np.linalg.eigh(X.T @ X)
    a = V[:, 0]
    if a[2] < 0:
        a = -a
    return c, a

def to_rh(pts, c, a):
    X = pts - c
    h = X @ a
    R = X - np.outer(h, a)
    r = np.linalg.norm(R, axis=1)
    return r, h

def resample(P, k):
    seg = np.linalg.norm(np.diff(P, axis=0), axis=1)
    s = np.r_[0.0, np.cumsum(seg)]
    if s[-1] <= 0:
        return np.repeat(P[:1], k, axis=0)
    t = np.linspace(0, s[-1], k)
    return np.stack([np.interp(t, s, P[:, j]) for j in range(P.shape[1])], 1)

def profile_from_rh(r, h, k=K_PROF):
    Q = np.stack([r, h], 1)
    Q = np.unique(np.round(Q, 4), axis=0)
    if len(Q) < 20:
        return None
    D = squareform(pdist(Q))
    T = minimum_spanning_tree(D)
    d0 = shortest_path(T, directed=False, indices=0)
    a = int(np.argmax(d0))
    da, pred = shortest_path(T, directed=False, indices=a, return_predecessors=True)
    b = int(np.argmax(da))
    path = [b]
    while path[-1] != a:
        nxt = int(pred[path[-1]])
        if nxt < 0 or nxt == path[-1]:
            break
        path.append(nxt)
    P = Q[path]
    w = max(3, len(P) // 20)
    ker = np.ones(w) / w
    Ps = np.stack([np.convolve(np.pad(P[:, j], (w // 2, w - 1 - w // 2), mode="edge"), ker, mode="valid") for j in range(2)], 1)
    e0, e1 = Ps[0], Ps[-1]
    if (e1[0], e1[1]) > (e0[0], e0[1]):
        Ps = Ps[::-1]
    return resample(Ps, k)

def segments(prof):
    out = {"profile": prof}
    s = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(prof, axis=0), axis=1))]
    s /= s[-1] if s[-1] > 0 else 1
    for name, (lo, hi) in SEGS.items():
        t = np.linspace(lo, hi, K_SEG)
        out[name] = np.stack([np.interp(t, s, prof[:, j]) for j in range(2)], 1)
    return out

def vessel(task):
    name, pts, mode = task
    c, a = frame(pts)
    r, h = to_rh(pts, c, a)
    keep = np.ones(len(r), bool)
    if mode and mode[0] == "sector":
        # azimuthal sector fragment simulation
        X = pts - c
        u = np.cross(a, [1.0, 0, 0])
        if np.linalg.norm(u) < 1e-6:
            u = np.cross(a, [0, 1.0, 0])
        u /= np.linalg.norm(u)
        v = np.cross(a, u)
        R = X - np.outer(X @ a, a)
        phi = np.arctan2(R @ v, R @ u)
        rng = np.random.default_rng(mode[2])
        p0 = rng.uniform(-np.pi, np.pi)
        dphi = np.mod(phi - p0, 2 * np.pi)
        keep = dphi <= mode[1] * 2 * np.pi
    prof = profile_from_rh(r[keep], h[keep])
    if prof is None:
        return name, None
    return name, {"curves": {k: v.tolist() for k, v in segments(prof).items()},
                  "dims": {"rim_diam": 2.0 * float(prof[0, 0]),
                           "height": float(h[keep].max() - h[keep].min()),
                           "n_pts": int(keep.sum())}}

def kabsch2(P, M):
    U, _, Vt = np.linalg.svd(P.T @ M)
    D = np.diag([1.0, np.sign(np.linalg.det(U @ Vt))])
    return U @ D @ Vt

def gpa(curves, iters=30):
    X = [C - C.mean(0) for C in curves]
    M = X[0]
    for _ in range(iters):
        X = [P @ kabsch2(P, M) for P in X]
        M2 = np.mean(X, axis=0)
        if np.max(np.abs(M2 - M)) < 1e-10:
            M = M2
            break
        M = M2
    return M, X

def arclen(P):
    return float(np.linalg.norm(np.diff(P, axis=0), axis=1).sum())

def deviations(curves):
    M, X = gpa(curves)
    L = arclen(M) + 1e-9
    return np.array([np.sqrt(np.mean(np.sum((P - M) ** 2, 1))) / L for P in X]), M

def casi_median(curves):
    if len(curves) < MIN_N:
        return None
    d, _ = deviations([np.asarray(c) for c in curves])
    return float(np.median(d))

def run(V, smoke, workers):
    out = {
        "id": "r260814_casi_pottery3d",
        "substitute_for": "Virtual Hampson A-1",
        "source": "Koutsoudis 3D Pottery Native American subset",
        "license": "research use; Native American = Hampson CC BY-NC-SA 3.0",
        "limitations": [
            "decimated benchmark OBJs, not raw tDAR scans",
            "rotational mid-line assumes approximate axial symmetry; handmade/effigy may fail",
            "not a drop-in for CeramicNet Sue-ware H1/H2 claims",
        ],
        "n_loaded": len(V),
        "smoke": smoke,
    }
    tasks = [(v["name"], v["pts"], None) for v in V]
    res = {}
    fail = 0
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for name, r in pool.map(vessel, tasks, chunksize=2):
            if r is None:
                fail += 1
            else:
                res[name] = r
    out["n_profile_ok"] = len(res)
    out["n_profile_fail"] = fail
    # group CASI by class
    from collections import defaultdict
    by = defaultdict(list)
    meta = {v["name"]: v for v in V}
    for name, r in res.items():
        by[meta[name]["cls"]].append(r)
    group_casi = {}
    for g, rows in by.items():
        entry = {"n": len(rows)}
        for c in CURVES:
            curves = [row["curves"][c] for row in rows if c in row["curves"]]
            entry[c] = casi_median(curves)
        group_casi[g] = entry
    out["group_casi"] = group_casi
    # overall NativeAmerican pool
    all_rows = list(res.values())
    overall = {"n": len(all_rows)}
    for c in CURVES:
        curves = [row["curves"][c] for row in all_rows if c in row["curves"]]
        overall[c] = casi_median(curves)
    out["overall_casi"] = overall
    # M4-style fragment stress on largest group
    if all_rows:
        names = sorted(res.keys())[: (12 if smoke else 30)]
        frag = {"rows": []}
        for frac in ([0.5] if smoke else [0.5, 0.3]):
            tasks2 = [(n, meta[n]["pts"], ("sector", frac, 7000 + j)) for j, n in enumerate(names) if n in meta]
            with ProcessPoolExecutor(max_workers=workers) as pool:
                rr = {n: r for n, r in pool.map(vessel, tasks2, chunksize=2) if r is not None}
            row = {"kind": "sector", "frac": frac, "computable": len(rr), "casi_profile": None}
            curves = [rr[n]["curves"]["profile"] for n in rr if "profile" in rr[n]["curves"]]
            row["casi_profile"] = casi_median(curves)
            frag["rows"].append(row)
        out["fragment_stress"] = frag
    out["ok"] = out["n_profile_ok"] >= 8
    return out, res

def find_data():
    here = Path(__file__).resolve().parent
    cands = [
        here / "data_NativeAmerican",
        Path(os.environ.get("RCQ_DATA", "")) / "R260814" / "3DPottery_NativeAmerican",
        Path("/volume3/Warehouse/ML/rcq_data/R260814/3DPottery_NativeAmerican"),
        Path("3DPottery_NativeAmerican"),
        Path("code/alt_data_20261016/data_NativeAmerican"),
    ]
    for p in cands:
        if p.is_dir() and any(p.rglob("*.obj")):
            return p
    return None

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default="")
    ap.add_argument("--out", default="results")
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    a = ap.parse_args()
    data = Path(a.data_dir) if a.data_dir else find_data()
    out_dir = Path(a.out) / ("pottery3d_smoke" if a.smoke else "pottery3d")
    out_dir.mkdir(parents=True, exist_ok=True)
    report = {"ok": False}
    if data is None:
        report["error"] = "3DPottery_NativeAmerican dir not found"
        (out_dir / "casi_pottery3d_results.json").write_text(json.dumps(report, indent=2))
        print(json.dumps(report, indent=2)); return 1
    t0 = time.time()
    V = load_dir(data, a.smoke)
    log("loaded", len(V), "from", data)
    if len(V) < 5:
        report["error"] = "too few OBJs"; report["n"] = len(V)
        (out_dir / "casi_pottery3d_results.json").write_text(json.dumps(report, indent=2))
        return 2
    out, res = run(V, a.smoke, a.workers)
    out["data_dir"] = str(data)
    out["duration_s"] = round(time.time() - t0, 1)
    out["env"] = {"job": os.environ.get("RCQ_JOB"), "machine": os.environ.get("RCQ_MACHINE")}
    (out_dir / "casi_pottery3d_results.json").write_text(json.dumps(out, indent=1, default=float))
    # slim profiles
    slim = {n: {"profile": r["curves"].get("profile"), "dims": r["dims"]} for n, r in list(res.items())[:80]}
    (out_dir / "profiles_slim.json").write_text(json.dumps(slim, separators=(",", ":")))
    log("ok=%s n_ok=%d fail=%d overall_profile=%s done %.0fs" % (
        out["ok"], out["n_profile_ok"], out["n_profile_fail"],
        out["overall_casi"].get("profile"), out["duration_s"]))
    return 0 if out["ok"] else 3

if __name__ == "__main__":
    sys.exit(main())
