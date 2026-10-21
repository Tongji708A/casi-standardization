"""CASI on real pottery: the Sue ware point clouds of Tatsuda et al. (JAS 2026, Zenodo 18262381, CC BY 4.0).

Written 2026-10-06 on Hal-Y9000P (not run there); runs through the NAS daemon (jobs r260814_sue_smoke,
r260814_sue). Design and pre-registered criteria: notes/DESIGN_EXP_20261006.md.

Data: 917 wheel-made Sue ware vessels (Sanage kilns, 8th-9th c.), one point cloud of 1024 points with normals
each, five vessel classes (B bowl, DB dish body, DBR dish body with ring base, DC dish cap, P plate); the file
name carries two kiln/phase designations (e.g. "O10K35"), used here as grouping labels (code1, code2).

Pipeline per vessel: rotation axis = least-variance principal direction (oriented to +z of the file), centre =
centroid; every point mapped to (r, h); the section mid-line profile is ordered along the longest path of a
Euclidean minimum spanning tree in (r, h), smoothed, oriented rim -> base and resampled by arc length. Named
curves = profile segments by arc-length fraction from the rim: rim [0, 0.2], wall [0.2, 0.6], base [0.6, 1.0],
plus the whole profile.
CASI (per group, per curve): GPA on the group's curves (translation + rotation; "form"), deviation of each
vessel = RMSD to the mean form / arc length of the mean form; CASI = median deviation. Profile layer reported
per curve; scalar layer = equal-weight mean over the three segments.
Baselines: CV of rim diameter, height and maximum diameter (Eerkens-Bettinger style); a DGroup-style
dispersion (closed section outline from the mirrored profile, elliptic Fourier descriptors with 20 harmonics,
size/rotation/start normalised, PCA within the class keeping 95 % variance, dispersion = mean distance of the
group's vessels to the group centroid). This is a re-implementation of the protocol, not the authors' code.
Experiments: M0 design forks (Procrustes vs SRVF elastic distance; arc-length vs rim-diameter normalisation;
equal vs n-weighted aggregation), M1 per-curve profile, M2 group contrasts and the separation signal, M3
controlled deformation of the rim on real vessels, M4 fragment simulation (azimuthal sector and rim-only).

    python casi_sue.py --zip <path to ceramicnet-supplement-v1.0.7.zip> --out results [--smoke] [--workers N]
"""
import argparse
import io
import json
import math
import os
import re
import sys
import time
import zipfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.sparse.csgraph import minimum_spanning_tree, shortest_path
from scipy.spatial import cKDTree
from scipy.spatial.distance import pdist, squareform

K_PROF = 60
SEGS = {"rim": (0.0, 0.2), "wall": (0.2, 0.6), "base": (0.6, 1.0)}
K_SEG = 20
CURVES = ["profile", "rim", "wall", "base"]
DIMS = ["rim_diam", "height", "max_diam"]
NAME_RE = re.compile(r"^(?P<cls>[A-Z]+)_[NM][oO0](?P<num>\d+)(?P<c1>[A-Z]+\d+)(?P<c2>[A-Z]+\d*)$")
MIN_N = 8


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


# ------------------------------------------------------------------ data
def load_zip(path, smoke=False):
    z = zipfile.ZipFile(path)
    out = []
    for n in sorted(z.namelist()):
        if "/ceramicnet_data/" not in n or not n.endswith(".txt") or "shape_names" in n:
            continue
        stem = n.rsplit("/", 1)[1][:-4]
        m = NAME_RE.match(stem)
        arr = np.loadtxt(io.StringIO(z.read(n).decode()))
        out.append({"name": stem, "cls": stem.split("_", 1)[0], "code1": m.group("c1") if m else None,
                    "code2": m.group("c2") if m else None, "pts": arr[:, :3], "nrm": arr[:, 3:6] if arr.shape[1] >= 6 else None})
    if smoke:
        keep, cnt = [], {}
        for v in out:
            k = (v["cls"], v["code1"])
            if cnt.get(k, 0) < 10:
                keep.append(v)
                cnt[k] = cnt.get(k, 0) + 1
        out = keep[:200]
    return out


# ------------------------------------------------------------------ geometry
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
    u = np.cross(a, [1.0, 0.0, 0.0])
    if np.linalg.norm(u) < 1e-6:
        u = np.cross(a, [0.0, 1.0, 0.0])
    u /= np.linalg.norm(u)
    v = np.cross(a, u)
    phi = np.arctan2(R @ v, R @ u)
    return r, h, phi


def arclen(P):
    return float(np.linalg.norm(np.diff(P, axis=0), axis=1).sum())


def resample(P, k):
    seg = np.linalg.norm(np.diff(P, axis=0), axis=1)
    s = np.r_[0.0, np.cumsum(seg)]
    if s[-1] <= 0:
        return np.repeat(P[:1], k, axis=0)
    t = np.linspace(0, s[-1], k)
    return np.stack([np.interp(t, s, P[:, j]) for j in range(P.shape[1])], 1)


def profile_from_rh(r, h, k=K_PROF):
    """Section mid-line: longest path of the Euclidean MST over (r, h), smoothed, rim -> base, arc-length resampled."""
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
        path.append(int(pred[path[-1]]))
    P = Q[path]
    # smooth across the wall thickness: running mean over a window of ~5 % of the path
    w = max(3, len(P) // 20)
    ker = np.ones(w) / w
    Ps = np.stack([np.convolve(np.pad(P[:, j], (w // 2, w - 1 - w // 2), mode="edge"), ker, mode="valid") for j in range(2)], 1)
    # orientation: rim end = end with the larger radius among the two ends (ties: higher h)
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


def dims_of(r, h, prof):
    return {"rim_diam": 2.0 * float(prof[0, 0]), "height": float(h.max() - h.min()), "max_diam": 2.0 * float(np.percentile(r, 99))}


def deform_rim(pts, c, a, amp, rng):
    """M3 (revised 10-06 before the formal run, see DESIGN_EXP 登记偏离 1): axisymmetric radial flare of the upper
    20 % of the height, ramping linearly to amp * z at the top, z ~ N(0, 1) drawn per vessel, so that vessels differ
    at the rim by an amount that scales with amp (an azimuthal wave averages out in the rotational projection)."""
    if amp <= 0:
        return pts
    r, h, phi = to_rh(pts, c, a)
    hn = (h - h.min()) / max(h.max() - h.min(), 1e-9)
    wgt = np.clip((hn - 0.8) / 0.2, 0, 1)
    dr = amp * rng.standard_normal() * wgt
    X = pts - c
    hv = np.outer(X @ a, a)
    R = X - hv
    rn = np.linalg.norm(R, axis=1, keepdims=True)
    return c + hv + R * (1 + dr[:, None] / np.maximum(rn, 1e-9))


def vessel(task):
    """task = (name, pts, mode); mode: None | ("deform", amp, seed) | ("sector", frac, seed) | ("rimonly", frac)."""
    name, pts, mode = task
    c, a = frame(pts)
    if mode and mode[0] == "deform":
        pts = deform_rim(pts, c, a, mode[1], np.random.default_rng(mode[2]))
    r, h, phi = to_rh(pts, c, a)
    keep = np.ones(len(r), bool)
    if mode and mode[0] == "sector":
        rng = np.random.default_rng(mode[2])
        p0 = rng.uniform(-np.pi, np.pi)
        dphi = np.mod(phi - p0, 2 * np.pi)
        keep = dphi <= mode[1] * 2 * np.pi
    prof = profile_from_rh(r[keep], h[keep])
    if prof is None:
        return name, None
    seg = segments(prof)
    d = dims_of(r[keep], h[keep], prof)
    if mode and mode[0] == "rimonly":
        # rim fragment: keep the points whose (r, h) lie within 3 mm of the upper `frac` of the section, extract the
        # fragment's own mid-line, and take as rim curve its first 0.2 / frac (i.e. 20 % of the full profile length,
        # assumed known per vessel class); height and maximum diameter are not measurable on such a fragment
        L = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(prof, axis=0), axis=1))]
        part = prof[L <= mode[1] * L[-1]]
        if len(part) < 3:
            return name, None
        dist, _ = cKDTree(part).query(np.stack([r, h], 1))
        k2 = dist < 3.0
        prof2 = profile_from_rh(r[k2], h[k2])
        if prof2 is None:
            return name, None
        L2 = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(prof2, axis=0), axis=1))]
        L2 /= L2[-1] if L2[-1] > 0 else 1
        t = np.linspace(0, min(1.0, 0.2 / mode[1]), K_SEG)
        seg = {"rim": np.stack([np.interp(t, L2, prof2[:, j]) for j in range(2)], 1)}
        d = {"rim_diam": 2.0 * float(prof2[0, 0]), "height": None, "max_diam": None}
    elif mode and mode[0] == "sector":
        d = {"rim_diam": d["rim_diam"], "height": d["height"], "max_diam": d["max_diam"]}
    return name, {"curves": {k: v.tolist() for k, v in seg.items() if v is not None}, "dims": d}


# ------------------------------------------------------------------ CASI and baselines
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


def deviations(curves, norm=None):
    M, X = gpa(curves)
    L = arclen(M) if norm is None else norm
    return np.array([np.sqrt(np.mean(np.sum((P - M) ** 2, 1))) / L for P in X]), M


def srvf_dist(P, Q, grid=30):
    """Elastic (SRVF) distance between two open planar curves, rotation-aligned, DP over a coarse warp grid."""
    def q_of(C):
        d = np.gradient(C, axis=0) * (len(C) - 1)
        n = np.linalg.norm(d, axis=1, keepdims=True)
        q = d / np.sqrt(np.maximum(n, 1e-12))
        return q / np.sqrt(max(np.mean(np.sum(q * q, 1)), 1e-12))
    P = resample(P, grid)
    Q = resample(Q, grid)
    P = P - P.mean(0)
    Q = Q - Q.mean(0)
    Q = Q @ kabsch2(Q, P)
    q1, q2 = q_of(P), q_of(Q)
    n = grid
    cost = np.full((n, n), np.inf)
    cost[0, 0] = 0.0
    nb = [(1, 1), (1, 2), (2, 1), (1, 3), (3, 1)]
    for i in range(1, n):
        for j in range(1, n):
            best = np.inf
            for di, dj in nb:
                pi, pj = i - di, j - dj
                if pi < 0 or pj < 0 or not np.isfinite(cost[pi, pj]):
                    continue
                slope = dj / di
                seg = 0.0
                for k in range(1, di + 1):
                    t = pi + k
                    s = pj + (k * dj) / di
                    s0 = int(np.floor(s))
                    s1 = min(s0 + 1, n - 1)
                    f = s - s0
                    qq = (1 - f) * q2[s0] + f * q2[s1]
                    seg += np.sum((q1[t] - np.sqrt(slope) * qq) ** 2)
                v = cost[pi, pj] + seg / n
                if v < best:
                    best = v
            cost[i, j] = best
    return float(np.sqrt(cost[-1, -1]))


def efd(contour, nh=20):
    """Elliptic Fourier descriptors (Kuhl & Giardina), normalised for size, rotation and start point."""
    d = np.diff(np.vstack([contour, contour[:1]]), axis=0)
    dt = np.linalg.norm(d, axis=1)
    dt[dt == 0] = 1e-12
    t = np.r_[0.0, np.cumsum(dt)]
    T = t[-1]
    coef = np.zeros((nh, 4))
    for n in range(1, nh + 1):
        c = T / (2 * n * n * np.pi * np.pi)
        phi = 2 * n * np.pi * t / T
        dc, ds = np.cos(phi[1:]) - np.cos(phi[:-1]), np.sin(phi[1:]) - np.sin(phi[:-1])
        coef[n - 1] = [c * np.sum(d[:, 0] / dt * dc), c * np.sum(d[:, 0] / dt * ds),
                       c * np.sum(d[:, 1] / dt * dc), c * np.sum(d[:, 1] / dt * ds)]
    a1, b1, c1, d1 = coef[0]
    th = 0.5 * np.arctan2(2 * (a1 * b1 + c1 * d1), a1 ** 2 - b1 ** 2 + c1 ** 2 - d1 ** 2)
    out = np.zeros_like(coef)
    for n in range(1, nh + 1):
        ct, st = np.cos(n * th), np.sin(n * th)
        a, b, c, dd = coef[n - 1]
        out[n - 1] = [a * ct + b * st, -a * st + b * ct, c * ct + dd * st, -c * st + dd * ct]
    a1s, c1s = out[0, 0], out[0, 2]
    psi = np.arctan2(c1s, a1s)
    E = np.sqrt(a1s ** 2 + c1s ** 2)
    R = np.array([[np.cos(psi), np.sin(psi)], [-np.sin(psi), np.cos(psi)]])
    for n in range(nh):
        m = R @ np.array([[out[n, 0], out[n, 1]], [out[n, 2], out[n, 3]]])
        out[n] = m.ravel() / E
    return out.ravel()[3:]


def section_outline(prof):
    """Closed section outline: the mid-line profile and its mirror image across the axis."""
    left = prof.copy()
    right = prof[::-1].copy()
    right[:, 0] = -right[:, 0]
    return np.vstack([left, right])


def dgroup_dispersion(feats, idx_groups):
    F = np.asarray(feats)
    F = F - F.mean(0)
    U, S, Vt = np.linalg.svd(F, full_matrices=False)
    var = S ** 2 / np.sum(S ** 2)
    k = int(np.searchsorted(np.cumsum(var), 0.95) + 1)
    Z = F @ Vt[:k].T
    return Z, k


def boot_ci(vals, fn, B, rng):
    vals = np.asarray(vals)
    n = len(vals)
    st = [fn(vals[rng.integers(0, n, n)]) for _ in range(B)]
    return [float(fn(vals)), float(np.percentile(st, 2.5)), float(np.percentile(st, 97.5))]


def cv(x):
    x = np.asarray([v for v in x if v is not None], float)
    return float(np.std(x, ddof=1) / np.mean(x)) if len(x) > 1 and np.mean(x) != 0 else float("nan")


# ------------------------------------------------------------------ analysis
def group_tables(V, res, B, rng, groups):
    """Per group: CASI per curve (median deviation, bootstrap CI), CV per dimension, DGroup dispersion."""
    out = {}
    by_cls = {}
    for g, names in groups.items():
        by_cls.setdefault(g[0], []).append(g)
    dg = {}
    for cls, gl in by_cls.items():
        names = [n for g in gl for n in groups[g]]
        feats = [efd(section_outline(np.asarray(res[n]["curves"]["profile"]))) for n in names]
        Z, k = dgroup_dispersion(feats, None)
        zmap = dict(zip(names, Z))
        for g in gl:
            dg[g] = (np.array([zmap[n] for n in groups[g]]), k)
    for g, names in groups.items():
        row = {"n": len(names), "casi": {}, "cv": {}, "dev": {}}
        for cname in CURVES:
            cs = [np.asarray(res[n]["curves"][cname]) for n in names]
            d, _ = deviations(cs)
            row["dev"][cname] = d.tolist()
            row["casi"][cname] = boot_ci(d, np.median, B, rng)
        sc = np.mean([row["dev"][s] for s in SEGS], axis=0)
        row["casi"]["scalar_equal"] = boot_ci(sc, np.median, B, rng)
        for dim in DIMS:
            x = [res[n]["dims"][dim] for n in names]
            row["cv"][dim] = boot_ci(np.array(x, float), lambda v: np.std(v, ddof=1) / np.mean(v), B, rng)
        Zg, k = dg[g]
        row["dgroup"] = boot_ci(Zg, lambda Zs: float(np.mean(np.linalg.norm(Zs - Zs.mean(0), axis=1))), B, rng)
        row["dgroup_pcs"] = k
        out["%s|%s" % g] = row
    return out


def contrasts(V, res, groups, tables, B, rng):
    """M2: pairs of phase groups within a class; differences with bootstrap CIs (resampling within each group)."""
    pairs = []
    keys = sorted(groups)
    for i, g1 in enumerate(keys):
        for g2 in keys[i + 1:]:
            if g1[0] != g2[0]:
                continue
            n1, n2 = groups[g1], groups[g2]
            t1, t2 = tables["%s|%s" % g1], tables["%s|%s" % g2]
            row = {"cls": g1[0], "g1": g1[1], "g2": g2[1], "n1": len(n1), "n2": len(n2), "diff": {}}

            def bdiff(a, b, fn):
                a, b = np.asarray(a), np.asarray(b)
                st = [fn(a[rng.integers(0, len(a), len(a))]) - fn(b[rng.integers(0, len(b), len(b))]) for _ in range(B)]
                st = np.asarray(st)
                p = 2 * min(np.mean(st <= 0), np.mean(st >= 0))
                return [float(fn(a) - fn(b)), float(np.percentile(st, 2.5)), float(np.percentile(st, 97.5)), float(min(p, 1.0))]

            for cname in ["rim", "wall", "base"]:
                row["diff"]["casi_" + cname] = bdiff(t1["dev"][cname], t2["dev"][cname], np.median)
            for dim in DIMS:
                a = [res[n]["dims"][dim] for n in n1]
                b = [res[n]["dims"][dim] for n in n2]
                row["diff"]["cv_" + dim] = bdiff(a, b, lambda v: np.std(v, ddof=1) / np.mean(v))
            pairs.append(row)
    # Benjamini-Hochberg over every CASI segment test of every pair
    tests = [(i, k) for i, r in enumerate(pairs) for k in r["diff"] if k.startswith("casi_")]
    ps = np.array([pairs[i]["diff"][k][3] for i, k in tests])
    if len(ps):
        o = np.argsort(ps)
        m = len(ps)
        q = np.empty(m)
        prev = 1.0
        for rank in range(m - 1, -1, -1):
            j = o[rank]
            prev = min(prev, ps[j] * m / (rank + 1))
            q[j] = prev
        for (i, k), qq in zip(tests, q):
            pairs[i]["diff"][k].append(float(qq))
    return pairs


def separation(pairs, dg_diff):
    """H2: a pair where some CASI segment difference passes BH q < 0.05 while no CV dimension and the DGroup
    dispersion show a difference (all their 95 % CIs include 0)."""
    sig, conv = [], []
    for r in pairs:
        key = (r["cls"], r["g1"], r["g2"])
        casi_hit = [k for k in r["diff"] if k.startswith("casi_") and len(r["diff"][k]) > 4 and r["diff"][k][4] < 0.05]
        cv_hit = [k for k in r["diff"] if k.startswith("cv_") and (r["diff"][k][1] > 0 or r["diff"][k][2] < 0)]
        dgd = dg_diff.get(key)
        dg_hit = bool(dgd and (dgd[1] > 0 or dgd[2] < 0))
        if casi_hit and not cv_hit and not dg_hit:
            sig.append({"pair": key, "casi_segments": casi_hit})
        if (cv_hit or dg_hit) and not casi_hit:
            conv.append({"pair": key, "cv": cv_hit, "dgroup": dg_hit})
    return sig, conv


def run_all(V, args, pool):
    rng = np.random.default_rng(20261006)
    B = args.boot
    t0 = time.time()
    tasks = [(v["name"], v["pts"], None) for v in V]
    res = dict(pool.map(vessel, tasks, chunksize=8))
    fails = [n for n, r in res.items() if r is None]
    res = {n: r for n, r in res.items() if r is not None}
    log(f"profiles: {len(res)} ok, {len(fails)} failed, {time.time() - t0:.0f}s")
    meta = {v["name"]: v for v in V}
    groups = {}
    for n in res:
        v = meta[n]
        groups.setdefault((v["cls"], v["code1"]), []).append(n)
    groups = {g: sorted(ns) for g, ns in groups.items() if len(ns) >= MIN_N and g[1]}
    log("groups (class|code1, n>=%d): %s" % (MIN_N, {"%s|%s" % g: len(ns) for g, ns in sorted(groups.items())}))
    out = {"n_vessels": len(V), "profiles_ok": len(res), "profile_failures": fails, "groups": {"%s|%s" % g: len(ns) for g, ns in groups.items()},
           "name_parse_failures": [v["name"] for v in V if v["code1"] is None]}
    # M1 and per-group tables
    tables = group_tables(V, res, B, rng, groups)
    out["M1_tables"] = {k: {kk: vv for kk, vv in t.items() if kk != "dev"} for k, t in tables.items()}
    log("M1 done %.0fs" % (time.time() - t0))
    # H1: segment heterogeneity within groups with n >= 15
    h1 = []
    for k, t in tables.items():
        if t["n"] < 15:
            continue
        a, b = np.asarray(t["dev"]["rim"]), np.asarray(t["dev"]["base"])
        st = []
        for _ in range(B):
            i = rng.integers(0, len(a), len(a))
            st.append(np.log(np.median(a[i]) / np.median(b[i])))
        h1.append({"group": k, "n": t["n"], "log_ratio_rim_base": [float(np.log(np.median(a) / np.median(b))), float(np.percentile(st, 2.5)),
                                                                     float(np.percentile(st, 97.5))]})
    out["H1"] = {"rows": h1, "holds": any(r["log_ratio_rim_base"][1] > 0 or r["log_ratio_rim_base"][2] < 0 for r in h1)}
    # M2 contrasts, DGroup differences for the same pairs
    pairs = contrasts(V, res, groups, tables, B, rng)
    dg_diff = {}
    by_cls = {}
    for g in groups:
        by_cls.setdefault(g[0], []).append(g)
    for cls, gl in by_cls.items():
        names = [n for g in gl for n in groups[g]]
        feats = [efd(section_outline(np.asarray(res[n]["curves"]["profile"]))) for n in names]
        Z, k = dgroup_dispersion(feats, None)
        zmap = dict(zip(names, Z))
        for i, g1 in enumerate(sorted(gl)):
            for g2 in sorted(gl)[i + 1:]:
                A = np.array([zmap[n] for n in groups[g1]])
                Bm = np.array([zmap[n] for n in groups[g2]])
                f = lambda Zs: float(np.mean(np.linalg.norm(Zs - Zs.mean(0), axis=1)))
                st = [f(A[rng.integers(0, len(A), len(A))]) - f(Bm[rng.integers(0, len(Bm), len(Bm))]) for _ in range(B)]
                dg_diff[(cls, g1[1], g2[1])] = [f(A) - f(Bm), float(np.percentile(st, 2.5)), float(np.percentile(st, 97.5))]
    for r in pairs:
        r["diff"]["dgroup"] = dg_diff.get((r["cls"], r["g1"], r["g2"]))
    sig, conv = separation(pairs, dg_diff)
    out["M2"] = {"pairs": pairs, "H2_separation_pairs": sig, "H2_holds": bool(sig), "converse_pairs": conv}
    log("M2 done: %d pairs, separation %d, converse %d, %.0fs" % (len(pairs), len(sig), len(conv), time.time() - t0))
    # M0 design forks on the largest group
    gbig = max(groups, key=lambda g: len(groups[g]))
    names = groups[gbig][: (12 if args.smoke else 60)]
    m0 = {"group": "%s|%s" % gbig, "n": len(names)}
    for cname in ("profile", "rim"):
        cs = [np.asarray(res[n]["curves"][cname]) for n in names]
        dp, M = deviations(cs)
        de = np.array(list(pool.map(_srvf_pair, [(c.tolist(), M.tolist()) for c in cs])))
        from scipy.stats import spearmanr
        m0[cname] = {"spearman_procrustes_vs_srvf": float(spearmanr(dp, de).correlation)}
        rd = np.mean([res[n]["dims"]["rim_diam"] for n in names])
        dr, _ = deviations(cs, norm=rd)
        m0[cname]["spearman_arclen_vs_rimdiam_norm"] = float(spearmanr(dp, dr).correlation)
    gk = sorted(tables)
    eq = [np.median(np.mean([tables[k]["dev"][s] for s in SEGS], axis=0)) for k in gk]
    nw = []
    for k in gk:
        t = tables[k]
        w = np.array([len(t["dev"][s]) for s in SEGS], float)
        nw.append(float(np.sum([w[i] * np.median(t["dev"][s]) for i, s in enumerate(SEGS)]) / w.sum()))
    from scipy.stats import spearmanr
    m0["scalar_equal_vs_nweighted_rank_spearman"] = float(spearmanr(eq, nw).correlation) if len(gk) > 2 else None
    out["M0"] = m0
    log("M0 done %.0fs" % (time.time() - t0))
    # M3: controlled rim deformation on the largest group
    names = groups[gbig][: (10 if args.smoke else len(groups[gbig]))]
    amps = [0.0, 0.5, 1.0, 2.0, 4.0] if not args.smoke else [0.0, 2.0]
    m3 = {"group": "%s|%s" % gbig, "n": len(names), "amps_mm": amps, "casi": {c: [] for c in CURVES}, "cv": {d: [] for d in DIMS}, "dgroup": []}
    for ai, amp in enumerate(amps):
        tasks = [(n, meta[n]["pts"], ("deform", amp, 1000 + j)) for j, n in enumerate(names)]  # same z per vessel at every amp
        rr = {n: r for n, r in pool.map(vessel, tasks, chunksize=4) if r is not None}
        ns = sorted(rr)
        for c in CURVES:
            d, _ = deviations([np.asarray(rr[n]["curves"][c]) for n in ns])
            m3["casi"][c].append(float(np.median(d)))
        for dd in DIMS:
            m3["cv"][dd].append(cv([rr[n]["dims"][dd] for n in ns]))
        feats = [efd(section_outline(np.asarray(rr[n]["curves"]["profile"]))) for n in ns]
        Z, _ = dgroup_dispersion(feats, None)
        m3["dgroup"].append(float(np.mean(np.linalg.norm(Z - Z.mean(0), axis=1))))
    from scipy.stats import spearmanr
    m3["spearman_rim"] = float(spearmanr(amps, m3["casi"]["rim"]).correlation)
    m3["spearman_base"] = float(spearmanr(amps, m3["casi"]["base"]).correlation)
    m3["base_rel_change_max"] = float(max(abs(x / m3["casi"]["base"][0] - 1) for x in m3["casi"]["base"]))
    out["M3"] = m3
    log("M3 done %.0fs" % (time.time() - t0))
    # M4: fragments (azimuthal sector, rim-only) on the largest group
    m4 = {"group": "%s|%s" % gbig, "rows": []}
    ref = {c: float(np.median(deviations([np.asarray(res[n]["curves"][c]) for n in names])[0])) for c in CURVES}
    m4["complete"] = ref
    for kind, fracs in (("sector", [0.5, 0.3]), ("rimonly", [0.4, 0.25])):
        for fr in fracs:
            tasks = [(n, meta[n]["pts"], (kind, fr, 7000 + j) if kind == "sector" else (kind, fr)) for j, n in enumerate(names)]
            rr = {n: r for n, r in pool.map(vessel, tasks, chunksize=4) if r is not None}
            ns = sorted(rr)
            row = {"kind": kind, "frac": fr, "computable_vessels": len(ns), "casi": {}, "rel_drift": {}}
            for c in CURVES:
                cs = [np.asarray(rr[n]["curves"][c]) for n in ns if c in rr[n]["curves"]]
                if len(cs) >= MIN_N:
                    v = float(np.median(deviations(cs)[0]))
                    row["casi"][c] = v
                    row["rel_drift"][c] = v / ref[c] - 1
            row["cv_computable"] = {d: sum(1 for n in ns if rr[n]["dims"][d] is not None) for d in DIMS}
            row["dgroup_computable"] = kind == "sector"
            m4["rows"].append(row)
    out["M4"] = m4
    log("M4 done %.0fs" % (time.time() - t0))
    return out, res


def _srvf_pair(t):
    return srvf_dist(np.asarray(t[0]), np.asarray(t[1]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--zip", required=True)
    ap.add_argument("--out", default="results")
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--workers", type=int, default=os.cpu_count() or 1)
    ap.add_argument("--boot", type=int, default=2000)
    a = ap.parse_args()
    if a.smoke:
        a.boot = 100
    out_dir = Path(a.out) / ("sue_smoke" if a.smoke else "sue")
    out_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    V = load_zip(a.zip, a.smoke)
    log(f"loaded {len(V)} vessels from {a.zip}")
    import platform
    env = {"python": sys.version.split()[0], "numpy": np.__version__, "machine": os.environ.get("RCQ_MACHINE", platform.node()),
           "job": os.environ.get("RCQ_JOB"), "args": vars(a)}
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        out, res = run_all(V, a, pool)
    out["env"] = env
    out["duration_s"] = round(time.time() - t0, 1)
    with open(out_dir / "casi_sue_results.json", "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1, default=float)
    with open(out_dir / "profiles.json", "w", encoding="utf-8") as fh:
        json.dump({n: {"profile": r["curves"]["profile"], "dims": r["dims"]} for n, r in res.items()}, fh, separators=(",", ":"))
    log("H1 holds=%s; H2 holds=%s (%d separation pairs, %d converse); M3 rho_rim=%.3f rho_base=%.3f; done %.0fs" % (
        out["H1"]["holds"], out["M2"]["H2_holds"], len(out["M2"]["H2_separation_pairs"]), len(out["M2"]["converse_pairs"]),
        out["M3"]["spearman_rim"], out["M3"]["spearman_base"], out["duration_s"]))


if __name__ == "__main__":
    main()
