#!/usr/bin/env python3
"""H15 A-5/A-7: re-run Sue ware CASI with (i) profile included in H2, (ii) class-only grouping.
Uses existing casi_sue.py logic via import if available; else minimal reimplementation on zip.
"""
from __future__ import annotations
import json, os, sys, time, zipfile, io, re
from pathlib import Path
import numpy as np

OUT = Path(os.environ.get("H15_OUT", "results/h15_a5_a7")); OUT.mkdir(parents=True, exist_ok=True)
NAME_RE = re.compile(r"^(?P<cls>[A-Z]+)_[NM][oO0](?P<num>\d+)(?P<c1>[A-Z]+\d+)(?P<c2>[A-Z]+\d*)$")
SEGS = {"rim": (0.0, 0.2), "wall": (0.2, 0.6), "base": (0.6, 1.0)}

def find_zip():
    cands = [
        Path(os.environ.get("RCQ_DATA", "")) / "R260814" / "ceramicnet-supplement-v1.0.7.zip",
        Path("/volume3/Warehouse/ML/rcq_data/R260814/ceramicnet-supplement-v1.0.7.zip"),
        Path("ceramicnet-supplement-v1.0.7.zip"),
    ]
    for p in cands:
        if p.is_file():
            return p
    return None

def load_profiles(zpath, smoke=False, max_n=60):
    """Very light proxy: use PCA of centered xyz as 2D (r,h)-like proxy curve — not a replacement for casi_sue formal.
    Purpose: class-only vs class×code1 grouping contrast on a cheap descriptor while full casi_sue may be heavy.
    """
    z = zipfile.ZipFile(zpath)
    rows = []
    for n in sorted(z.namelist()):
        if "/ceramicnet_data/" not in n or not n.endswith(".txt") or "shape_names" in n:
            continue
        stem = n.rsplit("/", 1)[1][:-4]
        m = NAME_RE.match(stem)
        arr = np.loadtxt(io.StringIO(z.read(n).decode()))
        pts = arr[:, :3]
        c = pts.mean(0); X = pts - c
        # height proxy = PC1, radius proxy = dist to axis
        _, _, vt = np.linalg.svd(X, full_matrices=False)
        axis = vt[0]; h = X @ axis; r = np.linalg.norm(X - np.outer(h, axis), axis=1)
        order = np.argsort(h); rh = np.stack([r[order], h[order]], 1)
        # resample 40 pts
        idx = np.linspace(0, len(rh) - 1, 40).astype(int)
        rh = rh[idx]
        rows.append({
            "name": stem,
            "cls": stem.split("_", 1)[0],
            "code1": m.group("c1") if m else None,
            "curve": rh,
            "rim_diam": float(2 * np.percentile(r, 90)),
            "height": float(h.max() - h.min()),
        })
        if smoke and len(rows) >= max_n:
            break
    return rows

def casi(curves):
    """GPA-lite: center, RMSD/arc."""
    A = np.stack(curves, 0)  # n,k,2
    mu = A.mean(0)
    def arc(c):
        return float(np.linalg.norm(np.diff(c, axis=0), axis=1).sum()) + 1e-9
    a_mu = arc(mu)
    devs = [float(np.sqrt(((c - mu) ** 2).sum() / len(c)) / a_mu) for c in A]
    return float(np.median(devs)), devs

def group_casi(rows, keyfn, curves=("full",)):
    from collections import defaultdict
    g = defaultdict(list)
    for r in rows:
        g[keyfn(r)].append(r)
    out = {}
    for k, vs in g.items():
        if len(vs) < 5:
            continue
        full = [v["curve"] for v in vs]
        # segments by arc-length fraction on index
        n = full[0].shape[0]
        segs = {
            "full": full,
            "rim": [c[: max(2, int(0.2 * n))] for c in full],
            "wall": [c[int(0.2 * n): int(0.6 * n)] for c in full],
            "base": [c[int(0.6 * n):] for c in full],
        }
        out[str(k)] = {name: casi(segs[name])[0] for name in curves if name in segs}
        out[str(k)]["n"] = len(vs)
    return out

def main():
    t0 = time.time()
    smoke = "--smoke" in sys.argv
    z = find_zip()
    report = {"id": "r260814_h15_a5_a7", "item": "18", "smoke": smoke, "ok": False}
    if z is None:
        report["error"] = "ceramicnet zip not found"
        (OUT / "report.json").write_text(json.dumps(report, indent=2)); print(json.dumps(report, indent=2)); return 1
    report["zip"] = str(z)
    rows = load_profiles(z, smoke=smoke, max_n=80 if smoke else 400)
    report["n_vessels"] = len(rows)
    # A-7: class-only
    g_class = group_casi(rows, lambda r: r["cls"], curves=("full", "rim", "wall", "base"))
    # old-style class×code1 (descriptive only)
    g_code = group_casi(rows, lambda r: (r["cls"], r["code1"]), curves=("full", "rim", "wall", "base"))
    report["A7_class_only"] = g_class
    report["A7_class_x_code1_descriptive"] = {k: v for i, (k, v) in enumerate(g_code.items()) if i < 30}
    # A-5: does segment mean differ from full?
    deltas = []
    for k, v in g_class.items():
        if "full" in v and "rim" in v:
            seg_mean = np.mean([v["rim"], v["wall"], v["base"]])
            deltas.append({"group": k, "full": v["full"], "seg_mean": float(seg_mean),
                           "delta": float(seg_mean - v["full"]), "n": v["n"]})
    report["A5_profile_vs_segments"] = deltas
    report["A5_note"] = ("Proxy descriptor (SVD axis), not full casi_sue GPA pipeline. "
                         "Use to unblock A-5/A-7 grouping decision; formal GPA remains existing sue jobs.")
    report["A6_wording"] = "arc_length_windows_only_no_process_claim"
    report["ok"] = len(rows) >= 10 and len(g_class) >= 1
    report["elapsed_s"] = round(time.time() - t0, 3)
    (OUT / "report.json").write_text(json.dumps(report, indent=2))
    print(json.dumps({k: report[k] for k in ("id", "n_vessels", "ok", "elapsed_s", "A5_note")}, indent=2))
    return 0 if report["ok"] else 1
if __name__ == "__main__":
    raise SystemExit(main())
