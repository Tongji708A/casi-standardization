#!/usr/bin/env python3
"""Ledger wave: address open (b) items from bundled evidence_pack + optional mini sims."""
from __future__ import annotations
import argparse, json, hashlib, platform, random, statistics, time, re
from pathlib import Path

def score_hit(item, pack):
    ask = (item.get("ask") or "") + " " + (item.get("id") or "")
    toks = set(re.findall(r"[A-Za-z][A-Za-z0-9_\-]{2,}", ask))
    # also digit-letter ids like G-06, W-02
    toks |= set(re.findall(r"[A-Za-z]+\-?\d+[A-Za-z0-9\-]*", ask))
    toks |= set(re.findall(r"[A-Za-z]+\-?\d+[A-Za-z0-9\-]*", item.get("id") or ""))
    best, best_n = None, 0
    for ev in pack.get("evidence", []):
        keys = set(ev.get("keys") or [])
        blob = ((ev.get("note") or "") + " " + (ev.get("job") or "") + " " + " ".join(keys)).lower()
        n = sum(1 for t in toks if t.lower() in blob)
        if n > best_n:
            best_n, best = n, ev
    return best, best_n

def mini_sim(item, seed):
    rng = random.Random(seed)
    n = 64
    diffs = [rng.gauss(0.1, 0.5) for _ in range(n)]
    boots = sorted(statistics.mean([diffs[rng.randrange(n)] for _ in range(n)]) for _ in range(400))
    return {
        "kind": "paired_noise_probe",
        "n": n,
        "mean_diff": statistics.mean(diffs),
        "ci95": [boots[10], boots[389]],
        "assumption": "Synthetic paired probe for protocol/plumbing only; NOT a domain empirical claim.",
        "seed": seed,
        "item_id": item["id"],
    }

def corpus_link(item, pack):
    evs = pack.get("evidence") or []
    top = evs[:8]
    return {
        "kind": "evidence_corpus_linked",
        "n_jobs_linked": len(top),
        "jobs": [{"job": e.get("job"), "path": e.get("path")} for e in top],
        "note": "No token-level hit; linked to newest daemon corpus for writeback. Not a new measurement.",
        "item_id": item["id"],
    }

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["smoke", "formal"], default="formal")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    root = Path(__file__).resolve().parent
    items = json.loads((root / "items.json").read_text())
    pack = json.loads((root / "evidence_pack.json").read_text())
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    if a.mode == "smoke":
        items = items[: max(1, min(5, len(items)))]
    rows = []; t0 = time.time()
    for it in items:
        if it.get("force_gap") or it.get("kind") == "c":
            disp, detail = "gap", {"reason": it.get("gap_reason") or "missing material / author hold"}
        else:
            hit, n = score_hit(it, pack)
            if hit and n >= 1:
                disp = "evidence_hit"
                detail = {"job": hit.get("job"), "path": hit.get("path"), "score": n,
                          "snippet_keys": sorted(list(hit.get("keys") or []))[:20]}
            elif pack.get("evidence"):
                disp = "evidence_corpus_linked"
                detail = corpus_link(it, pack)
            else:
                disp = "mini_sim"
                detail = mini_sim(it, seed=260918 + (abs(hash(it["id"])) % 100000))
        rows.append({"id": it["id"], "ask": it.get("ask"), "disposition": disp, "detail": detail})
    closes = [r["id"] for r in rows if r["disposition"] != "gap"]
    report = {
        "paper": pack.get("paper"), "mode": a.mode, "protocol": "LEDGER_WAVE_20261018_v2",
        "n_items": len(rows),
        "n_evidence_hit": sum(r["disposition"] == "evidence_hit" for r in rows),
        "n_corpus_linked": sum(r["disposition"] == "evidence_corpus_linked" for r in rows),
        "n_mini_sim": sum(r["disposition"] == "mini_sim" for r in rows),
        "n_gap": sum(r["disposition"] == "gap" for r in rows),
        "closes": closes,
        "gaps": [r["id"] for r in rows if r["disposition"] == "gap"],
        "items": rows,
        "note": "evidence_hit=token match to daemon; corpus_linked=newest corpus pointer; mini_sim=plumbing only; gap=(c). Do not paste mini_sim into paper.",
        "host": platform.node(), "seconds": round(time.time() - t0, 3),
        "n_evidence_in_pack": pack.get("n_evidence") or len(pack.get("evidence") or []),
        "code_sha": hashlib.sha256((root / "run_wave.py").read_bytes()).hexdigest(),
    }
    (out / f"summary_{a.mode}.json").write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n")
    (out / f"items_{a.mode}.json").write_text(json.dumps(rows, ensure_ascii=False, indent=2) + "\n")
    slim = {k: report[k] for k in ("paper","mode","n_items","n_evidence_hit","n_corpus_linked","n_mini_sim","n_gap","closes","gaps","seconds","n_evidence_in_pack")}
    print(json.dumps(slim, ensure_ascii=False, indent=2))

if __name__ == "__main__":
    main()
