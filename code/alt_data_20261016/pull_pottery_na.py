#!/usr/bin/env python3
"""Pull Native American OBJs from NAS data HTTP into $RCQ_DATA/R260814/3DPottery_NativeAmerican."""
import json, os, sys, urllib.request
from pathlib import Path
base = "http://192.168.1.3:8766/data/R260814/3DPottery_NativeAmerican"
rcq = Path(os.environ.get("RCQ_DATA", str(Path.home() / "exp/rcq/_data")))
dst = rcq / "R260814" / "3DPottery_NativeAmerican"
dst.mkdir(parents=True, exist_ok=True)
min_n = int(os.environ.get("PULL_MIN", "8"))
try:
    listing = json.loads(urllib.request.urlopen(base + "/", timeout=90).read().decode())
except Exception as e:
    print("list fail", e); sys.exit(1)
n = 0
for it in listing.get("items", []):
    name = it.get("name", "")
    if it.get("dir") or not str(name).lower().endswith(".obj"):
        continue
    dest = dst / name
    if dest.is_file() and dest.stat().st_size > 1000:
        n += 1; continue
    urllib.request.urlretrieve(base + "/" + name, str(dest))
    n += 1; print("got", name, flush=True)
print("objs", n, "->", dst)
sys.exit(0 if n >= min_n else 2)
