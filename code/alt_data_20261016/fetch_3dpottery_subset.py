#!/usr/bin/env python3
"""HTTP-range extract selected categories from Koutsoudis 3D Pottery benchmark zip.
Does NOT redistribute; stores OBJ locally under RCQ warehouse for research use only.
Native American subset = Virtual Hampson models (CC BY-NC-SA 3.0).
"""
from __future__ import annotations
import argparse, collections, hashlib, io, json, os, re, sys, time, urllib.request, zipfile

URL = "http://www.ipet.gr/~akoutsou/benchmark/dataset/3DPotteryDataset_v_1.zip"
UA = "Mozilla/5.0 research-fetch R260814-alt 20261016"

class RangeRaw(io.RawIOBase):
    def __init__(self, url, opener):
        self.url, self.opener, self.pos, self.calls, self.bytes = url, opener, 0, 0, 0
        req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": UA})
        with opener.open(req, timeout=60) as r:
            self.size = int(r.headers["Content-Length"])
            self.accept = (r.headers.get("Accept-Ranges") or "").lower() == "bytes"
    def seekable(self): return True
    def readable(self): return True
    def tell(self): return self.pos
    def seek(self, off, whence=0):
        self.pos = off if whence == 0 else (self.pos + off if whence == 1 else self.size + off)
        return self.pos
    def readinto(self, b):
        n = min(len(b), self.size - self.pos)
        if n <= 0: return 0
        req = urllib.request.Request(self.url, headers={
            "Range": "bytes=%d-%d" % (self.pos, self.pos + n - 1), "User-Agent": UA})
        last = None
        for attempt in range(6):
            try:
                with self.opener.open(req, timeout=180) as r:
                    data = r.read()
                    if r.status == 200 and len(data) > n:
                        raise RuntimeError("server ignored Range")
                break
            except Exception as e:
                last = e
                if "ignored Range" in str(e): raise
                time.sleep(2 + 3 * attempt)
        else:
            raise last
        b[:len(data)] = data
        self.pos += len(data); self.calls += 1; self.bytes += len(data)
        return len(data)

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()

def group_of(name):
    parts = name.replace("\\", "/").split("/")
    if len(parts) > 2 and parts[0].lower().startswith("3d model"):
        return parts[1]
    return parts[0] if len(parts) > 1 else "."

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True, help="dir for extracted OBJs")
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--match", action="append", default=[],
                    help="regex against category name; default Native American")
    ap.add_argument("--max-per-group", type=int, default=0, help="0=all")
    ap.add_argument("--proxy", default="")
    a = ap.parse_args()
    if not a.match:
        a.match = [r"Native American"]
    os.makedirs(a.out, exist_ok=True)
    handlers = []
    if a.proxy:
        handlers.append(urllib.request.ProxyHandler({"http": a.proxy, "https": a.proxy}))
    else:
        handlers.append(urllib.request.ProxyHandler({}))
    opener = urllib.request.build_opener(*handlers)
    # try direct then common local proxy
    raw = None
    attempts = []
    for label, proxy in (("direct", None), ("proxy7890", "http://127.0.0.1:7890")):
        try:
            op = urllib.request.build_opener(
                urllib.request.ProxyHandler({"http": proxy, "https": proxy} if proxy else {}))
            raw = RangeRaw(URL, op)
            attempts.append({"route": label, "ok": True, "size": raw.size, "ranges": raw.accept})
            opener = op
            break
        except Exception as e:
            attempts.append({"route": label, "ok": False, "error": repr(e)[:300]})
            print("route", label, "fail", e, flush=True)
    if raw is None:
        json.dump({"attempts": attempts, "ok": False}, open(a.manifest, "w"), indent=1)
        return 3
    if not raw.accept:
        print("no ranges; abort (use full download instead)", flush=True)
        return 4
    print("size %.1f MB ranges OK" % (raw.size / 1e6), flush=True)
    zf = zipfile.ZipFile(io.BufferedReader(raw, buffer_size=8 << 20))
    objs = [i for i in zf.infolist() if i.filename.lower().endswith(".obj") and "__MACOSX" not in i.filename]
    pats = [re.compile(p, re.I) for p in a.match]
    chosen = []
    by_g = collections.defaultdict(list)
    for i in objs:
        g = group_of(i.filename)
        if any(p.search(g) for p in pats):
            by_g[g].append(i)
    for g, items in sorted(by_g.items()):
        items = sorted(items, key=lambda x: x.filename)
        if a.max_per_group > 0:
            items = items[: a.max_per_group]
        chosen.extend(items)
        print("group", g, "n=", len(items), flush=True)
    man = {
        "url": URL, "started": time.strftime("%Y-%m-%d %H:%M:%S"),
        "attempts": attempts, "match": a.match,
        "groups": {g: len(v) for g, v in by_g.items()},
        "license_note": ("Benchmark: research only. Native American subset = Virtual Hampson "
                         "Museum models, CC BY-NC-SA 3.0. Not redistributed; local research copy."),
        "items": [],
    }
    for i in chosen:
        safe = re.sub(r"[^A-Za-z0-9._-]+", "_", i.filename)[-100:]
        dest = os.path.join(a.out, safe)
        if os.path.isfile(dest) and os.path.getsize(dest) == i.file_size:
            print("skip existing", safe, flush=True)
        else:
            t0 = time.time()
            with zf.open(i) as src, open(dest + ".part", "wb") as dst:
                while True:
                    b = src.read(1 << 20)
                    if not b: break
                    dst.write(b)
            os.replace(dest + ".part", dest)
            print("ok", safe, "%.1fMB" % (i.file_size/1e6), "%.1fs" % (time.time()-t0), flush=True)
        man["items"].append({
            "member": i.filename, "group": group_of(i.filename),
            "file": dest, "bytes": os.path.getsize(dest), "sha256": sha256(dest),
        })
    man["http_calls"] = raw.calls
    man["http_bytes"] = raw.bytes
    man["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
    man["ok"] = len(man["items"]) > 0
    json.dump(man, open(a.manifest, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    print("done", len(man["items"]), "objs; http_bytes %.1f MB" % (raw.bytes/1e6), flush=True)
    return 0 if man["ok"] else 2

if __name__ == "__main__":
    sys.exit(main())
