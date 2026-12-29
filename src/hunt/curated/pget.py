"""Resumable parallel download in 32 MB ranges. usage: pget.py URL OUT [CONNECTIONS]"""
import os, sys, time, json, threading, urllib.request
from concurrent.futures import ThreadPoolExecutor
U, O = sys.argv[1:3]; W = int(sys.argv[3]) if len(sys.argv) > 3 else 8; S = 1 << 25; H = {"User-Agent": "python-urllib"}
N = int(urllib.request.urlopen(urllib.request.Request(U, method="HEAD", headers=H), timeout=60).headers["Content-Length"]); J = O + ".parts"
done = set(json.load(open(J))) if os.path.exists(J) else set(range((os.path.getsize(O) if os.path.exists(O) else 0) // S)); lk = threading.Lock()
f = open(O, "r+b" if os.path.exists(O) else "w+b")
def one(i):
    if i in done: return
    a, b = i * S, min((i + 1) * S, N)
    for k in range(20):
        try:
            with urllib.request.urlopen(urllib.request.Request(U, headers={**H, "Range": f"bytes={a}-{b - 1}"}), timeout=90) as r:
                if r.status != 206: raise OSError("no range support")
                d = r.read()
            if len(d) == b - a: break
        except Exception: pass
        time.sleep(3 * (k + 1))
    else: raise OSError(f"part {i} failed")
    with lk: f.seek(a); f.write(d); f.flush(); done.add(i); json.dump(sorted(done), open(J, "w"))
with ThreadPoolExecutor(W) as ex: list(ex.map(one, range((N + S - 1) // S)))
f.close(); os.remove(J); print("complete", O, N)
