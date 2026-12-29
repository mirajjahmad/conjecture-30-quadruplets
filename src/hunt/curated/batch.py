"""Same search as scan.py for long lists of small ENA sets: sets are downloaded in parallel (up to 12), joined to ~0.3 Gb and searched together.
usage: python src/hunt/curated/batch.py SOURCE LIST [THREADS] [DOWNLOADS]     Sets already done by scan.py or batch.py are skipped.
Out: data/hunt/curated/scan/SOURCE/batch_N.{tsv,fa,done}; .done lists the member sets. Failed sets go to SOURCE.failed.tsv"""
import glob, json, os, sys, time, urllib.request, urllib.error
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import scan
src = sys.argv[1]; th = int(sys.argv[3]) if len(sys.argv) > 3 else 4; nd = int(sys.argv[4]) if len(sys.argv) > 4 else 12
D = f"{scan.BASE}/scan/{src}"; os.makedirs(D, exist_ok=True); os.makedirs(scan.TMP, exist_ok=True); scan.mini(); BAD = f"{scan.BASE}/scan/{src}.failed.tsv"
def dl(x):
    p = f"{scan.TMP}/dl.{src}.{x[0]}"
    for a in range(5):
        try:
            with urllib.request.urlopen(urllib.request.Request(x[1], headers={"User-Agent": "python-urllib"}), timeout=120) as r, open(p, "wb") as f:
                n = int(r.headers.get("Content-Length") or 0)
                while b := r.read(1 << 20): f.write(b)
            if n and os.path.getsize(p) != n: raise OSError("short")
            return x[0], p, ""
        except urllib.error.HTTPError as e:
            if e.code in (403, 404): return x[0], None, repr(e)
            err = repr(e)
        except OSError as e: err = repr(e)
        time.sleep(5 * (a + 1))
    return x[0], None, err
done = set(); nb = 0
for f in glob.glob(D + "/*.done"):
    s = json.load(open(f)); done |= set(s.get("sets", [s["id"]])); nb = max(nb, int(f.split("batch_")[1][:-5]) + 1 if "batch_" in f else 0)
bad = {l.split("\t")[0] for l in open(BAD)} if os.path.exists(BAD) else set()
L = [l.rstrip("\n").split("\t") for l in open(sys.argv[2])]; L = [x for x in L if x[0] not in done and x[0] not in bad]; B = [[]]; t = 0
for x in L:
    if B[-1] and (t + int(x[3]) > scan.CHUNK or len(B[-1]) >= 150): B.append([]); t = 0
    B[-1].append(x); t += int(x[3])
print(src, len(L), "sets left in", len(B), "batches", flush=True); pool = ThreadPoolExecutor(nd); nxt = None
sub = lambda b: [pool.submit(dl, x) for x in b]
for k, b in enumerate(B):
    if not b: continue
    F_ = nxt or sub(b); nxt = sub(B[k + 1]) if k + 1 < len(B) else None; t = time.time(); p = f"{scan.TMP}/{src}.batch"; o = f"{D}/batch_{nb + k}"
    R = [f.result() for f in F_]; ok = [r for r in R if r[1]]; tot = dict(n=0, kept=0, size=0); st = dict(src=src, id=f"batch_{nb + k}", kind="nt", near=0, related=0, inner=0)
    with open(BAD, "a") as f: f.writelines(f"{i}\t{e}\n" for i, q, e in R if not q)
    orig = scan.lines
    try:
        def merged():
            for i, q, _ in ok: yield from orig(q, "nt")
        scan.lines = lambda s, kind: merged() if s == "MERGED" else orig(s, kind)
        with open(o + ".tsv", "w", newline="\n") as T, open(o + ".fa", "w", newline="\n") as F:
            for _ in scan.pull("MERGED", p + ".fa", "nt", st): scan.search(p, "nt", th, st, T, F)
        st.update(ctrl_n=4, sets=[r[0] for r in ok], s=round(time.time() - t)); json.dump(st, open(o + ".done", "w")); print({a: b for a, b in st.items() if a != "sets"}, len(ok), "sets", flush=True)
    except Exception as e: print("BATCH FAILED", k, repr(e)[:300], [r[0] for r in ok][:5], flush=True)
    finally:
        scan.lines = orig
        for r in ok: os.remove(r[1])
pool.shutdown()
