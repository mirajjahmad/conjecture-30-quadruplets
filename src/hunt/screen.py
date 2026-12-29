"""Screen Logan contigs of many SRA runs for relatives of species 1/2. Nothing large is kept on disk.
usage: python src/hunt/screen.py LIST.txt [WORKERS]     (one accession per line; finished ones are skipped)
Per run: stream contigs from S3 -> keep >= 140 nt (MINLEN) -> DIAMOND blastx (code 4) v species 1/2 + Florida proteins, E<=1e-6
-> those contigs v the full panel -> best bits and identity per class and gene. Output: data/hunt/runs/ACC.tsv and .fa, ACC.done
Codon usage is not used for selection."""
import io, json, os, subprocess, sys, time, urllib.request, urllib.error
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import zstandard
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")); os.chdir(ROOT)
DMND = os.path.abspath("data/logan/tools/diamond/diamond.exe"); OUT = "data/hunt/runs"; TMP = "data/hunt/tmp"; MINLEN = int(os.environ.get("MINLEN", 140))
URL = "https://logan-pub.s3.amazonaws.com/c/{0}/{0}.contigs.fa.zst"


def blastx(q, db, out, *a):
    r = subprocess.run([DMND, "blastx", "-q", q, "-d", db, "-o", out, "--query-gencode", "4", "--masking", "0", "--comp-based-stats", "0", "-p", "4", "--quiet", "--tmpdir", TMP,
                        "-f", "6", "qseqid", "sseqid", "pident", "length", "evalue", "bitscore", "qstart", "qend", "sstart", "send", *a], capture_output=True, text=True)
    if r.returncode: raise RuntimeError(r.stderr[-500:])
    return [l.rstrip("\n").split("\t") for l in open(out)]


def contigs(acc, path):
    """Stream, filter, write FASTA. Returns (n contigs, n kept, bases)."""
    n = k = bp = 0
    with urllib.request.urlopen(URL.format(acc), timeout=120) as r, open(path, "wb") as o:
        rd = io.BufferedReader(zstandard.ZstdDecompressor().stream_reader(r, read_across_frames=True), 1 << 22)
        h, s = None, []
        def put():
            nonlocal k, bp
            q = b"".join(s)
            if len(q) >= MINLEN: o.write(h.split(None, 1)[0] + b"\n" + q + b"\n"); k += 1; bp += len(q)
        for l in rd:
            if l[:1] == b">":
                if h: put()
                h, s = l.rstrip(), []; n += 1
            else: s.append(l.rstrip())
        if h: put()
    return n, k, bp


def one(acc):
    if os.path.exists(f"{OUT}/{acc}.done"): return
    t = time.time(); fa = f"{TMP}/{acc}.fa"; st = {"acc": acc}
    try:
        for a in range(3):
            try: st["contigs"], st["kept"], st["bp"] = contigs(acc, fa); break
            except urllib.error.HTTPError as e:
                if e.code in (403, 404): st["error"] = "not in Logan"; break
                if a == 2: raise
            except Exception:
                if a == 2: raise
                time.sleep(5)
        if "error" not in st:
            st["dl_s"] = round(time.time() - t); hit = {x[0] for x in blastx(fa, "data/hunt/near", f"{TMP}/{acc}.1", "-e", "1e-6", "-k", "1")}; st["near"] = len(hit); seq = {}
            if hit:
                nm = None
                for l in open(fa):
                    if l[0] == ">": nm = l[1:].strip()
                    elif nm in hit: seq[nm] = l.strip()
                with open(fa, "w", newline="\n") as f: f.writelines(f">{n}\n{s}\n" for n, s in seq.items())
                B = defaultdict(dict)
                for q, s, pid, ln, ev, bits, qs, qe, ss, se in blastx(fa, "data/hunt/panel", f"{TMP}/{acc}.2", "-e", "1e-5", "-k", "0", "--very-sensitive"):
                    c, tip, g, _ = s.split("|"); v = B[q, g].get(c)
                    if v is None or float(bits) > v[0]: B[q, g][c] = (float(bits), float(pid), int(ln), tip)
                keep = set(); st["inner"] = 0
                with open(f"{OUT}/{acc}.tsv", "w", newline="\n") as f:
                    for (q, g), v in sorted(B.items()):
                        z = lambda c: v.get(c, (0, 0, 0, "-"))
                        if max(z("SP")[0], z("FL")[0]) > z("RF")[0]:
                            keep.add(q); st["inner"] += z("SP")[0] > max(z("FL")[0], z("RF")[0])
                            f.write("\t".join(map(str, [q, len(seq[q]), g, *z("SP"), *z("FL"), *z("RF")])) + "\n")
                with open(f"{OUT}/{acc}.fa", "w", newline="\n") as f: f.writelines(f">{q}\n{seq[q]}\n" for q in sorted(keep))
                st["related"] = len(keep)
        st["s"] = round(time.time() - t); json.dump(st, open(f"{OUT}/{acc}.done", "w")); print(json.dumps(st), flush=True)
    except Exception as e: print("FAILED", acc, repr(e)[:300], flush=True)
    finally:
        for x in (fa, f"{TMP}/{acc}.1", f"{TMP}/{acc}.2"):
            if os.path.exists(x): os.remove(x)


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True); os.makedirs(TMP, exist_ok=True)
    L = [l.split()[0] for l in open(sys.argv[1]) if l.strip()]
    with ThreadPoolExecutor(int(sys.argv[2]) if len(sys.argv) > 2 else 6) as ex: list(ex.map(one, L))
