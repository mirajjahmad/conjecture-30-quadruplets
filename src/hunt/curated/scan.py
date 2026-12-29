"""Search already-assembled FASTA files (local path or URL, .gz/.zst/plain, DNA or protein) with the same rule as src/hunt/screen.py.
usage: python src/hunt/curated/scan.py SOURCE LIST.tsv [DOWNLOAD_WORKERS] [THREADS_PER_SEARCH]     LIST: id <tab> url-or-path <tab> nt|aa
Downloads are streamed and only hits kept. Out: data/hunt/curated/scan/SOURCE/{id}.tsv (every contig x gene with a near hit), .fa, .done
Each file gets spike-ins: 4 Florida contigs (CTRL, must be found) and the same reversed, not complemented (NEG, must not be found)."""
import gzip, io, json, os, re, subprocess, sys, tarfile, threading, time, urllib.request, urllib.error, zipfile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import zstandard
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..")); os.chdir(ROOT)
DMND = os.path.abspath("data/logan/tools/diamond/diamond.exe"); BASE = "data/hunt/curated"; TMP = BASE + "/tmp"
FIRST = os.environ.get("FIRST", "--mid-sensitive -c1 -b0.3").split()
SEM = threading.Semaphore(int(os.environ.get("NSEARCH", "2")))  # searches at a time; downloads run in parallel
NEAR = os.environ.get("NEAR", "data/hunt/near"); CT = ("SRR24919644_806", "SRR24919644_1548", "SRR24919644_4646", "SRR24919647_1509")
def fa(path):
    h, s = None, []
    for l in open(path):
        if l[0] == ">":
            if h: yield h, "".join(s)
            h, s = l[1:].split()[0], []
        else: s.append(l.strip())
    if h: yield h, "".join(s)
def spikes(kind):
    if kind == "nt": x = [(h, s) for h, s in fa("data/q2/relatives.fa") if h in CT]
    else: x = [(h.replace("|", "_"), s) for h, s in fa("data/hunt/near.faa") if h.startswith("FL|") and "|cox" in h or h.startswith("FL|c4646|cob")]
    return [("CTRL_" + h, s) for h, s in x] + [("NEG_" + h, s[::-1]) for h, s in x]
def raw(src):
    r = open(src, "rb") if os.path.exists(src) else urllib.request.urlopen(urllib.request.Request(src, headers={"User-Agent": "python-urllib"}), timeout=180)
    return io.BufferedReader(r, 1 << 20)
def fits(f, kind):
    """Is this archive member of the wanted type? Judged by its first sequence lines."""
    x = b"".join(l for l in f.peek(20000)[:20000].split(b"\n")[:-1] if l[:1] != b">").upper()
    return bool(x) and (sum(x.count(c) for c in (b"A", b"C", b"G", b"T", b"N", b"U")) > .9 * len(x)) == (kind == "nt")
def lines(src, kind):
    """FASTA lines from plain, gzip, zstd, tar(.gz) or zip; members of an archive get their file name as a prefix."""
    r = raw(src); m = r.peek(4)[:4]
    if m[:2] == b"PK":
        if not os.path.exists(src): raise RuntimeError("zip must be local")
        with zipfile.ZipFile(src) as z:
            for n in z.namelist():
                if re.search(FAX, n):
                    f = plain(io.BufferedReader(z.open(n), 1 << 16))
                    if fits(f, kind): yield from tag(n, f)
        return
    x = plain(r)
    if x.peek(262)[257:262] == b"ustar" or src.split("?")[0].endswith((".tar.gz", ".tgz", ".tar")) or "tar.gz" in src:
        with tarfile.open(fileobj=x, mode="r|") as t:
            for e in t:
                if e.isfile() and re.search(FAX, e.name) and not os.path.basename(e.name).startswith("._"):
                    f = plain(io.BufferedReader(t.extractfile(e), 1 << 16))
                    if fits(f, kind): yield from tag(e.name, f)
        return
    if x.peek(1)[:1] != b">": raise RuntimeError("not FASTA: %r" % x.peek(80)[:80])
    yield from x
FAX = r"(?i)\.(fa|fasta|fna|faa|fas|pep|contigs|scaffolds|fsa)(\.gz)?$"
def tag(n, f):
    b = re.sub(r"[^\w.\-]", "_", os.path.basename(n)).encode()
    for l in f: yield b">" + b + b"|" + l[1:] if l[:1] == b">" else l
def plain(r):
    m = r.peek(4)[:4]
    if m[:2] == b"\x1f\x8b": return io.BufferedReader(gzip.GzipFile(fileobj=r), 1 << 22)
    if m == b"\x28\xb5\x2f\xfd": return io.BufferedReader(zstandard.ZstdDecompressor().stream_reader(r, read_across_frames=True), 1 << 22)
    return r
CHUNK = int(float(os.environ.get("CHUNK_GB", "0.3")) * 1e9)
def pull(src, path, kind, st):
    """Write chunks of up to CHUNK letters; yield after each. Long sequences are cut into 200 kb pieces overlapping by 5 kb (id:offset)."""
    st.update(n=0, kept=0, size=0); lo = int(os.environ.get("MINLEN", "200")) if kind == "nt" else 50; o = open(path, "wb"); c = 0
    def put(h, q):
        nonlocal c
        st["n"] += 1
        if len(q) < lo: return
        st["kept"] += 1; st["size"] += len(q); c += len(q); h = h[1:].split(None, 1)[0] if len(h) > 1 and not h[1:2].isspace() else b"x"; h = re.sub(rb"[^\w.\-|:]", b"_", h)[:160]
        if kind == "nt" and len(q) > 250_000:
            for i in range(0, len(q), 195_000): o.write(b">%s:%d\n%s\n" % (h, i, q[i:i + 200_000]))
        else: o.write(b">" + h + b"\n" + q + b"\n")
    def end():
        for h, q in spikes(kind): o.write(f">{h}\n{q}\n".encode())
        o.close()
    h, s = None, []
    for l in lines(src, kind):
        if l[:1] == b">":
            if h: put(h, b"".join(s))
            h, s = l.rstrip(), []
            if c > CHUNK: end(); yield; o = open(path, "wb"); c = 0
        else: s.append(l.strip())
    if h: put(h, b"".join(s))
    end(); yield
def dm(q, db, out, kind, th, *a):
    r = subprocess.run([DMND, "blastx" if kind == "nt" else "blastp", "-q", q, "-d", db, "-o", out, *(["--query-gencode", "4"] if kind == "nt" else []), "--masking", "0", "--comp-based-stats", "0", "-p", str(th),
                        "--quiet", "--tmpdir", TMP, "-f", "6", "qseqid", "sseqid", "pident", "length", "evalue", "bitscore", "qstart", "qend", "sstart", "send", *a], capture_output=True, text=True)
    if r.returncode: raise RuntimeError(r.stderr[-400:])
    return (l.rstrip("\n").split("\t") for l in open(out))
MINI = BASE + "/mini"
def mini():
    if os.path.exists(MINI + ".dmnd"): return
    P = list(fa("data/hunt/panel.faa")); ids = sorted({h.split("|")[1] for h, _ in P if h[:2] == "RF"}); pick = set(ids[::11])
    with open(MINI + ".faa", "w", newline="\n") as f: f.writelines(f">{h}\n{s}\n" for h, s in P if h[:2] != "RF" or h.split("|")[1] in pick)
    subprocess.run([DMND, "makedb", "--in", MINI + ".faa", "-d", MINI, "--quiet"], check=True)
def compare(p, kind, th, seq, db):
    B = defaultdict(dict)
    with open(p + ".2q", "w", newline="\n") as f: f.writelines(f">{n}\n{s}\n" for n, s in seq.items())
    for q, s, pid, ln, ev, bits, qs, qe, ss, se in dm(p + ".2q", db, p + ".2", kind, th, "-e", "1e-5", "-k", "0", "--very-sensitive", "-b0.3"):
        c, tip, g, _ = s.split("|"); v = B[q, g].get(c)
        if v is None or float(bits) > v[0]: B[q, g][c] = (float(bits), float(pid), int(ln), tip)
    return B
def search(p, kind, th, st, T, F):
    hit = {x[0] for x in dm(p + ".fa", NEAR, p + ".1", kind, th, "-e", "1e-6", "-k", "1", *FIRST)}; seq = {}
    with open(p + ".fa") as f:
        nm = None
        for l in f:
            if l[0] == ">": nm = l[1:].strip()
            elif nm in hit: seq[nm] = l.strip()
    ct = {h for h in hit if h.startswith("CTRL_")}; st["ctrl"] = min(st.get("ctrl", 99), len(ct)); st["neg"] = st.get("neg", 0) + sum(h.startswith("NEG_") for h in hit); st["chunks"] = st.get("chunks", 0) + 1
    if not seq: return
    # Two passes: near proteins + ~100 reference genomes, then the full panel only for contigs still ahead of those references.
    # A subset can only lower the RF score, so nothing that would win against the full panel is lost.
    B = compare(p, kind, th, seq, MINI); w = {q for (q, g), v in B.items() if max(v.get("SP", (0,))[0], v.get("FL", (0,))[0]) > v.get("RF", (0,))[0]}
    if w:
        for k, v in compare(p, kind, th, {q: seq[q] for q in w}, "data/hunt/panel").items(): B[k] = v
    z = lambda v, c: v.get(c, (0, 0, 0, "-")); st["near"] += len([h for h in hit if h[:4] not in ("CTRL", "NEG_")]); rel = set(); inner = set()
    for (q, g), v in sorted(B.items()):
        a, b, c = z(v, "SP"), z(v, "FL"), z(v, "RF")
        if q.startswith(("CTRL_", "NEG_")): continue
        if max(a[0], b[0]) > c[0]: rel.add(q)
        if a[0] > max(b[0], c[0]): inner.add(q)
        T.write("\t".join(map(str, [q, len(seq[q]), g, *a, *b, *c])) + "\n")
    F.writelines(f">{q}\n{seq[q]}\n" for q in sorted(rel)); st["related"] += len(rel); st["inner"] += len(inner)
def one(src, i, url, kind, th):
    D = f"{BASE}/scan/{src}"; os.makedirs(D, exist_ok=True); k = re.sub(r"[^\w.\-]", "_", i)
    if os.path.exists(f"{D}/{k}.done"): return
    p = f"{TMP}/{src}.{k}"
    for a in range(4):
        t = time.time(); st = {"src": src, "id": i, "kind": kind, "near": 0, "related": 0, "inner": 0}
        try:
            with open(f"{D}/{k}.tsv", "w", newline="\n") as T, open(f"{D}/{k}.fa", "w", newline="\n") as F:
                for _ in pull(url, p + ".fa", kind, st):
                    with SEM: search(p, kind, th, st, T, F)
            st["ctrl_n"] = len(spikes(kind)) // 2; st["s"] = round(time.time() - t); json.dump(st, open(f"{D}/{k}.done", "w")); print(json.dumps(st), flush=True); break
        except Exception as e:
            if getattr(e, "code", 0) in (403, 404) or a == 3 or isinstance(e, RuntimeError):
                print("FAILED", src, i, url, repr(e)[:300], flush=True)
                for x in (".tsv", ".fa"):
                    if os.path.exists(f"{D}/{k}{x}"): os.remove(f"{D}/{k}{x}")
                with open(f"{BASE}/scan/{src}.failed.tsv", "a") as f: f.write(f"{i}\t{url}\t{repr(e)[:200]}\n")
                break
            time.sleep(10 * (a + 1))
        finally:
            for x in (".fa", ".1", ".2", ".2q"):
                try: os.remove(p + x)
                except OSError: pass
if __name__ == "__main__":
    os.makedirs(TMP, exist_ok=True); mini(); src = sys.argv[1]; L = [l.rstrip("\n").split("\t") for l in open(sys.argv[2]) if l.strip()]
    w = int(sys.argv[3]) if len(sys.argv) > 3 else 1; th = int(sys.argv[4]) if len(sys.argv) > 4 else 6
    with ThreadPoolExecutor(w) as ex: list(ex.map(lambda x: one(src, x[0], x[1], x[2] if len(x) > 2 else "nt", th), L))
