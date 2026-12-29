"""Service control: does Branchwater have a minimum number of shared hashes? Query sketches of N hashes taken from the
Logan contigs of ACC (default SRR24919644) must return ACC itself; find the smallest N that does. Output: branchwater/floor.tsv"""
import gzip, io, json, os, sys, time, urllib.request
sys.path.insert(0, os.path.dirname(__file__))
import zstandard
from branchwater import D, K, sig, sketch
acc = sys.argv[1] if len(sys.argv) > 1 else "SRR24919644"
S, s, n = [], [], 0
with urllib.request.urlopen(f"https://logan-pub.s3.amazonaws.com/c/{acc}/{acc}.contigs.fa.zst", timeout=120) as r:
    for l in io.TextIOWrapper(zstandard.ZstdDecompressor().stream_reader(r, read_across_frames=True)):
        if l[0] == ">":
            q = "".join(s); s = []
            if len(q) >= 500: S.append(q); n += len(q)
            if n > 200000: break
        else: s.append(l.strip())
H = sketch(S); print(acc, len(S), "contigs", n, "nt", len(H), "hashes")
with open(f"{D}/floor.tsv", "w", newline="\n") as f:
    f.write("acc\thashes\thits\tcontainment_of_acc\n")
    for m in [x for x in (20, 40, 49, 50, 51, 60, 100, 150) if x <= len(H)]:
        r = urllib.request.Request("https://branchwater-api.sourmash.bio/search", gzip.compress(json.dumps(sig("floor", H[:m])).encode()), {"Content-Type": "application/octet-stream", "User-Agent": "Mozilla/5.0 (research script)"})
        L = [x.split(",") for x in urllib.request.urlopen(r, timeout=300).read().decode().split("\n")[1:] if x]
        row = [acc, m, len(L), dict((a, c) for a, c, *_ in L).get(acc, "-")]; print(*row, L[:4], flush=True); f.write("\t".join(map(str, row)) + "\n"); time.sleep(3)
