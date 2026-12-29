"""Branchwater query (k=21, scaled=1000 sourmash signature, DNA) for each lineage's joined mitochondrial contigs.
usage: branchwater.py   Output: data/hunt/kmer/branchwater/LINEAGE.csv, sketch.tsv
Documented API (https://branchwater.sourmash.bio/faq): POST a gzipped sketch to branchwater-api.sourmash.bio/search; index = SRA metagenomes to 2024-11-28.
One 1/1000 sketch hash per ~1 kb: a 20 kb query has ~20 hashes, so containment moves in steps of ~0.05."""
import gzip, hashlib, json, os, random, sys, time, urllib.request, urllib.error
sys.path.insert(0, os.path.dirname(__file__))
from queries import fasta
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..")); os.chdir(ROOT)
D = "data/hunt/kmer/branchwater"; K = 21; MAXH = round(2 ** 64 / 1000); M = 2 ** 64 - 1


def murmur(b, seed=42):
    """MurmurHash3 x64 128, first 64 bits."""
    r = lambda x, n: ((x << n) | (x >> (64 - n))) & M
    def fm(k):
        k ^= k >> 33; k = k * 0xff51afd7ed558ccd & M; k ^= k >> 33; k = k * 0xc4ceb9fe1a85ec53 & M; return k ^ k >> 33
    c1, c2 = 0x87c37b91114253d5, 0x4cf5ad432745937f; h1 = h2 = seed; n = len(b); e = n // 16 * 16
    for i in range(0, e, 16):
        k1 = int.from_bytes(b[i:i + 8], "little"); k2 = int.from_bytes(b[i + 8:i + 16], "little")
        h1 ^= r(k1 * c1 & M, 31) * c2 & M; h1 = ((r(h1, 27) + h2) * 5 + 0x52dce729) & M
        h2 ^= r(k2 * c2 & M, 33) * c1 & M; h2 = ((r(h2, 31) + h1) * 5 + 0x38495ab5) & M
    t = b[e:]; k1 = int.from_bytes(t[:8], "little"); k2 = int.from_bytes(t[8:], "little")
    if k2: h2 ^= r(k2 * c2 & M, 33) * c1 & M
    if k1: h1 ^= r(k1 * c1 & M, 31) * c2 & M
    h1 ^= n; h2 ^= n; h1 = (h1 + h2) & M; h2 = (h2 + h1) & M; h1 = fm(h1); h2 = fm(h2); return (h1 + h2) & M


assert murmur(b"ACG") == 1731421407650554201  # value in sourmash's own test-suite


def sketch(seqs):
    c = str.maketrans("ACGT", "TGCA"); H = set()
    for s in seqs:
        for i in range(len(s) - K + 1):
            k = s[i:i + K]
            if set(k) <= set("ACGT"):
                h = murmur(min(k, k.translate(c)[::-1]).encode())
                if h <= MAXH: H.add(h)
    return sorted(H)


def sig(name, H):
    m = hashlib.md5((str(K) + "".join(map(str, H))).encode()).hexdigest()
    return [{"class": "sourmash_signature", "email": "", "hash_function": "0.murmur64", "filename": name, "name": name, "license": "CC0", "version": 0.4,
             "signatures": [{"num": 0, "ksize": K, "seed": 42, "max_hash": MAXH, "mins": H, "md5sum": m, "molecule": "DNA"}]}]


def lineages():
    s1 = fasta("data/species1_mito_contigs.fa"); R = fasta("data/q2/relatives.fa")
    Q = {"species1": [v for k, v in s1.items() if k.startswith("ERR13828567_")],
         "species2": list(fasta("data/SRR12108688_276365.fa").values()) + list(fasta("results/ws-c-2026-12-24-species2-extra-contigs.fa").values()),
         "relA": list(fasta("data/q2/relative_a_joined.fa").values()) + [R["SRR24919644_806"], R["SRR24919643_208"]],
         "c1548": [R["SRR24919644_1548"]], "c4646": [R["SRR24919644_4646"]], "c1509": [R["SRR24919647_1509"]]}
    rnd = random.Random(30); Q["scramble"] = ["".join(rnd.sample(s, len(s))) for s in Q["species2"]]
    return Q


if __name__ == "__main__":
    os.makedirs(D, exist_ok=True); T = []
    for n, S in lineages().items():
        H = sketch(S); T.append((n, len(S), sum(map(len, S)), len(H)))
        if not H: print(n, "no sketch hashes, skipped"); continue
        p = gzip.compress(json.dumps(sig(n, H)).encode())
        try:
            t = time.time(); r = urllib.request.Request("https://branchwater-api.sourmash.bio/search", p, {"Content-Type": "application/octet-stream", "User-Agent": "Mozilla/5.0 (research script)"})
            b = urllib.request.urlopen(r, timeout=400).read().decode(); open(f"{D}/{n}.csv", "w", encoding="utf-8").write(b)
            print(n, T[-1], f"{time.time() - t:.0f}s", len(b), b[:200].replace("\n", " "), flush=True)
        except urllib.error.HTTPError as e: print(n, "HTTP", e.code, e.read()[:300], flush=True)
        except Exception as e: print(n, "FAILED", repr(e)[:300], flush=True)
        time.sleep(5)
    open(f"{D}/sketch.tsv", "w", newline="\n").write("lineage\tcontigs\tnt\thashes\n" + "".join("\t".join(map(str, x)) + "\n" for x in T))
