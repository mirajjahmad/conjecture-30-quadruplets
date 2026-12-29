"""Is a partial k-mer hit the same organism at low depth, or a different relative? For each run: stream its Logan contigs (>= 100 nt),
keep those with a DIAMOND blastx hit (code 4, E <= 1e-5) to data/hunt/near, then mmseqs nucleotide search v all known lineage contigs.
usage: identity.py ACC [...]   Output: data/hunt/kmer/identity/ACC.fa, ACC.m8 ; summary printed and appended to identity/summary.tsv"""
import io, os, shutil, subprocess, sys, time, urllib.request, urllib.error
from collections import defaultdict
sys.path.insert(0, os.path.dirname(__file__))
from queries import fasta
import zstandard
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..")); os.chdir(ROOT)
D = "data/hunt/kmer/identity"; DM = os.path.abspath("data/logan/tools/diamond/diamond.exe")
MM = next(os.path.abspath(os.path.join(r, f)) for r, _, fs in os.walk("data/logan/tools/mmseqs") for f in fs if f in ("mmseqs.exe", "mmseqs.bat", "mmseqs"))


def ref():
    from branchwater import lineages
    p = f"{D}/ref.fa"
    with open(p, "w", newline="\n") as f:
        for l, S in lineages().items():
            if l != "scramble": f.writelines(f">{l}|{i}\n{s}\n" for i, s in enumerate(S))
    return p


def one(acc, R):
    t = time.time(); tmp = f"{D}/{acc}.tmp.fa"; n = 0
    with urllib.request.urlopen(f"https://logan-pub.s3.amazonaws.com/c/{acc}/{acc}.contigs.fa.zst", timeout=120) as r, open(tmp, "wb") as o:
        h, s = None, []
        for l in io.BufferedReader(zstandard.ZstdDecompressor().stream_reader(r, read_across_frames=True), 1 << 22):
            if l[:1] == b">":
                if h:
                    q = b"".join(s)
                    if len(q) >= 100: o.write(h + b"\n" + q + b"\n"); n += 1
                h, s = l.split(None, 1)[0], []
            else: s.append(l.strip())
        q = b"".join(s)
        if h and len(q) >= 100: o.write(h + b"\n" + q + b"\n"); n += 1
    subprocess.run([DM, "blastx", "-q", tmp, "-d", "data/hunt/near", "-o", f"{D}/{acc}.dx", "--query-gencode", "4", "--masking", "0", "-p", "4", "--quiet", "-k", "1", "-e", "1e-5", "-f", "6", "qseqid"], check=True)
    keep = set(open(f"{D}/{acc}.dx").read().split()); nm = None
    with open(f"{D}/{acc}.fa", "w", newline="\n") as f:
        for l in open(tmp):
            if l[0] == ">": nm = l[1:].strip()
            elif nm in keep: f.write(f">{nm}\n{l}")
    os.remove(tmp); os.remove(f"{D}/{acc}.dx"); w = f"{D}/tmp_{acc}"
    if keep: subprocess.run([MM, "easy-search", f"{D}/{acc}.fa", R, f"{D}/{acc}.m8", w, "--search-type", "3", "--threads", "4", "-v", "1", "-s", "7.5", "-e", "1e-5",
                    "--format-output", "query,target,fident,alnlen,qlen,qstart,qend,tstart,tend,evalue,bits"], check=True)
    else: open(f"{D}/{acc}.m8", "w").close()
    shutil.rmtree(w, ignore_errors=True); B = {}
    for l in open(f"{D}/{acc}.m8"):
        x = l.rstrip().split("\t")
        if x[0] not in B or float(x[10]) > float(B[x[0]][10]): B[x[0]] = x
    L = defaultdict(list)
    for x in B.values(): L[x[1].split("|")[0]].append(x)
    for lin, v in sorted(L.items()):  # each contig counted once, for its best lineage
        al = sum(int(x[3]) for x in v); idn = sum(float(x[2]) * int(x[3]) for x in v) / al; top = max(v, key=lambda x: int(x[3]))
        row = [acc, n, len(keep), lin, len(v), al, f"{idn:.4f}", sum(float(x[2]) >= .98 for x in v), sum(.85 <= float(x[2]) < .98 for x in v), sum(float(x[2]) < .85 for x in v), f"{top[0]}:{top[3]}nt:{float(top[2]):.3f}", round(time.time() - t)]
        print(*row, sep="\t", flush=True); open(f"{D}/summary.tsv", "a", newline="\n").write("\t".join(map(str, row)) + "\n")
    if not L: print(acc, n, len(keep), "no nucleotide match", flush=True)


if __name__ == "__main__":
    os.makedirs(D, exist_ok=True); R = ref()
    if not os.path.exists(f"{D}/summary.tsv"): open(f"{D}/summary.tsv", "w", newline="\n").write("run\tcontigs100\tprotein_hits\tlineage\tcontigs\taligned_nt\tmean_identity\tn_ge98\tn_85_98\tn_lt85\tlongest\tseconds\n")
    for a in sys.argv[1:]:
        try: one(a, R)
        except urllib.error.HTTPError as e: print(a, "HTTP", e.code)
        except Exception as e: print(a, "FAILED", repr(e)[:400])
