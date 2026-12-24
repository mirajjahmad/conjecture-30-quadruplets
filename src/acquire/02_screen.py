"""WS-C step 2: stream Logan contigs, search six-frame ORFs (table 4) vs mito proteins.

usage: python src/acquire/02_screen.py ACC [ACC ...]
Contigs are streamed out of the .zst in ~300 MB chunks; each chunk is searched with
MMseqs2 (via mmseqs.bat) and deleted. No contig-length filter is applied by us; MMseqs2
only considers stop-to-stop ORFs >= 20 codons.
Two stages, because contigs-as-query took >10 min for one chunk:
  1. proteins (query) vs translated contigs (target), E <= 1000 -> permissive shortlist
  2. shortlisted contigs (query) vs the 40 proteins (target), -s 7.5
All reported E-values are from stage 2, so they do not depend on chunk or run size.
Outputs (data/logan/screen/): ACC.hits.tsv (all HSPs with E<=1), ACC.stats.json,
ACC.candidates.fa (contigs with any HSP E<1e-5).
"""
import io, json, os, shutil, subprocess, sys, time
import zstandard

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
os.chdir(ROOT)
LOGAN, RAW, OUT = "data/logan", "data/logan/raw", "data/logan/screen"
REF = "data/reference_phytophthora_mito.faa"
MM = os.path.join(ROOT, "data", "logan", "tools", "mmseqs")
CHUNK = 300_000_000
EVAL = 1e-5
COLS = "query,target,evalue,bits,pident,alnlen,qstart,qend,qlen,tstart,tend,tlen"


def mmseqs(*args):
    env = dict(os.environ)
    env["PATH"] = os.path.join(MM, "bin") + os.pathsep + env["PATH"]
    r = subprocess.run([os.path.join(MM, "mmseqs.bat"), *args], env=env,
                       capture_output=True, text=True, errors="replace")
    if r.returncode:
        sys.exit("mmseqs failed: %s\n%s\n%s" % (args, r.stdout[-3000:], r.stderr[-3000:]))


def search(fasta, out, tmp):
    mmseqs("easy-search", fasta, REF, out, tmp, "--translation-table", "4",
           "--min-length", "20", "--orf-start-mode", "1", "-s", "7.5", "-e", "1",
           "--max-seqs", "300", "--format-output", COLS, "-v", "1")
    shutil.rmtree(tmp, ignore_errors=True)


def shortlist(fasta, out, tmp):
    mmseqs("easy-search", REF, fasta, out, tmp, "--translation-table", "4",
           "--min-length", "20", "--orf-start-mode", "1", "-s", "7.5", "-e", "1000",
           "--max-seqs", "200000", "--format-output", "query,target,evalue,bits", "-v", "1")
    shutil.rmtree(tmp, ignore_errors=True)
    with open(out) as f:
        return {l.split("\t")[1] for l in f}


def records(path):
    with open(path, "rb") as fh:
        txt = io.TextIOWrapper(io.BufferedReader(
            zstandard.ZstdDecompressor().stream_reader(fh, read_across_frames=True), 1 << 20))
        name, seq = None, []
        for line in txt:
            if line[0] == ">":
                if name:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
        if name:
            yield name, "".join(seq)


def flush(acc, i, buf, hits, cand):
    fa, out = f"{OUT}/{acc}.chunk.fa", f"{OUT}/{acc}.chunk.tsv"
    with open(fa, "w", newline="\n") as f:
        f.writelines(f">{n}\n{s}\n" for n, s in buf)
    keep = shortlist(fa, out, f"{OUT}/tmp_{acc}")
    with open(fa, "w", newline="\n") as f:
        f.writelines(f">{n}\n{s}\n" for n, s in buf if n in keep)
    search(fa, out, f"{OUT}/tmp_{acc}")
    good = set()
    with open(out) as f:
        for line in f:
            hits.write(line)
            p = line.split("\t")
            if float(p[2]) < EVAL:
                good.add(p[0])
    for n, s in buf:
        if n in good:
            cand.write(f">{n}\n{s}\n")
    os.remove(fa); os.remove(out)
    print(f"  {acc} chunk {i}: {len(buf)} contigs, {len(keep)} shortlisted, {len(good)} candidates", flush=True)
    return len(good)


def main(acc):
    os.makedirs(OUT, exist_ok=True)
    t0, n, bp, ncand, lens = time.time(), 0, 0, 0, {"ge1kb": 0, "ge5kb": 0, "max": 0}
    with open(f"{OUT}/{acc}.hits.tsv", "w", newline="\n") as hits, \
         open(f"{OUT}/{acc}.candidates.fa", "w", newline="\n") as cand:
        buf, size, i = [], 0, 0
        for name, s in records(f"{RAW}/{acc}.contigs.fa.zst"):
            n += 1; bp += len(s); size += len(s)
            lens["ge1kb"] += len(s) >= 1000; lens["ge5kb"] += len(s) >= 5000
            lens["max"] = max(lens["max"], len(s))
            buf.append((name, s))
            if size >= CHUNK:
                ncand += flush(acc, i, buf, hits, cand); buf, size, i = [], 0, i + 1
        if buf:
            ncand += flush(acc, i, buf, hits, cand)
    st = dict(accession=acc, contigs=n, bases=bp, candidates=ncand, evalue_cutoff=EVAL,
              seconds=round(time.time() - t0), **lens)
    json.dump(st, open(f"{OUT}/{acc}.stats.json", "w"), indent=1)
    print(st, flush=True)


if __name__ == "__main__":
    for a in sys.argv[1:]:
        main(a)
