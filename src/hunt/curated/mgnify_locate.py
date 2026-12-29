"""Find which assembly contigs hold given MGnify proteins (MGYP...), by partial remote reads of the 509 GB Parquet table.
Run with data/hunt/curated/venv (pyarrow). usage: mgnify_locate.py OUT.tsv MGYP...   The 152 MB footer is cached."""
import io, os, sys, time, urllib.request
import pyarrow.parquet as pq
U = "https://ftp.ebi.ac.uk/pub/databases/metagenomics/peptide_database/current_release/mgy_proteins_metadata.parquet"
C = "data/hunt/curated/meta/mgy_footer.bin"
def rng(a, b):
    for k in range(6):
        try:
            d = urllib.request.urlopen(urllib.request.Request(U, headers={"Range": f"bytes={a}-{b - 1}", "User-Agent": "python-urllib"}), timeout=300).read()
            if len(d) == b - a: return d
        except OSError as e: print("retry", e, flush=True)
        time.sleep(5 * (k + 1))
    raise OSError("range failed")
SIZE = int(urllib.request.urlopen(urllib.request.Request(U, method="HEAD"), timeout=60).headers["Content-Length"])
class F(io.RawIOBase):
    p = 0; n = 0
    def readable(self): return True
    def seekable(self): return True
    def tell(self): return self.p
    def seek(self, o, w=0): self.p = o if w == 0 else self.p + o if w == 1 else SIZE + o; return self.p
    def read(self, k=-1):
        k = SIZE - self.p if k < 0 else min(k, SIZE - self.p); a = self.p; self.p += k; F.n += k
        if a >= SIZE - len(foot): return foot[a - SIZE + len(foot):][:k]
        return rng(a, a + k) if k else b""
if not os.path.exists(C):
    n = int.from_bytes(rng(SIZE - 8, SIZE - 4), "little") + 8; S = 1 << 23; open(C, "wb").write(b"".join(rng(x, min(x + S, SIZE)) for x in range(SIZE - n, SIZE, S)))
foot = open(C, "rb").read(); t = time.time(); f = pq.ParquetFile(F()); m = f.metadata; print(m.num_rows, "rows", m.num_row_groups, "groups", round(time.time() - t), "s", flush=True)
N = [m.row_group(0).column(i).path_in_schema for i in range(m.num_columns)]; k = N.index("protein_id"); ids = sorted(int(x[4:]) for x in sys.argv[2:])
G = [(g, [i for i in ids if s.min <= i <= s.max]) for g in range(m.num_row_groups) for s in [m.row_group(g).column(k).statistics] if s is not None]
G = [(g, i) for g, i in G if i]; print(len(G), "row groups may hold them;", "first ranges:", [(m.row_group(g).column(k).statistics.min, m.row_group(g).column(k).statistics.max, m.row_group(g).num_rows) for g, _ in G[:3]], "protein_id bytes", sum(m.row_group(g).column(k).total_compressed_size for g, _ in G), flush=True)
if len(G) > 60: sys.exit("too scattered")
want = [c for c in ("protein_id", "assembly_accession", "contig_id", "contig_name", "contig_length", "start_position", "end_position", "strand") if c in N]
with open(sys.argv[1], "w", newline="\n") as o:
    for g, i in G:
        c = f.read_row_group(g, columns=["protein_id"]).column(0).to_numpy(); hit = [j for j in range(0)] or __import__("numpy").isin(c, i).nonzero()[0]
        if len(hit):
            T = f.read_row_group(g, columns=want).take(hit).to_pylist()
            for r in T: l = "\t".join(str(r[w]) for w in want); o.write(l + "\n"); print(l, flush=True)
print("bytes read", F.n)
