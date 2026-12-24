"""Streaming reader for Logan contig .zst files, with ka (k-mer depth) and graph links."""
import io, re
import zstandard

RAW = "data/logan/raw"
_L = re.compile(r"L:([+-]):(\d+):([+-])")


def stream(acc):
    """yield (index:int, ka:float, links:[(own_strand, other_index, other_strand)], seq)"""
    with open(f"{RAW}/{acc}.contigs.fa.zst", "rb") as fh:
        txt = io.TextIOWrapper(io.BufferedReader(
            zstandard.ZstdDecompressor().stream_reader(fh, read_across_frames=True), 1 << 20))
        head, seq = None, []
        for line in txt:
            if line[0] == ">":
                if head: yield parse(head, seq)
                head, seq = line, []
            else:
                seq.append(line.strip())
        if head: yield parse(head, seq)


def parse(head, seq):
    p = head[1:].split(None, 2)
    idx = int(p[0].rsplit("_", 1)[1])
    ka = next((float(x[5:]) for x in p[1:2] if x.startswith("ka:f:")), float("nan"))
    links = [(a, int(b), c) for a, b, c in _L.findall(p[2])] if len(p) > 2 else []
    return idx, ka, links, "".join(seq)


def revcomp(s):
    return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def gc(s):
    return 100 * (s.count("G") + s.count("C")) / max(1, len(s))
