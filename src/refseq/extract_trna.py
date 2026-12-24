"""Stage 1: stream the RefSeq mitochondrion GenBank flat file -> JSONL of tRNA features.

Usage (from the repo root):
  .venv/Scripts/python.exe src/refseq/extract_trna.py

One JSON object per GenBank record, with every annotated tRNA feature. Records are
parsed one at a time, so memory use is bounded by the largest single genome.
"""
import argparse
import gzip
import json
import os
import re
import sys
import time

from Bio import SeqIO
from Bio.Seq import UndefinedSequenceError

FLANK = 15
POS_RE = re.compile(r"pos:(.+?),aa:", re.S)
SEQ_RE = re.compile(r"seq:([a-zA-Z]+)")
AA_RE = re.compile(r"aa:([A-Za-z]+)")


def location_positions(loc):
    """0-based genomic positions of a feature in transcript (5'->3') order."""
    out = []
    for part in loc.parts:
        rng = range(int(part.start), int(part.end))
        out.extend(reversed(rng) if part.strand == -1 else rng)
    return out


def parse_anticodon(raw, loc):
    """Return dict(seq, aa, idx, raw); idx = 0-based index of base 34 in the spliced tRNA."""
    raw1 = re.sub(r"\s+", "", raw)
    seq = SEQ_RE.search(raw1)
    aa = AA_RE.search(raw1)
    pos = POS_RE.search(raw1)
    idx = None
    if pos:
        spans = [(int(a) - 1, int(b or a)) for a, b in re.findall(r"(\d+)(?:\.\.(\d+))?", pos.group(1))]
        want = sorted(p for a, b in spans for p in range(a, b))
        order = location_positions(loc)
        where = {p: i for i, p in enumerate(order)}
        got = sorted(where[p] for p in want if p in where)
        if len(got) == 3 and got[2] - got[0] == 2:
            idx = got[0]
    return {
        "seq": seq.group(1).upper().replace("U", "T") if seq else None,
        "aa": aa.group(1) if aa else None,
        "idx": idx,
        "raw": raw1,
    }


def flanks(rec, loc, n=FLANK):
    """n bases of genomic sequence either side of the feature, in feature orientation."""
    s, e = int(loc.start), int(loc.end)
    if isinstance(getattr(loc, "parts", None), list) and len(loc.parts) > 1:
        return "", ""  # spliced or origin-spanning: flanks are not simply contiguous
    left, right = rec.seq[max(0, s - n):s], rec.seq[e:e + n]
    if loc.strand == -1:
        left, right = right.reverse_complement(), left.reverse_complement()
    return str(left).upper(), str(right).upper()


def record_row(rec, seq_source="inline"):
    tables, trnas, n_cds = set(), [], 0
    for f in rec.features:
        if f.type == "CDS":
            n_cds += 1
            tables.add(int(f.qualifiers.get("transl_table", ["1"])[0]))
        elif f.type == "tRNA":
            q = f.qualifiers
            try:
                seq = str(f.extract(rec.seq)).upper()
                up, down = flanks(rec, f.location)
            except (UndefinedSequenceError, ValueError, TypeError) as exc:
                print(f"no sequence {rec.id} {f.location}: {exc}", file=sys.stderr)
                seq, up, down = None, "", ""
            trnas.append({
                "product": "; ".join(q.get("product", [])),
                "gene": "; ".join(q.get("gene", [])),
                "note": "; ".join(q.get("note", [])),
                "location": str(f.location),
                "n_parts": len(f.location.parts),
                "partial": "<" in str(f.location) or ">" in str(f.location),
                "pseudo": "pseudo" in q or "pseudogene" in q,
                "seq": seq, "up": up, "down": down,
                "anticodon": parse_anticodon(q["anticodon"][0], f.location) if "anticodon" in q else None,
            })
    a = rec.annotations
    return {
        "accession": rec.id, "organism": a.get("organism", ""), "lineage": a.get("taxonomy", []),
        "date": a.get("date", ""), "length": len(rec.seq), "topology": a.get("topology", ""),
        "description": rec.description, "seq_source": seq_source, "transl_tables": sorted(tables), "n_cds": n_cds, "trnas": trnas,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gbff", default="data/refseq/mitochondrion.1.genomic.gbff.gz")
    ap.add_argument("--out", default="data/refseq/trna_features.jsonl")
    a = ap.parse_args()
    # Records that ship without inline sequence (see fetch_missing.py).
    missing = {}
    if os.path.exists("data/refseq/missing.fa"):
        missing = {r.id: r.seq for r in SeqIO.parse(open("data/refseq/missing.fa", encoding="utf-8"), "fasta")}
    t0, n = time.time(), 0
    with gzip.open(a.gbff, "rt", encoding="utf-8", errors="replace") as fh, \
            open(a.out, "w", encoding="utf-8", newline="\n") as out:
        for rec in SeqIO.parse(fh, "genbank"):
            if rec.id in missing:
                if len(missing[rec.id]) != len(rec.seq):
                    raise SystemExit(f"length mismatch for {rec.id}")
                rec.seq = missing[rec.id]
            out.write(json.dumps(record_row(rec, "efetch" if rec.id in missing else "inline")) + "\n")
            n += 1
            if n % 2000 == 0:
                print(f"{n} records, {time.time() - t0:.0f}s", flush=True)
    print(f"DONE {n} records, {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
