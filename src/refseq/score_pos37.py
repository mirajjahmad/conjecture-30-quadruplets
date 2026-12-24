"""Stage 2: anticodon + position 37 for every tRNA-Pro -> one row per RefSeq record.

Usage (repo root): .venv/Scripts/python.exe src/refseq/score_pos37.py
Writes results/ws-b-refseq_trna_pro_pos37.tsv (all records) and
data/refseq/trna_pro_features.jsonl (all tRNA-Pro features, used by report.py).
"""
import collections
import csv
import json
import re

from anticodon import infer, revcomp

IN = "data/refseq/trna_features.jsonl"
OUT = "results/ws-b-refseq_trna_pro_pos37.tsv"
FEATS = "data/refseq/trna_pro_features.jsonl"
MIN_LEN = 50  # shorter features cannot hold an anticodon arm plus acceptor stem
NOTE_AC = re.compile(r"anticod[oe][nm]\W*(?:is\W*)?([ACGTU]{3})\b|trn-?P\W*([ACGTU]GG)\b", re.I)
GENE_PRO = re.compile(r"trn-?P\W*[ACGTU]GG\b", re.I)

GROUPS = [  # first match in the lineage wins
    ("Labyrinthulomycetes", "Stramenopiles: labyrinthulids"), ("Labyrinthulea", "Stramenopiles: labyrinthulids"),
    ("Stramenopiles", "Stramenopiles"), ("Alveolata", "Alveolata"), ("Rhizaria", "Rhizaria"),
    ("Chordata", "Chordata"), ("Arthropoda", "Arthropoda"), ("Mollusca", "Mollusca"),
    ("Nematoda", "Nematoda"), ("Platyhelminthes", "Platyhelminthes"), ("Annelida", "Annelida"),
    ("Echinodermata", "Echinodermata"), ("Cnidaria", "Cnidaria"), ("Porifera", "Porifera"),
    ("Metazoa", "Other Metazoa"), ("Ascomycota", "Fungi: Ascomycota"), ("Basidiomycota", "Fungi: Basidiomycota"),
    ("Fungi", "Fungi: other"), ("Streptophyta", "Streptophyta (land plants + charophytes)"),
    ("Chlorophyta", "Chlorophyta"), ("Rhodophyta", "Rhodophyta"), ("Discoba", "Discoba"),
    ("Amoebozoa", "Amoebozoa"),
]


def group(lineage):
    for key, name in GROUPS:
        if key in lineage:
            return name
    return "Other/unclassified eukaryotes"


def is_pro(t):
    return t["product"] == "tRNA-Pro" or bool(GENE_PRO.search(t["gene"]))


def score_feature(t):
    s = t["seq"]
    d = dict(product=t["product"], gene=t["gene"], location=t["location"], partial=t["partial"], pseudo=t["pseudo"],
             seq=s, length=len(s or ""), explicit=(t["anticodon"] or {}).get("seq"), note_anticodon=None,
             status=None, method=None, anticodon=None, pos37=None, loop=None, stem=None,
             inferred_idx=None, inferred_confident=False, inferred37=None, explicit_idx=None, explicit37=None,
             revcomp37=None)
    m = NOTE_AC.search(t["note"] + " " + t["gene"])
    if m:
        d["note_anticodon"] = (m.group(1) or m.group(2)).upper().replace("U", "T")
    if not s:
        d["status"] = "no_sequence"
        return d
    inf = infer(s)
    if inf:
        d.update(inferred_idx=inf["idx"], inferred_confident=inf["confident"], inferred37=s[inf["idx"] + 3])
    a = t["anticodon"]
    usable = a and a["idx"] is not None and s[a["idx"]:a["idx"] + 3] == a["seq"] and a["seq"][1:] == "GG"
    if usable and a["idx"] + 3 < len(s):
        d.update(explicit_idx=a["idx"], explicit37=s[a["idx"] + 3])
    rc = infer(revcomp(s))
    if usable and d["explicit37"] in tuple("ACGT"):
        idx, d["method"], d["status"] = a["idx"], "explicit", "scored"
    elif len(s) < MIN_LEN:
        d["status"] = "too_short"
    elif inf and inf["confident"] and s[inf["idx"] + 3] in "ACGT" \
            and not (rc and rc["confident"] and rc["score"] > inf["score"]):
        idx, d["method"], d["status"] = inf["idx"], "inferred", "scored"
    elif rc and rc["confident"]:
        d["status"] = "wrong_strand_suspect"
        d["revcomp37"] = revcomp(s)[rc["idx"] + 3]
    elif t["partial"]:
        d["status"] = "partial_unresolved"
    elif not inf:
        d["status"] = "no_NGG_candidate"
    else:
        d["status"] = "low_confidence"
    if d["status"] == "scored":
        d.update(anticodon=s[idx:idx + 3], pos37=s[idx + 3], loop=s[idx - 2:idx + 5],
                 stem=s[idx - 7:idx - 2] + "/" + s[idx + 5:idx + 10])
    return d


def main():
    cols = ["accession", "organism", "group", "lineage", "genetic_code", "genetic_code_source", "record_date",
            "record_length", "seq_source", "n_tRNA", "n_tRNA_Pro", "n_scored", "status", "method", "anticodon",
            "pos37", "loop_32_38", "stem_27_31/39_43", "all_pos37", "explicit_inferred_disagree", "tRNA_Pro_seq"]
    with open(IN, encoding="utf-8") as fh, open(OUT, "w", encoding="utf-8", newline="") as o, \
            open(FEATS, "w", encoding="utf-8", newline="\n") as fo:
        w = csv.DictWriter(o, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for line in fh:
            r = json.loads(line)
            feats = [score_feature(t) for t in r["trnas"] if is_pro(t)]
            for f in feats:
                fo.write(json.dumps({"accession": r["accession"], "organism": r["organism"],
                                     "group": group(r["lineage"]), **f}) + "\n")
            good = [f for f in feats if f["status"] == "scored"]
            bases = [f["pos37"] for f in good]
            best = good[0] if good else (feats[0] if feats else {})
            # A record's value is a single base only when all its scored copies agree.
            pos37 = "" if not bases else bases[0] if len(set(bases)) == 1 else "mixed"
            tt = r["transl_tables"]
            w.writerow({
                "accession": r["accession"], "organism": r["organism"], "group": group(r["lineage"]),
                "lineage": "; ".join(r["lineage"]), "genetic_code": ",".join(map(str, tt)),
                "genetic_code_source": "CDS" if tt else "no CDS", "record_date": r["date"],
                "record_length": r["length"], "seq_source": r["seq_source"], "n_tRNA": len(r["trnas"]),
                "n_tRNA_Pro": len(feats), "n_scored": len(good),
                "status": best.get("status", "no_tRNA_Pro_annotated"), "method": best.get("method") or "",
                "anticodon": best.get("anticodon") or "", "pos37": pos37, "loop_32_38": best.get("loop") or "",
                "stem_27_31/39_43": best.get("stem") or "", "all_pos37": ",".join(bases),
                "explicit_inferred_disagree": int(any(
                    f["explicit_idx"] is not None and f["inferred_confident"]
                    and f["explicit_idx"] != f["inferred_idx"] for f in feats)),
                "tRNA_Pro_seq": best.get("seq") or "",
            })
    with open(OUT, encoding="utf-8") as fh:
        print(collections.Counter(r["status"] for r in csv.DictReader(fh, delimiter="\t")))


if __name__ == "__main__":
    main()
