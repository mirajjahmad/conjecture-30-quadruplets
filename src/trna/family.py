"""Rank all UCN-type tRNAs of all samples by identity to the family's serine tRNAs, against identity to other sources.
usage: python src/trna/family.py [MINID]"""
import json, glob, sys
from Bio.Align import PairwiseAligner
from show import fmt
A = PairwiseAligner(mode="global", match_score=1, mismatch_score=0, open_gap_score=-1.5, extend_gap_score=-.3)
def ident(a, b): x = A.align(a, b)[0]; return 100 * x.counts().identities / max(len(a), len(b))
T = json.load(open("data/trna/ours.json"))
REF = {"sp1 UGA": "GGGAATGTGTCCGAGGGGTTTAAAGAGGTAACTTTGAAAGTTATAAAGTCATGAAAGTGGCTTCCTGGGTTCGAATCCCAGCATTTCTG", "sp1 CGA": "AAGTACATGCCTGAGGGGTTGAAAGGGTAATCTTCGAAAGGTTTTAACTGAAAGGTTCCTGGGTTCGAATCCCAGTGTGCTTA", "sp1 GCU": "GAGGATATGCCTGAGAGGCTGAAGGGGTTAACCTGCTAAGTTAGTAGTCGTATGGCTCCTGGGTTCGAATCCCAGTATTCTCG",
 "A589 UGA": "GGAGGTATGGCAGAGATGGCTTATTGCGTTAGTTTTGAAAACTAAAAATTTGAATATTACTTAGGTTCGAATCCTAGTATTTCTG", "Av UGA": "AGAAATGTGCCTGAGTGGTTTAAAGGGCCAGTTTTGAACACTGGTGATAAAAAGACATATCGCCTGGGTTCGAATCCCAGCGTTTCTG",
 "D275 UGA": "GGAGAAATGACTGAGTGGTTAAAGGTGTTAATTTTGAAAGTTAAAGGTCAGTATTATACATTGGCTCGGGAGTTCGAATCTCTCTTTCTCTA", "Laby UGA": next(h["seq"] for h in T["Labyrinthula"] if h["ac"] == "TGA"), "LB UGA": next(h["seq"] for h in T["LB"] if h["ac"] == "TGA"), "Q CUA": next(h["seq"] for h in T["Q"] if h["ac"] == "CTA"), "N CUA": next(h["seq"] for h in T["N"] if h["ac"] == "CTA")}
if __name__ == "__main__":
    print("matrix"); K = list(REF)
    for a in K: print(f"{a:9}", *(f"{ident(REF[a], REF[b]):4.0f}" for b in K))
    mn = float(sys.argv[1]) if len(sys.argv) > 1 else 68
    for f in sorted(glob.glob("data/trna/runs/*.json")):
        d = json.load(open(f)); tg = {v["org"]: v["ka"] for v in d["walk"].values()}; print("==", d["acc"], tg); seen = set()
        R = sorted((( *max((ident(h["seq"], s), k) for k, s in REF.items()), h["c"], h) for h in d["ucn"]), key=lambda x: -x[0])
        for i, k, c, h in R:
            if i < mn or h["seq"] in seen: continue
            seen.add(h["seq"]); print(f"  {i:3.0f}% {k:9} c{c} len {h['clen']} ka {h['ka']:.0f} {fmt(h)}")
