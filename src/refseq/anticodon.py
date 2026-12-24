"""Locate the anticodon of a proline tRNA in its bare gene sequence.

Every NGG in the plausible window is a candidate. Each is scored on the structure it implies:

  27-31 / 39-43  anticodon stem: 5 pairs (Watson-Crick 2, G-U wobble 1, mismatch -1)
  33             U expected (+2); C tolerated (0); purine (-2)
  34-36          UGG +1.5 (the usual mitochondrial proline anticodon)
  spacing        distance to the 5' and 3' ends, mild quadratic penalty outside the usual range

  s[i-7:i-2] = 27-31, s[i-2] = 32, s[i-1] = 33, s[i:i+3] = 34-36,
  s[i+3] = 37, s[i+4] = 38, s[i+5:i+10] = 39-43   (i = 0-based index of base 34)

Pairing, base-33 and UGG weights come from textbook tRNA structure. The two spacing ranges were
chosen after seeing the histogram of explicit anticodon positions, so they are not independent of
the validation set; spacing=False switches them off, and report.py gives accuracy both ways.
"""
WC = {("A", "T"), ("T", "A"), ("G", "C"), ("C", "G")}
GU = {("G", "T"), ("T", "G")}
FIVE_RANGE = (27, 38)   # usual index of base 34; animal mt tRNAs often have a shortened D arm
THREE_RANGE = (26, 40)  # usual number of bases 3' of the anticodon; T arm may be shortened
COMP = str.maketrans("ACGTN", "TGCAN")


def revcomp(s):
    return s.translate(COMP)[::-1]


def stem(s, i):
    """(WC pairs, GU pairs) in the anticodon stem implied by base 34 at index i."""
    left, right = s[i - 7:i - 2], s[i + 5:i + 10][::-1]
    pairs = list(zip(left, right))
    return sum(p in WC for p in pairs), sum(p in GU for p in pairs)


def gap(x, lo, hi):
    return max(lo - x, x - hi, 0)


def candidates(s, prior=1.5, spacing=True):
    """All candidates as (score, index, wc, gu), best first."""
    out = []
    for i in range(17, len(s) - 14):
        if s[i + 1:i + 3] != "GG" or s[i] not in "ACGT":
            continue
        wc, gu = stem(s, i)
        score = 2 * wc + gu - (5 - wc - gu)
        score += {"T": 2, "C": 0}.get(s[i - 1], -2)
        score += prior if s[i] == "T" else 0
        if spacing:
            score -= 0.25 * gap(i, *FIVE_RANGE) ** 2 + 0.25 * gap(len(s) - i - 3, *THREE_RANGE) ** 2
        out.append((score, i, wc, gu))
    return sorted(out, key=lambda c: (-c[0], c[1]))


def infer(s, prior=1.5, spacing=True):
    """Best candidate as a dict, or None. 'confident' needs a credible stem and a clear winner."""
    c = candidates(s, prior, spacing)
    if not c:
        return None
    score, i, wc, gu = c[0]
    margin = score - c[1][0] if len(c) > 1 else 99.0
    return {"idx": i, "score": score, "wc": wc, "gu": gu, "margin": margin,
            "confident": wc + gu >= 4 and wc >= 2 and s[i - 1] in "TC" and margin >= 2 and score >= 7}
