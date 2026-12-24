"""Workstream A analysis. From the repo root:
PYTHONPATH=src python -m fsalign.analyse --tag 2026-12-24
Writes results/ws-a-<tag>-*.tsv and results/ws-a-<tag>-numbers.json; every number in the
report comes from the JSON.
"""
import argparse
import json
import os
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from math import comb
from Bio import SeqIO
from .__main__ import COLS, gene_of, row
from .controls.fetch import ACC
from .core import Params, align, clean, find_alignments, genetic_code, revcomp

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
CTRL = os.path.join(os.path.dirname(os.path.abspath(__file__)), "controls")
CONTIG = os.path.join(ROOT, "data", "SRR12108688_276365.fa")
PHYT = os.path.join(ROOT, "data", "reference_phytophthora_mito.faa")
TC = ("TCT", "TCC")


def fasta(path):
    with open(path, encoding="utf-8") as f:
        return [(r.id, r.description, str(r.seq)) for r in SeqIO.parse(f, "fasta")]


def loci(alns, max_overlap=0.5):
    """Greedy: best score first; drop an alignment if >50% of it overlaps a kept one."""
    kept = []
    for a, g in sorted(alns, key=lambda t: -t[0].score):
        s, e = a.fwd(a.start, a.end)
        ok = True
        for b, _ in kept:
            s2, e2 = b.fwd(b.start, b.end)
            if min(e, e2) - max(s, s2) + 1 > max_overlap * min(e - s + 1, e2 - s2 + 1):
                ok = False
        if ok:
            kept.append((a, g))
    return kept


POOL = None


def _job(args):
    nid, nt, pid, d, s, p = args
    return [(x, gene_of(d)) for x in find_alignments(nid, nt, pid, s, p)]


@lru_cache(None)
def run(nt_path, prot_path, p):
    nid, _, nt = fasta(nt_path)[0]
    jobs = [(nid, nt, pid, d, s, p) for pid, d, s in fasta(prot_path)]
    alns = [x for r in (POOL.map if POOL else map)(_job, jobs) for x in r]
    return loci(alns), sorted(alns, key=lambda t: -t[0].score), nt


def oriented(nt, a):
    return clean(nt) if a.strand == "+" else revcomp(nt)


def codons(a):
    return [u for u in a.units if u.bases]


def near_strict(us, k):
    """TCT/TCC heads a codon within two codons, in the frame the alignment itself reads."""
    return any(u.bases[:3] in TC for u in us[max(0, k - 2):k + 3])


def near_either(seq, s):
    """TCT/TCC within two codons in the frame upstream OR downstream of a +1 unit at s."""
    return any(seq[max(0, s + d):s + d + 3] in TC for d in (-6, -3, 0, 3, 6, -2, 1, 4, 7))


def binom_tail(k, n, p):
    return sum(comb(n, i) * p**i * (1 - p)**(n - i) for i in range(k, n + 1))


def shift_stats(kept, nt):
    c = Counter()
    base_s = base_e = tot = 0
    for a, _ in kept:
        seq, us = oriented(nt, a), codons(a)
        for k, u in enumerate(us):
            ns, ne = near_strict(us, k), near_either(seq, u.start)
            if u.shift == 1:
                c["plus1"] += 1; c["near_strict"] += ns; c["near_either"] += ne
                c["on_TCT_TCC"] += u.bases[:3] in TC
            elif u.shift == -1:
                c["minus1"] += 1
            else:
                tot += 1; base_s += ns; base_e += ne
    n = c["plus1"]
    r = {k: c[k] for k in ("plus1", "minus1", "near_strict", "near_either", "on_TCT_TCC")}
    r["elsewhere_strict"] = n - c["near_strict"]
    r["elsewhere_either"] = n - c["near_either"]
    r["background_strict"] = base_s / max(1, tot)
    r["background_either"] = base_e / max(1, tot)
    r["p_strict"] = binom_tail(c["near_strict"], n, r["background_strict"]) if n else None
    r["p_either"] = binom_tail(c["near_either"], n, r["background_either"]) if n else None
    r["aligned_codons"] = tot + n + c["minus1"]
    r["genes"] = [g for _, g in kept]
    return r


def codon_ranking(kept):
    """For every codon: how many of its in-frame occurrences carry a +1 shift on themselves."""
    seen, hit = Counter(), Counter()
    for a, _ in kept:
        for u in codons(a):
            if len(u.bases) >= 3:
                seen[u.bases[:3]] += 1
                hit[u.bases[:3]] += u.shift == 1
    return sorted(((c, hit[c], seen[c]) for c in seen), key=lambda t: (-t[1] / t[2], -t[2]))


def quad_stats(kept):
    four, three, types, ref, ctrl = 0, 0, Counter(), Counter(), Counter()
    ccn, cun = 0, Counter()
    for a, _ in kept:
        for u in codons(a):
            t = u.bases[:3]
            if t in TC and len(u.bases) == 4:
                four += 1; types[u.bases.replace("T", "U")] += 1; ref[u.ref] += 1
            elif t in TC and len(u.bases) == 3:
                three += 1
            elif len(u.bases) == 3:
                ccn += t[:2] == "CC"
                if t in ("TCA", "TCG"):
                    ctrl[u.ref] += 1
                if t[:2] == "CT":
                    cun[u.ref] += 1
    return {"as_quadruplet": four, "as_triplet": three, "types": dict(types.most_common()),
            "ref_residue_at_quads": dict(ref.most_common()),
            "ref_residue_at_UCA_UCG": dict(ctrl.most_common()),
            "ref_residue_at_CUN": dict(cun.most_common()), "CCN_triplets": ccn,
            "quad_share_of_prolines": four / max(1, four + ccn)}


def counterfactual(kept, nt, prots, p):
    """Withdraw the free quadruplet at one site at a time; report the score lost."""
    out = []
    for a, g in kept:
        seq = oriented(nt, a)
        for u in a.quads:
            r = align(seq, prots[a.prot_id], p, no_quad_at=(u.start,))
            s, e = a.fwd(u.start, u.start + 4)
            out.append((g, s, e, u.bases, u.ref, a.score, r[0], a.score - r[0]))
    return out


def read_rule(seq, i, rule, stops, end=None):
    """Read from i; codons in `rule` take four bases. -> (stop position or None, last position)"""
    end = len(seq) if end is None else end
    while i + 3 <= end:
        c = seq[i:i + 3]
        if c in stops:
            return i, i
        i += 4 if c in rule else 3
    return None, i


def orfs(kept, nt, table):
    """Reference-free reading: ATG...stop covering >=90% of each locus, triplet vs quad rule."""
    stops = {c for c, a in genetic_code(table).items() if a == "*"}
    out = []
    for a, g in kept:
        seq = oriented(nt, a)
        rec = {"gene": g}
        for name, rule in (("triplet", ()), ("quad", TC)):
            stop, last = read_rule(seq, a.start, rule, stops, a.end)
            rec[name + "_open_to_end"] = stop is None and last == a.end
            rec[name + "_first_stop_frac"] = 1.0 if stop is None else round(
                (stop - a.start) / (a.end - a.start), 3)
            best = 0, None
            for s in range(max(0, a.start - 300), a.end - 2):
                if seq[s:s + 3] == "ATG":
                    st, _ = read_rule(seq, s, rule, stops)
                    if st is not None:
                        cov = (min(st, a.end) - max(s, a.start)) / (a.end - a.start)
                        if cov > best[0]:
                            best = cov, a.fwd(s, st + 3)
            rec[name + "_orf_cover"] = round(best[0], 3)
            rec[name + "_orf_coords"] = best[1]
        out.append(rec)
    return out


def leave_one_out(kept, nt, table):
    """Read each locus with every TCT/TCC as a quadruplet except one, read as a triplet.
    No scores involved. Outcome per site: premature stop, or merely out of phase at the end."""
    stops = {c for c, a in genetic_code(table).items() if a == "*"}
    out = []
    for a, g in kept:
        seq = oriented(nt, a)
        sites, i, stop = [], a.start, None     # all TCT/TCC met by the rule inside the locus
        while i + 3 <= a.end:
            c = seq[i:i + 3]
            if c in stops:
                stop = i
                break
            if c in TC:
                sites.append(i)
            i += 4 if c in TC else 3
        full_end = a.end if stop is None else stop
        for s0 in sites:
            st, _ = read_rule(seq, s0 + 3, TC, stops)
            real, _ = read_rule(seq, s0 + 4, TC, stops)
            out.append((g, *a.fwd(s0, s0 + 4), seq[s0:s0 + 4],
                        "premature_stop" if st is not None and st < full_end else
                        "no_premature_stop", None if st is None else st - s0,
                        None if real is None else real - s0))
    return out


def stop_jumps(kept, nt, table):
    """+1 units left over in quad mode: is an in-frame stop hidden in or just after the unit?"""
    stops = {c for c, a in genetic_code(table).items() if a == "*"}
    out = []
    for a, g in kept:
        seq = oriented(nt, a)
        for u in a.shifts:
            old = [seq[i:i + 3] for i in range(u.start, a.end - 2, 3)]
            out.append({"gene": g, "coords": a.fwd(u.start, u.start + len(u.bases)), "bases": u.bases,
                        "shift": u.shift, "unshifted_reading": old,
                        "stop_avoided": any(c in stops for c in old),
                        "nt_to_alignment_end": a.end - u.start})
    return out


def conserved(kept, panels, min_species=4):
    """Reference residue at codons whose residue is identical in >= min_species references.
    `panels`: alignment lists in the same mode as `kept`; one residue per species per codon."""
    best = {}
    for x, _ in panels:
        sp = x.prot_id.split("|")[1].split(".")[0]
        for u in x.units:
            if u.kind == "M":
                k = (x.strand, u.start, len(u.bases), sp)
                if k not in best or best[k][0] < x.score:
                    best[k] = x.score, u.ref
    col = defaultdict(list)
    for (st, s, n, _), (_, r) in best.items():
        col[st, s, n].append(r)
    tally = {"UCU/UCC 4-base": Counter(), "UCU/UCC triplet": Counter(), "UCA/UCG": Counter(),
             "CUN": Counter(), "CCN": Counter()}
    for x, _ in kept:
        for u in codons(x):
            r = col.get((x.strand, u.start, len(u.bases)), [])
            if len(r) < min_species or len(set(r)) > 1:
                continue
            t, four = u.bases[:3], len(u.bases) == 4
            k = ("UCU/UCC 4-base" if four else "UCU/UCC triplet") if t in TC else None if four else \
                "UCA/UCG" if t in ("TCA", "TCG") else {"CT": "CUN", "CC": "CCN"}.get(t[:2])
            if k and len(u.bases) > 2:
                tally[k][r[0]] += 1
    return {k: {"sites": sum(v.values()), "P": v["P"], "residues": dict(v.most_common())}
            for k, v in tally.items()}


def codon_usage(kept):
    """In-frame triplet counts over the kept loci."""
    return Counter(u.bases for a, _ in kept for u in codons(a) if len(u.bases) == 3)


def cun_at_proline(ukept, qkept):
    """Are the CUN triplets aligned to Pro in unbiased mode just bases 2-4 of a quadruplet?"""
    q = {(x.strand, u.start + 1) for x, _ in qkept for u in x.quads}
    hits = [(x.strand, u.start) for x, _ in ukept for u in codons(x)
            if len(u.bases) == 3 and u.bases[:2] == "CT" and u.ref == "P"]
    return {"total": len(hits), "inside_a_quadruplet": sum(h in q for h in hits)}


def phase_check(ukept, qkept):
    """Per gene: net unbiased shift vs quadruplets + leftover shifts in the same span, mod 3."""
    out = []
    for a, g in ukept:
        b = next(x for x, h in qkept if h == g and x.strand == a.strand)
        net = sum(u.shift for u in a.shifts)
        exp = sum((u.quad or u.shift == 1) - (u.shift == -1) for u in b.units
                  if a.start <= u.start < a.end)
        out.append({"gene": g, "net_unbiased": net, "quad_mode": exp, "same_phase": (net - exp) % 3 == 0})
    return out


def fisher(a, b, c, d):
    """Two-sided Fisher exact test."""
    r, k, n = a + b, a + c, a + b + c + d
    pr = lambda x: comb(k, x) * comb(n - k, r - x) / comb(n, r)
    return sum(pr(x) for x in range(max(0, r + k - n), min(r, k) + 1) if pr(x) <= pr(a) * (1 + 1e-9))


def rule_scan(nt, table):
    """Longest stop-free runs on both strands when XYT/XYC take four bases, for all 16 boxes."""
    stops = {c for c, a in genetic_code(table).items() if a == "*"}
    rules = {"none (triplet)": ()}
    rules.update({x + y + "Y": (x + y + "T", x + y + "C") for x in "TCAG" for y in "TCAG"})
    out = []
    for name, rule in rules.items():
        cover, longest = 0, 0
        for seq in (clean(nt), revcomp(nt)):
            n = len(seq)
            L = [0] * (n + 5)
            for i in range(n - 3, -1, -1):
                c = seq[i:i + 3]
                if c not in stops:
                    st = 4 if c in rule else 3
                    L[i] = L[i + st] + st
            longest = max(longest, max(L))
            mark = bytearray(n + 5)
            for i in range(n):
                if L[i] >= 450:
                    mark[i:i + L[i]] = b"\1" * L[i]
            cover += sum(mark)
        out.append({"rule": name, "longest_open_nt": longest, "nt_in_open_runs_ge450": cover})
    return sorted(out, key=lambda r: -r["nt_in_open_runs_ge450"])


def merged_panel(path):
    """Second, independent reference set: CDS proteins of the control mitogenomes."""
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        for a in ACC:
            for i, d, s in fasta(os.path.join(CTRL, a + ".faa")):
                f.write(f">{i} {d.split(' ', 1)[1]}\n{s}\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", required=True)
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    out = lambda n: os.path.join(ROOT, "results", f"ws-a-{a.tag}-{n}")
    if os.path.exists(out("numbers.json")) and not a.force:
        ap.error("results for this tag exist; use a new tag")
    U, Q = Params("unbiased"), Params("quad")
    prots = {i: s for i, _, s in fasta(PHYT)}
    N = {}
    for name, p in (("unbiased", U), ("quad", Q)):
        kept, alns, nt = run(CONTIG, PHYT, p)
        ids = {id(x) for x, _ in kept}
        with open(out(name + ".tsv"), "w", encoding="utf-8", newline="\n") as f:
            f.write(f"# {p}\n" + "\t".join(["kept_locus"] + COLS) + "\n")
            for x, g in alns:
                f.write("\t".join([str(id(x) in ids)] + [str(v) for v in row(x, g)]) + "\n")
        N[name] = {"shifts": shift_stats(kept, nt), "quads": quad_stats(kept), "loci": [
            dict(gene=g, coords=x.fwd(x.start, x.end), score=x.score, identity=round(x.identity, 3),
                 plus1=sum(u.shift == 1 for u in x.shifts), minus1=sum(u.shift == -1 for u in x.shifts),
                 quads=len(x.quads), stops=x.n_stops) for x, g in kept]}
    ukept, _, nt = run(CONTIG, PHYT, U)
    qkept, _, _ = run(CONTIG, PHYT, Q)

    # Each unbiased shift against the nearest quadruplet of the quad-mode alignment.
    qpos = [x.fwd(u.start, u.start + 4)[0] for x, _ in qkept for u in x.quads]
    shifts = []
    for x, g in ukept:
        us, seq = codons(x), oriented(nt, x)
        for k, u in enumerate(us):
            if u.shift:
                s, e = x.fwd(u.start, u.start + len(u.bases))
                shifts.append([g, s, e, u.shift, u.bases, u.ref, near_strict(us, k),
                               near_either(seq, u.start), min(abs(s - q) for q in qpos)])
    with open(out("shifts.tsv"), "w", encoding="utf-8", newline="\n") as f:
        f.write("gene\tstart\tend\tdirection\tbases\tref\tnear_strict\tnear_either\tnt_to_nearest_quad\n")
        f.writelines("\t".join(map(str, r)) + "\n" for r in shifts)
    N["shift_to_quad_nt"] = {"plus1_within_9": sum(r[3] == 1 and r[8] <= 9 for r in shifts),
                             "plus1": sum(r[3] == 1 for r in shifts),
                             "minus1_within_9": sum(r[3] == -1 and r[8] <= 9 for r in shifts),
                             "minus1": sum(r[3] == -1 for r in shifts)}
    N["codon_ranking_unbiased"] = [list(t) for t in codon_ranking(ukept) if t[1]]

    cf = counterfactual(qkept, nt, prots, Q)
    with open(out("counterfactual.tsv"), "w", encoding="utf-8", newline="\n") as f:
        f.write("gene\tstart\tend\tbases\tref\tscore\tscore_without_this_quad\tloss\n")
        f.writelines("\t".join(map(str, r)) + "\n" for r in cf)
    loss = sorted(r[7] for r in cf)
    N["counterfactual"] = {"sites": len(loss), "min": loss[0], "median": loss[len(loss) // 2],
                           "loss_gt0": sum(v > 0 for v in loss), "loss_ge10": sum(v >= 10 for v in loss)}
    N["orfs"] = orfs(qkept, nt, 4)
    loo = leave_one_out(qkept, nt, 4)
    with open(out("leave-one-out.tsv"), "w", encoding="utf-8", newline="\n") as f:
        f.write("gene\tstart\tend\tbases\toutcome\tnt_to_stop_as_triplet\tnt_to_stop_as_quad\n")
        f.writelines("\t".join(map(str, r)) + "\n" for r in loo)
    N["leave_one_out"] = {"sites": len(loo), "premature_stop": sum(r[4] == "premature_stop" for r in loo)}
    N["leftover_shifts_quad_mode"] = stop_jumps(qkept, nt, 4)
    N["phase_check"] = phase_check(ukept, qkept)
    N["cun_at_proline_unbiased"] = cun_at_proline(ukept, qkept)
    use = codon_usage(qkept)
    N["codon_usage_quad_mode"] = {c: use[c] for c in sorted(use)}
    upos = [x.fwd(u.start, u.start + len(u.bases))[0] for x, _ in ukept for u in x.shifts]
    N["quads_with_unbiased_shift_within_9nt"] = sum(min(abs(q - v) for v in upos) <= 9 for q in qpos)
    s = N["unbiased"]["shifts"]
    N["fisher_vs_page_sp2"] = {k: fisher(s["near_" + k], s["elsewhere_" + k], 76, 5)
                               for k in ("strict", "either")}
    N["rule_scan"] = rule_scan(nt, 4)

    N["sweep"] = []
    grid = [("baseline", {})]
    grid += [(f"frameshift {v}", {"frameshift": v}) for v in (-4, -8, -16, -20, -30)]
    grid += [("page proline settings (stop -12, min 140)", {"stop": -12, "min_score": 140})]
    grid += [(f"table {t}", {"table": t}) for t in (1, 23)]
    grid += [(f"fs_residue {v}", {"fs_residue": v}) for v in ("neutral", "any")]
    for name, kw in grid:
        k, _, _ = run(CONTIG, PHYT, Params("unbiased", **kw))
        kq, _, _ = run(CONTIG, PHYT, Params("quad", **kw))
        N["sweep"].append({"setting": name, **shift_stats(k, nt),
                           **{"q_" + a: b for a, b in quad_stats(kq).items()
                              if a in ("as_quadruplet", "as_triplet")},
                           "q_plus1": shift_stats(kq, nt)["plus1"],
                           "q_minus1": shift_stats(kq, nt)["minus1"]})

    N["controls"] = []
    for acc, sp in ACC.items():
        path = os.path.join(CTRL, acc + ".fna")
        k, _, cnt = run(path, PHYT, U)
        kq, _, _ = run(path, PHYT, Q)
        qs = quad_stats(kq)
        cu = codon_usage(k)
        N["controls"].append({"accession": acc, "species": sp, **shift_stats(k, cnt),
                              "mean_identity": round(sum(x.identity for x, _ in k) / max(1, len(k)), 3),
                              "q_as_quadruplet": qs["as_quadruplet"], "q_as_triplet": qs["as_triplet"],
                              "UCN_codons": {c: cu[c] for c in ("TCT", "TCC", "TCA", "TCG")},
                              "NNT_NNC_codons": sum(v for c, v in cu.items() if c[2] in "TC"),
                              "NNA_NNG_codons": sum(v for c, v in cu.items() if c[2] in "AG"),
                              "fourfold_box_Y_vs_R": {b: [cu[b + "T"] + cu[b + "C"], cu[b + "A"] + cu[b + "G"]]
                                                      for b in ("TC", "CC", "AC", "GC", "GT", "GG", "CT", "CG")},
                              "rule_scan_ge450": {r["rule"]: r["nt_in_open_runs_ge450"]
                                                  for r in rule_scan(cnt, 4)}})

    N["controls_total"] = {k: sum(c[k] for c in N["controls"]) for k in
                           ("plus1", "minus1", "near_strict", "near_either", "aligned_codons",
                            "q_as_quadruplet", "q_as_triplet")}
    panel = out("second-panel.faa")
    merged_panel(panel)
    k, _, _ = run(CONTIG, panel, U)
    kq, _, _ = run(CONTIG, panel, Q)
    N["second_panel"] = {"n_proteins": len(fasta(panel)), "unbiased": shift_stats(k, nt),
                         "quad_shifts": shift_stats(kq, nt), "quad": quad_stats(kq)}
    phyt_q = {(x.strand, u.start) for x, _ in qkept for u in x.quads}
    pan_q = {(x.strand, u.start) for x, _ in kq for u in x.quads}
    N["second_panel"]["sites_shared"] = len(phyt_q & pan_q)
    N["second_panel"]["sites_phytophthora_only"] = len(phyt_q - pan_q)
    N["second_panel"]["sites_panel_only"] = len(pan_q - phyt_q)
    N["conserved_sites"] = {
        name: conserved(kp, run(CONTIG, PHYT, p)[1] + run(CONTIG, panel, p)[1])
        for name, p, kp in (("unbiased", U, ukept), ("quad", Q, qkept))}

    with open(out("numbers.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(N, f, indent=1)
    print(json.dumps(N))


if __name__ == "__main__":
    with ProcessPoolExecutor(10) as POOL:
        main()
