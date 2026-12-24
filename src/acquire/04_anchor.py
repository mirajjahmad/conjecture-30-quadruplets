"""WS-C step 4 (library): which contigs are anchored to the species-2 contig?"""


def anchored(tsv, minid=80):
    """contigs with an HSP to SRR12108688_276365 at >= 80% id and >= 100 nt that covers >= 70% of the
    contig or is >= 300 nt. Input: a table from 03_nucl_recruit.py. Codons are never inspected."""
    r = {}
    for l in open(tsv):
        p = l.rstrip("\n").split("\t")
        al = abs(int(p[7]) - int(p[6])) + 1
        if float(p[4]) >= minid and al >= 100 and (al >= 0.7 * int(p[8]) or al >= 300):
            if p[0] not in r or al > r[p[0]]["aln"]:
                lo, hi = sorted((int(p[9]), int(p[10])))
                r[p[0]] = dict(id=float(p[4]), aln=al, t1=lo, t2=hi)
    return r
