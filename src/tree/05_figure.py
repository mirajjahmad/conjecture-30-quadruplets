"""Tree step 5: SVG phylogram of the main tree, plus newick copies for results/."""
import shutil
from treeio import *
R = D + "/run/"
COL = {"sp": "#b3261e", "fl": "#1f5fa8", "lab": "#2f7d4f", "o": "#333333"}
FULL = {"species1": "Species 1 (four-base codons)", "species2": "Species 2 (four-base codons)", "relA_core": "relA_core (Florida Keys)",
        **{c: c + " (Florida Keys)" for c in FLORIDA[1:]}}

if __name__ == "__main__":
    t, _ = load(R + "main.treefile"); cov = {k: sum(c not in "-X" for c in s) for k, s in fa(R + "main.fa").items()}
    tot = len(next(iter(fa(R + "main.fa").values()))); pos = {}; y = [0]
    sz = lambda c: len(c.get_terminals())
    def lay(c, x):
        x += c.branch_length or 0
        if c.name: yy = y[0]; y[0] += 1
        else: ys = [lay(k, x) for k in sorted(c.clades, key=sz)]; yy = (ys[0] + ys[-1]) / 2
        pos[id(c)] = (x, yy); return yy
    lay(t.root, 0)
    mx = max(p[0] for p in pos.values()); W, H = 1010, 150 + 27 * y[0]; X = lambda v: 75 + v / mx * 740; Y = lambda v: 85 + 27 * v
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" font-family="Arial, sans-serif"><rect width="100%" height="100%" fill="#fff"/>',
         '<text x="30" y="30" font-size="19" font-weight="bold">Mitochondrial protein tree (17 genes, partitioned ML)</text>',
         f'<text x="30" y="52" font-size="13" fill="#555">Branch labels: SH-aLRT / UFBoot. Bold = both strong (at least 80 / 95). Percent = share of the {tot:,} sites present in that tip.</text>']
    def draw(c):
        x, yy = pos[id(c)]
        for k in c.clades:
            a, b = pos[id(k)]
            o.append(f'<path d="M{X(x):.1f} {Y(yy):.1f}V{Y(b):.1f}H{X(a):.1f}" fill="none" stroke="#444" stroke-width="1.6"/>'); draw(k)
        if c.name:
            k = "sp" if c.name in SP else "fl" if c.name in FLORIDA else "lab" if c.name in LABY else "o"
            o.append(f'<text x="{X(x)+6:.1f}" y="{Y(yy)+5:.1f}" font-size="14" fill="{COL[k]}" font-weight="{"bold" if k in ("sp","fl") else "normal"}">{FULL.get(c.name, c.name)} <tspan font-size="11" font-weight="normal" fill="#777">{100*cov[c.name]/tot:.0f}%</tspan></text>')
        elif getattr(c, "sup", ""):
            a, b = (float(v) for v in c.sup.split("/")); s = a >= 80 and b >= 95
            o.append(f'<text x="{X(x)-4:.1f}" y="{Y(yy)-4:.1f}" font-size="10.5" text-anchor="end" fill="{"#111" if s else "#a05a00"}" font-weight="{"bold" if s else "normal"}" stroke="#fff" stroke-width="3" paint-order="stroke">{c.sup}</text>')
    draw(t.root)
    yb = H - 30; o.append(f'<path d="M75 {yb}H{X(.2):.1f}" stroke="#444" stroke-width="1.6"/><text x="75" y="{yb+17}" font-size="12">0.2 substitutions per site</text></svg>')
    open(f"results/tree-{TAG}-main.svg", "w", encoding="utf-8", newline="\n").write("\n".join(o))
    names = ["main", "mask", "long", "drop_all_florida", "drop_small", "main_c20", "mask_c20", "main_lg4x"] + ["drop_" + x for x in FLORIDA] + ["only_" + x for x in FLORIDA]
    names += [x + "_c20" for x in ("only_relA_core", "only_c1590", "drop_small", "drop_c4646")] + ["gene_" + g for g in ("cox1", "cob", "nad1", "nad5", "cox3")]
    for n in names: shutil.copyfile(f"{R}{n}.treefile", f"results/tree-{TAG}-{n}.nwk")
