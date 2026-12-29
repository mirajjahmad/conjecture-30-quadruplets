"""Small newick helpers (Biopython): rooting on outgroups, text drawing, support lookup."""
from io import StringIO
from Bio import Phylo
from common import *


def load(path, root=True):
    t = Phylo.read(path, "newick")
    for c in t.get_nonterminals():
        c.sup = c.name if c.name else (str(c.confidence) if c.confidence is not None else ""); c.name = None; c.confidence = None
    tips = {x.name for x in t.get_terminals()}
    og = [x for x in OUTGROUP if x in tips]
    if root and og:
        # root on the largest outgroup set that is one side of a branch, trying the full set first
        for s in (og, *[[x] for x in ("Reclinomonas", "Rhodomonas") if x in tips]):
            for c in t.find_clades():
                n = {x.name for x in c.get_terminals()}
                if n == set(s) or tips - n == set(s): return reroot(t, set(s)), s
    return t, None


def splits(t):
    """Map: frozenset of tips on one side -> (support label, branch length), stored for both sides."""
    al = frozenset(x.name for x in t.get_terminals()); d = {}
    for c in t.find_clades():
        if c is t.root: continue
        n = frozenset(x.name for x in c.get_terminals()); v = (getattr(c, "sup", ""), c.branch_length or 0)
        for s in (n, al - n):
            if s not in d or not d[s][0]: d[s] = v
    return d


def reroot(t, s):
    """Rebuild as a nested structure rooted on the branch that separates s; supports stay on their branches."""
    adj = {}
    def walk(c):
        for k in c.clades:
            e = (k.branch_length or 0, getattr(k, "sup", ""))
            adj.setdefault(id(c), []).append((k, e)); adj.setdefault(id(k), []).append((c, e)); walk(k)
    walk(t.root)
    from Bio.Phylo.BaseTree import Clade, Tree
    def build(c, par, e):
        ks = [build(k, c, f) for k, f in adj.get(id(c), []) if k is not par]
        if len(ks) == 1 and not c.name:
            ks[0].branch_length += e[0]; ks[0].sup = ks[0].sup or e[1]; return ks[0]
        n = Clade(branch_length=e[0], name=c.name, clades=ks); n.sup = "" if c.name else e[1]; return n
    al = {x.name for x in t.get_terminals()}
    for c in t.find_clades():
        for k, e in adj.get(id(c), []):
            if k in c.clades:
                n = {x.name for x in k.get_terminals()}
                if n == s or al - n == s:
                    h = (e[0] / 2, e[1]); a, b = build(k, c, h), build(c, k, h)
                    if n != s: a, b = b, a
                    r = Clade(clades=[a, b]); r.sup = ""; return Tree(root=r)


def sister(t, group):
    """Smallest clade strictly containing `group` in the rooted tree: (is monophyletic, support, sister tips, parent support)."""
    g = set(group); best = None
    al = {x.name for x in t.get_terminals()}
    if not g <= al: return None
    path = sorted((c for c in t.find_clades() if g <= {x.name for x in c.get_terminals()}), key=lambda c: len(c.get_terminals()))
    c = path[0]; mono = {x.name for x in c.get_terminals()} == g
    if not mono: return False, None, sorted({x.name for x in c.get_terminals()} - g), getattr(c, "sup", "")
    p = path[1]
    return True, getattr(c, "sup", ""), sorted({x.name for x in p.get_terminals()} - g), getattr(p, "sup", "")


def text(t):
    out = []
    size = lambda c: len(c.get_terminals())
    def rec(c, pre, last, top):
        lab = c.name or f"[{getattr(c, 'sup', '') or '-'}]"
        out.append(("" if top else pre + ("`-- " if last else "|-- ")) + lab)
        ks = sorted(c.clades, key=size)
        for i, k in enumerate(ks): rec(k, "" if top else pre + ("    " if last else "|   "), i == len(ks) - 1, False)
    rec(t.root, "", True, True); return "\n".join(out)


if __name__ == "__main__":
    import sys
    for p in sys.argv[1:]:
        t, r = load(p); print("\n" + p, "rooted on", r); print(text(t))
