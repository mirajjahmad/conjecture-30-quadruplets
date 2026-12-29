"""Shared choices for the tree scripts: reference tips, paths, small helpers. All chosen before any tree was seen."""
import os, subprocess
D = "data/tree"; TAG = os.environ.get("TREE_TAG", "2026-12-28"); SEED = "30"
IQ = D + "/tools/iqtree/iqtree-2.4.0-Windows/bin/iqtree2.exe"
MAFFT = D + "/tools/mafft/mafft-win/mafft.bat"
GENES = "cox1 cox2 cox3 cob atp6 atp9 nad1 nad2 nad3 nad4 nad4L nad5 nad6 nad7 nad9 nad11 rps12".split()
FLORIDA = ["relA_core", "c1590", "c1548", "c4646", "c1509"]
SP = ["species1", "species2"]
REFS = {  # accession: (tip name, group)
    "MT267870": ("Labyrinthula", "Labyrinthulomycetes"), "MH259702": ("Aurantiochytrium", "Labyrinthulomycetes"),
    "KU183024": ("Schizochytrium", "Labyrinthulomycetes"), "AF288091": ("Thraustochytrium", "Labyrinthulomycetes"),
    "NC_000946": ("Cafeteria", "Opalozoa"), "NC_044635": ("Cafileria", "Opalozoa"),
    "NC_016739": ("Phaeodactylum", "Ochrophyta"), "NC_056371": ("Trieres", "Ochrophyta"), "NC_027747": ("Triparma", "Ochrophyta"),
    "NC_057168": ("Pelagomonas", "Ochrophyta"), "NC_002571": ("Ochromonas", "Ochrophyta"), "NC_002174": ("Synura", "Ochrophyta"),
    "NC_016738": ("Heterosigma", "Ochrophyta"), "NC_013837": ("Chattonella", "Ochrophyta"), "NC_022257": ("Nannochloropsis", "Ochrophyta"),
    "NC_041506": ("Vischeria", "Ochrophyta"), "NC_030223": ("Ectocarpus", "Ochrophyta"), "NC_053869": ("Schizocladia", "Ochrophyta"),
    "NC_005984": ("Saprolegnia", "Oomycota"), "NC_045089": ("Phytophthora", "Oomycota"), "NC_027966": ("Pythium", "Oomycota"),
    "NC_026310": ("Paracercomonas", "Rhizaria"), "NC_034004": ("Spongospora", "Rhizaria"),
    "NC_002572": ("Rhodomonas", "Cryptophyceae"), "NC_005332": ("Emiliania", "Haptophyta"), "NC_001823": ("Reclinomonas", "Jakobida")}
# Known very long branches: only used in the extra 'longbranch' sensitivity run, not in the main tree.
LONG = {"NC_014338": ("Proteromonas", "Opalozoa"), "NC_011212": ("Blastocystis", "Opalozoa"), "NC_008338": ("Tetrahymena", "Alveolata")}
OUTGROUP = ["Paracercomonas", "Spongospora", "Rhodomonas", "Emiliania", "Reclinomonas"]
LABY = ["Labyrinthula", "Aurantiochytrium", "Schizochytrium", "Thraustochytrium"]


def fa(path):
    out, k = {}, None
    for l in open(path, encoding="utf-8"):
        l = l.strip()
        if l.startswith(">"): k = l[1:].split()[0]; out[k] = []
        elif k: out[k].append(l)
    return {k: "".join(v) for k, v in out.items()}


def wfa(path, d):
    with open(path, "w", newline="\n") as f:
        for k, s in d.items(): f.write(f">{k}\n{s}\n")


def mafft(args, out):
    r = subprocess.run([os.path.abspath(MAFFT), *args], capture_output=True, text=True, stdin=subprocess.DEVNULL)
    if ">" not in r.stdout: raise RuntimeError(r.stderr[-2000:])
    open(out, "w", newline="\n").write(r.stdout)


def iq(args, prefix, threads=8):
    """Run IQ-TREE with the fixed seed; skip if finished."""
    if os.path.exists(prefix + ".iqtree"): return prefix
    a = [os.path.abspath(IQ), *args, "--prefix", prefix, "-seed", SEED, "-T", str(threads), "-redo", "--quiet"]
    r = subprocess.run(a, capture_output=True, text=True, stdin=subprocess.DEVNULL)
    if r.returncode and os.path.exists(prefix + ".iqtree"): os.remove(prefix + ".iqtree")  # partial report: do not skip next time
    if r.returncode or not os.path.exists(prefix + ".iqtree"): raise RuntimeError(prefix + "\n" + (r.stdout + r.stderr)[-3000:])
    return prefix
