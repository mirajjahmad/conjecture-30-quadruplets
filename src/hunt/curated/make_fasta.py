"""Write results/hunt-curated-2026-12-28.fa: main candidates PLA and ELK, then the minor fragments and one new outgroup-grade genome. usage: PYTHONPATH="src;src/tree" python src/hunt/curated/make_fasta.py"""
import glob, sys
sys.path.insert(0, "src/tree"); from common import fa
B = "data/hunt/curated/"; o = []
C = fa(B + "cand2.fa"); add = lambda n, s, t: o.append(f">{n} {t}\n{s}\n")
def find(cid, pat):
    for f in glob.glob(B + pat):
        for k, s in fa(f).items():
            if k == cid or k.split("|")[-1].startswith(cid): return s
    raise KeyError(cid)
P = "organism=PLA class=candidate source=ERZ23492180 run=SRR17458640 sample=SAMN24661218 study=PRJNA777294 plastic biofilm, Atlantic off North Carolina"
add("PLA_scaffold_483", C["PLA_scaffold_483"], P + " original=DRIS22-1_SAMN24661218_METAG-scaffold_483 (contains 100 N; 3' end meets 5' end of scaffold_190 inside cox1, 6 nt overlap)")
add("PLA_scaffold_190", C["PLA_scaffold_190"], P + " original=DRIS22-1_SAMN24661218_METAG-scaffold_190")
for k, s in fa(B + "elk_cand.fa").items():
    n = "NODE_" + k.split("NODE_")[1]; x = " same organism not certain (atp9 only, other depth)" if "214393" in k else ""
    add("ELK_" + "_".join(n.split("_")[:2]), s, f"organism=ELK{'?' if x else ''} class=candidate source=ERZ781359 run=SRR4030105 study=PRJNA336658 microbial mat, Elkhorn Slough, California original={n}{x}")
for c, r, t in [("NODE_50270_length_961_cov_1.903974", "SRR17458605", "PLB? cox1"), ("NODE_41688_length_1064_cov_1.927651", "SRR17458605", "PLB? cox2"), ("NODE_44838_length_1022_cov_2.471562", "SRR17458605", "PLB? nad1,nad4L")]:
    add("PLB_" + "_".join(c.split("_")[:2]), find(c, "scan/plastic/SRR17458605_mgnify.fa"), f"class=fragment near ELK/PLA genes={t.split()[1]} source=ERZ21854033 run={r} original={c}")
for c, g in [("SRR4030107_843074", "cob,nad9"), ("SRR5256710_375866", "cob"), ("SRR5256710_22866", "cob"), ("SRR5256710_56228", "cox2"), ("SRR5256710_322230", "nad1,nad4L")]:
    add("D275like_" + c, find(c, f"scan/elkhorn_logan/{c.split('_')[0]}.fa"), f"class=fragment near D275 genes={g} source=Logan run={c.split('_')[0]} microbial mat, Elkhorn Slough")
for c, g in [("SRR27352957_389163", "cob"), ("SRR27352957_1199829", "cox1")]:
    add("H_" + c, find(c, "scan/plastic2/SRR27352957.fa"), f"class=fragment of known organism H, new locality genes={g} source=Logan run=SRR27352957 plastic biofilm, Ashmore Reef, Australia")
for c, g in [("GLQY01824696", "nad7"), ("GLQY01628071", "nad11")]: add(c, find(c, "scan/tsa_stramenopiles/*.fa"), f"class=fragment genes={g} source=GLQY01 transcriptome of the seaweed Fucus vesiculosus")
add("CGCGKZ010000012", find("CGCGKZ010000012", "scan/*/*.fa"), "class=outgroup Labyrinthula-like mitochondrial genome, not a candidate source=CGCGKZ01 (coralline alga Mesophyllum expansum set)")
open("results/hunt-curated-2026-12-28.fa", "w", newline="\n").writelines(o); print(len(o)); [print(x.split("\n")[0][:110], len(x.split("\n")[1])) for x in o]
