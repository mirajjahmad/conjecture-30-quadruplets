"""Pick ENA 'primary metagenome' assemblies (MGnify, SPIRE and others; not in the WGS set list) from coastal and surface habitats.
Runs already in the raw-SRA hunt lists (data/hunt/list*.txt) are left out. Out: data/hunt/curated/meta/ena_t1.lst (surfaces, mats, algae, seagrass, animals), ena_t2.lst (estuary, coastal, reef water, sediment)"""
import csv, glob, re
from collections import Counter, defaultdict
csv.field_size_limit(10**9); M = "data/hunt/curated/meta/"; raw = {l.split()[0] for f in glob.glob("data/hunt/list*.txt") for l in open(f) if l.strip()}
T1 = re.compile(r"seagrass|halophila|zostera|posidonia|thalassia|ulva|macroalga|seaweed|kelp|turf|algae metagenome|epiphyt|epibio|plastisphere|plastic|biofilm|biofoul|microbial mat|hypersaline|saltmarsh|salt marsh|slough|mangrove|coral|ascidian|tunicate|sea squirt|clam|mussel|oyster|mollus|crab|shrimp|crustacean|copepod|annelid|sea turtle|aquarium|aquacultur|fish farm|mariculture|sea urchin|echinoderm|stromatolite|cnidarian|jellyfish|anemone|dinoflagellate|diatom|protist", re.I)
T2 = re.compile(r"estuar|coast|lagoon|harbo|\bbay\b|reef|intertidal|tidal|beach|gulf|marine sediment|brackish|saline|bloom", re.I)
SEA = re.compile(r"marine|sea|ocean|estuar|coral|reef|salt|saline|algae|sponge|mangrove|lagoon|bay|coast|mollus|annelid|crust|shrimp|fish|aqua|cnidar|biofilm|plasti|mat |mats|microbial mat|dinofl|echino|tunicate|sediment", re.I)
NO = re.compile(r"gut metagenome|human|feces|fecal|wastewater|sludge|soil|bioreactor|oral|skin|freshwater|dental|catheter|drinking|hospital|mine |hot spring|groundwater|lake|river|glacier|cave|food", re.I)
O = {1: [], 2: []}; seen = set(); dup = 0; S = defaultdict(lambda: [0, 0])
for r in csv.DictReader(open(M + "primary_metagenomes.tsv", encoding="utf-8"), delimiter="\t"):
    t = " | ".join((r["scientific_name"], r["study_title"], r["sample_description"], r["country"])); tier = 1 if T1.search(t) else 2 if T2.search(t) else 0
    if not tier or not SEA.search(t) or NO.search(r["scientific_name"]) or (NO.search(t) and "mat" not in t and "lough" not in t): continue
    run = re.search(r"[SED]RR\d+", r["analysis_alias"] + " " + r["submitted_ftp"]); run = run[0] if run else ""
    if run and run in raw: dup += 1; continue
    if run and run in seen: continue
    seen.add(run); u = [x for x in r["submitted_ftp"].split(";") if re.search(r"\.(fa|fasta|fna)(\.gz)?$", x)]; z = [int(x) for x in (r["submitted_bytes"] or "0").split(";") if x.isdigit()]
    if not u: u = [x for x in r["generated_ftp"].split(";") if re.search(r"\.(fa|fasta|fna)(\.gz)?$", x)]; z = [int(x) for x in (r["generated_bytes"] or "0").split(";") if x.isdigit()]
    if not u or not z or z[0] < 100_000: continue
    O[tier].append((r["analysis_accession"], "https://" + u[0], "nt", max(z) * 3, r["scientific_name"], run + " " + r["study_title"][:90].replace("\t", " "))); S[tier, r["scientific_name"]][0] += 1; S[tier, r["scientific_name"]][1] += max(z) / 1e9
print("already in raw hunt:", dup)
for t, L in O.items():
    L.sort(key=lambda x: x[3]); open(M + f"ena_t{t}.lst", "w", newline="\n", encoding="utf-8").writelines("\t".join(map(str, x)) + "\n" for x in L)
    print("tier", t, len(L), "assemblies", round(sum(x[3] for x in L) / 3e9, 1), "GB gz;", "; ".join(f"{k[1]} {v[0]} {v[1]:.1f}" for k, v in sorted(S.items(), key=lambda x: -x[1][1]) if k[0] == t and v[1] > .5))
