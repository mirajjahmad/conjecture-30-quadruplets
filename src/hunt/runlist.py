"""Pick SRA runs to screen, by habitat only (never by sequence content). Writes data/hunt/runs.tsv and data/hunt/list.txt.
Tiers run from closest habitat or lineage (1) to broadest (6); see T.
At most CAP runs per study, evenly spaced through the study. Size limits keep one run from dominating."""
import csv, io, random, sys, time, urllib.parse, urllib.request
from collections import Counter, defaultdict
API = "https://www.ebi.ac.uk/ena/portal/api/search"; F = "run_accession,study_accession,scientific_name,library_strategy,library_source,base_count,country,study_title,first_public"
def q(query, tries=3):
    d = urllib.parse.urlencode(dict(result="read_run", query=query, fields=F, format="tsv", limit=0)).encode()
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(API, d), timeout=300) as r: return list(csv.DictReader(io.StringIO(r.read().decode()), delimiter="\t"))
        except Exception as e:
            print("retry", query[:60], repr(e)[:100], flush=True); time.sleep(10)
    return []
META = lambda n: f'scientific_name="{n}"'
TT = lambda *a: [f"tax_tree({t})" for t in a]
# tier: (max runs per study, queries)
T = {1: (10, TT(35131, 2683628)),                                                          # Labyrinthulomycetes; Bigyra
     2: (8, TT(55458, 27254, 55487, 25926, 26319, 16365, 33103) + [META("seagrass metagenome")]),   # seagrasses; ulvophyte green algae
     3: (4, [META(x) for x in ("algae metagenome", "phycosphere metagenome", "epibiont metagenome", "aquaculture metagenome", "aquatic viral metagenome", "coral reef metagenome", "plant metagenome")] + TT(52939, 80969, 6760, 8174)),
     4: (3, [META(x) for x in ("coral metagenome", "sponge metagenome", "sea squirt metagenome", "invertebrate metagenome", "mollusc metagenome", "sea urchin metagenome", "fish metagenome", "fish gut metagenome", "shrimp gut metagenome", "mangrove metagenome", "salt marsh metagenome", "tidal flat metagenome", "microbial mat metagenome")]),
     5: (2, TT(2870, 2806, 2797, 6125, 6132, 6040, 6103, 44927, 7705, 7625, 6685, 6563, 40030)),
     6: (2, [META(x) for x in ("marine sediment metagenome", "biofilm metagenome", "estuary metagenome", "marine plankton metagenome", "seawater metagenome", "marine metagenome")])}
CAP = {t: v[0] for t, v in T.items()}; T = {t: v[1] for t, v in T.items()}
MAR = ("marine", "sea", "ocean", "coast", "reef", "coral", "mangrove", "estuar", "bay", "tidal", "lagoon", "seagrass", "alga", "ulva", "kelp", "saline", "salt", "mariculture", "aquacult", "shrimp", "oyster", "clam", "beach", "gulf", "harbor", "harbour", "intertidal", "plastic", "island", "atoll")
if __name__ == "__main__":
    out = []; seen = set()
    for t, qs in T.items():
        for x in qs:
            R = q(x); S = defaultdict(list); names = Counter(r["scientific_name"] for r in R).most_common(3)
            for r in R:
                b = int(r["base_count"] or 0); st, src = r["library_strategy"], r["library_source"]
                if r["run_accession"] in seen or b < (3e8 if t == 1 else 1e9) or b > 6e10: continue
                if st == "AMPLICON" and b < 1.5e9: continue
                if st in ("Hi-C", "ChIP-Seq", "Bisulfite-Seq", "RAD-Seq", "miRNA-Seq", "ncRNA-Seq", "ATAC-seq"): continue
                if any(w in x for w in ("biofilm", "sediment", "invertebrate", "fish", "plant meta", "viral", "mat meta", "aquaculture", "mollusc")) and not any(w in (r["study_title"] + r["country"]).lower() for w in MAR): continue
                S[r["study_accession"]].append(r)
            n = 0
            for s, v in S.items():
                v.sort(key=lambda r: r["run_accession"]); c = CAP[t]; k = v if len(v) <= c else [v[i * len(v) // c] for i in range(c)]
                for r in k: seen.add(r["run_accession"]); out.append((t, x, r)); n += 1
            print(t, x, "runs", len(R), "| usable studies", len(S), "| picked", n, "|", names, flush=True)
    random.seed(30); g = defaultdict(list)
    for o in out: g[o[0]].append(o)
    for v in g.values(): random.shuffle(v)
    out = [o for t in sorted(g) for o in g[t]]
    with open("data/hunt/runs.tsv", "w", newline="\n", encoding="utf-8") as f:
        f.write("tier\tquery\t" + F.replace(",", "\t") + "\n")
        for t, x, r in out: f.write("\t".join([str(t), x, *[(r[c] or "").replace("\t", " ") for c in F.split(",")]]) + "\n")
    with open("data/hunt/list.txt", "w", newline="\n") as f: f.writelines(r["run_accession"] + "\n" for _, _, r in out)
    print("TOTAL", len(out), Counter(o[0] for o in out), "Tbases", round(sum(int(o[2]["base_count"]) for o in out) / 1e12, 1))
