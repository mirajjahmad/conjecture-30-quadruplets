"""ENA annotation of hit runs, sibling runs and habitat candidates; builds runs_ranked.txt.
usage: annotate.py [refetch]
 1. reads every data/hunt/kmer/logan/QUERY/QUERY.tsv -> results/hunt-kmer-2026-12-28.tsv (one row per lineage x run, best query coverage)
 2. all runs of hit studies and of the studies the lineages came from
 3. habitat candidates: shotgun runs of marine metagenome taxa and seagrass/macroalga hosts, scored on study + sample text
 4. ranks, keeps 0.2-80 Gb, checks the run exists in Logan (HEAD on its contig file, 4 threads) -> data/hunt/kmer/runs_ranked.txt (<= 1500)"""
import csv, glob, os, re, sys, time, urllib.parse, urllib.request, urllib.error
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..")); os.chdir(ROOT); csv.field_size_limit(10 ** 9)
E = "data/hunt/kmer/ena"; API = "https://www.ebi.ac.uk/ena/portal/api/"; RES = "results/hunt-kmer-2026-12-28.tsv"
F = "run_accession,study_accession,first_public,collection_date,scientific_name,library_strategy,library_source,base_count,country,sample_title,study_title,host,isolation_source,environment_biome"
LIN = {l.split("\t")[0]: l.split("\t")[1] for l in open("data/hunt/kmer/queries.tsv")}
SOURCE = {"PRJEB81273": "species 1 source study", "PRJNA1348496": "species 1 source study", "PRJNA904067": "species 1 source study", "PRJNA642709": "species 2 source study", "PRJNA983846": "Florida relatives' source study"}
TAXA = ["marine metagenome", "seawater metagenome", "algae metagenome", "seagrass metagenome", "coral metagenome", "sponge metagenome", "aquaculture metagenome", "biofilm metagenome", "microbial mat metagenome",
        "phycosphere metagenome", "coral reef metagenome", "epibiont metagenome", "aquatic viral metagenome", "marine plankton metagenome", "estuary metagenome", "aquarium metagenome", "invertebrate metagenome",
        "mangrove metagenome", "symbiont metagenome", "tidal flat metagenome", "mollusc metagenome", "aquatic metagenome", "marine sediment metagenome", "beach sand metagenome", "salt marsh metagenome"]
HOST = {"Hydrocharitaceae": 26319, "Zosteraceae": 27254, "Posidonia": 55487, "Cymodoceaceae": 25926, "Ulvales": 3113, "Bryopsidales": 33104, "Phaeophyceae": 2870, "Florideophyceae": 2806, "Tunicata": 7712}
STRAT = '(library_strategy="WGS" OR library_strategy="RNA-Seq" OR library_strategy="WGA" OR library_strategy="OTHER")'
# habitat text -> score; best one counts
H = [(r"\bulva|green tide|enteromorpha", 9, "Ulva / green tide"), (r"seagrass|halophila|posidonia|zostera|thalassia|cymodocea|syringodium|halodule|enhalus|amphibolis", 9, "seagrass"),
     (r"turf alga|algal turf|cyanobacterial tuft|cyanobacterial mat|lyngbya|moorena", 9, "turf / cyanobacterial tufts"), (r"sea spray|aerosoli|mesocosm|wave channel", 8, "sea spray / mesocosm bloom"),
     (r"\bseaweed|macroalga|kelp|sargassum|gracilaria|phycosphere|epiphyt|caulerpa|saccharina|macrocystis|laminaria|fucus|asparagopsis|pyropia|porphyra", 8, "macroalgae"),
     (r"sea ?bream|sea ?bass|aquacultur|mariculture|fish farm|shrimp (pond|farm|culture)|recirculat|hatchery|oyster|mussel|abalone|sea cucumber", 7, "aquaculture"),
     (r"algal bloom|phytoplankton bloom|spring bloom|red tide|bloom", 6, "coastal bloom"), (r"biofouling|biofilm|plastic|plastisphere", 8.5, "marine biofilm / plastisphere (proven habitat)"), (r"ascidia|tunicate|botryll|styela|ciona|didemn", 8.5, "ascidians (proven habitat)"), (r"mangrove", 5, "mangrove"),
     (r"coral|reef|symbiodini", 5, "coral / reef"), (r"sponge|bryozoa|hydroid|anemone|sea urchin|invertebrate", 5, "benthic invertebrates"),
     (r"coastal|estuar|lagoon|bay\b|harbou?r|intertidal|tidal|pier|littoral", 4, "coastal water")]
H.sort(key=lambda x: -x[1])
WARM = r"florida|bahamas|caribbean|mediterranean|greece|crete|italy|spain|israel|egypt|red sea|saudi|hawaii|australia|great barrier|curacao|belize|panama|bermuda|puerto|mexico|singapore|malaysia|thailand|indonesia|philippines|china|taiwan|okinawa|japan|korea|california|san diego|la jolla|croatia|cyprus|turkey|france|portugal|india|brazil|fiji|polynesia|guam|qingdao|yellow sea"
MARINE = r"marine|sea\b|seawater|ocean|coast|reef|coral|harbou?r|\bbay\b|gulf|intertidal|mangrove|saltwater|island|florida|plastisphere"
BAD = r"auxenochlorella|chlorella|reservoir|bioreactor|activated sludge|dental|oral|cystic|drinking|16s|18s|amplicon|deep[- ]sea|hydrotherm|abyssal|hadal|cold seep|arctic|antarct|freshwater|lake|river|wastewater|sewage|single[- ]cell|\bsag\b|trench|methane|groundwater|subsurface|permafrost|soil"


def get(url, tries=4):
    for i in range(tries):
        try: return urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "research-script"}), timeout=300).read().decode("utf-8", "replace")
        except Exception as e:
            if i == tries - 1: raise
            time.sleep(8 * (i + 1))


def cached(name, url):
    p = f"{E}/{name}.tsv"
    if not os.path.exists(p) or "refetch" in sys.argv:
        t = get(url); open(p, "w", encoding="utf-8", newline="\n").write(t); time.sleep(1)
    return list(csv.DictReader(open(p, encoding="utf-8"), delimiter="\t", quoting=csv.QUOTE_NONE))


def study(s): return cached(s, f"{API}filereport?accession={s}&result=read_run&fields={F}")
def search(name, q): return cached(name.replace(" ", "_"), f"{API}search?" + urllib.parse.urlencode({"result": "read_run", "query": q, "fields": F, "limit": 0, "format": "tsv"}))


def hits():
    """{(lineage, run): row}, best coverage over that lineage's queries."""
    B = {}
    for p in glob.glob("data/hunt/kmer/logan/*/*.tsv"):
        q = os.path.basename(p)[:-4]
        for r in csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"):
            k = LIN[q], r["ID"]; c = float(r["kmer_coverage"]); d = B.setdefault(k, {"cov": -1, "q": {}, "logan": r}); d["q"][q] = c
            if c > d["cov"]: d["cov"] = c
    return B


def in_logan(a):
    for i in range(3):
        try: urllib.request.urlopen(urllib.request.Request(f"https://logan-pub.s3.amazonaws.com/c/{a}/{a}.contigs.fa.zst", method="HEAD"), timeout=60).close(); return True
        except urllib.error.HTTPError as e:
            if e.code in (403, 404): return False
        except Exception: pass
        time.sleep(3)
    return False


if __name__ == "__main__":
    os.makedirs(E, exist_ok=True); X = hits(); info = {}; stud = set(SOURCE)
    for (l, a), d in X.items():
        if a not in info: info[a] = (cached("run_" + a, f"{API}filereport?accession={a}&result=read_run&fields={F}") or [{}])[0]
        s = info[a].get("study_accession") or d["logan"]["bioproject"]; d["study"] = s; stud.add(s)
    ident = defaultdict(dict); p = "data/hunt/kmer/identity/contig_check.tsv"  # from identity.py + contig_check.py
    if os.path.exists(p):
        for r in csv.DictReader(open(p), delimiter="\t"): ident[r["run"]][r["lineage"]] = r
    with open(RES, "w", encoding="utf-8", newline="\n") as f:
        f.write("lineage\trun\tbest_kmer_coverage\tqueries\tstudy\torganism\tstrategy\tsource\tGbases\tcountry\tcollected\tpublic\tsample\ttitle\tcontig_check\n")
        for (l, a), d in sorted(X.items(), key=lambda x: (x[0][0], -x[1]["cov"])):
            i = info[a]; c = ident.get(a, {}).get(l)
            f.write("\t".join([l, a, f"{d['cov']:.4f}", ";".join(f"{q}={v}" for q, v in sorted(d["q"].items())), d["study"], i.get("scientific_name", ""), i.get("library_strategy", ""), i.get("library_source", ""), f"{int(i.get('base_count') or 0) / 1e9:.2f}",
                    i.get("country", ""), i.get("collection_date", ""), i.get("first_public", ""), i.get("sample_title", ""), i.get("study_title", ""),
                    (f"{c['same_contigs']} contigs, {c['same_nt']} nt, {float(c['same_identity']) * 100:.1f}% id" if c and c["same_contigs"] != "0" else "none >= 97% in contigs") if a in ident else "not run"]) + "\n")
    print("lineage x run rows:", len(X), Counter(l for l, _ in X))
    C = {}  # run -> (score, reason, row)
    def add(r, sc, why):
        a = r["run_accession"]; g = int(r["base_count"] or 0) / 1e9
        if .2 <= g <= 80 and (a not in C or sc > C[a][0]): C[a] = (sc, why, r)
    hit_runs = defaultdict(list)
    for (l, a), d in X.items(): hit_runs[a].append((l, d["cov"]))
    n_hit = Counter(d["study"] for d in X.values())
    for s in stud:
        for r in study(s):
            a = r["run_accession"]
            if a in hit_runs:
                m = max(c for _, c in hit_runs[a]); part = m < .9
                add(r, 300 if a == "SRR6854600" else (200 if part else 150) + m, ("LEAD third close organism, ~90-91% nt identity to species 1 and 2 (look in unitigs; contigs are only 151-201 nt); " if a == "SRR6854600" else "") + ("partial" if part else "full") + " k-mer hit: " + ", ".join(f"{l} {c:.2f}" for l, c in sorted(hit_runs[a])))
            elif s == "PRJNA449022" and r["library_source"] != "METAGENOMIC": pass  # turtle tissue
            elif s == "PRJNA438384": add(r, 125, f"sibling run of {s}: SRR6854600 there has contigs near species 1+2 but neither")
            elif s in n_hit: add(r, 100 + min(n_hit[s], 20), f"sibling run of k-mer hit study {s}")
            elif s == "PRJEB81273" and not re.search(r"tank ?-?_?(water|surface)|incoming|outflow", r["sample_title"] or "", re.I):
                if re.search(r"gill|skin", r["sample_title"] or "", re.I): add(r, 7.5, f"fish gill/skin run, {SOURCE[s]} {s}")
            else: add(r, 90, f"sibling run, {SOURCE[s]} {s}")
    R = []
    for t in TAXA: R += search(t, f'scientific_name="{t}" AND {STRAT}')
    for h, x in HOST.items(): R += [dict(r, _host=h) for r in search("host_" + h, f"tax_tree({x}) AND {STRAT}")]
    per = Counter(); cand = []
    for r in R:
        txt = " ".join(r[k] or "" for k in ("study_title", "sample_title", "scientific_name", "host", "isolation_source", "environment_biome")).lower(); b = next(((s, n) for p, s, n in H if re.search(p, txt)), None)
        if not b or re.search(BAD, (r["study_title"] or "").lower() + " " + (r["sample_title"] or "").lower()): continue
        s, n = b
        if n.startswith(("marine biofilm", "turf")) and not re.search(MARINE, txt + " " + r["country"].lower()): continue
        if n.startswith("aquaculture") and re.search(r"carp|tilapia|catfish|trout|crayfish|zebrafish|koi", txt): continue
        w = bool(re.search(WARM, (r["country"] + " " + txt).lower())); s += 1.5 * w
        if r["library_source"] in ("METAGENOMIC", "METATRANSCRIPTOMIC"): s += 1
        if "_host" in r: s -= 2.5  # host genomes and transcriptomes: associated microbes are minor
        cand.append((s, n + (", warm/temperate coast" if w else ""), r))
    # best runs first inside a study: larger ones see more of a minor member; at most 25 runs per study
    for s, n, r in sorted(cand, key=lambda x: (-x[0], x[2]["study_accession"], -min(int(x[2]["base_count"] or 0), 4 * 10 ** 10))):
        k = r["study_accession"]; per[k] += 1
        if per[k] <= 25: add(r, s - .02 * per[k], f"habitat: {n}; {k} {(r['study_title'] or '')[:70]}")
    O = sorted(C.items(), key=lambda x: -x[1][0]); print("candidates:", len(O))
    out = "data/hunt/kmer/runs_ranked.txt"; best, i = [], 0; log = f"{E}/logan_head.tsv"; seen = dict(l.split() for l in open(log)) if os.path.exists(log) else {}
    while len(best) < 1500 and i < len(O):
        B = O[i:i + 200]; i += 200; todo = [a for a, _ in B if a not in seen]
        with ThreadPoolExecutor(4) as ex: seen.update((a, str(int(v))) for a, v in zip(todo, ex.map(in_logan, todo)))
        open(log, "w", newline="\n").write("".join(f"{a}\t{v}\n" for a, v in seen.items())); best += [x for x in B if seen[x[0]] == "1"]
    best = best[:1500]
    with open(out + ".tmp", "w", encoding="utf-8", newline="\n") as f: f.writelines(f"{a}\t{re.sub(chr(9), ' ', w)}\n" for a, (s, w, r) in best)
    os.replace(out + ".tmp", out); print("ranked:", len(best), "| not in Logan among checked:", sum(v == "0" for v in seen.values()))
    K = defaultdict(lambda: [0, 0, "", "", ""])
    for a, (s, w, r) in best: k = K[r["study_accession"]]; k[0] += 1; k[1] = max(k[1], s); k[2] = r["country"]; k[3] = r["study_title"]; k[4] = w.split(";")[0]
    with open("data/hunt/kmer/studies_ranked.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("study\truns_listed\tbest_score\tcountry\ttitle\treason\n"); f.writelines(f"{s}\t{k[0]}\t{k[1]:.2f}\t{k[2]}\t{k[3]}\t{k[4]}\n" for s, k in sorted(K.items(), key=lambda x: -x[1][1]))
