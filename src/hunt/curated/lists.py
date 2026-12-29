"""Make scan lists from the ENA set tables (data/hunt/curated/meta/{wgs,tsa}_set.TAX.tsv; see README lines in the report)."""
import csv, re, sys
csv.field_size_limit(10**9); M = "data/hunt/curated/meta/"
def rows(f):
    for r in csv.DictReader(open(M + f, encoding="utf-8"), delimiter="\t"):
        r["bp"] = int(r["base_count"] or 0); yield r
def url(a, t):
    m = re.match(r"([A-Z]+)(\d\d)", a); return f"https://ftp.ebi.ac.uk/pub/databases/ena/{t}/public/{a[:3].lower()}/{m[1]}{m[2]}.fasta.gz", m[0]
def w(name, R, cap=None):
    R = sorted((r for r in R if cap is None or r["bp"] <= cap), key=lambda r: r["bp"]); t = name[:3]
    with open(M + name, "w", newline="\n") as f:
        for r in R: u, k = url(r["accession"], t); f.write(f"{k}\t{u}\tnt\t{r['bp']}\t{r['scientific_name']}\t{r['isolation_source'][:80]}\n")
    print(name, len(R), round(sum(r["bp"] for r in R) / 1e9, 2), "Gb")
if __name__ == "__main__":
    st = list(rows("wgs_set.33634.tsv")); w("wgs_stramenopiles.lst", st); w("tsa_stramenopiles.lst", rows("tsa_set.33634.tsv"))
    E = list(rows("tsa_set.2759.tsv")); w("tsa_euk_all.lst", E)
    sea = re.compile(r"marine|seawater|sea water|ocean|estuar|coral|reef|seagrass|sponge|alga|plankton|lagoon|mangrove|aquacultur|aquarium|fish|mollus|cnidarian|symbiont|biofilm|plasti|invertebrate|sea squirt|crustacean|protist|annelid|echino|epibiont|gill|aquatic|stromatolite|microbial mat|whale fall|saltern|brine|cold seep|hydrothermal|coast|tidal|shrimp|oyster|clam|mussel|ballast|macroalga|ulva|kelp|halophila|zostera", re.I)
    for t in ("wgs", "tsa"):
        R = list(rows(t + "_set.408169.tsv"))
        w(t + "_meta_sea.lst", [r for r in R if sea.search(" ".join((r["scientific_name"], r["description"], r["isolation_source"], r["host"])))])
    # marine hosts and all other protists, by NCBI lineage
    H = dict(Mollusca=6447, Malacostraca=6681, Copepoda=6830, Cnidaria=6073, Porifera=6040, Echinodermata=7586, Annelida=6340, Tunicata=7712, Bryozoa=10205, Ctenophora=10197, Nemertea=6217, Pomacentridae=30863, Rhodophyta=2763, Ulvophyceae=3166)
    grass = re.compile(r"^(Halophila|Zostera|Posidonia|Thalassia|Enhalus|Cymodocea|Halodule|Syringodium|Thalassodendron|Amphibolis|Phyllospadix|Ruppia) ")
    big = {33208, 4751, 33090, 33634}
    for t in ("tsa", "wgs"):
        E = [(r, {int(x) for x in r["tax_lineage"].split(";") if x}) for r in rows(t + "_set.euk.tsv")]
        w(t + "_marine_hosts.lst", [r for r, l in E if l & set(H.values()) or grass.match(r["scientific_name"])]); w(t + "_protists.lst", [r for r, l in E if not l & big])
        print({k: sum(v in l for _, l in E) for k, v in H.items()})
        if t == "wgs":
            w("wgs_seaweed_sponge.lst", [r for r, l in E if l & {H[k] for k in ("Porifera", "Bryozoa", "Rhodophyta", "Ulvophyceae")} or grass.match(r["scientific_name"])], 6e8)
            w("wgs_bigyra.lst", [r for r, l in E if 2683628 in l])
    # added after a relative turned up in a salt-marsh microbial mat: habitats the first word list had left out
    seen = {l.split("\t")[0] for l in open(M + "wgs_meta_sea.lst")}; more = re.compile(r"hypersaline|sediment|salt|soda lake|hot spring|wetland|marsh|mud|lagoon|harbo|bay\b|beach|sand|shore|tide|biocrust|saline|surface|glass|tank|pond|shell", re.I)
    w("wgs_meta_more.lst", [r for r in rows("wgs_set.408169.tsv") if url(r["accession"], "wgs")[1] not in seen and r["bp"] > 1e7 and more.search(" ".join((r["scientific_name"], r["description"], r["isolation_source"]))) and not re.search("gut|human|feces|soil|sludge", r["scientific_name"])])
