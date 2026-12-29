"""Remote NCBI BLAST by the URL API (no email sent). usage: ncbi_blast.py NAME DB PROGRAM GENES(comma) [ENTREZ_QUERY]
Queries: species 1 (else 2) proteins from near.faa, plus relA/c1509 for control. Output: data/hunt/curated/ncbi/NAME.xml, NAME.tsv"""
import os, re, sys, time, urllib.parse, urllib.request
import xml.etree.ElementTree as ET
B = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"; D = "data/hunt/curated/ncbi/"; os.makedirs(D, exist_ok=True)
def post(**k): return urllib.request.urlopen(urllib.request.Request(B, data=urllib.parse.urlencode(k).encode(), headers={"User-Agent": "python-urllib"}), timeout=180).read().decode("utf-8", "replace")
def queries(genes):
    L = open("data/hunt/near.faa").read().split(">")[1:]; out = []; seen = set()
    for x in L:
        h, s = x.split("\n")[:2]; c, t, g, n = h.split("|")
        if c == "SP" and g in genes and (t, g) not in seen and len(s) > 60: seen.add((t, g)); out.append(f">{t}_{g}\n{s}")
    return "\n".join(out)
def run(name, db, prog, genes, eq=""):
    k = dict(CMD="Put", PROGRAM=prog, DATABASE=db, QUERY=queries(genes), EXPECT="1e-5", HITLIST_SIZE="250", FILTER="F", COMPOSITION_BASED_STATISTICS="0")
    if prog == "tblastn": k["DB_GENETIC_CODE"] = "4"
    if eq: k["ENTREZ_QUERY"] = eq
    r = post(**k); m = re.search(r"RID = (\S+)", r)
    if not m or not m[1]: print(name, "SUBMIT FAILED", re.sub(r"<[^>]+>|\s+", " ", r)[-600:]); return
    rid = m[1]; print(name, rid, flush=True); t = time.time()
    while True:
        time.sleep(60); r = post(CMD="Get", RID=rid, FORMAT_OBJECT="SearchInfo"); s = re.search(r"Status=(\w+)", r)
        if s and s[1] == "READY": break
        if not s or s[1] != "WAITING" or time.time() - t > 5400: print(name, "FAILED", s and s[1], round(time.time() - t)); return
    x = post(CMD="Get", RID=rid, FORMAT_TYPE="XML"); open(D + name + ".xml", "w", encoding="utf-8").write(x); parse(name)
def parse(name):
    n = 0
    with open(D + name + ".tsv", "w", encoding="utf-8", newline="\n") as f:
        root = ET.parse(D + name + ".xml").getroot(); st = root.find(".//Statistics")
        if st is not None: print(name, "db:", {c.tag[11:]: c.text for c in st})
        for it in root.iter("Iteration"):
            q = it.findtext("Iteration_query-def")
            for h in it.iter("Hit"):
                p = max(h.iter("Hsp"), key=lambda p: float(p.findtext("Hsp_bit-score"))); al = int(p.findtext("Hsp_align-len")); n += 1
                f.write("\t".join([q, h.findtext("Hit_accession"), h.findtext("Hit_len"), "%.1f" % (100 * int(p.findtext("Hsp_identity")) / al), str(al), p.findtext("Hsp_evalue"), p.findtext("Hsp_bit-score"), p.findtext("Hsp_hit-from"), p.findtext("Hsp_hit-to"), h.findtext("Hit_def")[:120]]) + "\n")
    print(name, "hits", n, flush=True)
if __name__ == "__main__":
    a = sys.argv[1:]; run(a[0], a[1], a[2], set(a[3].split(",")), a[4] if len(a) > 4 else "")
