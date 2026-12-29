"""Small E-utilities client (no email or key sent). count(db, term); fetch_fasta(term, path, rettype) by history server."""
import json, re, sys, time, urllib.parse, urllib.request
B = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
def get(u, d=None, tries=5):
    for a in range(tries):
        try:
            time.sleep(.4); return urllib.request.urlopen(urllib.request.Request(B + u, data=urllib.parse.urlencode(d).encode() if d else None), timeout=180).read()
        except Exception as e:
            if a == tries - 1: raise
            time.sleep(3 * (a + 1))
def search(db, term, n=0):
    r = json.loads(get("esearch.fcgi", dict(db=db, term=term, retmode="json", usehistory="y", retmax=n)), strict=False)["esearchresult"]
    return int(r.get("count", 0)), r.get("webenv"), r.get("querykey"), r.get("idlist", []), r.get("errorlist")
def fetch(db, term, path, rettype="fasta", step=2000):
    c, we, qk, _, _ = search(db, term); k = 0
    with open(path, "wb") as f:
        for s in range(0, c, step):
            for a in range(4):
                x = get("efetch.fcgi", dict(db=db, WebEnv=we, query_key=qk, retstart=s, retmax=step, rettype=rettype, retmode="text")).lstrip()
                if x[:1] == b">" or rettype != "fasta": break
                time.sleep(5)
            else: print("BAD CHUNK", s, x[:200])
            f.write(x); k += x.count(b"\n>") + (x[:1] == b">")
    return c, k
if __name__ == "__main__":
    for t in sys.argv[2:]: r = search(sys.argv[1], t); print(r[0], t, r[4] or "", flush=True)
