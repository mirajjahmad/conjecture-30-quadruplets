"""Join the partial mtDNA contigs of Wideman et al. 2020 (figshare 7314728) into one FASTA, SAG name first."""
import json, os, urllib.request
g = lambda u: urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "python-urllib"}), timeout=60).read()
o = "data/hunt/curated/genbank/wideman2020_contigs.fna"; os.makedirs(os.path.dirname(o), exist_ok=True); n = 0
with open(o, "w", newline="\n") as f:
    for x in json.loads(g("https://api.figshare.com/v2/articles/7314728"))["files"]:
        for l in g(x["download_url"]).decode().splitlines():
            if l.startswith(">"): n += 1; l = f">{x['name'][:-3]}|{n}|" + l[1:].split()[0]
            f.write(l + "\n")
print(n, "contigs")
