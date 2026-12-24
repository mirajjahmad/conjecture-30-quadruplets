"""Fetch FASTA for GenBank records that ship without inline sequence (CON-style records).

Finds them by scanning data/refseq/trna_features.jsonl for tRNAs with seq == null, downloads
them from NCBI efetch into data/refseq/missing.fa. Re-run extract_trna.py afterwards; it
picks the file up automatically.
"""
import json
import urllib.request

rows = [json.loads(l) for l in open("data/refseq/trna_features.jsonl", encoding="utf-8")]
ids = [r["accession"] for r in rows if any(t["seq"] is None for t in r["trnas"])]
print(len(ids), "records without inline sequence")
if ids:
    url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=fasta"
           "&retmode=text&id=" + ",".join(ids))
    text = urllib.request.urlopen(url, timeout=180).read().decode("utf-8")
    with open("data/refseq/missing.fa", "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    got = {l[1:].split()[0] for l in text.splitlines() if l.startswith(">")}
    print("fetched", len(got), "| still missing:", sorted(set(ids) - got))
