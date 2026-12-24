"""Download control mitogenomes + their CDS proteins from NCBI into this directory (skips existing)."""
import os
import time
import urllib.request

ACC = {"NC_000946": "Cafeteria roenbergensis", "NC_002571": "Ochromonas danica",
       "AF288091": "Thraustochytrium aureum", "MH259702": "Aurantiochytrium acetophilum",
       "MT267870": "Labyrinthula sp. SR_Ha_C"}
HERE = os.path.dirname(os.path.abspath(__file__))
URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={}&rettype={}&retmode=text"

if __name__ == "__main__":
    for a in ACC:
        for rt, ext in (("fasta", "fna"), ("fasta_cds_aa", "faa")):
            out = os.path.join(HERE, f"{a}.{ext}")
            if os.path.exists(out):
                continue
            data = urllib.request.urlopen(URL.format(a, rt), timeout=60).read().decode("utf-8")
            assert data.startswith(">"), (a, rt, data[:100])
            with open(out, "w", encoding="utf-8", newline="\n") as f:
                f.write(data)
            time.sleep(0.5)
        print(a, open(os.path.join(HERE, f"{a}.fna"), encoding="utf-8").readline().strip(),
              open(os.path.join(HERE, f"{a}.faa"), encoding="utf-8").read().count(">"), "CDS")
