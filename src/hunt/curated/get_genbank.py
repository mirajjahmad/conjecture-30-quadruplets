"""Download the GenBank nucleotide sets searched as source 'genbank' (E-utilities, history server). With arguments: only those sets."""
import os, sys
sys.path.insert(0, os.path.dirname(__file__)); from eutils import fetch
D = "data/hunt/curated/genbank/"; os.makedirs(D, exist_ok=True)
Q = {"mito_protist": "mitochondrion[filter] AND 300:400000[slen] AND eukaryota[organism] NOT metazoa[organism] NOT fungi[organism] NOT viridiplantae[organism]",
     "mito_envsamples": "environmental samples[organism] AND mitochondrion[filter] AND 300:400000[slen]",
     "uncultured_mito_title": "(uncultured[title] OR environmental[title] OR metagenome[title] OR \"single cell\"[title]) AND mitochondri*[title] AND 300:400000[slen]",
     "uncultured_euk": "environmental samples[organism] AND eukaryota[organism] AND 3000:400000[slen] NOT mitochondrion[filter]",
     "uncultured_strameno": "environmental samples[organism] AND stramenopiles[organism] AND 1000:400000[slen] NOT mitochondrion[filter] NOT \"ribosomal RNA\"[title]",
     "bigyra_nuccore": "bigyra[organism] AND 300:400000[slen] NOT wgs[filter] NOT tsa[filter]",
     "widemann_sags": "MK188935:MK188947[accn] OR MN082144:MN082145[accn]"}
with open(D + "list.tsv", "w", newline="\n") as L:
    for k, q in Q.items():
        L.write(f"{k}\t{D}{k}.fna\tnt\n")
        if k not in sys.argv[1:] and len(sys.argv) > 1: continue
        c, n = fetch("nuccore", q, D + k + ".fna"); print(k, "records", c, "sequences written", n, flush=True)
