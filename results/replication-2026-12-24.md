# Replication on contigs the aligner was not developed on (2026-12-24)

The WS-A aligner and its scoring functions were run unmodified, with default settings, on the
species-1 contigs (12 from `ERR13828567`, 21.6 kb) and five species-2 contigs not used in WS-A
(12.7 kb). WS-C chose the contigs without using codons or reading frames. Strict "near" (UCU/UCC
heads a codon within two codons, in the aligned frame) is the primary definition.

| Measure | Page sp. 1 | Species 1 | Species 2, five new contigs | Species 2, WS-A contig |
|---|---|---|---|---|
| +1 / -1 shifts, unbiased | 95 / 2 | 87 / 3 | 51 / 1 | 39 / 4 |
| +1 near / elsewhere, strict | 83 / 12 | 74 / 13 | 40 / 11 | 31 / 8 |
| +1 near / elsewhere, either-frame | 83 / 12 | 83 / 4 | 48 / 3 | 36 / 3 |
| UCU/UCC as quadruplet / triplet | 187 / 1 (both species) | 95 / 1 | 54 / 1 | 44 / 0 |
| UCUA / UCUG / UCUU / UCCG / UCCA | 56 / 22 / 18 / 4 / 1 | 51 / 21 / 18 / 4 / 1 | 30 / 11 / 7 / 5 / 1 | 26 / 7 / 9 / 0 / 2 |
| Conserved quadruplet sites at proline | 74 of 77 | 79 of 79 | 46 of 46 | 35 of 35 |
| Conserved UCA/UCG sites at proline | 4 of 94 (pooled) | 2 of 57 | 1 of 34 | 1 of 26 |
| Quadruplet share of prolines | 84% | 83% | 86% | 83% |

- Strict near fraction, species 1: 85% against the page's 87% (Fisher p = 0.67).
- Loci open end to end: 16 of 17 (species 1) and 6 of 6 (species 2) with the four-base rule; 0 with triplets.
- Reference-free scan, DNA in stop-free runs of 450 nt or more: species 1 has 12,216 nt under UCU/UCC,
  2,783 under triplets and 3,805 under the best of 31 other codon pairs. Species 2: 7,405 / 1,625 / 2,260.
- Second source: of 95 species-1 quadruplets, 89 have matching flanks in Yellow Sea contigs
  (PRJNA1348496) and all 89 have exactly four bases between them. Six could not be matched.

## Exceptions

- **cox3, both species, same site.** `GGU UCU AAC UUUA`: the aligner reads UCU as a serine triplet and puts
  the extra base two codons later. `UCUA ACU UUA` also fits the DNA. The extra base is there; its position is ambiguous.
- **nad2, species 1.** Not open to the end only because the alignment steps over the terminal stop. The ORF covers 99.9%.

## Limitations

- Conserved-site counts come from quadruplet-favouring mode, and our conserved-site rule differs from the page's.
- The page's species-1 contigs and ours are assemblies of overlapping public runs. This re-tests its analysis;
  it is not evidence from new organisms.
- Agreement is between assemblies. Raw reads and RNA were not checked.
- The two species share most sites, so they are not independent evidence.
- Alignment cannot separate four-base decoding from +1 slippage.

Reproduce: `PYTHONPATH=src .venv/Scripts/python.exe src/checks/replicate.py <new-output.json>` and
`src/checks/exceptions.py`.
