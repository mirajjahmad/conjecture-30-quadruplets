# Search of curated and already-assembled sources for a closer relative (2026-12-28/29)

## Headline

**No triplet-reading organism clearly closer to species 1 and 2 than the known relatives was found.**

**Two new triplet-reading organisms were found, both close to mx** (mx = the merged c1548 + c4646 + c1509 organism from Florida and Xiamen):

- **PLA**: 26.8 kb in two scaffolds, probably most of its mitochondrial genome, from biofilm on plastic in the Atlantic off North Carolina.
- **ELK**: 18.3 kb in three contigs, from a microbial mat in Elkhorn Slough, California. It is in all 12 runs of that site we could search.

They matter because mx was the weak point of the family tree: it sits next to species 1 + 2, but on one very long branch.
With PLA and ELK added, the mx group is still placed beside species 1 + 2, still with weak support (73/76; 27/59 under a second model).
One rival position, beside the relA/H group, now fits worse (AU p = 0.049; the earlier test gave 0.13). A position outside both groups is still possible (p = 0.39).

No new four-base organism was found.

## Candidates

Identity is % / aligned amino acids. SP = best of species 1 and 2; FL = best of the Florida relatives, including mx; RF = best of 1,090 reference mitochondrial genomes.
All are class (b), "about as close as the Florida relatives". None is class "closer".

### PLA

Assembly ERZ23492180 (run SRR17458640, sample SAMN24661218, study PRJNA777294; "Mature Plastic Biofilm", 33.69 N 76.62 W, 2017-05-16). Scaffold_483 (9,195 nt, contains 100 N) and scaffold_190 (17,638 nt).

| Gene | SP | FL | RF | ELK |
|---|---|---|---|---|
| cox1, first part (scaffold_483) | 76.8 / 181 | 80.4 / 184 | 74.0 / 181 | 96 / 181 |
| cox1, second part (scaffold_190) | 71.5 / 288 | 83.3 / 287 | 66.9 / 290 | 90 / 290 |
| cob | 54.6 / 366 | 64.7 / 368 | 58.3 / 367 | 82 / 362 |
| nad1 | 57.2 / 304 | 65.0 / 297 | 47.5 / 322 | 76 / 296 |
| cox3 | 49.4 / 267 | 60.4 / 265 | 48.7 / 271 | 82 / 271 |
| nad5 | 34.1 / 619 | 44.5 / 569 | 30.2 / 656 | 65 / 557 |
| cox2 | 54.5 / 224 | 55.1 / 227 | 51.9 / 237 | 81 / 225 |
| atp6 | 37.9 / 243 | 56.8 / 220 | 44.0 / 209 | 74 / 226 |
| nad4 | 34.0 / 438 | 47.1 / 350 | 35.6 / 441 | 66 / 397 |
| nad3 | 39.6 / 101 | 64.9 / 97 | 39.4 / 109 | 82 / 109 |

Also present: atp9, nad2, nad4L, nad6, and a second, partial copy of the start of cox3.

- **Reading frame:** intact, no stop codons. One 2-nt slip in the nad4 alignment, not at a UCU/UCC codon.
- **Codons:** UCU+UCC 87, UCA+UCG 141 (38%), over 3,332 aligned amino acids.
- **Are the two scaffolds one molecule?** Probably. cox1 stops at residue 181 on one and continues at 181 on the other, with a 6 nt overlap. No raw read crosses the join; one read pair does, with a normal insert (309 nt; median 274).

### ELK

Assembly ERZ781359 (run SRR4030105, study PRJNA336658). NODE_7880 (6,583 nt), NODE_8794 (6,084 nt), NODE_9849 (5,620 nt).

| Gene | SP | FL | RF |
|---|---|---|---|
| cox1 | 72.6 / 470 | 79.3 / 474 | 68.0 / 482 |
| cob | 55.5 / 364 | 67.1 / 368 | 55.6 / 369 |
| nad1 | 54.1 / 307 | 63.5 / 299 | 47.6 |
| cox3 | 50.9 / 267 | 60.6 / 264 | 47.6 / 271 |
| nad5 | 35.4 / 622 | 47.2 / 534 | 33.0 |
| cox2 | 55.3 / 228 | 56.2 / 226 | 53.1 / 228 |
| atp6 | 38.9 / 247 | 54.3 / 223 | 39.6 / 240 |
| nad4 | 35.3 | 46.6 / 350 | 35.2 |
| nad3 | 40.4 / 109 | 66.0 / 97 | 39.3 / 112 |

- **Reading frame:** intact, no stop codons. Three small slips in the poorly conserved nad4 and nad5, none at a UCU/UCC codon.
- **Codons:** UCU+UCC 71, UCA+UCG 136 (34%), over 3,365 aligned amino acids.
- **Confirmation:** contigs at least 95% identical in protein occur in all 12 Elkhorn Slough runs searched (94 to 2,844 amino acids per run), in an independent assembly.
- **Not certain:** NODE_214393 (846 nt, atp9 only) has a different read depth and may be another organism. It is not counted above.

PLA and ELK are 75.4% identical to each other over 3,162 aligned positions, 60-62% to mx and 47-49% to species 1 and 2.

### Placement

Existing 17-gene alignment of `results/hunt-2026-12-29` plus PLA and ELK. Support is SH-aLRT/UFBoot.

| Grouping | Partitioned model | LG+C20 |
|---|---|---|
| ELK + PLA | 100/100 | 100/100 |
| M2 + (ELK, PLA) | 51/71 | 81/85 |
| mx + M2 + ELK + PLA | 100/100 | 100/100 |
| that group beside species 1 + 2 | 73/76 | 27/59 |

AU test for the position of the group: beside species 1 + 2 p = 0.62; outside both that pair and the relA/H group 0.39; beside the relA/H group 0.049; beside E263 0.016; the other two positions below 0.001.

### Fragments, too short to place

| Fragments | Where | Nearest | Codons UCY / UCR | Note |
|---|---|---|---|---|
| 3 contigs, 961-1,064 nt (cox1, cox2, nad1) | plastic biofilm off Georgia, SRR17458605 | ELK 92% cox1; PLA 87% cox2; both 78% nad1 | 15 / 40 | Another member of the mx group. One frame slip in nad1 |
| 5 contigs, 533-922 nt (cob, cox2, nad1) | Elkhorn Slough mat, SRR4030107, SRR5256710 | D275: cob 84%, 84% and 72%; cox2 81%; nad1 77% | 15 / 22 | May be more than one organism |
| 2 contigs, 382 and 243 nt (cob, cox1) | plastic biofilm, Ashmore Reef, Australia, SRR27352957 | H: 99% and 100% | not counted | Known organism H, new place |
| 2 transcripts, 512 and 261 nt (nad7, nad11) | seaweed *Fucus vesiculosus* transcriptome, GLQY01 | nad7: species 2 67% / 170, *Labyrinthula* 63%; nad11: relA 63% / 86 | 3 / 5 | nad7 is unknown in the other relatives, so "ahead" means little |

Auckland harbour plastic (PRJNA1163745) and the Elkhorn runs hold many more pieces under 120 amino acids from the same families. None is convincingly closer to species 1 and 2.

**Extra outgroup:** CGCGKZ010000012 (28,207 nt, from the coralline alga *Mesophyllum expansum* set) is a *Labyrinthula*-like mitochondrial genome (cob 63%, nad1 61%, nad5 53%, nad7 74% to MT267870). Not a candidate, but useful for rooting.

## Sources

"Reversed" are nonsense sequences that must not be found. Unless stated, every chunk searched contained 4 known Florida contigs and 4 reversed ones: **all known contigs were found and no reversed one, in every completed source.**

### Searched completely

| Source | Size | Outcome |
|---|---|---|
| Wideman 2020 single-cell mitochondrial contigs (figshare 7314728) + GenBank MK188935-47, MN082144-45 | 596 + 15 contigs | nothing |
| GenBank mitochondrial, protist | 179,448 seqs, 0.25 Gb | nothing |
| GenBank mitochondrial, environmental + titled "uncultured" | 75,826 seqs | nothing |
| GenBank uncultured eukaryotes, uncultured stramenopiles, all Bigyra | 79,257 + 187,096 + 340,997 seqs | nothing |
| WGS genomes, Bigyra | 134 sets, 2.6 Gb | nothing |
| TSA transcriptomes, stramenopiles | 333 sets, 15.9 Gb | GLQY01 fragments |
| TSA, marine metagenomes | 109 sets, 10 Gb | ties with ordinary genomes only |
| Tara single-cell genomes (MAST-3, MAST-4, chrysophytes; Genoscope) | 8 sets, 0.19 Gb | nothing |
| BBMO single-cell genomes (Zenodo 18786764) | 147 cells, 11.7 Gb | nothing |
| 22 flagellate transcriptomes (figshare 22148027); eKOI cox1 database | 0.13 Gb; 15,947 seqs | nothing |
| EukProt v3 proteins and transcriptomes | 28.2 M proteins; 6.8 Gb | nothing |
| MMETSP re-assemblies (Zenodo 3247846) | 32.1 M transcripts, 23.2 Gb | nothing |
| Florida coral metagenome assemblies (Zenodo 11493752) | 19.8 Gb | nothing |
| Tara Southern Ocean contigs >= 1.5 kb | 1.8 Gb | nothing |
| ColabFold environmental + UniRef proteins (includes MGnify, BFD, MetaEuk, SMAG, TOPAZ), 21 queries | 245,931 hits | four MGnify proteins, all from the ELK assembly |
| Elkhorn Slough mat: ERZ781359 + 12 sibling runs (Logan) | 0.7 + 10.7 Gb | **ELK**, D275-like fragments |
| ENA microbial mats and similar | 30 of 32 assemblies, 7.3 Gb | nothing |
| Atlantic plastic debris PRJNA777294: 88 assemblies (contigs >= 1 kb), then 71 of 72 runs (Logan) | 7.1 Gb for the runs | **PLA**, fragments of another mx-group organism |
| Ashmore Reef and Auckland plastic, PRJNA1057347 + PRJNA1163745 (Logan) | 132 runs, 17.5 Gb | fragments of known families, incl. H |

### Searched in part

| Source | Done | Not done |
|---|---|---|
| WGS, marine metagenomes | 2,535 of 3,413 sets, 12.6 of 392 Gb, smallest first | the large sets |
| WGS, other protists | 506 of 1,736 sets, 3.2 of 120 Gb | the large sets |
| ENA assemblies of sea squirts, corals, algae, biofilm, molluscs, worms | 2 of 323 | nearly all |
| Tara Oceans contigs >= 2.5 kb (searched at >= 4 kb) | 8 of 11 regions: 3.54 M contigs, 27 Gb. Nothing | north and south Indian Ocean; Southern Ocean (only its >= 1.5 kb subset, above) |
| NCBI remote BLAST | env_nt (cox1), env_nr, core_nt (cox1, cob; no animals, fungi, plants). Best were bacterial or known labyrinthulids (cox1 up to 73.6%, cob 66%). Known labyrinthulids found | see below |

### Failed or dropped

- **NCBI nr:** three attempts, all timed out. **TSA (tsa_nt, tsa_nr) remote BLAST:** no result returned; the TSA files were searched locally instead. **core_nt with five genes at once:** hit NCBI's CPU limit.
- **METdb:** the site now leads only to general pages, no download. Its overlap with MMETSP was not checked.
- **MATOU v1.5 (Tara genes):** download stopped at the time limit; not searched, partial file deleted. **Ocean Gene Atlas:** not queried, since MATOU is its database.
- **MGnify protein pages and API:** 404. Hits were traced with the 2019 mapping file instead.
- **figshare 31292452 curated mitogenomes:** downloaded, not searched (mostly animals, fungi and plants; repeats GenBank).
- **Tara 2.5 kb archive:** the first download was corrupt, so regions were fetched one by one; three did not finish in time.
- **Single files:** SRR6201537 and SRR17458638 are not in Logan; 2 freshwater mat assemblies were corrupt; 8 WGS sets could not be downloaded.
- **Not started:** seaweed and sponge WGS, marine host TSA, remaining protist TSA, large stramenopile WGS. Lists are in `data/hunt/curated/meta/`.

## Controls

| Test | Result |
|---|---|
| 8 known Florida contigs, with all Florida proteins hidden | 8 of 8 found. Single genes can still fall behind the references, so the rule can miss a contig that carries only one gene |
| The same contigs reversed | 0 found |
| Species 1's own contigs, with its proteins hidden | 196 of 274 found, so four-base organisms are detectable despite frameshifts |
| 4 known + 4 reversed contigs in every chunk (14 known in protein sets) | all found; 0 reversed |

## Method

Same as `src/hunt/screen.py`: DIAMOND blastx, genetic code 4, no masking; first against the known relatives (E <= 1e-6), then hits against the full panel, comparing best scores per gene. A contig was looked at when SP or FL beat RF at >= 45% identity over >= 60 amino acids.
atp9 and nad4L alone were ignored. **Codon use was never used to find or rank candidates;** codons were counted afterwards.

## Limitations

- "Not found" covers only what was searched. The big marine sets, where a rare organism is most likely, are mostly unsearched.
- Fast first-pass settings can miss relatives with short or very divergent contigs.
- Sources finished before 01:12 on Dec 29 (stramenopile TSA, Bigyra WGS, Wideman, most GenBank sets) used the panel as it was before mx was added as one sequence. Its Florida pieces were already in it.
- Later finds (H, A589, B607, C715, D275, E263, M2) were not in the search panel. Hits were compared with them afterwards.
- PLA has about 7x read depth; ELK about 3.5-3.9x. Single codons may be wrong.
- PLA's two scaffolds are treated as one organism on the evidence above. ELK's three contigs are grouped by equal depth, non-overlapping genes and equal similarity to PLA.
- Placement beside species 1 + 2 is weakly supported and may still be affected by the group's long branch.

**Practical lead:** the archives label 4,900 runs "plastisphere metagenome" (439 of them whole-genome or RNA data). When checked on Dec 29, **none was in `data/hunt/list*.txt`**.
Plastic biofilm gave the best find here. This search covered three of those studies; still open are marine sets such as PRJNA1163968 (Auckland, RNA) and PRJNA1259746 (Sagami Bay, deep sea). Several others are wastewater or river plastic.

## Reproduce

From the repo root, `PYTHONIOENCODING=utf-8 PYTHONPATH="src;src/tree;src/hunt"`, scripts in `src/hunt/curated/`, run with `.venv/Scripts/python.exe`:

1. Lists and downloads: `get_genbank.py`, `figshare_wideman.py`, `lists.py`, `ena_assemblies.py`, `big.sh dl`, `pget.py URL OUT`.
2. Search: `scan.py SOURCE LIST` (single files), `batch.py SOURCE LIST` (many small sets), `queue.sh`, `big.sh scan`, `tara.sh A` and `tara.sh B`; `colabfold.py` and `ncbi_blast.py` for remote searches. All resume; `MINLEN` sets the shortest contig.
3. Controls: `control.py`. Totals: `summary.py`.
4. Candidates: `pick.py OUT.fa SOURCE`, `versus.py OUT.fa` (identity to each known organism), `evaluate.py FASTA OUT.json` (frame, codons).
5. Join of PLA: `join_reads.py`, `join_pairs.py`. Placement: `place.py pieces|align|trees|au`. FASTA: `make_fasta.py`.

Data: `data/hunt/curated/` (77 GB of downloads in `big/`, safe to delete). Sequences: `results/hunt-curated-2026-12-28.fa` (19 records).
No email, name or other personal detail was sent to any service.
