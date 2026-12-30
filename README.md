# Conjecture 30 — four-base proline codons in two marine protists

Independent in-silico re-test of Claude Conjecture **#30**:
*"Mitochondria of two marine protists may encode most prolines with four-base codons."*

Source: https://conjectures.claude.com/genome-gazing/30 (the page's own text and data files are not copied here).
This is an independent check, not affiliated with or endorsed by Anthropic. Most of the code, analysis and write-ups were
produced with Claude Code. Nothing here has been peer reviewed.

## [Evidence audit](results/audit-2026-12-29.md)

With both focal species removed from the protein reference panel, 133 of 154 aligned UCU/UCC units span four bases in the two protists, versus 0 of 510 in relatives. Of those 133, 127 align opposite proline. Counts depend on the reference panel. These observations support the frame pattern but leave ribosome movement unresolved.

The audit revises the earlier interpretation of Q2. Low use in relatives tracks a broader codon preference, and the reconstructed node predates an unsampled branch. The order of events remains open.

## Results so far (2026-12-29)

| Question | Result | Details |
|---|---|---|
| Do UCU/UCC take a fourth base and line up with proline? | **Held up.** Species 1, other samples: 95 of 96 UCU/UCC are quadruplets. Species 2: 44 of 44 in the main contig, 54 of 55 in five more | [aligner](results/ws-a-2026-12-24.md), [replication](results/replication-2026-12-24.md) |
| Is proline tRNA A37 unusual? | **Held up.** 0 of 240 stramenopile records have it, but 24.9% of all records do, mostly animals | [tRNA survey](results/ws-b-2026-12-24.md) |
| Four-base decoding, or ribosome slippage? | **Not settled.** Sequence alignment cannot tell them apart | |
| Q1: do quadruplets preserve dispensable prolines? | **Too little data** | [power check](results/q1-power-2026-12-24.md) |
| Q2: did UCU/UCC empty out before lengthening? | **Timing unresolved.** Newly found three-base relatives and *Labyrinthula* have nearly emptied UCU/UCC (0-9% of UCN codons); the ancestor is estimated at about 8-15% (range 2-33%). But that leans on four relatives (23-25% without them), and one family that may be the closest three-base relatives still uses them (20-48%). No clearly closer relative was found | [hunt for relatives](results/q2-hunt-2026-12-29.md), [curated collections](results/hunt-curated-2026-12-28.md) |
| Q2, tRNA: did the serine tRNA gene change? | **No visible change.** Its anticodon loop shows no consistent difference between organisms that emptied UCU/UCC and those that use them; a chemical modification would not show. New clue: both four-base species carry an extra serine tRNA (CGA) that none of 236 published stramenopile genomes has | [serine tRNA](results/trna-ser-2026-12-29.md) |
| Is the four-base code older than species 1 and 2? | **Probably.** A third close organism has four bases at all 16 sites covered, from few reads. The source page already reports a third four-base species; whether it is the same one was not checked | [same report](results/q2-hunt-2026-12-29.md) |

**Correction (2026-12-29):** earlier versions spoke of four triplet-using relatives. Three of them (c1548, c4646, c1509) are one
organism, so there were two. Reports dated 2026-12-28 still use the old count.

## The claim

In two unnamed marine protists (probable stramenopiles), mitochondrial genes stay in
frame only if nearly every `UCU`/`UCC` codon is extended by a fourth base (A, G or U).
These four-base units align with conserved prolines in reference proteins and would
account for ~85% of mitochondrial prolines.

Key numbers from the page, which we aim to reproduce or refute:

| Claim | Reported value |
|---|---|
| UCU/UCC codons keeping frame only as quadruplets | 187 of 188 |
| Forward (+1) vs backward (−1) frameshifts, species 1 | 95 vs 2 |
| Forward frameshifts within 2 codons of UCU/UCC (sp1) | 83 near vs 12 elsewhere |
| Same, species 2 | 76 near vs 5 elsewhere |
| Conserved quadruplet sites aligning with proline | 74/77 (sp1), 62/65 (sp2) |
| Control triplets UCA/UCG aligning with proline | 4 of 94 |
| In-frame CUN aligning with proline | 0 of 20 (leucine at 12/20) |
| Quadruplet counts sp1/sp2 | UCUA 56/49, UCUG 22/17, UCUU 18/16, UCCG 4/4, UCCA 1/3 |
| RNA observations retaining the fourth base | 938 of 940 |
| Proline tRNA position 37 = A; absent in stramenopile RefSeq | 0 of 238 |

## The two open questions (both fully computational)

1. **Do four-base codons preserve even dispensable prolines** by turning base
   substitutions into frameshifts? Test: proline loss rate vs triplet-using relatives.
2. **Did a serine tRNA stop reading UCU/UCC before they lengthened?** Test: find
   relatives that avoid UCU and UCC while keeping UCA/UCG as serine.

The page's own stated weakness, and our main target:
> "Ribosomal slippage onto CUN, rather than four-base decoding, remains the default
> explanation." … "How the quadruplets are read therefore remains open."

## Verified environment (all tested on this machine, 2026-12-24)

Windows 11, i9-14900KF (24c/32t), 32 GB RAM, 1.7 TB free. **No WSL, no Docker, no C compiler.**

| Tool | Status |
|---|---|
| Python 3.12.16 via `uv` | venv at `.venv` |
| `pyhmmer` 0.12.3 | works (HMM search verified) |
| `biopython` 1.89, `biotite` 2.0.0, `numpy`, `polars`, `zstandard` | works |
| `ViennaRNA` 2.8.0 | works (RNA folding verified) |
| MMseqs2 (win64) | works **only via `mmseqs/mmseqs.bat`**, not `bin/mmseqs.exe` directly — the workflows need the bundled busybox/cygwin |
| NCBI eutils, ENA portal, UniProt, AlphaFold, RCSB | all reachable |
| `VIA-align`, ARAGORN, tRNAscan-SE, Infernal | **unavailable** (need Linux/gcc) |

### Data access — established facts

- **Logan** (pre-assembled SRA contigs) is public and works:
  `https://logan-pub.s3.amazonaws.com/c/{ACC}/{ACC}.contigs.fa.zst`
  FASTA headers are `>{ACC}_{index}`.
- **Only `SRR12108688_276365` is confirmed to be a Logan contig.** The conjecture's
  `ERR13828567_*` and `SRR35862876_*` IDs probably come from Anthropic's *own* assembly:
  Logan's `ERR13828567_10197` is a 40 kb contig with no significant mito homology. This is
  an inference; the other named IDs had not been searched when this was written. Species-1 contigs must be **reassembled**
  from reads using the page's 25-mer recruitment method.
- RefSeq mitochondrion division: `mitochondrion.1.genomic.gbff.gz` (403 MB) — contains
  annotated tRNA features, so the position-37 survey needs **no** tRNA predictor.
- `SRR12108688` raw fastq is 56 GB; Logan avoids downloading it.

### Already confirmed here

`data/SRR12108688_276365.fa` (8,952 bp, GC 31.6%) is genuinely mitochondrial:
MMseqs2 vs *Phytophthora infestans* mito proteins gives E=3.2e-59 (218 bits).
Critically, **the same reference protein hits in multiple frames at overlapping
coordinates** (`NP_037603.1_9`, apocytochrome b, in minus-frames 0, 1 and 2 across
about nt 4863–5980 of the reverse complement). This is suggestive of frameshifts
interrupting a gene, but is not proof of them or of quadruplet decoding.

Correction (2026-12-24): this section first gave the span as "nt 1622–1976". Those were
amino-acid positions in the translated frames.

An early 11-aa sliding-window frame test is **invalid**: because of the coordinate error
above it scanned nt 1600–2000, outside the cob gene. It is not evidence either way. A proper frameshift-aware aligner is required.

## Ground rules

- Every claim in `results/` must be reproducible by a script in `src/`.
- Report null and contradictory results. The page itself lists its limitations; ours must too.
- Positive and negative controls are mandatory, not optional.
- Never overwrite a result file; write a new timestamped one.
