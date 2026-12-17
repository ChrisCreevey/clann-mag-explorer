# Synthetic community example

A made-up five-genome metagenome with three binning tools whose mistakes are planted on purpose, so every part of
Clann MAG Explorer has something to show. It is what the **Load example data** buttons load.

Regenerate it (deterministic — same files every time) with `node tools/make-community-example.js`.

| File | What it is |
|---|---|
| `community.fasta` | 210 contigs, ~825 kb |
| `metabat2.tsv`, `maxbin2.tsv`, `concoct.tsv` | one contig→bin table per tool (labels are the file names) |
| `coverage.tsv` | depth in two samples |
| `truth.tsv` | the real genome of every contig (not loaded by the app; for checking your reading of it) |

Marker genes are real reference proteins from the shipped 40-family set, back-translated with a GC-biased codon
choice, so each genome also has its own composition signature. Each marker gene sits on its own contig (see the note
at the bottom).

## The five genomes

| Genome | GC | Contigs | Marker families planted | Depth (s1 / s2) | Role in the demo |
|---|---|---|---|---|---|
| A | 38% | 54 | 40 (complete) | 42 / 45 | clean, high-quality reference case |
| B | 52% | 50 | 37 | 15 / 60 | high-quality, but some tools drop or steal its contigs |
| C | 66% | 43 | 32 | 92 / 11 | gets split in two by one tool |
| D | 45% | 19 | 14 | 22 / 21 | small, incomplete; two tools merge it with other genomes |
| E | 59% | 38 | 28 | 31 / 30 | split into two bins by one tool |
| junk | random | 6 | 0 | low | short contigs nobody should bin (two are left unbinned by every tool) |

(The app detects 36 of B's 37 planted genes; one falls under the search threshold. A, C, D and E are detected in full.)

## What each tool gets wrong

| Tool | Mistakes |
|---|---|
| `metabat2` | puts three genome-B contigs into A's bin (**contamination**); otherwise close to correct |
| `maxbin2` | **merges D into B**; **splits C** into two bins; **splits E** into two bins; drops two B contigs |
| `concoct` | moves two genome-C contigs into D's bin; sends one small B contig to A's bin; scatters some junk |

## Things to look for

What the app shows when this loads (checked against the live build):

- **Five putative MAGs**, one per genome, in the reconciliation table. After the majority vote A, B and C read as
  complete (HIGH tier), E as ~95% (HIGH), and D as ~47% (LOW) — D really is the incomplete one.
- **Completeness is recall-adjusted.** The app divides the fraction of the 40 families found by the search's expected
  recall (default 0.74, adjustable under *Thresholds & parameters*), so 32 planted families (C) already read as 100%.
  On this synthetic data the search finds essentially every planted gene, so the adjustment flatters the larger
  genomes; on real genomes, which are more divergent from the reference set, it is closer to right.
- **Disputed contigs.** The "Held elsewhere" / "Held here" columns pick up the planted disagreements: the 19 genome-D
  contigs that `maxbin2` merged into B's bin count as disputed for B's MAG but are held by D's MAG on the vote (two
  tools say D). Select the MAG for B or A to see the stolen contigs in the contig network, with each tool's vote.
- **Splits.** `maxbin2`'s two-way splits of C and E each match one bin from the other tools, so each shows as a single
  MAG with only half its contigs voted for by `maxbin2`.
- **Composition and coverage.** The genomes separate by GC (38 / 45 / 52 / 59 / 66%) and by depth between the two
  samples — the signal behind the outlier flags.
- **Unreferenced contigs.** Two junk contigs are in no table and are excluded on load (the header says so).

## A limitation this example works around

The marker-gene search reports at most one marker family per contig: its margin check compares each family's best
score with every other family's on the *same contig*, so two genuine marker genes sharing a contig suppress each
other. Real assemblies with long contigs that carry several single-copy genes (e.g. ribosomal protein clusters) will
therefore under-count completeness. This example avoids it by giving each marker gene its own contig.
