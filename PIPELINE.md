# EDU Sequence Pipeline

This pipeline turns immune-receptor sequences into a similarity network:

```text
FASTA / AIRR TSV
  -> normalize, filter, deduplicate
  -> optional DNA-to-protein translation
  -> MAFFT multiple sequence alignment
  -> pairwise distances on aligned columns
  -> dense Prim MST
  -> TSV/JSON/PNG outputs
```

Use the cloned environment that contains MAFFT:

```bash
conda activate bv2026_msa
```

## IMGT FASTA Example

```bash
python EDU/immune_pipeline.py \
  --input-fasta EDU/data/IMGT_V-QUEST_reference_directory/Bos_taurus/IG/IGHD.fasta \
  --output-dir EDU/results/pipeline_bos_ighd_prod \
  --prefix bos_ighd \
  --alphabet dna \
  --mafft-mode globalpair \
  --gap-policy count \
  --pics
```

This is the best first example: `IGHD.fasta` is small, interpretable, and has
real duplicated D-segment sequences.

## BCR TSV Example

```bash
python EDU/immune_pipeline.py \
  --input-tsv EDU/data/BCR_data.tsv \
  --tsv-sequence-column sequence_vdj \
  --where locus=IGH \
  --productive-only \
  --limit 80 \
  --output-dir EDU/results/pipeline_bcr_igh_sample \
  --prefix bcr_igh_sample \
  --alphabet dna \
  --mafft-mode auto \
  --gap-policy ignore-pairwise \
  --pics
```

For full repertoires, start without `--pics` and with a sensible `--limit`.
MSA and all-pairs distances scale roughly with the number and length of
sequences.

## Outputs

Each run writes:

```text
<prefix>.00_report.json           parameters, counts, and output paths
<prefix>.01_cleaned.fasta         normalized/deduplicated input for MAFFT
<prefix>.01_records.tsv           record metadata and dedup counts
<prefix>.02_aligned.fasta         MAFFT alignment
<prefix>.02_mafft.log             MAFFT stderr/strategy log
<prefix>.03_mst.tsv               MST edges: from, to, distance
<prefix>.03_nodes.tsv             node stats: count, gaps, ungapped length
<prefix>.03_distance_matrix.tsv   pairwise distances, for small/medium N
<prefix>.04_mst.png               MST graph picture, if --pics
<prefix>.04_distance_heatmap.png  distance heatmap, if --pics
```

## Distance Modes

`--gap-policy count` treats `-` as a normal alignment character. This is strict
and makes insertions/deletions contribute to distance.

`--gap-policy ignore-pairwise` ignores positions where either sequence has a
gap. This focuses on substitutions in comparable residues/nucleotides.

`--gap-policy ignore-double-gap` ignores only columns where both sequences have
gaps.

Add `--normalize-distances` to output p-distances instead of raw mismatch counts.

## Tests

```bash
conda run -n bv2026_msa python -m unittest EDU/test_immune_pipeline.py
```

## Interactive GUI

Run the local GUI:

```bash
conda run -n bv2026_msa python EDU/pipeline_gui.py --port 8765
```

Open:

```text
http://127.0.0.1:8765
```

The GUI is a desktop-style single-page app with a **left icon navigation rail**
and dedicated screens (Analyze · Alignment · Network · Heatmap · Composition ·
Tables · Report · Jobs), a persistent stage stepper, and a top metrics bar.

It supports:

- existing local FASTA/TSV paths and drag-and-drop uploads;
- FASTA and AIRR/10x-like TSV inputs;
- optimized, global, local, and fast MAFFT modes;
- deduplication, optional DNA translation, TSV filters, productive-only filter;
- optional IMGT/reference best-hit annotation via Biopython;
- a 9-node pipeline **stepper** plus live job status, logs, and metrics;
- **live MAFFT progress** streamed per step (long alignments no longer look stalled);
- a **colored alignment viewer** (nucleotide/amino-acid letters, consensus row,
  position ruler, zoom) that scales to thousands of sequences via a
  virtualized canvas;
- an **instanced 3D MST graph** that handles thousands of nodes without
  freezing (grid-bucketed layout that settles then freezes);
- result tabs that **always render at any scale**: a 2D radial **MST** tree, a
  downsampled pairwise **Heatmap**, a per-column residue **Composition** chart
  (Geneious-style), plus **Tables** and the JSON **Report**;
- TSV previews and a `?job=<id>&tab=<name>` deep-link to reopen a finished run
  on a specific tab.

The design (palette, Manrope type, pill buttons, cards, brand mark) is adapted
from the reference material in `EDU/ozon.design.example/`. See
[docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) and [docs/PLAN.md](docs/PLAN.md).
