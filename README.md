<p align="center">
  <img src="assets/icon.png" alt="IGV-Rust Icon" width="128" />
</p>

# IGV-Rust — Native Rust Integrative Genomics Viewer

A fast, pure-Rust desktop Integrative Genomics Viewer (IGV) built with `eframe`/`egui`, `noodles`, `bigtools`, and `resvg`. Zero JVM or WebView dependencies—compiles to a single native binary or macOS `.app`/`.dmg` bundle with GPU-accelerated 2D canvas rendering.

## Core Capabilities

### Supported Genomics Formats
- **Reference Genomes**: FASTA (`.fa`, `.fasta`, `.fna`) with `.fai` or automatic in-memory indexing, plus BGZF-compressed `.fa.gz` (`.fai` + `.gzi`).
- **Alignments**: BAM (`.bam` + `.bai` indexed or unindexed fallback), SAM (`.sam`), and CRAM (`.cram` + `.crai` with reference FASTA).
- **Variants**: VCF (`.vcf`, `.vcf.gz` + `.tbi` tabix) and BCF (`.bcf` + `.csi`) with per-sample genotype matrices.
- **Annotations**: GFF3 / GTF (`.gff`, `.gff3`, `.gtf`, plain or `.gz`) with full gene/transcript exon-CDS-UTR models and gene name search; BED (`.bed`, `.bed.gz`, BED3–BED12) and BigBed (`.bb`, `.bigBed`).
- **Quantitative Signal Tracks**: BigWig (`.bw`, `.bigWig`) and BedGraph (`.bedGraph`, `.bg`, `.gz`).

### IGV Visualization & Analysis
- **Chromosome Ideogram** with UCSC `cytoBand.txt` / `cytoBandIdeo.txt` Giemsa G-banding support (auto-discovered alongside FASTA or loaded via `File -> Load CytoBand`) and interactive drag/click viewport scrubber.
- **Genomic Ruler** with click-and-drag zoom selection and navigation history (Back/Forward).
- **Reference Sequence & 3-Frame Amino Acid Translation** with strand flipping (`+` / `-`) and sequence copy (forward & reverse complement).
- **Lightweight Sequence Alignment (BLAT-like, `Cmd/Ctrl+F`)**: Pure-Rust query-indexed k-mer seed-chain-align tool for rapidly locating primers, probes, reads, or spliced cDNA fragments across the loaded reference (supports mismatches, indels, multi-exon splicing, and multi-FASTA). Includes a virtualized multi-hit results drawer with chromosome distribution pills, pairwise alignment preview, ideogram & canvas hit overlays, one-click `Pin Track`, and LRU caching + adjacent-hit prefetching for instant switching (`F3` / `Shift+F3`).
- **JBrowse 2-Style Feature Sequence Inspector**: Click any gene/transcript/BED feature to view, highlight, copy, or save FASTA for **CDS**, **Protein (phase-aware)**, **cDNA (spliced exons)**, **Individual Exons (Multi-FASTA)**, **Genomic (full introns)**, **Genomic ± Up/Downstream flanks**, and **Genomic (collapsed introns)**, with automatic `5'→3'` minus-strand reverse complementation and per-exon copy buttons.
- **Alignment Track**:
  - Coverage pileup histogram with classic allele-frequency mismatch stacking (`>= 20%`).
  - **Sashimi / Splice Junction Arcs** computed from CIGAR `N` skips with read counts & strand coloring.
  - Display modes: **Expanded**, **Squished**, **Collapsed**, and **View as Pairs** (mate connectors).
  - Color by: Insert Size & Pair Orientation, Strand, First-of-Pair Strand, Insert Size, Pair Orientation, Read Group (`RG`), MAPQ, or Gray.
  - Sort by Start, Base at Center, Strand, MAPQ, Insert Size, Read Group; Group by Strand, Read Group, Pair Orientation, or First-of-Pair Strand.
  - Quality-shaded mismatches, purple `I` insertion markers, deletion bars, and soft-clipped base overlays.
- **Interactive Inspector Panel**: Click any read, variant, gene/feature, or coverage position to view decoded SAM flags, tags, genotypes, attributes, copy sequence, or jump to mate.
- **Workflow & Engineering**:
  - Built-in **TP53 Demo Dataset** available on the welcome screen, in the File menu, or with `--demo`.
  - Drag & drop files directly onto the window.
  - Bookmarks / Regions of Interest (ROI) manager with BED import/export.
  - Session save/load (`.json`).
  - Publication-quality **Vector SVG** and **HiDPI PNG (2x)** snapshot export.
  - **IGV-compatible Local TCP Socket Server** (default `127.0.0.1:60151`) and batch script runner (`--batch`).

## Browsing large datasets

File imports run in order, and tracks load in parallel. Dimmed tracks marked **Loading** show a preview of the previous overlapping window. Click a record after the loading label clears. The track header or its tooltip identifies indexed and sequential access. Reopen a track after replacing its data or index on disk.

- At 150 kb or less, coverage and splice counts include every alignment passing the active filters. The displayed reads are sampled above 4,000. The header reports displayed and eligible counts.
- Above 5,000 annotations, 10,000 variants, or the cohort detail budget of 500,000 genotype cells, zoom in for individual records. The overview counts each overlapping record at its first visible base.
- BigWig overviews use covered-base weighted averages. Zoom summaries approximate the distribution within each summary interval. Gaps are excluded from the average.
- Batch snapshots wait for current track data. A failed query blocks snapshot writing and displays an error.

See [release notes](CHANGELOG.md) for version details.

## Build & Run

```bash
# Run directly (starts with a clean workspace; drag & drop files or use File menu)
cargo run --release

# Launch with the built-in TP53 Demo Dataset
cargo run --release -- --demo

# Open your own reference FASTA and tracks
cargo run --release -- \
  --genome /path/to/hg38.fa \
  --cytoband /path/to/cytoBandIdeo.txt.gz \
  --track /path/to/sample.bam \
  --track /path/to/variants.vcf.gz \
  --track /path/to/genes.gff3 \
  --track /path/to/chipseq.bw \
  --locus chr17:7668400-7687550

# Start in dark theme
cargo run --release -- --dark
```

## Verification

```bash
cargo test --locked
cargo test --locked --release --test viewport_bench -- --ignored --nocapture
```

The opt-in benchmark synthesizes 100,000 alignments and compares SAM, unindexed BAM and indexed BAM. It reports the first egui update and the time until the target locus and read count are available. It excludes GPU presentation. Each measurement uses 21 pans after warm-up, at 200 bp per step over a 1 kb window.

## macOS Packaging, Code Signing & Notarization

```bash
SIGN_IDENTITY="Developer ID Application: Your Name (TEAMID)" \
NOTARY_PROFILE="your-notarytool-profile" \
./scripts/package_macos.sh
```

This builds `dist/IGV-Rust.app` and `dist/IGV-Rust-<version>-macOS-<arch>.dmg`, signs with Hardened Runtime, submits to Apple Notarization, and staples the ticket.

### Remote Control (IGV Socket Protocol)

While `igv-rust` is running (default port `60151`), send commands from any terminal or script:

```bash
printf "goto chr17:4330-4450\nsort base\nsnapshot tp53_exon5.png\n" | nc 127.0.0.1 60151
```
