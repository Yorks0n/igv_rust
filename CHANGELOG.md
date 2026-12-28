# Changes

## 0.3.1

- Fix macOS file open/save dialogs (`NSOpenPanel` / `NSSavePanel`) so `Edit` menu shortcuts (`Cmd+V`, `Cmd+C`, `Cmd+X`, `Cmd+A`, `Cmd+Z`) work properly inside native panels and `Cmd+Shift+G` Go-to-Folder sheets.
- Support pasting a copied local file or folder (Finder `Cmd+C` or copied path text) directly with `Cmd+V` inside macOS file dialogs to immediately jump to that folder or the copied file's parent directory.

## 0.3.0

- Add a lightweight pure-Rust BLAT-like sequence alignment tool (`Cmd/Ctrl+F`, toolbar `BLAT`, or `Tools -> Sequence Alignment / BLAT`) to quickly locate DNA/RNA or multi-FASTA fragments on the loaded reference genome without external index files.
- Support adaptive 2-bit k-mer seeding with bitset filtering, streaming chunked reference scanning (parallel across chromosomes for plain FASTA and in-memory genomes), Gotoh banded affine-gap Smith-Waterman refinement, and multi-exon spliced chaining (`N` skips with canonical splice-boundary scoring).
- Display multi-locus results in a resizable bottom drawer with chromosome distribution filter pills, strand/exact filters, sortable virtualized hit table (`ScrollArea::show_rows`), query-coverage minimap, and lazily cached pairwise alignment viewer; show hits on the chromosome ideogram, an interactive BLAT canvas strip with mismatch/indel overlays, and vertical highlight guides across tracks, plus one-click `Pin Track` and Inspector `BLAT Seq`.
- Add `Arc`-backed O(1) `TrackCache`, bounded LRU reference/track viewport caching, and low-priority background prefetching of adjacent hits for instantaneous, flicker-free switching via clicks, `F3` / `Shift+F3`, or `Up` / `Down`.

## 0.2.0

- Open files and restore sessions in the background. Keep the current session on a failed restore. Process queued navigation after imports and wait for current data before writing snapshots.
- Run viewport queries on a bounded worker pool. Discard obsolete results and disable inspection of dimmed previews until the requested data arrives.
- Cache a padded window of raw alignments per track and recompute the visible pileup after filtering. Reuse BAM, indexed VCF/BCF and BGZF FASTA readers and their indexes.
- Use BigWig zoom summaries at coarse scales. Aggregate intervals by covered length with pixel-bounded output, excluding missing spans.
- Cache packed rows and search suggestions, skip offscreen drawing, index annotation overlaps and repaint on socket activity.

## 0.1.2

- Resolve coordinate syntax strictly and use the same gene lookup for the search box, startup locus and batch commands.
- Accumulate depth and splice counts from every read passing the track filters. Sample only the displayed reads. Zoom to 150 kb or less for exact pileups.
- Preserve INFO, END, AF and AD through indexed VCF and BCF decoding. Handle multi-allelic and partially missing genotypes.
- Report index errors and replace silent detail limits with whole-window density plots. Each overlapping feature contributes once at its first visible base.
