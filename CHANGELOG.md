# Changes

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
