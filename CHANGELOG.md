# Changes

## 0.1.2

- Resolve coordinate syntax strictly and use the same gene lookup for the search box, startup locus and batch commands.
- Accumulate depth and splice counts from every read passing the track filters. Sample only the displayed reads. Zoom to 150 kb or less for exact pileups.
- Preserve INFO, END, AF and AD through indexed VCF and BCF decoding. Handle multi-allelic and partially missing genotypes.
- Report index errors and replace silent detail limits with whole-window density plots. Each overlapping feature contributes once at its first visible base.
