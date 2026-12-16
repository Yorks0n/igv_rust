# Viewport navigation on macOS arm64

The same headless egui benchmark ran against v0.1.1 (8faae0c) and v0.2.0 with Rust 1.91.1 in release mode. A 1 kb window on a single track moved by 200 bp per step over 100,000 synthetic 100M reads. Each run measured 21 pans after warm-up, without a FASTA or remote socket. All numbers below are milliseconds.

| Track | v0.1.1 input median | v0.2.0 input median | v0.1.1 ready median | v0.2.0 ready median | v0.1.1 ready P95 | v0.2.0 ready P95 |
|---|---:|---:|---:|---:|---:|---:|
| SAM | 117.259 | 0.061 | 117.264 | 0.223 | 118.577 | 36.666 |
| BAM without BAI | 94.976 | 0.062 | 94.980 | 0.213 | 95.858 | 12.035 |
| BAM with BAI | 0.480 | 0.060 | 0.482 | 0.215 | 0.577 | 0.751 |

Input measures the first egui update after the key event. Ready includes the query and a frame showing the requested coordinates and the expected number of reads. The harness sleeps for 50 microseconds between polls, so scheduling and polling overhead affect sub-millisecond readings. Neither metric measures GPU presentation.

Nearby pans often reuse cached records. A cache miss can still require a full scan of an unindexed file. Indexed BAM improved in median readiness but had a higher P95 in this run. Larger datasets, many simultaneous tracks, long-distance jumps and network storage need separate profiling.

## Reproduction

Run from the repository root with the same lockfile and toolchain. For comparisons with an older revision, use the identical test file from this release in both source trees.

```sh
cargo test --release --locked --test viewport_bench -- --ignored --nocapture
```
