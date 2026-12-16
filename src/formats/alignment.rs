use anyhow::{Context, Result};
use noodles::bam;
use noodles::core::{Position, Region};
use noodles::cram;
use noodles::fasta;
use noodles::sam;
use noodles::sam::alignment::Record as SamRecordTrait;
use noodles::sam::alignment::record::cigar::op::Kind as NoodlesCigarKind;
use noodles::sam::alignment::record::data::field::Value as NoodlesTagValue;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::BufReader;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};

use crate::core::locus::{GenomicLocus, canonical_chrom};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum CigarOp {
    Match(u32),
    Ins(u32),
    Del(u32),
    Skip(u32),
    SoftClip(u32),
    HardClip(u32),
    Pad(u32),
    Eq(u32),
    Diff(u32),
}

impl CigarOp {
    pub fn to_short_string(self) -> String {
        match self {
            CigarOp::Match(n) => format!("{}M", n),
            CigarOp::Ins(n) => format!("{}I", n),
            CigarOp::Del(n) => format!("{}D", n),
            CigarOp::Skip(n) => format!("{}N", n),
            CigarOp::SoftClip(n) => format!("{}S", n),
            CigarOp::HardClip(n) => format!("{}H", n),
            CigarOp::Pad(n) => format!("{}P", n),
            CigarOp::Eq(n) => format!("{}=", n),
            CigarOp::Diff(n) => format!("{}X", n),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PairOrientation {
    /// Normal forward-reverse pair (F1R2 or F2R1)
    NormalFR,
    /// Inverted left-left (both forward)
    LL,
    /// Inverted right-right (both reverse)
    RR,
    /// Tandem / outward RF
    RL,
    /// Mate mapped on another chromosome
    InterChromosomal,
    /// Unpaired or mate unmapped
    Single,
}

#[derive(Debug, Clone)]
pub struct AlignedBlock {
    pub ref_start: u64,
    pub ref_end: u64,
    pub read_offset: usize,
}

#[derive(Debug, Clone)]
pub struct ReadInsertion {
    pub ref_pos: u64,
    pub seq: Vec<u8>,
}

#[derive(Debug, Clone)]
pub struct ReadDeletion {
    pub ref_start: u64,
    pub len: u32,
}

#[derive(Debug, Clone)]
pub struct ReadSoftClip {
    pub is_left: bool,
    pub ref_pos: u64,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
}

#[derive(Debug, Clone)]
pub struct ReadMismatch {
    pub ref_pos: u64,
    pub base: u8,
    pub qual: u8,
}

#[derive(Debug, Clone)]
pub struct AlignedRead {
    pub qname: String,
    pub flag: u16,
    pub chrom: String,
    /// 1-based inclusive start
    pub start: u64,
    /// 1-based inclusive end
    pub end: u64,
    pub mapq: u8,
    pub cigar: Vec<CigarOp>,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
    pub mate_chrom: Option<String>,
    pub mate_start: Option<u64>,
    pub tlen: i32,
    pub tags: Vec<(String, String)>,

    // Derived layout helpers
    pub blocks: Vec<AlignedBlock>,
    pub insertions: Vec<ReadInsertion>,
    pub deletions: Vec<ReadDeletion>,
    pub soft_clips: Vec<ReadSoftClip>,
    pub splices: Vec<(u64, u64)>,
    pub mismatches: Vec<ReadMismatch>,
}

impl AlignedRead {
    pub fn is_paired(&self) -> bool {
        (self.flag & 0x1) != 0
    }
    pub fn is_proper_pair(&self) -> bool {
        (self.flag & 0x2) != 0
    }
    pub fn is_unmapped(&self) -> bool {
        (self.flag & 0x4) != 0
    }
    pub fn is_mate_unmapped(&self) -> bool {
        (self.flag & 0x8) != 0
    }
    pub fn is_reverse(&self) -> bool {
        (self.flag & 0x10) != 0
    }
    pub fn is_mate_reverse(&self) -> bool {
        (self.flag & 0x20) != 0
    }
    pub fn is_read1(&self) -> bool {
        (self.flag & 0x40) != 0
    }
    pub fn is_read2(&self) -> bool {
        (self.flag & 0x80) != 0
    }
    pub fn is_secondary(&self) -> bool {
        (self.flag & 0x100) != 0
    }
    pub fn is_qc_fail(&self) -> bool {
        (self.flag & 0x200) != 0
    }
    pub fn is_duplicate(&self) -> bool {
        (self.flag & 0x400) != 0
    }
    pub fn is_supplementary(&self) -> bool {
        (self.flag & 0x800) != 0
    }

    pub fn cigar_string(&self) -> String {
        self.cigar.iter().map(|op| op.to_short_string()).collect()
    }

    pub fn tag_value(&self, key: &str) -> Option<&str> {
        self.tags
            .iter()
            .find(|(k, _)| k == key)
            .map(|(_, v)| v.as_str())
    }

    pub fn read_group(&self) -> Option<&str> {
        self.tag_value("RG")
    }

    pub fn pair_orientation(&self) -> PairOrientation {
        if !self.is_paired() || self.is_mate_unmapped() {
            return PairOrientation::Single;
        }
        if let Some(mc) = &self.mate_chrom {
            if canonical_chrom(mc) != canonical_chrom(&self.chrom) {
                return PairOrientation::InterChromosomal;
            }
        }
        let rev = self.is_reverse();
        let mrev = self.is_mate_reverse();
        if !rev && !mrev {
            return PairOrientation::LL;
        }
        if rev && mrev {
            return PairOrientation::RR;
        }
        let mate_pos = self.mate_start.unwrap_or(self.start);
        if (!rev && mrev && self.start <= mate_pos) || (rev && !mrev && self.start >= mate_pos) {
            PairOrientation::NormalFR
        } else {
            PairOrientation::RL
        }
    }

    /// Recompute blocks, indels, soft-clips, splices, and mismatches against `ref_seq` starting at `ref_start`.
    pub fn compute_derived(&mut self, ref_start: u64, ref_seq: &[u8]) {
        self.blocks.clear();
        self.insertions.clear();
        self.deletions.clear();
        self.soft_clips.clear();
        self.splices.clear();
        self.mismatches.clear();

        let mut rpos = self.start;
        let mut qpos = 0usize;
        let mut cur_block_start: Option<u64> = None;
        let mut cur_block_qoff = 0usize;
        let mut seen_aligned = false;

        for &op in &self.cigar {
            match op {
                CigarOp::Match(n) | CigarOp::Eq(n) | CigarOp::Diff(n) => {
                    let n_u64 = n as u64;
                    let n_usize = n as usize;
                    if cur_block_start.is_none() {
                        cur_block_start = Some(rpos);
                        cur_block_qoff = qpos;
                    }
                    seen_aligned = true;

                    // Compare bases with reference for mismatch overlay
                    if !ref_seq.is_empty() && !self.seq.is_empty() {
                        for i in 0..n_usize {
                            let gp = rpos + i as u64;
                            let qi = qpos + i;
                            if qi < self.seq.len() && gp >= ref_start {
                                let ri = (gp - ref_start) as usize;
                                if ri < ref_seq.len() {
                                    let rb = ref_seq[ri].to_ascii_uppercase();
                                    let qb = self.seq[qi].to_ascii_uppercase();
                                    if qb != b'N' && rb != b'N' && qb != rb && qb != b'=' {
                                        let qual = self.qual.get(qi).copied().unwrap_or(30);
                                        self.mismatches.push(ReadMismatch {
                                            ref_pos: gp,
                                            base: qb,
                                            qual,
                                        });
                                    }
                                }
                            }
                        }
                    }

                    rpos += n_u64;
                    qpos += n_usize;
                }
                CigarOp::Ins(n) => {
                    let n_usize = n as usize;
                    let ins_seq = if qpos + n_usize <= self.seq.len() {
                        self.seq[qpos..qpos + n_usize].to_vec()
                    } else {
                        vec![b'N'; n_usize]
                    };
                    self.insertions.push(ReadInsertion {
                        ref_pos: rpos,
                        seq: ins_seq,
                    });
                    qpos += n_usize;
                }
                CigarOp::Del(n) => {
                    self.deletions.push(ReadDeletion {
                        ref_start: rpos,
                        len: n,
                    });
                    rpos += n as u64;
                }
                CigarOp::Skip(n) => {
                    if let Some(bs) = cur_block_start.take() {
                        if rpos > bs {
                            self.blocks.push(AlignedBlock {
                                ref_start: bs,
                                ref_end: rpos - 1,
                                read_offset: cur_block_qoff,
                            });
                        }
                    }
                    let j_start = rpos;
                    let j_end = rpos + n as u64 - 1;
                    self.splices.push((j_start, j_end));
                    rpos += n as u64;
                }
                CigarOp::SoftClip(n) => {
                    let n_usize = n as usize;
                    let sc_seq = if qpos + n_usize <= self.seq.len() {
                        self.seq[qpos..qpos + n_usize].to_vec()
                    } else {
                        vec![b'N'; n_usize]
                    };
                    let sc_qual = if qpos + n_usize <= self.qual.len() {
                        self.qual[qpos..qpos + n_usize].to_vec()
                    } else {
                        vec![20; n_usize]
                    };
                    self.soft_clips.push(ReadSoftClip {
                        is_left: !seen_aligned,
                        ref_pos: rpos,
                        seq: sc_seq,
                        qual: sc_qual,
                    });
                    qpos += n_usize;
                }
                CigarOp::HardClip(_) | CigarOp::Pad(_) => {}
            }
        }

        if let Some(bs) = cur_block_start {
            if rpos > bs {
                self.blocks.push(AlignedBlock {
                    ref_start: bs,
                    ref_end: rpos - 1,
                    read_offset: cur_block_qoff,
                });
            }
        }
        if rpos > self.start {
            self.end = rpos - 1;
        }
    }

    /// Return the read base aligned at 1-based genomic position `pos`, if any.
    pub fn base_at(&self, pos: u64) -> Option<u8> {
        if pos < self.start || pos > self.end || self.seq.is_empty() {
            return None;
        }
        let mut rpos = self.start;
        let mut qpos = 0usize;
        for &op in &self.cigar {
            match op {
                CigarOp::Match(n) | CigarOp::Eq(n) | CigarOp::Diff(n) => {
                    let n64 = n as u64;
                    if pos >= rpos && pos < rpos + n64 {
                        let idx = qpos + (pos - rpos) as usize;
                        return self.seq.get(idx).copied();
                    }
                    rpos += n64;
                    qpos += n as usize;
                }
                CigarOp::Ins(n) | CigarOp::SoftClip(n) => {
                    qpos += n as usize;
                }
                CigarOp::Del(n) | CigarOp::Skip(n) => {
                    let n64 = n as u64;
                    if pos >= rpos && pos < rpos + n64 {
                        return Some(b'-');
                    }
                    rpos += n64;
                }
                CigarOp::HardClip(_) | CigarOp::Pad(_) => {}
            }
        }
        None
    }
}

#[derive(Debug, Clone, Default)]
pub struct PileupBase {
    pub total: u32,
    pub a: u32,
    pub c: u32,
    pub g: u32,
    pub t: u32,
    pub n: u32,
    pub del: u32,
    pub ref_base: u8,
}

impl PileupBase {
    pub fn non_ref_fraction(&self) -> f32 {
        if self.total == 0 {
            return 0.0;
        }
        let ref_count = match self.ref_base.to_ascii_uppercase() {
            b'A' => self.a,
            b'C' => self.c,
            b'G' => self.g,
            b'T' => self.t,
            _ => self.total,
        };
        let alt = self.total.saturating_sub(ref_count);
        alt as f32 / self.total as f32
    }
}

#[derive(Debug, Clone)]
pub struct SpliceJunction {
    pub start: u64,
    pub end: u64,
    pub count: u32,
    pub plus_count: u32,
    pub minus_count: u32,
}

#[derive(Debug, Clone, Default)]
pub struct AlignmentQueryResult {
    pub reads: Vec<AlignedRead>,
    pub coverage: Vec<PileupBase>,
    pub coverage_start: u64,
    pub junctions: Vec<SpliceJunction>,
    pub downsampled: bool,
    pub total_in_region: usize,
    pub eligible: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum DisplayMode {
    Expanded,
    Squished,
    Collapsed,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum ReadColorBy {
    Default,
    Strand,
    InsertSizeAndPairOrientation,
    InsertSize,
    PairOrientation,
    ReadGroup,
    MapQ,
    FirstOfPairStrand,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum ReadSortBy {
    Start,
    Strand,
    BaseAtCenter,
    MapQ,
    InsertSize,
    ReadGroup,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum ReadGroupBy {
    None,
    Strand,
    ReadGroup,
    PairOrientation,
    FirstOfPairStrand,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AlignmentDisplayOptions {
    pub display_mode: DisplayMode,
    pub color_by: ReadColorBy,
    pub sort_by: ReadSortBy,
    pub group_by: ReadGroupBy,
    pub show_coverage: bool,
    pub show_sashimi: bool,
    pub show_soft_clips: bool,
    pub view_as_pairs: bool,
    pub hide_duplicates: bool,
    pub hide_secondary: bool,
    pub hide_supplementary: bool,
    pub min_mapq: u8,
    pub allele_freq_threshold: f32,
    pub insert_size_min: i32,
    pub insert_size_max: i32,
    pub show_all_bases: bool,
}

impl Default for AlignmentDisplayOptions {
    fn default() -> Self {
        Self {
            display_mode: DisplayMode::Expanded,
            color_by: ReadColorBy::InsertSizeAndPairOrientation,
            sort_by: ReadSortBy::Start,
            group_by: ReadGroupBy::None,
            show_coverage: true,
            show_sashimi: true,
            show_soft_clips: true,
            view_as_pairs: false,
            hide_duplicates: false,
            hide_secondary: true,
            hide_supplementary: false,
            min_mapq: 0,
            allele_freq_threshold: 0.20,
            insert_size_min: 100,
            insert_size_max: 800,
            show_all_bases: false,
        }
    }
}

/// A single item placed in a packed row (either a single read or a linked pair of reads).
#[derive(Debug, Clone)]
pub struct PackedItem {
    pub read_indices: Vec<usize>,
    pub start: u64,
    pub end: u64,
}

#[derive(Debug, Clone)]
pub struct PackedGroup {
    pub label: Option<String>,
    pub rows: Vec<Vec<PackedItem>>,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug, Hash)]
pub struct ReadFilter {
    duplicates: bool,
    secondary: bool,
    supplementary: bool,
    mapq: u8,
}

impl AlignmentDisplayOptions {
    pub fn filter(&self) -> ReadFilter {
        ReadFilter {
            duplicates: self.hide_duplicates,
            secondary: self.hide_secondary,
            supplementary: self.hide_supplementary,
            mapq: self.min_mapq,
        }
    }
}

impl ReadFilter {
    fn accepts(self, r: &AlignedRead) -> bool {
        !r.is_unmapped()
            && r.mapq >= self.mapq
            && !(self.duplicates && r.is_duplicate())
            && !(self.secondary && r.is_secondary())
            && !(self.supplementary && r.is_supplementary())
    }
}

/// Filter, sort, group, and pack reads into non-overlapping horizontal rows.
pub fn pack_alignments(
    reads: &[AlignedRead],
    opts: &AlignmentDisplayOptions,
    center_pos: u64,
) -> Vec<PackedGroup> {
    let mut filtered_indices: Vec<usize> = reads
        .iter()
        .enumerate()
        .filter(|(_, r)| opts.filter().accepts(r))
        .map(|(i, _)| i)
        .collect();

    // Sort according to user selection
    filtered_indices.sort_by(|&a, &b| {
        let ra = &reads[a];
        let rb = &reads[b];
        let primary = match opts.sort_by {
            ReadSortBy::Start => ra.start.cmp(&rb.start),
            ReadSortBy::Strand => ra.is_reverse().cmp(&rb.is_reverse()),
            ReadSortBy::BaseAtCenter => {
                let ba = ra.base_at(center_pos).unwrap_or(b'~');
                let bb = rb.base_at(center_pos).unwrap_or(b'~');
                ba.cmp(&bb)
            }
            ReadSortBy::MapQ => rb.mapq.cmp(&ra.mapq),
            ReadSortBy::InsertSize => rb.tlen.abs().cmp(&ra.tlen.abs()),
            ReadSortBy::ReadGroup => ra
                .read_group()
                .unwrap_or("")
                .cmp(rb.read_group().unwrap_or("")),
        };
        primary.then_with(|| ra.start.cmp(&rb.start))
    });

    // Partition into groups
    let mut groups_map: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    match &opts.group_by {
        ReadGroupBy::None => {
            groups_map.insert(String::new(), filtered_indices);
        }
        ReadGroupBy::Strand => {
            for idx in filtered_indices {
                let key = if reads[idx].is_reverse() {
                    "Reverse (-)"
                } else {
                    "Forward (+)"
                };
                groups_map.entry(key.to_string()).or_default().push(idx);
            }
        }
        ReadGroupBy::ReadGroup => {
            for idx in filtered_indices {
                let key = reads[idx]
                    .read_group()
                    .unwrap_or("Unassigned RG")
                    .to_string();
                groups_map.entry(key).or_default().push(idx);
            }
        }
        ReadGroupBy::PairOrientation => {
            for idx in filtered_indices {
                let key = format!("{:?}", reads[idx].pair_orientation());
                groups_map.entry(key).or_default().push(idx);
            }
        }
        ReadGroupBy::FirstOfPairStrand => {
            for idx in filtered_indices {
                let r = &reads[idx];
                let first_rev = if r.is_read1() {
                    r.is_reverse()
                } else {
                    r.is_mate_reverse()
                };
                let key = if first_rev {
                    "First-of-pair (-)"
                } else {
                    "First-of-pair (+)"
                };
                groups_map.entry(key.to_string()).or_default().push(idx);
            }
        }
    }

    let mut result = Vec::new();
    for (group_key, indices) in groups_map {
        // Build items (either single reads or linked pairs by qname)
        let mut items: Vec<PackedItem> = Vec::new();
        if opts.view_as_pairs {
            let mut by_qname: HashMap<&str, Vec<usize>> = HashMap::new();
            let mut order: Vec<&str> = Vec::new();
            for idx in indices {
                let qn = reads[idx].qname.as_str();
                if !by_qname.contains_key(qn) {
                    order.push(qn);
                }
                by_qname.entry(qn).or_default().push(idx);
            }
            for qn in order {
                if let Some(mut pair) = by_qname.remove(qn) {
                    pair.sort_by_key(|&i| reads[i].start);
                    let start = pair.iter().map(|&i| reads[i].start).min().unwrap_or(0);
                    let end = pair.iter().map(|&i| reads[i].end).max().unwrap_or(0);
                    items.push(PackedItem {
                        read_indices: pair,
                        start,
                        end,
                    });
                }
            }
        } else {
            for idx in indices {
                items.push(PackedItem {
                    read_indices: vec![idx],
                    start: reads[idx].start,
                    end: reads[idx].end,
                });
            }
        }

        // Greedy interval packing into rows
        let mut rows: Vec<Vec<PackedItem>> = Vec::new();
        let mut row_ends: Vec<u64> = Vec::new();
        let pad = 2u64;

        if opts.display_mode == DisplayMode::Collapsed {
            // Put everything in 1 row (classic collapsed overlay)
            if !items.is_empty() {
                rows.push(items);
            }
        } else {
            for item in items {
                let mut placed = false;
                for (r_idx, r_end) in row_ends.iter_mut().enumerate() {
                    if item.start > *r_end + pad {
                        *r_end = item.end;
                        rows[r_idx].push(item.clone());
                        placed = true;
                        break;
                    }
                }
                if !placed {
                    row_ends.push(item.end);
                    rows.push(vec![item]);
                }
            }
        }

        result.push(PackedGroup {
            label: if group_key.is_empty() {
                None
            } else {
                Some(group_key)
            },
            rows,
        });
    }

    result
}

/// Compute per-base coverage pileup and splice junctions from a set of reads.
pub fn compute_pileup_and_junctions(
    reads: &[AlignedRead],
    region_start: u64,
    region_end: u64,
    ref_seq: &[u8],
) -> (Vec<PileupBase>, Vec<SpliceJunction>) {
    let mut pile = Pileup::new(region_start, region_end, ref_seq);
    for r in reads {
        if !r.is_unmapped() && !r.is_secondary() {
            pile.add(r);
        }
    }
    pile.finish()
}

#[derive(Default)]
struct Pileup {
    start: u64,
    coverage: Vec<PileupBase>,
    junctions: BTreeMap<(u64, u64), (u32, u32, u32)>,
}

impl Pileup {
    fn new(region_start: u64, region_end: u64, ref_seq: &[u8]) -> Self {
        let span = region_end.saturating_sub(region_start) + 1;
        let coverage = if span <= 150_000 {
            let mut cov = vec![PileupBase::default(); span as usize];
            for (i, b) in cov.iter_mut().enumerate() {
                if i < ref_seq.len() {
                    b.ref_base = ref_seq[i].to_ascii_uppercase();
                }
            }
            cov
        } else {
            Vec::new()
        };

        Self {
            start: region_start,
            coverage,
            ..Default::default()
        }
    }

    fn add(&mut self, r: &AlignedRead) {
        let region_start = self.start;
        let coverage = &mut self.coverage;
        let region_end = region_start + coverage.len() as u64 - 1;
        let junc_map = &mut self.junctions;
        for &(js, je) in &r.splices {
            let entry = junc_map.entry((js, je)).or_insert((0, 0, 0));
            entry.0 += 1;
            if r.is_reverse() {
                entry.2 += 1;
            } else {
                entry.1 += 1;
            }
        }

        if coverage.is_empty() {
            return;
        }
        let mut rpos = r.start;
        let mut qpos = 0usize;
        for &op in &r.cigar {
            match op {
                CigarOp::Match(n) | CigarOp::Eq(n) | CigarOp::Diff(n) => {
                    let n_usize = n as usize;
                    for i in 0..n_usize {
                        let gp = rpos + i as u64;
                        if gp >= region_start && gp <= region_end {
                            let idx = (gp - region_start) as usize;
                            if idx < coverage.len() {
                                let cell = &mut coverage[idx];
                                cell.total += 1;
                                let qb = r
                                    .seq
                                    .get(qpos + i)
                                    .copied()
                                    .unwrap_or(cell.ref_base)
                                    .to_ascii_uppercase();
                                match qb {
                                    b'A' => cell.a += 1,
                                    b'C' => cell.c += 1,
                                    b'G' => cell.g += 1,
                                    b'T' => cell.t += 1,
                                    b'=' => match cell.ref_base {
                                        b'A' => cell.a += 1,
                                        b'C' => cell.c += 1,
                                        b'G' => cell.g += 1,
                                        b'T' => cell.t += 1,
                                        _ => cell.n += 1,
                                    },
                                    _ => cell.n += 1,
                                }
                            }
                        }
                    }
                    rpos += n as u64;
                    qpos += n_usize;
                }
                CigarOp::Ins(n) | CigarOp::SoftClip(n) => {
                    qpos += n as usize;
                }
                CigarOp::Del(n) => {
                    for i in 0..n as u64 {
                        let gp = rpos + i;
                        if gp >= region_start && gp <= region_end {
                            let idx = (gp - region_start) as usize;
                            if idx < coverage.len() {
                                coverage[idx].del += 1;
                            }
                        }
                    }
                    rpos += n as u64;
                }
                CigarOp::Skip(n) => {
                    rpos += n as u64;
                }
                CigarOp::HardClip(_) | CigarOp::Pad(_) => {}
            }
        }
    }

    fn finish(self) -> (Vec<PileupBase>, Vec<SpliceJunction>) {
        let junctions = self
            .junctions
            .into_iter()
            .map(
                |((start, end), (count, plus_count, minus_count))| SpliceJunction {
                    start,
                    end,
                    count,
                    plus_count,
                    minus_count,
                },
            )
            .collect();

        (self.coverage, junctions)
    }
}

struct BamReader {
    reader: bam::io::Reader<noodles::bgzf::io::Reader<File>>,
    header: sam::Header,
    index: bam::bai::Index,
}

#[derive(Default)]
pub(crate) struct ReadWindow {
    // Private to one open track. Only complete raw windows may be reused.
    bam: Option<BamReader>,
    region: Option<(GenomicLocus, Vec<AlignedRead>)>,
}

/// Alignment data source backing an alignment track.
#[derive(Clone)]
pub enum AlignmentSource {
    Bam {
        path: PathBuf,
        index_path: Option<PathBuf>,
        header_chroms: Vec<(String, u64)>,
    },
    Sam {
        path: PathBuf,
        header_chroms: Vec<(String, u64)>,
    },
    Cram {
        path: PathBuf,
        crai_path: Option<PathBuf>,
        fasta_path: Option<PathBuf>,
        header_chroms: Vec<(String, u64)>,
    },
    InMemory {
        reads: Vec<AlignedRead>,
    },
}

impl AlignmentSource {
    pub fn open_bam(path: &Path) -> Result<Self> {
        let mut reader = bam::io::reader::Builder::default()
            .build_from_path(path)
            .with_context(|| format!("Failed opening BAM {}", path.display()))?;
        let header = reader.read_header()?;
        let header_chroms = extract_sam_header_chroms(&header);
        let index_path = find_bam_index(path);
        Ok(Self::Bam {
            path: path.to_path_buf(),
            index_path,
            header_chroms,
        })
    }

    pub fn open_sam(path: &Path) -> Result<Self> {
        let mut reader = sam::io::reader::Builder::default()
            .build_from_path(path)
            .with_context(|| format!("Failed opening SAM {}", path.display()))?;
        let header = reader.read_header()?;
        let header_chroms = extract_sam_header_chroms(&header);
        Ok(Self::Sam {
            path: path.to_path_buf(),
            header_chroms,
        })
    }

    pub fn open_cram(path: &Path, fasta_path: Option<PathBuf>) -> Result<Self> {
        let mut builder = cram::io::reader::Builder::default();
        if let Some(ref fa) = fasta_path {
            if let Ok(repo) = build_fasta_repository(fa) {
                builder = builder.set_reference_sequence_repository(repo);
            }
        }
        let mut reader = builder
            .build_from_path(path)
            .with_context(|| format!("Failed opening CRAM {}", path.display()))?;
        let header = reader.read_header()?;
        let header_chroms = extract_sam_header_chroms(&header);
        let crai_path = find_crai_index(path);
        Ok(Self::Cram {
            path: path.to_path_buf(),
            crai_path,
            fasta_path,
            header_chroms,
        })
    }

    pub fn set_fasta_path(&mut self, fa: Option<PathBuf>) {
        if let Self::Cram { fasta_path, .. } = self {
            *fasta_path = fa;
        }
    }

    pub fn header_chroms(&self) -> Vec<(String, u64)> {
        match self {
            Self::Bam { header_chroms, .. }
            | Self::Sam { header_chroms, .. }
            | Self::Cram { header_chroms, .. } => header_chroms.clone(),
            Self::InMemory { .. } => Vec::new(),
        }
    }

    pub fn query(
        &self,
        chrom: &str,
        start: u64,
        end: u64,
        ref_seq: &[u8],
        max_reads: usize,
    ) -> Result<AlignmentQueryResult> {
        self.query_filtered(
            chrom,
            start,
            end,
            ref_seq,
            max_reads,
            AlignmentDisplayOptions::default().filter(),
        )
    }

    pub fn query_filtered(
        &self,
        chrom: &str,
        start: u64,
        end: u64,
        ref_seq: &[u8],
        max_reads: usize,
        filter: ReadFilter,
    ) -> Result<AlignmentQueryResult> {
        self.query_window(
            &GenomicLocus::new(chrom, start, end),
            ref_seq,
            max_reads,
            filter,
            None,
            &AtomicBool::new(false),
        )
    }

    pub(crate) fn query_window(
        &self,
        locus: &GenomicLocus,
        ref_seq: &[u8],
        max_reads: usize,
        filter: ReadFilter,
        window: Option<&mut ReadWindow>,
        cancelled: &AtomicBool,
    ) -> Result<AlignmentQueryResult> {
        let (chrom, start, end) = (locus.chrom.as_str(), locus.start, locus.end);
        let mut pile = Pileup::new(start, end, ref_seq);
        let mut reads = Vec::new();
        let mut total_in_region = 0;
        let mut eligible = 0usize;
        // Reservoir sampling only affects glyphs. Count every passing read before eviction.
        let mut rng = 0x19d3_5e71_09bc_71f1u64;
        let mut accept = |mut read: AlignedRead| {
            total_in_region += 1;
            if !filter.accepts(&read) {
                return;
            }
            eligible += 1;
            read.compute_derived(start, ref_seq);
            pile.add(&read);
            if reads.len() < max_reads {
                reads.push(read);
            } else {
                rng ^= rng << 13;
                rng ^= rng >> 7;
                rng ^= rng << 17;
                let i = (rng % eligible as u64) as usize;
                if i < max_reads {
                    reads[i] = read;
                }
            }
        };
        if let Some(cache) = window {
            if let Some((bounds, raw)) = &cache.region
                && bounds.chrom == chrom
                && bounds.start <= start
                && bounds.end >= end
            {
                for read in raw.iter().filter(|r| r.start <= end && r.end >= start) {
                    accept(read.clone());
                }
            } else {
                // Indexed seeks are cheap. Avoid decoding a full extra screen on either side.
                let pad = match self {
                    Self::Bam {
                        index_path: Some(_),
                        ..
                    }
                    | Self::Cram {
                        crai_path: Some(_), ..
                    } => (locus.len() * 2 / 5).min(10_000),
                    _ => locus.len().min(25_000),
                };
                let bounds =
                    GenomicLocus::new(chrom, start.saturating_sub(pad), end.saturating_add(pad));
                let mut raw = Some(Vec::new());
                let mut bytes = 0;
                self.visit(&bounds, &mut cache.bam, cancelled, |read| {
                    bytes += read.seq.len()
                        + read.qual.len()
                        + read.qname.len()
                        + read.cigar.len() * 8
                        + read
                            .tags
                            .iter()
                            .map(|(k, v)| k.len() + v.len() + 48)
                            .sum::<usize>()
                        + 512;
                    if bytes > 12 * 1024 * 1024 {
                        raw = None;
                    }
                    if read.start <= end && read.end >= start {
                        if let Some(buf) = &mut raw {
                            buf.push(read.clone());
                        }
                        accept(read);
                    } else if let Some(buf) = &mut raw {
                        buf.push(read);
                    }
                })?;
                cache.region = raw.map(|reads| (bounds, reads));
            }
        } else {
            self.visit(locus, &mut None, cancelled, accept)?;
        }
        let (coverage, junctions) = pile.finish();
        Ok(AlignmentQueryResult {
            reads,
            coverage,
            coverage_start: start,
            junctions,
            downsampled: eligible > max_reads,
            total_in_region,
            eligible,
        })
    }

    fn visit(
        &self,
        locus: &GenomicLocus,
        cached: &mut Option<BamReader>,
        cancelled: &AtomicBool,
        mut accept: impl FnMut(AlignedRead),
    ) -> Result<()> {
        let (chrom, start, end) = (locus.chrom.as_str(), locus.start, locus.end);
        let target = canonical_chrom(chrom);
        let mut emit = |r: AlignedRead| {
            if r.start <= end && r.end >= start && canonical_chrom(&r.chrom) == target {
                accept(r);
            }
        };
        let region = |name: &str| -> Result<Region> {
            let s = Position::try_from(start.max(1) as usize)?;
            let e = Position::try_from(end.max(start).max(1) as usize)?;
            Ok(Region::new(name, s..=e))
        };
        match self {
            Self::InMemory { reads } => {
                for read in reads {
                    if read.start <= end && read.end >= start {
                        emit(read.clone());
                    }
                }
            }
            Self::Bam {
                path,
                index_path,
                header_chroms,
            } => {
                let name = match_header_chrom(chrom, header_chroms);
                if let Some(idx) = index_path {
                    if cached.is_none() {
                        let index = bam::bai::fs::read(idx)
                            .with_context(|| format!("Cannot read BAI index {}", idx.display()))?;
                        let mut reader =
                            bam::io::reader::Builder::default().build_from_path(path)?;
                        let header = reader.read_header()?;
                        *cached = Some(BamReader {
                            reader,
                            header,
                            index,
                        });
                    }
                    let BamReader {
                        reader,
                        header,
                        index,
                    } = cached.as_mut().unwrap();
                    for rec in reader.query(header, &*index, &region(&name)?)? {
                        if cancelled.load(Ordering::Relaxed) {
                            anyhow::bail!("Superseded view");
                        }
                        if let Some(r) = convert_sam_record(&rec?, header, &name) {
                            emit(r);
                        }
                    }
                } else {
                    let mut reader = bam::io::reader::Builder::default().build_from_path(path)?;
                    let header = reader.read_header()?;
                    for rec in reader.records() {
                        if cancelled.load(Ordering::Relaxed) {
                            anyhow::bail!("Superseded view");
                        }
                        let rec = rec?;
                        if let Some(r) = convert_overlap(&rec, &header, &name, start, end)? {
                            emit(r);
                        }
                    }
                }
            }
            Self::Sam {
                path,
                header_chroms,
            } => {
                let name = match_header_chrom(chrom, header_chroms);
                let mut reader = sam::io::Reader::new(BufReader::new(File::open(path)?));
                let header = reader.read_header()?;
                for rec in reader.record_bufs(&header) {
                    if cancelled.load(Ordering::Relaxed) {
                        anyhow::bail!("Superseded view");
                    }
                    let rec = rec?;
                    if let Some(r) = convert_overlap(&rec, &header, &name, start, end)? {
                        emit(r);
                    }
                }
            }
            Self::Cram {
                path,
                crai_path,
                fasta_path,
                header_chroms,
            } => {
                let name = match_header_chrom(chrom, header_chroms);
                let repo = fasta_path
                    .as_deref()
                    .map(build_fasta_repository)
                    .transpose()?;
                if let Some(idx) = crai_path {
                    let crai = cram::crai::fs::read(idx)
                        .with_context(|| format!("Cannot read CRAI index {}", idx.display()))?;
                    let mut builder = cram::io::indexed_reader::Builder::default().set_index(crai);
                    if let Some(r) = repo {
                        builder = builder.set_reference_sequence_repository(r);
                    }
                    let mut reader = builder.build_from_path(path)?;
                    let header = reader.read_header()?;
                    for rec in reader.query(&header, &region(&name)?)? {
                        if cancelled.load(Ordering::Relaxed) {
                            anyhow::bail!("Superseded view");
                        }
                        if let Some(r) = convert_sam_record(&rec?, &header, &name) {
                            emit(r);
                        }
                    }
                } else {
                    let mut builder = cram::io::reader::Builder::default();
                    if let Some(r) = repo {
                        builder = builder.set_reference_sequence_repository(r);
                    }
                    let mut reader = builder.build_from_path(path)?;
                    let header = reader.read_header()?;
                    for rec in reader.records(&header) {
                        if cancelled.load(Ordering::Relaxed) {
                            anyhow::bail!("Superseded view");
                        }
                        let rec = rec?;
                        if let Some(r) = convert_overlap(&rec, &header, &name, start, end)? {
                            emit(r);
                        }
                    }
                }
            }
        }
        Ok(())
    }
}

fn extract_sam_header_chroms(header: &sam::Header) -> Vec<(String, u64)> {
    header
        .reference_sequences()
        .iter()
        .map(|(name, map)| {
            (
                String::from_utf8_lossy(name.as_ref()).into_owned(),
                map.length().get() as u64,
            )
        })
        .collect()
}

fn match_header_chrom(query: &str, header_chroms: &[(String, u64)]) -> String {
    if let Some((name, _)) = header_chroms.iter().find(|(n, _)| n == query) {
        return name.clone();
    }
    let qc = canonical_chrom(query);
    if let Some((name, _)) = header_chroms.iter().find(|(n, _)| canonical_chrom(n) == qc) {
        return name.clone();
    }
    query.to_string()
}

fn find_bam_index(bam_path: &Path) -> Option<PathBuf> {
    let mut p1 = bam_path.as_os_str().to_os_string();
    p1.push(".bai");
    let c1 = PathBuf::from(p1);
    if c1.exists() {
        return Some(c1);
    }
    let c2 = bam_path.with_extension("bai");
    if c2.exists() {
        return Some(c2);
    }
    None
}

fn find_crai_index(cram_path: &Path) -> Option<PathBuf> {
    let mut p1 = cram_path.as_os_str().to_os_string();
    p1.push(".crai");
    let c1 = PathBuf::from(p1);
    if c1.exists() {
        return Some(c1);
    }
    let c2 = cram_path.with_extension("crai");
    if c2.exists() {
        return Some(c2);
    }
    None
}

fn build_fasta_repository(fasta_path: &Path) -> Result<fasta::Repository> {
    let reader = fasta::io::indexed_reader::Builder::default().build_from_path(fasta_path)?;
    let adapter = fasta::repository::adapters::IndexedReader::new(reader);
    Ok(fasta::Repository::new(adapter))
}

// Reject off-screen records before copying sequences, quality scores and auxiliary tags.
fn convert_overlap<R: SamRecordTrait>(
    rec: &R,
    header: &sam::Header,
    name: &str,
    start: u64,
    end: u64,
) -> Result<Option<AlignedRead>> {
    if rec
        .alignment_start()
        .transpose()?
        .is_none_or(|p| p.get() as u64 > end)
        || rec
            .alignment_end()
            .transpose()?
            .is_none_or(|p| (p.get() as u64) < start)
    {
        return Ok(None);
    }
    let Some((chrom, _)) = rec.reference_sequence(header).transpose()? else {
        return Ok(None);
    };
    if chrom.as_ref() as &[u8] != name.as_bytes() {
        return Ok(None);
    }
    Ok(convert_sam_record(rec, header, name))
}

fn convert_sam_record<R: SamRecordTrait>(
    rec: &R,
    header: &sam::Header,
    fallback_chrom: &str,
) -> Option<AlignedRead> {
    let flags = rec.flags().ok()?;
    let flag_bits = flags.bits();
    let start_pos = rec.alignment_start()?.ok()?.get() as u64;

    let chrom = rec
        .reference_sequence_id(header)
        .and_then(|res| res.ok())
        .and_then(|id| header.reference_sequences().get_index(id))
        .map(|(name, _)| String::from_utf8_lossy(name.as_ref()).into_owned())
        .unwrap_or_else(|| fallback_chrom.to_string());

    let mate_chrom = rec
        .mate_reference_sequence_id(header)
        .and_then(|res| res.ok())
        .and_then(|id| header.reference_sequences().get_index(id))
        .map(|(name, _)| String::from_utf8_lossy(name.as_ref()).into_owned());

    let mate_start = rec
        .mate_alignment_start()
        .and_then(|res| res.ok())
        .map(|p| p.get() as u64);

    let mapq = rec
        .mapping_quality()
        .and_then(|res| res.ok())
        .map(|m| m.get())
        .unwrap_or(0);

    let tlen = rec.template_length().ok().unwrap_or(0);

    let qname = rec
        .name()
        .map(|n| String::from_utf8_lossy(n.as_ref()).into_owned())
        .unwrap_or_else(|| "*".to_string());

    let mut cigar = Vec::new();
    let mut ref_span = 0u64;
    for op_res in rec.cigar().iter() {
        if let Ok(op) = op_res {
            let len = op.len() as u32;
            let mapped = match op.kind() {
                NoodlesCigarKind::Match => {
                    ref_span += len as u64;
                    CigarOp::Match(len)
                }
                NoodlesCigarKind::Insertion => CigarOp::Ins(len),
                NoodlesCigarKind::Deletion => {
                    ref_span += len as u64;
                    CigarOp::Del(len)
                }
                NoodlesCigarKind::Skip => {
                    ref_span += len as u64;
                    CigarOp::Skip(len)
                }
                NoodlesCigarKind::SoftClip => CigarOp::SoftClip(len),
                NoodlesCigarKind::HardClip => CigarOp::HardClip(len),
                NoodlesCigarKind::Pad => CigarOp::Pad(len),
                NoodlesCigarKind::SequenceMatch => {
                    ref_span += len as u64;
                    CigarOp::Eq(len)
                }
                NoodlesCigarKind::SequenceMismatch => {
                    ref_span += len as u64;
                    CigarOp::Diff(len)
                }
            };
            cigar.push(mapped);
        }
    }

    let seq: Vec<u8> = rec.sequence().iter().collect();
    let qual: Vec<u8> = rec.quality_scores().iter().filter_map(|q| q.ok()).collect();

    let mut tags = Vec::new();
    for field_res in rec.data().iter() {
        if let Ok((tag, val)) = field_res {
            let k = String::from_utf8_lossy(tag.as_ref()).into_owned();
            let v = match val {
                NoodlesTagValue::Character(c) => (c as char).to_string(),
                NoodlesTagValue::Int8(x) => x.to_string(),
                NoodlesTagValue::UInt8(x) => x.to_string(),
                NoodlesTagValue::Int16(x) => x.to_string(),
                NoodlesTagValue::UInt16(x) => x.to_string(),
                NoodlesTagValue::Int32(x) => x.to_string(),
                NoodlesTagValue::UInt32(x) => x.to_string(),
                NoodlesTagValue::Float(x) => format!("{:.3}", x),
                NoodlesTagValue::String(s) => String::from_utf8_lossy(s.as_ref()).into_owned(),
                NoodlesTagValue::Hex(s) => String::from_utf8_lossy(s.as_ref()).into_owned(),
                NoodlesTagValue::Array(_) => "[array]".to_string(),
            };
            tags.push((k, v));
        }
    }

    let end = start_pos + ref_span.saturating_sub(1);

    Some(AlignedRead {
        qname,
        flag: flag_bits,
        chrom,
        start: start_pos,
        end,
        mapq,
        cigar,
        seq,
        qual,
        mate_chrom,
        mate_start,
        tlen,
        tags,
        blocks: Vec::new(),
        insertions: Vec::new(),
        deletions: Vec::new(),
        soft_clips: Vec::new(),
        splices: Vec::new(),
        mismatches: Vec::new(),
    })
}
