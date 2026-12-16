use anyhow::{Context, Result};
use flate2::read::MultiGzDecoder;
use noodles::bcf;
use noodles::core::{Position, Region};
use noodles::csi::{self, BinningIndex};
use noodles::tabix;
use noodles::vcf;
use noodles::vcf::variant::Record as VcfRecordTrait;
use noodles::vcf::variant::io::Write as _;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::sync::{
    Mutex,
    atomic::{AtomicBool, Ordering},
};

use crate::core::locus::canonical_chrom;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VariantType {
    Snv,
    Insertion,
    Deletion,
    Mnv,
    Sv,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GenotypeCall {
    HomRef,
    Het,
    HomAlt,
    NoCall,
}

#[derive(Debug, Clone)]
pub struct SampleGenotype {
    pub sample: String,
    pub gt_str: String,
    pub call: GenotypeCall,
    pub dp: Option<u32>,
    pub gq: Option<u32>,
    pub ad: Option<String>,
}

#[derive(Debug, Clone)]
pub struct VariantRecord {
    pub chrom: String,
    pub pos: u64,
    pub end: u64,
    pub id: String,
    pub ref_allele: String,
    pub alt_alleles: Vec<String>,
    pub qual: Option<f32>,
    pub filter: String,
    pub info: Vec<(String, String)>,
    pub genotypes: Vec<SampleGenotype>,
    pub variant_type: VariantType,
    pub allele_freq: Option<f32>,
}

impl VariantRecord {
    pub fn classify(ref_allele: &str, alt_alleles: &[String]) -> VariantType {
        let Some(first_alt) = alt_alleles.first() else {
            return VariantType::Snv;
        };
        if first_alt.starts_with('<') || first_alt.contains('[') || first_alt.contains(']') {
            return VariantType::Sv;
        }
        let rlen = ref_allele.len();
        let alen = first_alt.len();
        if rlen == 1 && alen == 1 {
            VariantType::Snv
        } else if alen > rlen {
            VariantType::Insertion
        } else if alen < rlen {
            VariantType::Deletion
        } else {
            VariantType::Mnv
        }
    }
}

#[derive(Debug, Clone, Default)]
pub struct VariantQueryResult {
    pub samples: Vec<String>,
    pub variants: Vec<VariantRecord>,
}

type Compressed = noodles::bgzf::io::Reader<File>;

pub struct Indexed<R, I> {
    reader: R,
    header: vcf::Header,
    index: I,
}

type VcfCache = Mutex<Option<Box<Indexed<vcf::io::Reader<Compressed>, tabix::Index>>>>;
type BcfCache = Mutex<Option<Box<Indexed<bcf::io::Reader<Compressed>, csi::Index>>>>;

pub enum VariantSource {
    /// Plain `.vcf` or `.vcf.gz` (with optional `.tbi` tabix index for O(log N) random access)
    Vcf {
        path: PathBuf,
        tbi_path: Option<PathBuf>,
        cached: VcfCache,
        samples: Vec<String>,
        is_gz: bool,
    },
    /// Binary `.bcf` (with optional `.csi` index)
    Bcf {
        path: PathBuf,
        csi_path: Option<PathBuf>,
        cached: BcfCache,
        samples: Vec<String>,
    },
    InMemory {
        samples: Vec<String>,
        variants: Vec<VariantRecord>,
    },
}

impl VariantSource {
    pub fn open(path: &Path) -> Result<Self> {
        let lower = path.to_string_lossy().to_ascii_lowercase();
        if lower.ends_with(".bcf") {
            let mut reader = bcf::io::reader::Builder::default()
                .build_from_path(path)
                .with_context(|| format!("Failed opening BCF {}", path.display()))?;
            let header = reader.read_header()?;
            let samples: Vec<String> = header.sample_names().iter().cloned().collect();
            let csi_path = find_sidecar(path, ".csi");
            return Ok(Self::Bcf {
                path: path.to_path_buf(),
                csi_path,
                cached: Default::default(),
                samples,
            });
        }

        let is_gz = lower.ends_with(".gz") || lower.ends_with(".bgz");
        let tbi_path = if is_gz {
            find_sidecar(path, ".tbi")
        } else {
            None
        };
        let samples = read_vcf_samples(path, is_gz)?;

        Ok(Self::Vcf {
            path: path.to_path_buf(),
            tbi_path,
            cached: Default::default(),
            samples,
            is_gz,
        })
    }

    pub fn samples(&self) -> &[String] {
        match self {
            Self::Vcf { samples, .. }
            | Self::Bcf { samples, .. }
            | Self::InMemory { samples, .. } => samples,
        }
    }

    pub fn query(&self, chrom: &str, start: u64, end: u64) -> Result<VariantQueryResult> {
        let mut variants = Vec::new();
        self.visit(chrom, start, end, &AtomicBool::new(false), |v| {
            variants.push(v)
        })?;
        Ok(VariantQueryResult {
            samples: self.samples().to_vec(),
            variants,
        })
    }

    pub(super) fn visit(
        &self,
        chrom: &str,
        start: u64,
        end: u64,
        cancelled: &AtomicBool,
        mut emit: impl FnMut(VariantRecord),
    ) -> Result<()> {
        let target = canonical_chrom(chrom);
        match self {
            Self::InMemory { variants, .. } => {
                for v in variants {
                    if v.end >= start && v.pos <= end && canonical_chrom(&v.chrom) == target {
                        emit(v.clone());
                    }
                }
            }
            Self::Vcf {
                path,
                tbi_path: Some(idx),
                cached,
                samples,
                ..
            } => {
                let mut guard = cached
                    .lock()
                    .map_err(|_| anyhow::anyhow!("VCF reader unavailable"))?;
                if guard.is_none() {
                    let index = tabix::fs::read(idx)
                        .with_context(|| format!("Cannot read TBI index {}", idx.display()))?;
                    let mut reader = vcf::io::Reader::new(Compressed::new(File::open(path)?));
                    let header = reader.read_header()?;
                    *guard = Some(Box::new(Indexed {
                        reader,
                        header,
                        index,
                    }));
                }
                let Indexed {
                    reader,
                    header,
                    index,
                } = guard.as_deref_mut().unwrap();
                let name = resolve_tabix_chrom(chrom, index);
                let region = variant_region(&name, start, end)?;
                for rec in reader.query(header, &*index, &region)? {
                    if cancelled.load(Ordering::Relaxed) {
                        break;
                    }
                    emit(convert_noodles_variant(&rec?, header, samples)?);
                }
            }
            Self::Vcf {
                path,
                is_gz,
                samples,
                ..
            } => {
                scan_vcf_lines(
                    path, *is_gz, &target, start, end, samples, cancelled, &mut emit,
                )?;
            }
            Self::Bcf {
                path,
                csi_path: Some(idx),
                cached,
                samples,
            } => {
                let mut guard = cached
                    .lock()
                    .map_err(|_| anyhow::anyhow!("BCF reader unavailable"))?;
                if guard.is_none() {
                    let index = csi::fs::read(idx)
                        .with_context(|| format!("Cannot read CSI index {}", idx.display()))?;
                    let mut reader = bcf::io::Reader::new(File::open(path)?);
                    let header = reader.read_header()?;
                    *guard = Some(Box::new(Indexed {
                        reader,
                        header,
                        index,
                    }));
                }
                let Indexed {
                    reader,
                    header,
                    index,
                } = guard.as_deref_mut().unwrap();
                let name = header
                    .contigs()
                    .keys()
                    .find(|k| *k == chrom || canonical_chrom(k) == target)
                    .map(String::as_str)
                    .unwrap_or(chrom);
                let region = variant_region(name, start, end)?;
                for rec in reader.query(header, &*index, &region)? {
                    if cancelled.load(Ordering::Relaxed) {
                        break;
                    }
                    emit(convert_noodles_variant(&rec?, header, samples)?);
                }
            }
            Self::Bcf { path, samples, .. } => {
                let mut reader = bcf::io::reader::Builder::default().build_from_path(path)?;
                let header = reader.read_header()?;
                for rec in reader.records() {
                    if cancelled.load(Ordering::Relaxed) {
                        break;
                    }
                    let rec = rec?;
                    if canonical_chrom(rec.reference_sequence_name(header.string_maps())?) != target
                    {
                        continue;
                    }
                    let vr = convert_noodles_variant(&rec, &header, samples)?;
                    if vr.end >= start && vr.pos <= end {
                        emit(vr);
                    }
                }
            }
        }
        Ok(())
    }
}

fn find_sidecar(path: &Path, ext: &str) -> Option<PathBuf> {
    let mut s = path.as_os_str().to_os_string();
    s.push(ext);
    let p = PathBuf::from(s);
    if p.exists() { Some(p) } else { None }
}

fn read_vcf_samples(path: &Path, is_gz: bool) -> Result<Vec<String>> {
    let f = File::open(path).with_context(|| format!("Failed opening VCF {}", path.display()))?;
    let reader: Box<dyn BufRead> = if is_gz {
        Box::new(BufReader::new(MultiGzDecoder::new(f)))
    } else {
        Box::new(BufReader::new(f))
    };
    for line in reader.lines() {
        let line = line?;
        if line.starts_with("#CHROM") {
            let cols: Vec<&str> = line.split('\t').collect();
            if cols.len() > 9 {
                return Ok(cols[9..].iter().map(|s| s.to_string()).collect());
            }
            return Ok(Vec::new());
        }
        if !line.starts_with('#') {
            break;
        }
    }
    Ok(Vec::new())
}

fn variant_region(name: &str, start: u64, end: u64) -> Result<Region> {
    Ok(Region::new(
        name,
        Position::try_from(start.max(1) as usize)?
            ..=Position::try_from(end.max(start).max(1) as usize)?,
    ))
}

fn resolve_tabix_chrom(query: &str, index: &tabix::Index) -> String {
    if let Some(h) = index.header() {
        let qc = canonical_chrom(query);
        for name in h.reference_sequence_names() {
            let s = String::from_utf8_lossy(name.as_ref());
            if s == query || canonical_chrom(&s) == qc {
                return s.into_owned();
            }
        }
    }
    query.to_string()
}

fn scan_vcf_lines(
    path: &Path,
    is_gz: bool,
    target_canon: &str,
    start: u64,
    end: u64,
    samples: &[String],
    cancelled: &AtomicBool,
    emit: &mut impl FnMut(VariantRecord),
) -> Result<()> {
    let f = File::open(path)?;
    let reader: Box<dyn BufRead> = if is_gz {
        Box::new(BufReader::new(MultiGzDecoder::new(f)))
    } else {
        Box::new(BufReader::new(f))
    };
    for line in reader.lines() {
        let line = line?;
        if cancelled.load(Ordering::Relaxed) {
            break;
        }
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        // Quick chrom prefix check before full parse
        if let Some(first_tab) = line.find('\t') {
            if canonical_chrom(&line[..first_tab]) != target_canon {
                continue;
            }
        }
        if let Some(vr) = parse_vcf_line(&line, samples) {
            if vr.end >= start && vr.pos <= end {
                emit(vr);
            }
        }
    }
    Ok(())
}

// Use the same field parser for all sources, including INFO flags, arrays and phased GT.
fn convert_noodles_variant<R: VcfRecordTrait>(
    rec: &R,
    header: &vcf::Header,
    samples: &[String],
) -> Result<VariantRecord> {
    let mut writer = vcf::io::Writer::new(Vec::new());
    writer.write_variant_record(header, rec)?;
    parse_vcf_line(std::str::from_utf8(writer.get_ref())?, samples)
        .context("Invalid variant record")
}

pub fn parse_vcf_line(line: &str, samples: &[String]) -> Option<VariantRecord> {
    let cols: Vec<&str> = line
        .trim_end_matches(&['\r', '\n'][..])
        .split('\t')
        .collect();
    if cols.len() < 8 {
        return None;
    }
    let chrom = cols[0].to_string();
    let pos = cols[1].parse::<u64>().ok()?;
    let id = cols[2].to_string();
    let ref_allele = cols[3].to_string();
    let alt_alleles: Vec<String> = if cols[4] == "." {
        Vec::new()
    } else {
        cols[4].split(',').map(|s| s.to_string()).collect()
    };
    let qual = if cols[5] == "." {
        None
    } else {
        cols[5].parse::<f32>().ok()
    };
    let filter = cols[6].to_string();

    let mut info = Vec::new();
    let mut info_end: Option<u64> = None;
    let mut info_af: Option<f32> = None;

    if cols[7] != "." {
        for kv in cols[7].split(';') {
            if let Some((k, v)) = kv.split_once('=') {
                if k == "END" {
                    info_end = v.parse::<u64>().ok();
                } else if k == "AF" {
                    info_af = v.split(',').next().and_then(|x| x.parse::<f32>().ok());
                }
                info.push((k.to_string(), v.to_string()));
            } else if !kv.is_empty() {
                info.push((kv.to_string(), "true".to_string()));
            }
        }
    }

    let mut genotypes = Vec::new();
    if cols.len() >= 10 {
        let format_keys: Vec<&str> = cols[8].split(':').collect();
        let gt_idx = format_keys.iter().position(|&k| k == "GT");
        let dp_idx = format_keys.iter().position(|&k| k == "DP");
        let gq_idx = format_keys.iter().position(|&k| k == "GQ");
        let ad_idx = format_keys.iter().position(|&k| k == "AD");

        for (i, sample_val) in cols[9..].iter().enumerate() {
            let sample_name = samples
                .get(i)
                .cloned()
                .unwrap_or_else(|| format!("Sample{}", i + 1));
            let parts: Vec<&str> = sample_val.split(':').collect();
            let gt_str = gt_idx
                .and_then(|idx| parts.get(idx))
                .copied()
                .unwrap_or("./.")
                .to_string();
            let call = classify_gt(&gt_str);
            let dp = dp_idx
                .and_then(|idx| parts.get(idx))
                .and_then(|v| v.parse::<u32>().ok());
            let gq = gq_idx
                .and_then(|idx| parts.get(idx))
                .and_then(|v| v.parse::<u32>().ok());
            let ad = ad_idx.and_then(|idx| parts.get(idx)).map(|v| v.to_string());
            genotypes.push(SampleGenotype {
                sample: sample_name,
                gt_str,
                call,
                dp,
                gq,
                ad,
            });
        }
    }

    let allele_freq = info_af.or_else(|| compute_af_from_gts(&genotypes));
    let end = info_end.unwrap_or_else(|| pos + ref_allele.len().saturating_sub(1) as u64);
    let variant_type = VariantRecord::classify(&ref_allele, &alt_alleles);

    Some(VariantRecord {
        chrom,
        pos,
        end,
        id,
        ref_allele,
        alt_alleles,
        qual,
        filter,
        info,
        genotypes,
        variant_type,
        allele_freq,
    })
}

pub fn classify_gt(gt: &str) -> GenotypeCall {
    let mut first = None;
    let mut different = false;
    for a in gt.split(['/', '|']) {
        let Ok(index) = a.parse::<u32>() else {
            return GenotypeCall::NoCall;
        };
        different |= *first.get_or_insert(index) != index;
    }
    match first {
        None => GenotypeCall::NoCall,
        Some(_) if different => GenotypeCall::Het,
        Some(0) => GenotypeCall::HomRef,
        Some(_) => GenotypeCall::HomAlt,
    }
}

fn compute_af_from_gts(gts: &[SampleGenotype]) -> Option<f32> {
    let mut alt_alleles = 0u32;
    let mut total_alleles = 0u32;
    for g in gts {
        for a in g.gt_str.split(&['/', '|'][..]) {
            if a == "." {
                continue;
            }
            total_alleles += 1;
            if a == "1" {
                alt_alleles += 1;
            }
        }
    }
    if total_alleles == 0 {
        None
    } else {
        Some(alt_alleles as f32 / total_alleles as f32)
    }
}
