use anyhow::{Context, Result, anyhow};
use noodles::core::{Position, Region};
use noodles::fasta;
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

use super::locus::{ChromosomeInfo, resolve_chrom_name};

#[derive(Debug, Clone)]
struct SimpleFaiRecord {
    name: String,
    length: u64,
    offset: u64,
    line_bases: u64,
    line_width: u64,
}

/// Reference genome backend supporting:
/// 1. Indexed plain FASTA (`.fa` / `.fasta` with `.fai`, or auto-indexed on load if `.fai` is absent)
/// 2. BGZF-compressed FASTA (`.fa.gz` + `.fai` + `.gzi`) via `noodles::fasta`
/// 3. In-memory reference (for built-in demo dataset & unit tests)
enum ReferenceBackend {
    PlainFasta {
        path: PathBuf,
        records: HashMap<String, SimpleFaiRecord>,
    },
    BgzfFasta {
        reader: std::sync::Mutex<fasta::io::IndexedReader<noodles::bgzf::IndexedReader<File>>>,
    },
    InMemory {
        sequences: HashMap<String, Vec<u8>>,
    },
}

pub struct ReferenceGenome {
    pub name: String,
    pub path: Option<PathBuf>,
    pub chromosomes: Vec<ChromosomeInfo>,
    backend: ReferenceBackend,
}

impl ReferenceGenome {
    pub fn has_sequence(&self) -> bool {
        !matches!(&self.backend,ReferenceBackend::InMemory{sequences} if sequences.is_empty())
    }

    pub fn from_in_memory(name: impl Into<String>, seqs: Vec<(String, Vec<u8>)>) -> Self {
        let mut chromosomes = Vec::with_capacity(seqs.len());
        let mut map = HashMap::with_capacity(seqs.len());
        for (cname, seq) in seqs {
            chromosomes.push(ChromosomeInfo {
                name: cname.clone(),
                length: seq.len() as u64,
            });
            map.insert(cname, seq);
        }
        Self {
            name: name.into(),
            path: None,
            chromosomes,
            backend: ReferenceBackend::InMemory { sequences: map },
        }
    }

    pub fn open(path: &Path) -> Result<Self> {
        let name = path
            .file_name()
            .and_then(|s| s.to_str())
            .unwrap_or("Reference")
            .to_string();

        let lower = path.to_string_lossy().to_ascii_lowercase();
        let is_bgzf = lower.ends_with(".gz") || lower.ends_with(".bgz");

        let fai_path = find_fai_path(path);

        if is_bgzf {
            let fai = fai_path.ok_or_else(|| {
                anyhow!(
                    "Compressed FASTA '{}' requires a .fai index (run `samtools faidx`)",
                    path.display()
                )
            })?;
            let gzi = find_gzi_path(path).ok_or_else(|| {
                anyhow!(
                    "Compressed FASTA '{}' requires a .gzi index (run `samtools faidx`)",
                    path.display()
                )
            })?;
            let index = fasta::fai::fs::read(&fai)
                .with_context(|| format!("Failed reading FAI index {}", fai.display()))?;
            let chromosomes = index
                .as_ref()
                .iter()
                .map(|r| ChromosomeInfo {
                    name: String::from_utf8_lossy(r.name().as_ref()).into_owned(),
                    length: r.length(),
                })
                .collect();
            let compressed = noodles::bgzf::IndexedReader::new(
                File::open(path)?,
                noodles::bgzf::gzi::fs::read(&gzi)?,
            );
            let reader = std::sync::Mutex::new(fasta::io::IndexedReader::new(compressed, index));
            return Ok(Self {
                name,
                path: Some(path.to_path_buf()),
                chromosomes,
                backend: ReferenceBackend::BgzfFasta { reader },
            });
        }

        // Plain FASTA: use existing .fai or build in-memory .fai index automatically!
        let fai_records = if let Some(fai) = fai_path {
            parse_fai_file(&fai)?
        } else {
            build_in_memory_fai(path)?
        };

        let chromosomes: Vec<ChromosomeInfo> = fai_records
            .iter()
            .map(|r| ChromosomeInfo {
                name: r.name.clone(),
                length: r.length,
            })
            .collect();
        let records = fai_records
            .into_iter()
            .map(|r| (r.name.clone(), r))
            .collect();

        Ok(Self {
            name,
            path: Some(path.to_path_buf()),
            chromosomes,
            backend: ReferenceBackend::PlainFasta {
                path: path.to_path_buf(),
                records,
            },
        })
    }

    pub fn chrom_length(&self, chrom: &str) -> Option<u64> {
        let resolved = resolve_chrom_name(chrom, &self.chromosomes)?;
        self.chromosomes
            .iter()
            .find(|c| c.name == resolved)
            .map(|c| c.length)
    }

    /// Fetch 1-based inclusive sequence `[start, end]`. Returns uppercase ASCII bytes.
    pub fn fetch_sequence(&self, chrom: &str, start: u64, end: u64) -> Result<Vec<u8>> {
        let resolved = resolve_chrom_name(chrom, &self.chromosomes)
            .ok_or_else(|| anyhow!("Chromosome '{}' not found in reference", chrom))?;
        let start = start.max(1);
        let chrom_len = self
            .chromosomes
            .iter()
            .find(|c| c.name == resolved)
            .map(|c| c.length)
            .unwrap_or(0);
        if chrom_len == 0 || start > chrom_len {
            return Ok(Vec::new());
        }
        let end = end.min(chrom_len).max(start);

        match &self.backend {
            ReferenceBackend::InMemory { sequences } => {
                let seq = sequences
                    .get(&resolved)
                    .ok_or_else(|| anyhow!("Missing sequence '{}'", resolved))?;
                let s0 = (start - 1) as usize;
                let e0 = (end as usize).min(seq.len());
                if s0 >= e0 {
                    return Ok(Vec::new());
                }
                Ok(seq[s0..e0].iter().map(|b| b.to_ascii_uppercase()).collect())
            }
            ReferenceBackend::PlainFasta { path, records } => {
                let rec = records
                    .get(&resolved)
                    .ok_or_else(|| anyhow!("Missing FAI record '{}'", resolved))?;
                fetch_plain_fasta_slice(path, rec, start, end)
            }
            ReferenceBackend::BgzfFasta { reader } => {
                let mut reader = reader
                    .lock()
                    .map_err(|_| anyhow!("FASTA reader unavailable"))?;
                let p_start = Position::try_from(start as usize)?;
                let p_end = Position::try_from(end as usize)?;
                let region = Region::new(resolved.as_str(), p_start..=p_end);
                let record = reader.query(&region)?;
                Ok(record
                    .sequence()
                    .as_ref()
                    .iter()
                    .map(|b| b.to_ascii_uppercase())
                    .collect())
            }
        }
    }

    /// Build a noodles FASTA repository (needed for CRAM decoding).
    pub fn fasta_path(&self) -> Option<&Path> {
        self.path.as_deref()
    }

    /// True when multiple chromosomes can be streamed concurrently without lock contention.
    pub fn supports_parallel_scan(&self) -> bool {
        !matches!(&self.backend, ReferenceBackend::BgzfFasta { .. })
    }

    /// Stream 1-based inclusive `[start_1based, end_1based]` of a chromosome in sequential chunks
    /// of up to `chunk_size` uppercase bases, retaining `overlap` trailing bases across consecutive
    /// chunks so k-mer seeds / short hits spanning chunk boundaries are never missed.
    pub fn stream_chromosome_chunks<F>(
        &self,
        chrom: &str,
        start_1based: u64,
        end_1based: u64,
        chunk_size: usize,
        overlap: usize,
        cancelled: &std::sync::atomic::AtomicBool,
        mut on_chunk: F,
    ) -> Result<()>
    where
        F: FnMut(u64, &[u8]) -> Result<()>,
    {
        use std::sync::atomic::Ordering;

        let resolved = resolve_chrom_name(chrom, &self.chromosomes)
            .ok_or_else(|| anyhow!("Chromosome '{}' not found in reference", chrom))?;
        let chrom_len = self
            .chromosomes
            .iter()
            .find(|c| c.name == resolved)
            .map(|c| c.length)
            .unwrap_or(0);
        let start = start_1based.max(1);
        if chrom_len == 0 || start > chrom_len {
            return Ok(());
        }
        let end = end_1based.min(chrom_len);
        if end < start {
            return Ok(());
        }

        let chunk_size = chunk_size.max(4096);
        let overlap = overlap.min(chunk_size / 2);

        match &self.backend {
            ReferenceBackend::InMemory { sequences } => {
                let seq = sequences
                    .get(&resolved)
                    .ok_or_else(|| anyhow!("Missing sequence '{}'", resolved))?;
                let mut cur = start;
                let mut upper_buf: Vec<u8> = Vec::new();
                while cur <= end {
                    if cancelled.load(Ordering::Acquire) {
                        return Ok(());
                    }
                    let c_end = (cur + chunk_size as u64 - 1).min(end);
                    let s0 = (cur - 1) as usize;
                    let e0 = (c_end as usize).min(seq.len());
                    if s0 >= e0 {
                        break;
                    }
                    let slice = &seq[s0..e0];
                    if slice.iter().all(|b| !b.is_ascii_lowercase()) {
                        on_chunk(cur, slice)?;
                    } else {
                        upper_buf.clear();
                        upper_buf.extend(slice.iter().map(|b| b.to_ascii_uppercase()));
                        on_chunk(cur, &upper_buf)?;
                    }
                    if c_end >= end {
                        break;
                    }
                    cur = c_end.saturating_sub(overlap as u64) + 1;
                }
                Ok(())
            }
            ReferenceBackend::PlainFasta { path, records } => {
                let rec = records
                    .get(&resolved)
                    .ok_or_else(|| anyhow!("Missing FAI record '{}'", resolved))?;
                if rec.line_bases == 0 {
                    return Ok(());
                }
                let s0 = start - 1;
                let start_line = s0 / rec.line_bases;
                let start_col = s0 % rec.line_bases;
                let byte_start = rec.offset + start_line * rec.line_width + start_col;

                let mut file = File::open(path)?;
                file.seek(SeekFrom::Start(byte_start))?;

                let total_bases = (end - start + 1) as usize;
                let mut remaining = total_bases;
                let mut raw = vec![0u8; 262_144];
                let mut buf = Vec::with_capacity(chunk_size + 1024);
                let mut chunk_start = start;

                while remaining > 0 {
                    if cancelled.load(Ordering::Acquire) {
                        return Ok(());
                    }
                    let n = file.read(&mut raw)?;
                    if n == 0 {
                        break;
                    }
                    for &b in &raw[..n] {
                        if b == b'\n' || b == b'\r' || b == b' ' {
                            continue;
                        }
                        if b == b'>' {
                            remaining = 0;
                            break;
                        }
                        buf.push(b.to_ascii_uppercase());
                        remaining -= 1;
                        if buf.len() >= chunk_size {
                            on_chunk(chunk_start, &buf)?;
                            if cancelled.load(Ordering::Acquire) {
                                return Ok(());
                            }
                            let keep = overlap.min(buf.len());
                            let advance = buf.len() - keep;
                            buf.copy_within(advance.., 0);
                            buf.truncate(keep);
                            chunk_start += advance as u64;
                        }
                        if remaining == 0 {
                            break;
                        }
                    }
                }
                if !buf.is_empty() && !cancelled.load(Ordering::Acquire) {
                    on_chunk(chunk_start, &buf)?;
                }
                Ok(())
            }
            ReferenceBackend::BgzfFasta { .. } => {
                let mut cur = start;
                while cur <= end {
                    if cancelled.load(Ordering::Acquire) {
                        return Ok(());
                    }
                    let c_end = (cur + chunk_size as u64 - 1).min(end);
                    let seq = self.fetch_sequence(&resolved, cur, c_end)?;
                    if !seq.is_empty() {
                        on_chunk(cur, &seq)?;
                    }
                    if c_end >= end {
                        break;
                    }
                    cur = c_end.saturating_sub(overlap as u64) + 1;
                }
                Ok(())
            }
        }
    }
}

fn find_fai_path(fasta_path: &Path) -> Option<PathBuf> {
    let mut p = fasta_path.as_os_str().to_os_string();
    p.push(".fai");
    let candidate = PathBuf::from(p);
    if candidate.exists() {
        return Some(candidate);
    }
    None
}

fn find_gzi_path(fasta_path: &Path) -> Option<PathBuf> {
    let mut p = fasta_path.as_os_str().to_os_string();
    p.push(".gzi");
    let candidate = PathBuf::from(p);
    if candidate.exists() {
        return Some(candidate);
    }
    None
}

fn parse_fai_file(path: &Path) -> Result<Vec<SimpleFaiRecord>> {
    let f = File::open(path).with_context(|| format!("Failed opening {}", path.display()))?;
    let reader = BufReader::new(f);
    let mut records = Vec::new();
    for line in reader.lines() {
        let line = line?;
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 5 {
            continue;
        }
        records.push(SimpleFaiRecord {
            name: cols[0].to_string(),
            length: cols[1].parse()?,
            offset: cols[2].parse()?,
            line_bases: cols[3].parse()?,
            line_width: cols[4].parse()?,
        });
    }
    Ok(records)
}

fn build_in_memory_fai(path: &Path) -> Result<Vec<SimpleFaiRecord>> {
    let f = File::open(path).with_context(|| format!("Failed opening FASTA {}", path.display()))?;
    let mut reader = BufReader::new(f);
    let mut records = Vec::new();
    let mut current: Option<SimpleFaiRecord> = None;
    let mut offset = 0u64;
    let mut buf = Vec::new();

    loop {
        buf.clear();
        let n = reader.read_until(b'\n', &mut buf)?;
        if n == 0 {
            break;
        }
        let line_start = offset;
        offset += n as u64;

        if buf.starts_with(b">") {
            if let Some(rec) = current.take() {
                records.push(rec);
            }
            let header = String::from_utf8_lossy(&buf[1..]);
            let name = header
                .split_whitespace()
                .next()
                .unwrap_or("unknown")
                .to_string();
            current = Some(SimpleFaiRecord {
                name,
                length: 0,
                offset,
                line_bases: 0,
                line_width: 0,
            });
        } else if let Some(rec) = current.as_mut() {
            let trimmed_len = buf
                .iter()
                .rev()
                .skip_while(|&&b| b == b'\n' || b == b'\r')
                .count() as u64;
            if trimmed_len == 0 {
                continue;
            }
            if rec.line_bases == 0 {
                rec.offset = line_start;
                rec.line_bases = trimmed_len;
                rec.line_width = n as u64;
            }
            rec.length += trimmed_len;
        }
    }
    if let Some(rec) = current.take() {
        records.push(rec);
    }
    Ok(records)
}

fn fetch_plain_fasta_slice(
    path: &Path,
    rec: &SimpleFaiRecord,
    start_1based: u64,
    end_1based: u64,
) -> Result<Vec<u8>> {
    let s0 = start_1based - 1;
    let count = (end_1based - start_1based + 1) as usize;
    if rec.line_bases == 0 {
        return Ok(Vec::new());
    }
    let start_line = s0 / rec.line_bases;
    let start_col = s0 % rec.line_bases;
    let byte_start = rec.offset + start_line * rec.line_width + start_col;

    let end_0 = end_1based - 1;
    let end_line = end_0 / rec.line_bases;
    let end_col = end_0 % rec.line_bases;
    let byte_end = rec.offset + end_line * rec.line_width + end_col + 1;

    let bytes_to_read = byte_end.saturating_sub(byte_start) as usize;
    let mut file = File::open(path)?;
    file.seek(SeekFrom::Start(byte_start))?;
    let mut raw = vec![0u8; bytes_to_read];
    let n = file.read(&mut raw)?;
    raw.truncate(n);

    let mut out = Vec::with_capacity(count);
    for b in raw {
        if b != b'\n' && b != b'\r' && b != b' ' {
            out.push(b.to_ascii_uppercase());
            if out.len() >= count {
                break;
            }
        }
    }
    Ok(out)
}

pub fn complement_base(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        b'N' => b'N',
        other => other,
    }
}

pub fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    seq.iter().rev().map(|&b| complement_base(b)).collect()
}

/// Standard genetic code translation for a 3-byte codon.
pub fn translate_codon(codon: &[u8]) -> char {
    if codon.len() < 3 {
        return 'X';
    }
    let c = [
        codon[0].to_ascii_uppercase(),
        codon[1].to_ascii_uppercase(),
        codon[2].to_ascii_uppercase(),
    ];
    match &c {
        b"TTT" | b"TTC" => 'F',
        b"TTA" | b"TTG" | b"CTT" | b"CTC" | b"CTA" | b"CTG" => 'L',
        b"ATT" | b"ATC" | b"ATA" => 'I',
        b"ATG" => 'M',
        b"GTT" | b"GTC" | b"GTA" | b"GTG" => 'V',
        b"TCT" | b"TCC" | b"TCA" | b"TCG" | b"AGT" | b"AGC" => 'S',
        b"CCT" | b"CCC" | b"CCA" | b"CCG" => 'P',
        b"ACT" | b"ACC" | b"ACA" | b"ACG" => 'T',
        b"GCT" | b"GCC" | b"GCA" | b"GCG" => 'A',
        b"TAT" | b"TAC" => 'Y',
        b"TAA" | b"TAG" | b"TGA" => '*',
        b"CAT" | b"CAC" => 'H',
        b"CAA" | b"CAG" => 'Q',
        b"AAT" | b"AAC" => 'N',
        b"AAA" | b"AAG" => 'K',
        b"GAT" | b"GAC" => 'D',
        b"GAA" | b"GAG" => 'E',
        b"TGT" | b"TGC" => 'C',
        b"TGG" => 'W',
        b"CGT" | b"CGC" | b"CGA" | b"CGG" | b"AGA" | b"AGG" => 'R',
        b"GGT" | b"GGC" | b"GGA" | b"GGG" => 'G',
        _ => 'X',
    }
}

/// Compute 3-frame translation codons for a fetched sequence slice starting at `seq_start` (1-based).
/// Returns `(codon_start_1based, amino_acid)` for frame `frame_idx` in `0..3`.
pub fn translate_slice_frame(
    seq: &[u8],
    seq_start: u64,
    frame_idx: u64,
    reverse_strand: bool,
) -> Vec<(u64, char)> {
    let mut out = Vec::new();
    if seq.len() < 3 {
        return out;
    }
    let rem = (seq_start + 3 - (frame_idx % 3)) % 3;
    let first_offset = if rem == 0 { 0 } else { (3 - rem) as usize };

    let mut i = first_offset;
    while i + 3 <= seq.len() {
        let codon = if reverse_strand {
            [
                complement_base(seq[i + 2]),
                complement_base(seq[i + 1]),
                complement_base(seq[i]),
            ]
        } else {
            [seq[i], seq[i + 1], seq[i + 2]]
        };
        out.push((seq_start + i as u64, translate_codon(&codon)));
        i += 3;
    }
    out
}
