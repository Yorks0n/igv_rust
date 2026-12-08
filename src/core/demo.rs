use crate::core::cytoband::{CytoBand, CytoBandSet, CytoStain};
use crate::core::genome::ReferenceGenome;
use crate::core::locus::GenomicLocus;
use crate::formats::alignment::{AlignedRead, AlignmentSource, CigarOp};
use crate::formats::annotation::{
    AnnotationFeature, AnnotationSource, Strand, SubFeature, SubFeatureKind,
};
use crate::formats::signal::{SignalBin, SignalSource};
use crate::formats::variant::{
    GenotypeCall, SampleGenotype, VariantRecord, VariantSource, VariantType,
};
use crate::formats::Track;

/// Deterministic lightweight PRNG so the demo dataset is reproducible across runs.
struct Lcg(u64);
impl Lcg {
    fn next_u64(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0
    }
    fn next_range(&mut self, max: u64) -> u64 {
        if max == 0 {
            0
        } else {
            self.next_u64() % max
        }
    }
    fn next_f32(&mut self) -> f32 {
        ((self.next_u64() >> 40) as f32) / ((1u64 << 24) as f32)
    }
}

pub struct DemoDataset {
    pub genome: ReferenceGenome,
    pub cytobands: CytoBandSet,
    pub tracks: Vec<Track>,
    pub initial_locus: GenomicLocus,
}

/// Build a comprehensive, realistic multi-track Demo Dataset modeled on human TP53 (`chr17`),
/// BRAF (`chr7`), and a short `chr1` contig so every IGV feature can be demonstrated out of the box.
pub fn build_demo_dataset(start_track_id: &mut u64) -> DemoDataset {
    let mut rng = Lcg(0x5EED_16F0_CAFE);
    let bases = [b'A', b'C', b'G', b'T'];

    // Create 12,000 bp synthetic chr17 region (1..=12000), 8,000 bp chr7, 6,000 bp chr1
    let mut chr17_seq: Vec<u8> = (0..12_000)
        .map(|_| bases[rng.next_range(4) as usize])
        .collect();
    // Plant realistic ATG start and splice sites (GT..AG) around exons
    let plant = |seq: &mut [u8], pos1: usize, motif: &[u8]| {
        if pos1 >= 1 && pos1 - 1 + motif.len() <= seq.len() {
            seq[pos1 - 1..pos1 - 1 + motif.len()].copy_from_slice(motif);
        }
    };
    plant(&mut chr17_seq, 2850, b"ATG");
    plant(&mut chr17_seq, 3201, b"GT");
    plant(&mut chr17_seq, 4199, b"AG");
    plant(&mut chr17_seq, 4551, b"GT");
    plant(&mut chr17_seq, 5499, b"AG");
    plant(&mut chr17_seq, 5851, b"GT");
    plant(&mut chr17_seq, 6999, b"AG");
    plant(&mut chr17_seq, 7380, b"TGA");

    let chr7_seq: Vec<u8> = (0..8_000)
        .map(|_| bases[rng.next_range(4) as usize])
        .collect();
    let chr1_seq: Vec<u8> = (0..6_000)
        .map(|_| bases[rng.next_range(4) as usize])
        .collect();

    let genome = ReferenceGenome::from_in_memory(
        "Demo Genome (hg38-mini)",
        vec![
            ("chr17".to_string(), chr17_seq.clone()),
            ("chr7".to_string(), chr7_seq.clone()),
            ("chr1".to_string(), chr1_seq.clone()),
        ],
    );

    // 1. Gene annotation track (GFF3/GTF style gene/transcript models)
    let gene_features = vec![
        AnnotationFeature {
            id: "ENST00000269305".into(),
            name: "TP53-201".into(),
            chrom: "chr17".into(),
            start: 2400,
            end: 7850,
            strand: Strand::Minus,
            score: Some(1000.0),
            feature_type: "mRNA".into(),
            thick_start: Some(2850),
            thick_end: Some(7382),
            rgb: None,
            subfeatures: vec![
                SubFeature { start: 2400, end: 2849, kind: SubFeatureKind::Utr3, phase: None },
                SubFeature { start: 2850, end: 3200, kind: SubFeatureKind::Cds, phase: Some(0) },
                SubFeature { start: 4200, end: 4550, kind: SubFeatureKind::Cds, phase: Some(0) },
                SubFeature { start: 5500, end: 5850, kind: SubFeatureKind::Cds, phase: Some(0) },
                SubFeature { start: 7000, end: 7382, kind: SubFeatureKind::Cds, phase: Some(0) },
                SubFeature { start: 7383, end: 7850, kind: SubFeatureKind::Utr5, phase: None },
            ],
            attributes: vec![
                ("gene_name".into(), "TP53".into()),
                ("transcript_id".into(), "ENST00000269305".into()),
                ("biotype".into(), "protein_coding".into()),
                ("description".into(), "Tumor protein p53 (canonical isoform)".into()),
            ],
        },
        AnnotationFeature {
            id: "ENST00000413465".into(),
            name: "TP53-202".into(),
            chrom: "chr17".into(),
            start: 2600,
            end: 7600,
            strand: Strand::Minus,
            score: Some(850.0),
            feature_type: "mRNA".into(),
            thick_start: Some(2850),
            thick_end: Some(5850),
            rgb: None,
            subfeatures: vec![
                SubFeature { start: 2600, end: 2849, kind: SubFeatureKind::Utr3, phase: None },
                SubFeature { start: 2850, end: 3200, kind: SubFeatureKind::Cds, phase: Some(0) },
                SubFeature { start: 5500, end: 5850, kind: SubFeatureKind::Cds, phase: Some(0) },
                SubFeature { start: 7000, end: 7600, kind: SubFeatureKind::Utr5, phase: None },
            ],
            attributes: vec![
                ("gene_name".into(), "TP53".into()),
                ("transcript_id".into(), "ENST00000413465".into()),
                ("biotype".into(), "protein_coding (exon-skipping isoform)".into()),
            ],
        },
        AnnotationFeature {
            id: "ENST00000316024".into(),
            name: "WRAP53".into(),
            chrom: "chr17".into(),
            start: 7700,
            end: 10800,
            strand: Strand::Plus,
            score: Some(920.0),
            feature_type: "mRNA".into(),
            thick_start: Some(8200),
            thick_end: Some(10400),
            rgb: None,
            subfeatures: vec![
                SubFeature { start: 7700, end: 8199, kind: SubFeatureKind::Utr5, phase: None },
                SubFeature { start: 8200, end: 8600, kind: SubFeatureKind::Cds, phase: Some(0) },
                SubFeature { start: 9300, end: 9800, kind: SubFeatureKind::Cds, phase: Some(0) },
                SubFeature { start: 10100, end: 10400, kind: SubFeatureKind::Cds, phase: Some(0) },
                SubFeature { start: 10401, end: 10800, kind: SubFeatureKind::Utr3, phase: None },
            ],
            attributes: vec![
                ("gene_name".into(), "WRAP53".into()),
                ("biotype".into(), "protein_coding".into()),
            ],
        },
        AnnotationFeature {
            id: "ENST00000288602".into(),
            name: "BRAF".into(),
            chrom: "chr7".into(),
            start: 1200,
            end: 6500,
            strand: Strand::Minus,
            score: Some(1000.0),
            feature_type: "mRNA".into(),
            thick_start: Some(1600),
            thick_end: Some(6100),
            rgb: None,
            subfeatures: vec![
                SubFeature { start: 1200, end: 1599, kind: SubFeatureKind::Utr3, phase: None },
                SubFeature { start: 1600, end: 2100, kind: SubFeatureKind::Cds, phase: Some(0) },
                SubFeature { start: 3400, end: 3900, kind: SubFeatureKind::Cds, phase: Some(0) },
                SubFeature { start: 5400, end: 6100, kind: SubFeatureKind::Cds, phase: Some(0) },
                SubFeature { start: 6101, end: 6500, kind: SubFeatureKind::Utr5, phase: None },
            ],
            attributes: vec![
                ("gene_name".into(), "BRAF".into()),
                ("biotype".into(), "protein_coding".into()),
            ],
        },
    ];

    let mut tracks = Vec::new();

    // 2. Synthetic BAM Alignment Track with:
    // - Exonic & intronic WGS/RNA-seq reads
    // - Heterozygous SNP at chr17:4360 (ref -> alt ~48%)
    // - Homozygous SNP at chr17:5640 (~94%)
    // - 3bp deletion at chr17:4420 (~45%)
    // - 4bp insertion at chr17:5710 (~40%)
    // - Soft-clipped reads near chr17:4545
    // - Spliced RNA-seq reads across exons (3200->4200, 4550->5500, 5850->7000, and exon-skipping 3200->5500!)
    // - Discordant insert size & inverted orientation pairs
    let snp1_pos: u64 = 4360;
    let snp1_ref = chr17_seq[(snp1_pos - 1) as usize];
    let snp1_alt = mutate_base(snp1_ref);

    let snp2_pos: u64 = 5640;
    let snp2_ref = chr17_seq[(snp2_pos - 1) as usize];
    let snp2_alt = mutate_base(snp2_ref);

    let del_pos: u64 = 4420;
    let ins_pos: u64 = 5710;

    let mut reads = Vec::new();
    let mut read_counter = 1u64;

    // Generate dense paired-end reads across chr17:2750..7500
    let regions = [(2800u64, 3250u64), (4150, 4620), (5450, 5920), (6950, 7450)];
    for &(r_start, r_end) in &regions {
        for _ in 0..75 {
            let read_len = 100usize;
            let pos1 = r_start + rng.next_range((r_end - r_start).saturating_sub(110).max(1));
            let is_discordant_large = rng.next_f32() < 0.06;
            let is_inverted = rng.next_f32() < 0.05;
            let insert_dist = if is_discordant_large {
                1250 + rng.next_range(350)
            } else {
                220 + rng.next_range(160)
            };
            let pos2 = (pos1 + insert_dist).min(11_800);
            let tlen = (pos2 + read_len as u64 - pos1) as i32;
            let qname = format!("NB501:12:H7K2:{:05}", read_counter);
            read_counter += 1;
            let rg = if read_counter % 2 == 0 {
                "SampleA"
            } else {
                "SampleB"
            };
            let mapq = if rng.next_f32() < 0.05 { 0 } else { 60 };

            for mate_idx in 0..2 {
                let start = if mate_idx == 0 { pos1 } else { pos2 };
                let mate_s = if mate_idx == 0 { pos2 } else { pos1 };
                let is_rev = if is_inverted {
                    false
                } else {
                    mate_idx == 1
                };
                let mate_rev = if is_inverted {
                    false
                } else {
                    mate_idx == 0
                };

                let mut flag: u16 = 0x1; // paired
                if !is_discordant_large && !is_inverted {
                    flag |= 0x2; // proper pair
                }
                if is_rev {
                    flag |= 0x10;
                }
                if mate_rev {
                    flag |= 0x20;
                }
                flag |= if mate_idx == 0 { 0x40 } else { 0x80 };

                let (cigar, seq, qual) = synthesize_read_seq(
                    &chr17_seq,
                    start,
                    read_len,
                    snp1_pos,
                    snp1_alt,
                    snp2_pos,
                    snp2_alt,
                    del_pos,
                    ins_pos,
                    &mut rng,
                );

                let ref_len: u64 = cigar
                    .iter()
                    .map(|op| match *op {
                        CigarOp::Match(n) | CigarOp::Del(n) | CigarOp::Skip(n) => n as u64,
                        _ => 0,
                    })
                    .sum();

                reads.push(AlignedRead {
                    qname: qname.clone(),
                    flag,
                    chrom: "chr17".into(),
                    start,
                    end: start + ref_len.saturating_sub(1),
                    mapq,
                    cigar,
                    seq,
                    qual,
                    mate_chrom: Some("chr17".into()),
                    mate_start: Some(mate_s),
                    tlen: if mate_idx == 0 { tlen } else { -tlen },
                    tags: vec![
                        ("RG".into(), rg.into()),
                        ("NM".into(), "1".into()),
                        ("AS".into(), "192".into()),
                    ],
                    blocks: Vec::new(),
                    insertions: Vec::new(),
                    deletions: Vec::new(),
                    soft_clips: Vec::new(),
                    splices: Vec::new(),
                    mismatches: Vec::new(),
                });
            }
        }
    }

    // Add spliced RNA-seq reads to demonstrate Sashimi splice junction arcs!
    let splice_specs = [
        (3201u64, 4199u64, 24usize, true),  // Exon 1 -> Exon 2
        (4551u64, 5499u64, 28usize, true),  // Exon 2 -> Exon 3
        (5851u64, 6999u64, 22usize, true),  // Exon 3 -> Exon 4
        (3201u64, 5499u64, 9usize, false),  // Alternative exon-skipping isoform!
    ];
    for &(j_start, j_end, count, mostly_minus) in &splice_specs {
        let skip_len = (j_end - j_start + 1) as u32;
        for _ in 0..count {
            let left_len = 28 + rng.next_range(35) as u32;
            let right_len = 95u32.saturating_sub(left_len).max(20);
            let start = j_start - left_len as u64;
            let mut seq = Vec::with_capacity((left_len + right_len) as usize);
            let s1 = (start - 1) as usize;
            seq.extend_from_slice(&chr17_seq[s1..s1 + left_len as usize]);
            let s2 = j_end as usize;
            seq.extend_from_slice(&chr17_seq[s2..s2 + right_len as usize]);
            let qual = vec![34u8; seq.len()];
            let is_rev = if mostly_minus {
                rng.next_f32() < 0.85
            } else {
                rng.next_f32() < 0.5
            };
            let qname = format!("RNA_SPLICE_{:05}", read_counter);
            read_counter += 1;
            let cigar = vec![
                CigarOp::Match(left_len),
                CigarOp::Skip(skip_len),
                CigarOp::Match(right_len),
            ];
            let end = start + left_len as u64 + skip_len as u64 + right_len as u64 - 1;
            reads.push(AlignedRead {
                qname,
                flag: if is_rev { 0x10 } else { 0x0 },
                chrom: "chr17".into(),
                start,
                end,
                mapq: 60,
                cigar,
                seq,
                qual,
                mate_chrom: None,
                mate_start: None,
                tlen: 0,
                tags: vec![
                    ("RG".into(), "RNAseq_Tumor".into()),
                    ("XS".into(), if is_rev { "-".into() } else { "+".into() }),
                ],
                blocks: Vec::new(),
                insertions: Vec::new(),
                deletions: Vec::new(),
                soft_clips: Vec::new(),
                splices: Vec::new(),
                mismatches: Vec::new(),
            });
        }
    }

    // Build tracks in classic IGV visual order
    let id = next_id(start_track_id);
    tracks.push(Track::new_alignment(
        id,
        "Tumor_WGS_RNA.bam (Demo)".into(),
        None,
        AlignmentSource::InMemory { reads },
    ));

    // 3. Variant Track (VCF) with 3 samples
    let samples: Vec<String> = vec![
        "SampleA_Tumor".into(),
        "SampleB_MatchedNormal".into(),
        "SampleC_Control".into(),
    ];
    let del_ref = String::from_utf8_lossy(&chr17_seq[(del_pos - 2) as usize..(del_pos + 2) as usize])
        .into_owned();
    let del_alt = del_ref[0..1].to_string();
    let ins_ref = (chr17_seq[(ins_pos - 1) as usize] as char).to_string();
    let ins_alt = format!("{}ACGT", ins_ref);

    let variants = vec![
        VariantRecord {
            chrom: "chr17".into(),
            pos: snp1_pos,
            end: snp1_pos,
            id: "rs28934576".into(),
            ref_allele: (snp1_ref as char).to_string(),
            alt_alleles: vec![(snp1_alt as char).to_string()],
            qual: Some(428.5),
            filter: "PASS".into(),
            info: vec![
                ("DP".into(), "76".into()),
                ("AF".into(), "0.48".into()),
                ("CLNSIG".into(), "Pathogenic".into()),
                ("GENE".into(), "TP53".into()),
            ],
            genotypes: vec![
                SampleGenotype {
                    sample: samples[0].clone(),
                    gt_str: "0/1".into(),
                    call: GenotypeCall::Het,
                    dp: Some(76),
                    gq: Some(99),
                    ad: Some("40,36".into()),
                },
                SampleGenotype {
                    sample: samples[1].clone(),
                    gt_str: "0/0".into(),
                    call: GenotypeCall::HomRef,
                    dp: Some(64),
                    gq: Some(99),
                    ad: Some("64,0".into()),
                },
                SampleGenotype {
                    sample: samples[2].clone(),
                    gt_str: "0/0".into(),
                    call: GenotypeCall::HomRef,
                    dp: Some(58),
                    gq: Some(99),
                    ad: Some("58,0".into()),
                },
            ],
            variant_type: VariantType::Snv,
            allele_freq: Some(0.48),
        },
        VariantRecord {
            chrom: "chr17".into(),
            pos: del_pos - 1,
            end: del_pos + 2,
            id: "COSV526612".into(),
            ref_allele: del_ref,
            alt_alleles: vec![del_alt],
            qual: Some(312.0),
            filter: "PASS".into(),
            info: vec![
                ("DP".into(), "68".into()),
                ("AF".into(), "0.42".into()),
                ("TYPE".into(), "Inframe_Deletion_3bp".into()),
            ],
            genotypes: vec![
                SampleGenotype {
                    sample: samples[0].clone(),
                    gt_str: "0/1".into(),
                    call: GenotypeCall::Het,
                    dp: Some(68),
                    gq: Some(99),
                    ad: Some("39,29".into()),
                },
                SampleGenotype {
                    sample: samples[1].clone(),
                    gt_str: "0/0".into(),
                    call: GenotypeCall::HomRef,
                    dp: Some(61),
                    gq: Some(99),
                    ad: Some("61,0".into()),
                },
                SampleGenotype {
                    sample: samples[2].clone(),
                    gt_str: "./.".into(),
                    call: GenotypeCall::NoCall,
                    dp: None,
                    gq: None,
                    ad: None,
                },
            ],
            variant_type: VariantType::Deletion,
            allele_freq: Some(0.42),
        },
        VariantRecord {
            chrom: "chr17".into(),
            pos: snp2_pos,
            end: snp2_pos,
            id: "rs1042522".into(),
            ref_allele: (snp2_ref as char).to_string(),
            alt_alleles: vec![(snp2_alt as char).to_string()],
            qual: Some(890.2),
            filter: "PASS".into(),
            info: vec![
                ("DP".into(), "82".into()),
                ("AF".into(), "0.95".into()),
                ("CLNSIG".into(), "Benign".into()),
            ],
            genotypes: vec![
                SampleGenotype {
                    sample: samples[0].clone(),
                    gt_str: "1/1".into(),
                    call: GenotypeCall::HomAlt,
                    dp: Some(82),
                    gq: Some(99),
                    ad: Some("2,80".into()),
                },
                SampleGenotype {
                    sample: samples[1].clone(),
                    gt_str: "1/1".into(),
                    call: GenotypeCall::HomAlt,
                    dp: Some(71),
                    gq: Some(99),
                    ad: Some("0,71".into()),
                },
                SampleGenotype {
                    sample: samples[2].clone(),
                    gt_str: "0/1".into(),
                    call: GenotypeCall::Het,
                    dp: Some(65),
                    gq: Some(99),
                    ad: Some("33,32".into()),
                },
            ],
            variant_type: VariantType::Snv,
            allele_freq: Some(0.95),
        },
        VariantRecord {
            chrom: "chr17".into(),
            pos: ins_pos,
            end: ins_pos,
            id: "NOVEL_INS_4BP".into(),
            ref_allele: ins_ref,
            alt_alleles: vec![ins_alt],
            qual: Some(265.4),
            filter: "PASS".into(),
            info: vec![
                ("DP".into(), "72".into()),
                ("AF".into(), "0.38".into()),
            ],
            genotypes: vec![
                SampleGenotype {
                    sample: samples[0].clone(),
                    gt_str: "0/1".into(),
                    call: GenotypeCall::Het,
                    dp: Some(72),
                    gq: Some(95),
                    ad: Some("45,27".into()),
                },
                SampleGenotype {
                    sample: samples[1].clone(),
                    gt_str: "0/0".into(),
                    call: GenotypeCall::HomRef,
                    dp: Some(70),
                    gq: Some(99),
                    ad: Some("70,0".into()),
                },
                SampleGenotype {
                    sample: samples[2].clone(),
                    gt_str: "0/0".into(),
                    call: GenotypeCall::HomRef,
                    dp: Some(64),
                    gq: Some(99),
                    ad: Some("64,0".into()),
                },
            ],
            variant_type: VariantType::Insertion,
            allele_freq: Some(0.38),
        },
    ];
    let id = next_id(start_track_id);
    tracks.push(Track::new_variant(
        id,
        "Somatic_Variants.vcf.gz (Demo)".into(),
        None,
        VariantSource::InMemory { samples, variants },
    ));

    // 4. Signal Track 1: H3K27ac ChIP-seq signal (positive peaks)
    let mut chip_bins = Vec::new();
    let mut pos = 1u64;
    while pos < 12_000 {
        let mid = pos as f32 + 25.0;
        let p1 = 42.0 * (-((mid - 7600.0) / 420.0).powi(2)).exp();
        let p2 = 28.0 * (-((mid - 4380.0) / 260.0).powi(2)).exp();
        let p3 = 19.0 * (-((mid - 5680.0) / 220.0).powi(2)).exp();
        let noise = 1.2 + rng.next_f32() * 2.5;
        chip_bins.push(SignalBin {
            start: pos,
            end: pos + 49,
            value: p1 + p2 + p3 + noise,
        });
        pos += 50;
    }
    let id = next_id(start_track_id);
    tracks.push(Track::new_signal(
        id,
        "H3K27ac_ChIPseq.bw (Demo)".into(),
        None,
        SignalSource::from_bins("chr17", chip_bins),
    ));

    // 5. Signal Track 2: PhyloP Conservation (positive & negative values)
    let mut phylop_bins = Vec::new();
    let mut pos = 1u64;
    while pos < 12_000 {
        let in_exon = (2850..=3200).contains(&pos)
            || (4200..=4550).contains(&pos)
            || (5500..=5850).contains(&pos)
            || (7000..=7382).contains(&pos);
        let val = if in_exon {
            2.2 + rng.next_f32() * 3.8
        } else {
            -2.4 + rng.next_f32() * 3.2
        };
        phylop_bins.push(SignalBin {
            start: pos,
            end: pos + 39,
            value: val,
        });
        pos += 40;
    }
    let id = next_id(start_track_id);
    let mut phylop_track = Track::new_signal(
        id,
        "PhyloP_100way.bedGraph (Demo)".into(),
        None,
        SignalSource::from_bins("chr17", phylop_bins),
    );
    phylop_track.signal_opts.style = crate::formats::signal::SignalStyle::Bar;
    tracks.push(phylop_track);

    // 6. BED regulatory regions track
    let bed_features = vec![
        AnnotationFeature {
            id: "enh_1".into(),
            name: "TP53_Promoter_CpG".into(),
            chrom: "chr17".into(),
            start: 7250,
            end: 8050,
            strand: Strand::Unknown,
            score: Some(980.0),
            feature_type: "BED".into(),
            thick_start: Some(7400),
            thick_end: Some(7850),
            rgb: Some([22, 163, 74]),
            subfeatures: Vec::new(),
            attributes: vec![("element".into(), "Active Promoter".into())],
        },
        AnnotationFeature {
            id: "enh_2".into(),
            name: "DNA_Binding_Domain".into(),
            chrom: "chr17".into(),
            start: 4220,
            end: 5830,
            strand: Strand::Minus,
            score: Some(860.0),
            feature_type: "BED".into(),
            thick_start: Some(4250),
            thick_end: Some(5800),
            rgb: Some([217, 119, 6]),
            subfeatures: Vec::new(),
            attributes: vec![("domain".into(), "PF00870 p53 DNA-binding domain".into())],
        },
        AnnotationFeature {
            id: "enh_3".into(),
            name: "Hotspot_Exon5".into(),
            chrom: "chr17".into(),
            start: 4320,
            end: 4460,
            strand: Strand::Unknown,
            score: Some(950.0),
            feature_type: "BED".into(),
            thick_start: None,
            thick_end: None,
            rgb: Some([220, 38, 38]),
            subfeatures: Vec::new(),
            attributes: vec![("note".into(), "Mutation hotspot cluster".into())],
        },
    ];
    let id = next_id(start_track_id);
    let mut bed_track = Track::new_annotation(
        id,
        "Regulatory_Domains.bed (Demo)".into(),
        None,
        AnnotationSource::from_features(bed_features),
    );
    bed_track.height = 68.0;
    tracks.push(bed_track);

    // 7. GFF3 Gene Models track (classic IGV bottom reference gene track)
    let id = next_id(start_track_id);
    let mut gene_track = Track::new_annotation(
        id,
        "RefSeq_Genes.gff3 (Demo)".into(),
        None,
        AnnotationSource::from_features(gene_features),
    );
    gene_track.height = 105.0;
    tracks.push(gene_track);

    let cytobands = CytoBandSet::from_bands(
        "Demo CytoBands (hg38-mini)",
        vec![
            CytoBand { chrom: "chr17".into(), start: 1, end: 1800, name: "p13.3".into(), stain: CytoStain::Gneg },
            CytoBand { chrom: "chr17".into(), start: 1801, end: 3400, name: "p13.2".into(), stain: CytoStain::Gpos50 },
            CytoBand { chrom: "chr17".into(), start: 3401, end: 5200, name: "p13.1".into(), stain: CytoStain::Gneg },
            CytoBand { chrom: "chr17".into(), start: 5201, end: 6200, name: "p12".into(), stain: CytoStain::Gpos75 },
            CytoBand { chrom: "chr17".into(), start: 6201, end: 7200, name: "p11.2".into(), stain: CytoStain::Gneg },
            CytoBand { chrom: "chr17".into(), start: 7201, end: 7700, name: "p11.1".into(), stain: CytoStain::Acen },
            CytoBand { chrom: "chr17".into(), start: 7701, end: 8200, name: "q11.1".into(), stain: CytoStain::Acen },
            CytoBand { chrom: "chr17".into(), start: 8201, end: 9800, name: "q11.2".into(), stain: CytoStain::Gpos25 },
            CytoBand { chrom: "chr17".into(), start: 9801, end: 11000, name: "q12".into(), stain: CytoStain::Gpos100 },
            CytoBand { chrom: "chr17".into(), start: 11001, end: 12000, name: "q21.1".into(), stain: CytoStain::Gneg },
        ],
    );

    DemoDataset {
        genome,
        cytobands,
        tracks,
        initial_locus: GenomicLocus::new("chr17", 4120, 5960),
    }
}

fn next_id(counter: &mut u64) -> u64 {
    let id = *counter;
    *counter += 1;
    id
}

fn mutate_base(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => b'G',
        b'G' => b'A',
        b'C' => b'T',
        _ => b'C',
    }
}

#[allow(clippy::too_many_arguments)]
fn synthesize_read_seq(
    ref_seq: &[u8],
    start: u64,
    read_len: usize,
    snp1_pos: u64,
    snp1_alt: u8,
    snp2_pos: u64,
    snp2_alt: u8,
    del_pos: u64,
    ins_pos: u64,
    rng: &mut Lcg,
) -> (Vec<CigarOp>, Vec<u8>, Vec<u8>) {
    let mut cigar = Vec::new();
    let mut seq = Vec::with_capacity(read_len + 12);
    let mut qual = Vec::with_capacity(read_len + 12);
    let bases = [b'A', b'C', b'G', b'T'];

    let end = start + read_len as u64 - 1;

    // Optional soft clip near exon boundary ~4545
    let has_right_sc = start <= 4530 && end >= 4555 && rng.next_f32() < 0.35;
    let has_del = start + 10 < del_pos && end > del_pos + 12 && rng.next_f32() < 0.45;
    let has_ins = start + 10 < ins_pos && end > ins_pos + 12 && rng.next_f32() < 0.42;

    if has_del {
        let left = (del_pos - start) as usize;
        let del_len = 3usize;
        let right = read_len.saturating_sub(left);
        cigar.push(CigarOp::Match(left as u32));
        cigar.push(CigarOp::Del(del_len as u32));
        cigar.push(CigarOp::Match(right as u32));
        for i in 0..left {
            let gp = start + i as u64;
            seq.push(pick_base(ref_seq, gp, snp1_pos, snp1_alt, snp2_pos, snp2_alt, rng));
            qual.push(28 + rng.next_range(12) as u8);
        }
        for i in 0..right {
            let gp = del_pos + del_len as u64 + i as u64;
            seq.push(pick_base(ref_seq, gp, snp1_pos, snp1_alt, snp2_pos, snp2_alt, rng));
            qual.push(28 + rng.next_range(12) as u8);
        }
    } else if has_ins {
        let left = (ins_pos - start) as usize;
        let right = read_len.saturating_sub(left);
        cigar.push(CigarOp::Match(left as u32));
        cigar.push(CigarOp::Ins(4));
        cigar.push(CigarOp::Match(right as u32));
        for i in 0..left {
            let gp = start + i as u64;
            seq.push(pick_base(ref_seq, gp, snp1_pos, snp1_alt, snp2_pos, snp2_alt, rng));
            qual.push(30 + rng.next_range(10) as u8);
        }
        seq.extend_from_slice(b"ACGT");
        qual.extend_from_slice(&[34, 34, 34, 34]);
        for i in 0..right {
            let gp = ins_pos + i as u64;
            seq.push(pick_base(ref_seq, gp, snp1_pos, snp1_alt, snp2_pos, snp2_alt, rng));
            qual.push(30 + rng.next_range(10) as u8);
        }
    } else if has_right_sc {
        let aligned = (4550 - start).min((read_len - 12) as u64).max(20) as usize;
        let sc = read_len - aligned;
        cigar.push(CigarOp::Match(aligned as u32));
        cigar.push(CigarOp::SoftClip(sc as u32));
        for i in 0..aligned {
            let gp = start + i as u64;
            seq.push(pick_base(ref_seq, gp, snp1_pos, snp1_alt, snp2_pos, snp2_alt, rng));
            qual.push(32);
        }
        for _ in 0..sc {
            seq.push(bases[rng.next_range(4) as usize]);
            qual.push(18);
        }
    } else {
        cigar.push(CigarOp::Match(read_len as u32));
        for i in 0..read_len {
            let gp = start + i as u64;
            let b = pick_base(ref_seq, gp, snp1_pos, snp1_alt, snp2_pos, snp2_alt, rng);
            let q = if rng.next_f32() < 0.004 {
                // Occasional low-qual sequencing error
                10
            } else {
                26 + rng.next_range(14) as u8
            };
            seq.push(if q == 10 { mutate_base(b) } else { b });
            qual.push(q);
        }
    }

    (cigar, seq, qual)
}

fn pick_base(
    ref_seq: &[u8],
    gp: u64,
    snp1_pos: u64,
    snp1_alt: u8,
    snp2_pos: u64,
    snp2_alt: u8,
    rng: &mut Lcg,
) -> u8 {
    let idx = (gp.saturating_sub(1) as usize).min(ref_seq.len().saturating_sub(1));
    let rb = ref_seq[idx];
    if gp == snp1_pos && rng.next_f32() < 0.48 {
        return snp1_alt;
    }
    if gp == snp2_pos && rng.next_f32() < 0.95 {
        return snp2_alt;
    }
    rb
}
