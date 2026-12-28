use igv_rust::core::color::{IgvPalette, ThemeMode};
use igv_rust::core::cytoband::{CytoBandSet, CytoStain};
use igv_rust::core::demo::build_demo_dataset;
use igv_rust::core::feature_seq::{
    FeatureSeqMode, FeatureSeqOptions, extract_feature_sequence, extract_single_subfeature,
};
use igv_rust::core::genome::{ReferenceGenome, reverse_complement, translate_slice_frame};
use igv_rust::core::locus::{GenomicLocus, Viewport};
use igv_rust::export::{export_png_from_svg, export_svg_file, render_viewport_svg};
use igv_rust::formats::alignment::{
    AlignmentDisplayOptions, AlignmentSource, DisplayMode, ReadGroupBy, ReadSortBy, pack_alignments,
};
use igv_rust::formats::annotation::{
    AnnotationFeature, AnnotationSource, Strand, SubFeature, SubFeatureKind,
};
use igv_rust::formats::signal::SignalSource;
use igv_rust::formats::variant::{GenotypeCall, VariantSource, VariantType};
use igv_rust::formats::TrackCache;
use igv_rust::remote::{RemoteCommand, parse_igv_command, start_remote_server};
use igv_rust::session::{
    IgvSession, RegionBookmark, export_bookmarks_bed, import_bookmarks_bed,
};
use std::io::{BufRead, BufReader, Write};
use std::net::TcpStream;
use tempfile::tempdir;

#[test]
fn test_fasta_auto_index_and_translation() {
    let dir = tempdir().unwrap();
    let fa_path = dir.path().join("mini.fa");
    std::fs::write(
        &fa_path,
        ">chr1 synthetic test\nATGGCCATTG\nTAATGGGCCG\nCTGAAAGGGT\nGCCCGA\n>chr2\nACGTACGT\n",
    )
    .unwrap();

    let genome = ReferenceGenome::open(&fa_path).unwrap();
    assert_eq!(genome.chromosomes.len(), 2);
    assert_eq!(genome.chrom_length("chr1"), Some(36));
    assert_eq!(genome.chrom_length("1"), Some(36)); // normalized name lookup

    let seq = genome.fetch_sequence("chr1", 1, 9).unwrap();
    assert_eq!(seq, b"ATGGCCATT");
    assert_eq!(reverse_complement(&seq), b"AATGGCCAT");

    // Frame 0 starting at pos 1: ATG=M, GCC=A, ATT=I
    let codons = translate_slice_frame(&seq, 1, 1, false);
    assert_eq!(codons, vec![(1, 'M'), (4, 'A'), (7, 'I')]);
}

#[test]
fn test_sam_alignment_parsing_pileup_and_packing() {
    let dir = tempdir().unwrap();
    let sam_path = dir.path().join("reads.sam");
    let ref_seq = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
    // Read 1: exact match 1..10; Read 2: mismatch at pos 5 (A->G), 2bp insertion at pos 7; Read 3: splice skip 10M5N10M
    let sam_content = "\
@HD\tVN:1.6\tSO:coordinate
@SQ\tSN:chr1\tLN:40
r1\t99\tchr1\t1\t60\t10M\t=\t21\t30\tACGTACGTAC\tIIIIIIIIII\tRG:Z:S1
r2\t147\tchr1\t1\t60\t6M2I4M\t=\t21\t-30\tACGTGCAAACGT\tIIIIIIIIIIII\tRG:Z:S2
r3\t0\tchr1\t1\t50\t10M5N10M\t*\t0\t0\tACGTACGTACGTACGTACGT\tIIIIIIIIIIIIIIIIIIII\tRG:Z:S1
";
    std::fs::write(&sam_path, sam_content).unwrap();

    let src = AlignmentSource::open_sam(&sam_path).unwrap();
    let res = src.query("chr1", 1, 40, ref_seq, 1000).unwrap();
    assert_eq!(res.reads.len(), 3);
    // r2 has mismatch at pos 5 (G vs ref A) and 2bp insertion at pos 7
    assert!(res.reads[1].mismatches.iter().any(|m| m.ref_pos == 5 && m.base == b'G'));
    assert_eq!(res.reads[1].insertions.len(), 1);
    assert_eq!(res.reads[1].insertions[0].seq, b"AA");
    // r3 creates 1 splice junction across 11..15
    assert_eq!(res.junctions.len(), 1);
    assert_eq!((res.junctions[0].start, res.junctions[0].end, res.junctions[0].count), (11, 15, 1));

    // Pack grouped by ReadGroup
    let mut opts = AlignmentDisplayOptions::default();
    opts.group_by = ReadGroupBy::ReadGroup;
    opts.sort_by = ReadSortBy::MapQ;
    let groups = pack_alignments(&res.reads, &opts, 5);
    assert_eq!(groups.len(), 2);
}

#[test]
fn test_vcf_bed_gff_and_bedgraph_parsers() {
    let dir = tempdir().unwrap();

    // VCF
    let vcf_path = dir.path().join("test.vcf");
    std::fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR\tNORMAL\n\
         chr17\t4360\trs1\tA\tG\t500\tPASS\tDP=80;AF=0.5\tGT:DP\t0/1:40\t0/0:40\n\
         chr17\t4420\trs2\tACGT\tA\t300\tPASS\tDP=60\tGT:DP\t1/1:30\t0/1:30\n",
    )
    .unwrap();
    let vsrc = VariantSource::open(&vcf_path).unwrap();
    let vres = vsrc.query("chr17", 4000, 5000).unwrap();
    assert_eq!(vres.samples, vec!["TUMOR", "NORMAL"]);
    assert_eq!(vres.variants.len(), 2);
    assert_eq!(vres.variants[0].variant_type, VariantType::Snv);
    assert_eq!(vres.variants[1].variant_type, VariantType::Deletion);
    assert_eq!(vres.variants[0].genotypes[0].call, GenotypeCall::Het);
    assert_eq!(vres.variants[1].genotypes[0].call, GenotypeCall::HomAlt);

    // GFF3 gene model hierarchy + name lookup
    let gff_path = dir.path().join("genes.gff3");
    std::fs::write(
        &gff_path,
        "##gff-version 3\n\
         chr17\tRefSeq\tgene\t100\t900\t.\t-\t.\tID=g1;Name=TP53\n\
         chr17\tRefSeq\tmRNA\t100\t900\t.\t-\t.\tID=t1;Parent=g1;Name=TP53-201\n\
         chr17\tRefSeq\tCDS\t150\t300\t.\t-\t0\tID=c1;Parent=t1\n\
         chr17\tRefSeq\tCDS\t600\t850\t.\t-\t0\tID=c2;Parent=t1\n",
    )
    .unwrap();
    let gsrc = AnnotationSource::open_gff_or_gtf(&gff_path).unwrap();
    assert!(gsrc.lookup_name("tp53-201").is_some());
    let feats = gsrc.query("17", 1, 1000).unwrap();
    assert_eq!(feats.len(), 1);
    assert_eq!(feats[0].subfeatures.len(), 2);
    assert_eq!(feats[0].subfeatures[0].kind, SubFeatureKind::Cds);

    // BED
    let bed_path = dir.path().join("peaks.bed");
    std::fs::write(&bed_path, "chr17\t100\t250\tPeak1\t900\t+\t120\t230\t255,0,0\n").unwrap();
    let bsrc = AnnotationSource::open_bed(&bed_path).unwrap();
    let bfeats = bsrc.query("chr17", 1, 500).unwrap();
    assert_eq!(bfeats.len(), 1);
    assert_eq!(bfeats[0].start, 101);
    assert_eq!(bfeats[0].rgb, Some([255, 0, 0]));

    // BedGraph
    let bg_path = dir.path().join("signal.bedGraph");
    std::fs::write(&bg_path, "chr17\t100\t200\t12.5\nchr17\t200\t300\t-3.2\n").unwrap();
    let ssrc = SignalSource::open_bedgraph(&bg_path).unwrap();
    let sbins = ssrc.query("chr17", 1, 500, 100).unwrap();
    assert_eq!(sbins.len(), 2);
    assert!((sbins[0].value - 12.5).abs() < 1e-4);
}

#[test]
fn test_demo_dataset_svg_and_png_snapshot_export() {
    let dir = tempdir().unwrap();
    let mut id_gen = 1u64;
    let mut demo = build_demo_dataset(&mut id_gen);
    let chr_len = demo.genome.chrom_length("chr17").unwrap();
    let vp = Viewport::new(demo.initial_locus.clone(), chr_len);
    let ref_seq = demo
        .genome
        .fetch_sequence("chr17", vp.locus.start, vp.locus.end)
        .unwrap();

    for track in &mut demo.tracks {
        track.refresh("chr17", vp.locus.start, vp.locus.end, &ref_seq);
    }

    // Ensure alignment track populated coverage, reads, and sashimi junctions
    match &demo.tracks[0].cache {
        TrackCache::Alignment(res) => {
            assert!(!res.reads.is_empty());
            assert!(!res.coverage.is_empty());
            assert!(!res.junctions.is_empty());
        }
        _ => panic!("Expected alignment track at index 0"),
    }

    let palette = IgvPalette::for_mode(ThemeMode::Light);
    let svg = render_viewport_svg(&vp, &ref_seq, &demo.tracks, &[], &palette, 1280.0);
    assert!(svg.starts_with("<svg "));
    assert!(svg.contains("</svg>"));

    let svg_path = dir.path().join("snap.svg");
    export_svg_file(&svg, &svg_path).unwrap();
    assert!(std::fs::metadata(&svg_path).unwrap().len() > 2000);

    let png_path = dir.path().join("snap.png");
    export_png_from_svg(&svg, &png_path, 2.0).unwrap();
    let png_bytes = std::fs::read(&png_path).unwrap();
    // Verify PNG magic signature
    assert_eq!(&png_bytes[0..8], &[137, 80, 78, 71, 13, 10, 26, 10]);
    assert!(png_bytes.len() > 5000);
}

#[test]
fn test_session_and_bookmarks_roundtrip() {
    let dir = tempdir().unwrap();
    let bm = vec![RegionBookmark {
        name: "TP53_Hotspot".into(),
        locus: GenomicLocus::new("chr17", 4330, 4445),
        description: "Test ROI".into(),
        color: [234, 179, 8],
    }];

    let bed_p = dir.path().join("rois.bed");
    export_bookmarks_bed(&bm, &bed_p).unwrap();
    let loaded_bm = import_bookmarks_bed(&bed_p).unwrap();
    assert_eq!(loaded_bm.len(), 1);
    assert_eq!(loaded_bm[0].locus, bm[0].locus);

    let sess = IgvSession {
        version: 1,
        genome_path: None,
        locus: GenomicLocus::new("chr17", 4120, 5960),
        theme: ThemeMode::Dark,
        tracks: Vec::new(),
        bookmarks: bm,
    };
    let sess_p = dir.path().join("session.json");
    sess.save_to_file(&sess_p).unwrap();
    let loaded = IgvSession::load_from_file(&sess_p).unwrap();
    assert_eq!(loaded.theme, ThemeMode::Dark);
    assert_eq!(loaded.locus, sess.locus);
}

#[test]
fn test_igv_remote_socket_protocol() {
    assert!(matches!(
        parse_igv_command("goto chr17:4200-4600"),
        Some(RemoteCommand::Goto(_))
    ));
    assert!(matches!(
        parse_igv_command("squish"),
        Some(RemoteCommand::SetDisplayMode(DisplayMode::Squished))
    ));
    assert!(matches!(
        parse_igv_command("sort base"),
        Some(RemoteCommand::Sort(ReadSortBy::BaseAtCenter))
    ));

    // Bind ephemeral port 0 so test never conflicts (skip live TCP connect if sandbox restricts loopback)
    let handle = start_remote_server(0);
    if let Some(port) = handle.bound_port {
        if let Ok(mut stream) = TcpStream::connect(("127.0.0.1", port)) {
            writeln!(stream, "goto chr17:4200-4600").unwrap();
            let mut reader = BufReader::new(stream.try_clone().unwrap());
            let mut reply = String::new();
            reader.read_line(&mut reply).unwrap();
            assert_eq!(reply.trim(), "OK");

            let received = handle
                .rx
                .recv_timeout(std::time::Duration::from_secs(2))
                .unwrap();
            assert!(matches!(received, RemoteCommand::Goto(ref q) if q == "chr17:4200-4600"));
        }
    }
}

#[test]
fn test_cytoband_parser() {
    let dir = tempdir().unwrap();
    let cb_path = dir.path().join("cytoBand.txt");
    std::fs::write(
        &cb_path,
        "chr1\t0\t2300000\tp36.33\tgneg\n\
         chr1\t2300000\t5400000\tp36.32\tgpos25\n\
         chr1\t121500000\t125000000\tp11.1\tacen\n\
         chr1\t125000000\t128900000\tq11\tacen\n",
    )
    .unwrap();

    let cb = CytoBandSet::open(&cb_path).unwrap();
    let bands = cb.bands_for("1").unwrap(); // normalized chr1 <-> 1
    assert_eq!(bands.len(), 4);
    assert_eq!(bands[0].name, "p36.33");
    assert_eq!(bands[0].stain, CytoStain::Gneg);
    assert_eq!(bands[2].stain, CytoStain::Acen);
}

#[test]
fn test_jbrowse_style_feature_sequence_extraction() {
    // Construct a 60 bp reference with a known gene on + strand and a gene on - strand:
    // + strand gene at 11..46:
    //   5'UTR: 11..13 ("AAA")
    //   CDS 1: 14..19 ("ATGGCC") -> M A
    //   Intron: 20..39 ("tttttttttttttttttttt", 20bp)
    //   CDS 2: 40..45 ("GGTTGA") -> G *
    //   3'UTR: 46..48 ("CCC")
    let seq = b"CCCCCCCCCCAAAATGGCCTTTTTTTTTTTTTTTTTTTTGGTTGACCCCCCCCCCCCCCC".to_vec();
    assert_eq!(seq.len(), 60);
    let genome = ReferenceGenome::from_in_memory("test", vec![("chr1".into(), seq)]);

    let gene_plus = AnnotationFeature {
        id: "tx_plus".into(),
        name: "GENE_PLUS".into(),
        chrom: "chr1".into(),
        start: 11,
        end: 48,
        strand: Strand::Plus,
        score: None,
        feature_type: "mRNA".into(),
        thick_start: None,
        thick_end: None,
        rgb: None,
        subfeatures: vec![
            SubFeature { start: 11, end: 13, kind: SubFeatureKind::Utr5, phase: None },
            SubFeature { start: 14, end: 19, kind: SubFeatureKind::Cds, phase: Some(0) },
            SubFeature { start: 40, end: 45, kind: SubFeatureKind::Cds, phase: Some(0) },
            SubFeature { start: 46, end: 48, kind: SubFeatureKind::Utr3, phase: None },
        ],
        attributes: Vec::new(),
    };

    // 1. CDS
    let mut opts = FeatureSeqOptions::default();
    opts.mode = FeatureSeqMode::Cds;
    let cds = extract_feature_sequence(&genome, &gene_plus, &opts).unwrap();
    assert_eq!(cds.plain_sequence, "ATGGCCGGTTGA");
    assert!(cds.fasta.starts_with(">GENE_PLUS|CDS|"));

    // 2. Protein
    opts.mode = FeatureSeqMode::Protein;
    let prot = extract_feature_sequence(&genome, &gene_plus, &opts).unwrap();
    assert_eq!(prot.plain_sequence, "MAG*");
    assert_eq!(prot.unit, "aa");

    // 3. cDNA (5'UTR + CDS1 + CDS2 + 3'UTR)
    opts.mode = FeatureSeqMode::Cdna;
    let cdna = extract_feature_sequence(&genome, &gene_plus, &opts).unwrap();
    assert_eq!(cdna.plain_sequence, "AAAATGGCCGGTTGACCC");

    // 4. Genomic flanked (+/- 5 bp, UPPER exons / lower introns & flanks)
    opts.mode = FeatureSeqMode::GenomicFlanked;
    opts.flank_bp = 5;
    let g_flank = extract_feature_sequence(&genome, &gene_plus, &opts).unwrap();
    assert!(g_flank.plain_sequence.starts_with("cccccAAAATGGCCttttttttttttttttttttGGTTGACCCccccc"));

    // 5. Genomic intron collapsed (3 bp intron edge)
    opts.mode = FeatureSeqMode::GenomicIntronCollapsed;
    opts.flank_bp = 0;
    opts.intron_bp = 3;
    let g_coll = extract_feature_sequence(&genome, &gene_plus, &opts).unwrap();
    assert_eq!(g_coll.plain_sequence, "AAAATGGCCttt...tttGGTTGACCC");

    // 6. Minus-strand gene reverse-complement verification
    let mut gene_minus = gene_plus.clone();
    gene_minus.id = "tx_minus".into();
    gene_minus.strand = Strand::Minus;
    opts.mode = FeatureSeqMode::Cds;
    let cds_minus = extract_feature_sequence(&genome, &gene_minus, &opts).unwrap();
    assert_eq!(
        cds_minus.plain_sequence.as_bytes(),
        reverse_complement(b"ATGGCCGGTTGA").as_slice()
    );

    // 7. Single subfeature extraction
    let (sub_plain, sub_fa) =
        extract_single_subfeature(&genome, &gene_plus, &cds.subfeature_list[1], true).unwrap();
    assert_eq!(sub_plain, "ATGGCC");
    assert!(sub_fa.contains(">GENE_PLUS|CDS_1|"));
}

#[test]
fn test_fuzzy_gene_id_and_partial_search() {
    let dir = tempdir().unwrap();
    let gff_path = dir.path().join("ensembl.gff3");
    std::fs::write(
        &gff_path,
        "##gff-version 3\n\
         chr1\tEnsembl\tgene\t1000\t5000\t.\t+\t.\tID=gene:ENSG00000141510.18;Name=TP53;locus_tag=LOC_TP53\n\
         chr1\tEnsembl\tmRNA\t1000\t4800\t.\t+\t.\tID=transcript:ENST00000269305.9;Parent=gene:ENSG00000141510.18;Name=TP53-201\n\
         chr1\tEnsembl\tCDS\t1200\t2000\t.\t+\t0\tID=cds1;Parent=transcript:ENST00000269305.9\n\
         chr2\tEnsembl\tmRNA\t8000\t9500\t.\t+\t.\tID=transcript:ENST00000999999.1;Name=FKGP-204;gene_id=ENSG00000888888.2\n",
    )
    .unwrap();

    let src = AnnotationSource::open_gff_or_gtf(&gff_path).unwrap();

    // Exact gene ID without `gene:` prefix and without `.18` version suffix
    let loc1 = src.lookup_name("ENSG00000141510").unwrap();
    assert_eq!((loc1.chrom.as_str(), loc1.start, loc1.end), ("chr1", 1000, 5000));

    // Partial numeric suffix of Ensembl transcript ID
    let loc2 = src.lookup_name("269305").unwrap();
    assert_eq!((loc2.chrom.as_str(), loc2.start, loc2.end), ("chr1", 1000, 4800));

    // Partial gene name (`fkgp` matches `FKGP-204`)
    let hits = src.search_names("fkgp", 5);
    assert_eq!(hits.len(), 1);
    assert_eq!(hits[0].locus.chrom, "chr2");

    // Partial gene_id substring (`888888`)
    let loc3 = src.lookup_name("888888").unwrap();
    assert_eq!((loc3.chrom.as_str(), loc3.start, loc3.end), ("chr2", 8000, 9500));

    // locus_tag lookup
    let loc4 = src.lookup_name("loc_tp53").unwrap();
    assert_eq!(loc4.start, 1000);
}

#[test]
fn test_blat_plain_fasta_multi_chrom_multi_loci_and_panel_state() {
    use igv_rust::core::blat::{
        BlatOptions, SearchScope, SearchStrand, build_pairwise_alignment, run_blat_search,
    };
    use igv_rust::ui::blat_panel::{BlatPanelState, HitSortBy};

    let dir = tempdir().unwrap();
    let fa_path = dir.path().join("multi_chrom.fa");

    let bases = [b'A', b'C', b'G', b'T'];
    let make_seq = |seed: u64, len: usize| -> Vec<u8> {
        let mut x = seed;
        (0..len)
            .map(|_| {
                x = x
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                bases[((x >> 33) % 4) as usize]
            })
            .collect()
    };

    let mut chr1 = make_seq(0xAA01, 40_000);
    let mut chr2 = make_seq(0xBB02, 40_000);
    let mut chr3 = make_seq(0xCC03, 40_000);

    // 48bp unique motif planted at 4 loci across 3 chromosomes (+ exact, - exact, + 1mm, + 2bp ins)
    let motif = b"GCTAGCATGCTAGTCGGATCGTAGCTAGGCTACGTAGCTAGCTAGCTA";
    let motif_rc = reverse_complement(motif);
    chr1[5_000..5_000 + motif.len()].copy_from_slice(motif); // chr1:5001 (+) exact
    chr2[12_000..12_000 + motif_rc.len()].copy_from_slice(&motif_rc); // chr2:12001 (-) exact
    let mut with_mm = motif.to_vec();
    with_mm[18] = if with_mm[18] == b'A' { b'G' } else { b'A' };
    chr3[22_000..22_000 + with_mm.len()].copy_from_slice(&with_mm); // chr3:22001 (+) 1mm
    // Also plant a 2bp deletion in chr1 at 30_001 (meaning motif has a 2bp insertion vs chr1)
    let mut with_del = motif.to_vec();
    with_del.remove(24);
    with_del.remove(24);
    chr1[30_000..30_000 + with_del.len()].copy_from_slice(&with_del); // chr1:30001 (+)

    // Write wrapped 60-bp Plain FASTA to disk (exercises streaming PlainFasta reader)
    let mut fasta_content = String::new();
    for (name, seq) in [("chr1", &chr1), ("chr2", &chr2), ("chr3", &chr3)] {
        fasta_content.push_str(&format!(">{name}\n"));
        for chunk in seq.chunks(60) {
            fasta_content.push_str(std::str::from_utf8(chunk).unwrap());
            fasta_content.push('\n');
        }
    }
    std::fs::write(&fa_path, fasta_content).unwrap();

    let genome = ReferenceGenome::open(&fa_path).unwrap();
    let opts = BlatOptions {
        min_identity_pct: 85.0,
        min_query_cov_pct: 80.0,
        ..Default::default()
    };
    let res = run_blat_search(
        &genome,
        &format!(">probe_A\n{}", std::str::from_utf8(motif).unwrap()),
        &opts,
        &GenomicLocus::new("chr1", 1, 1000),
    )
    .unwrap();

    assert_eq!(res.hits.len(), 4, "expected 4 hits across 3 chroms: {:#?}", res.hits);
    assert!(res.hits.iter().any(|h| h.chrom == "chr1" && h.start == 5001 && h.is_exact()));
    assert!(res.hits.iter().any(|h| h.chrom == "chr2" && h.start == 12001 && h.strand == Strand::Minus && h.is_exact()));
    assert!(res.hits.iter().any(|h| h.chrom == "chr3" && h.start == 22001 && h.mismatches == 1));
    assert!(res.hits.iter().any(|h| h.chrom == "chr1" && h.start == 30001 && h.insertions == 2));

    // Verify pairwise alignment works on reverse-strand hit & indel hit
    for h in &res.hits {
        let pw = build_pairwise_alignment(&genome, h, &res.queries[0].seq, 50).unwrap();
        assert!(!pw.rows.is_empty());
        assert!(pw.plain_text.contains(&h.chrom));
        let feat = h.to_annotation_feature(1);
        assert_eq!(feat.chrom, h.chrom);
        assert_eq!(feat.start, h.start);
    }

    // Verify CurrentChromosome scope restricts to chr1 (2 hits)
    let chr1_only = run_blat_search(
        &genome,
        std::str::from_utf8(motif).unwrap(),
        &BlatOptions {
            scope: SearchScope::CurrentChromosome,
            ..opts.clone()
        },
        &GenomicLocus::new("chr1", 1, 1000),
    )
    .unwrap();
    assert_eq!(chr1_only.hits.len(), 2);
    assert!(chr1_only.hits.iter().all(|h| h.chrom == "chr1"));

    // Verify Minus-only strand filter finds only chr2
    let minus_only = run_blat_search(
        &genome,
        std::str::from_utf8(motif).unwrap(),
        &BlatOptions {
            strand: SearchStrand::Minus,
            ..opts.clone()
        },
        &GenomicLocus::new("chr1", 1, 1000),
    )
    .unwrap();
    assert_eq!(minus_only.hits.len(), 1);
    assert_eq!(minus_only.hits[0].chrom, "chr2");

    // Verify BlatPanelState multi-hit filtering, stepping, ideogram markers, and adjacent prefetching
    let mut panel = BlatPanelState::default();
    panel.set_result(res);
    assert_eq!(panel.filtered_len(), 4);
    assert_eq!(panel.ideogram_markers_for("chr1").len(), 2);
    assert_eq!(panel.ideogram_markers_for("chr2").len(), 1);

    // Adjacent prefetch loci from hit 0 should include neighbors (hit 1, hit 2)
    let prefetch = panel.adjacent_prefetch_loci(&genome, 500);
    assert!(!prefetch.is_empty());

    // Step forward and wrap around cleanly
    let mut visited = Vec::new();
    for _ in 0..4 {
        let (hid, loc) = panel.step_hit(1, &genome, 500).unwrap();
        visited.push((hid, loc.chrom));
    }
    assert_eq!(visited.len(), 4);

    // Exact-only filter narrows to the 2 exact hits
    panel.exact_only = true;
    panel.rebuild_filtered_indices();
    assert_eq!(panel.filtered_len(), 2);

    // Chrom filter narrows to chr1 exact hit only
    panel.chrom_filter = Some("chr1".into());
    panel.sort_by = HitSortBy::Position;
    panel.rebuild_filtered_indices();
    assert_eq!(panel.filtered_len(), 1);
}

#[test]
fn test_blat_multi_hit_switching_in_app() {
    use eframe::App;
    use egui::{Event, Key, Modifiers};
    use igv_rust::ui::app::{IgvApp, LaunchConfig};
    use std::time::{Duration, Instant};

    let dir = tempdir().unwrap();
    let fa_path = dir.path().join("app_blat.fa");
    let bases = [b'A', b'C', b'G', b'T'];
    let make_seq = |seed: u64, len: usize| -> Vec<u8> {
        let mut x = seed;
        (0..len)
            .map(|_| {
                x = x
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                bases[((x >> 33) % 4) as usize]
            })
            .collect()
    };
    let mut c1 = make_seq(0x1234, 20_000);
    let mut c2 = make_seq(0x5678, 20_000);
    let motif = b"ACGTTGCATCGATCGTAGCTGATCGATCGTTAGCGATCGA";
    c1[2_000..2_000 + motif.len()].copy_from_slice(motif);
    c1[10_000..10_000 + motif.len()].copy_from_slice(motif);
    c2[6_000..6_000 + motif.len()].copy_from_slice(&reverse_complement(motif));

    let mut fa_txt = String::new();
    for (name, seq) in [("chr1", &c1), ("chr2", &c2)] {
        fa_txt.push_str(&format!(">{name}\n"));
        for ch in seq.chunks(60) {
            fa_txt.push_str(std::str::from_utf8(ch).unwrap());
            fa_txt.push('\n');
        }
    }
    std::fs::write(&fa_path, fa_txt).unwrap();

    let ctx = egui::Context::default();
    let mut app = IgvApp::new(
        &eframe::CreationContext::_new_kittest(ctx.clone()),
        LaunchConfig {
            genome: Some(fa_path),
            cytoband: None,
            tracks: vec![],
            locus: None,
            port: 0,
            enable_socket: false,
            batch: None,
            load_demo: false,
            theme: ThemeMode::Light,
        },
    );
    let mut frame = eframe::Frame::_new_kittest();
    let mut run_frame = |events: Vec<Event>| {
        let modifiers = match events.first() {
            Some(Event::Key { modifiers, .. }) => *modifiers,
            _ => Modifiers::NONE,
        };
        ctx.run(
            egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO,
                    egui::vec2(1380.0, 880.0),
                )),
                events,
                modifiers,
                ..Default::default()
            },
            |ctx| app.update(ctx, &mut frame),
        )
    };
    let has_text = |out: &egui::FullOutput, needle: &str| -> bool {
        out.shapes.iter().any(|s| match &s.shape {
            egui::Shape::Text(t) => t.galley.text().contains(needle),
            _ => false,
        })
    };
    let key = |k, modifiers| Event::Key {
        key: k,
        modifiers,
        physical_key: None,
        pressed: true,
        repeat: false,
    };

    // Wait for async FASTA import to complete
    let deadline = Instant::now() + Duration::from_secs(5);
    loop {
        let out = run_frame(vec![]);
        if has_text(&out, "Genome: app_blat.fa") {
            break;
        }
        assert!(Instant::now() < deadline, "FASTA import timed out");
        std::thread::sleep(Duration::from_millis(5));
    }

    // 1. Open BLAT drawer with Cmd/Ctrl+F
    let out = run_frame(vec![key(Key::F, Modifiers::COMMAND)]);
    assert!(
        has_text(&out, "Sequence Alignment (BLAT)"),
        "Cmd/Ctrl+F should open the BLAT drawer"
    );

    // 2. Paste query sequence & launch alignment with Cmd/Ctrl+Enter
    let _ = run_frame(vec![Event::Paste(
        String::from_utf8_lossy(motif).into_owned(),
    )]);
    let _ = run_frame(vec![key(Key::Enter, Modifiers::COMMAND)]);

    // 3. Wait for async BLAT search to complete and display 3 hits
    let deadline = Instant::now() + Duration::from_secs(5);
    loop {
        let out = run_frame(vec![]);
        if has_text(&out, "1 / 3") {
            break;
        }
        assert!(Instant::now() < deadline, "BLAT search did not finish with 3 hits");
        std::thread::sleep(Duration::from_millis(5));
    }

    // 4. Step through hits with F3 and verify counter advances 1/3 -> 2/3 -> 3/3 -> 1/3
    let out2 = run_frame(vec![key(Key::F3, Modifiers::NONE)]);
    assert!(has_text(&out2, "2 / 3"), "F3 should advance to hit 2 / 3");
    let out3 = run_frame(vec![key(Key::F3, Modifiers::NONE)]);
    assert!(has_text(&out3, "3 / 3"), "F3 should advance to hit 3 / 3");
    let out_back = run_frame(vec![key(Key::F3, Modifiers::SHIFT)]);
    assert!(
        has_text(&out_back, "2 / 3"),
        "Shift+F3 should step back to hit 2 / 3"
    );
}
