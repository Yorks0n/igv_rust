use igv_rust::{
    core::locus::{ChromosomeInfo, GenomicLocus},
    formats::{
        Track, TrackCache,
        alignment::{AlignmentDisplayOptions, AlignmentSource},
        variant::{GenotypeCall, VariantSource, classify_gt},
    },
};
use noodles::vcf::variant::io::Write as _;
use noodles::{bam, bcf, bgzf, csi, sam, tabix, vcf};
use std::{
    fs::{self, File},
    io::Write,
};
use tempfile::tempdir;

#[test]
fn gene_names_are_not_coordinates() {
    let chroms = [ChromosomeInfo {
        name: "chr17".into(),
        length: 12000,
    }];
    for s in [
        "TP53",
        "TP53-201",
        "ENST00000269305",
        "gene:ENSG00000141510",
        "chr17:12oops",
        "17:1,2",
    ] {
        assert_eq!(GenomicLocus::parse(s, "chr17", &chroms), None);
    }
    assert_eq!(
        GenomicLocus::parse("17:1,123-4,567", "chr17", &chroms),
        Some(GenomicLocus::new("chr17", 1123, 4567))
    );
}

#[test]
fn indexed_and_plain_variants_match() -> anyhow::Result<()> {
    let dir = tempdir()?;
    let plain = dir.path().join("x.vcf");
    let gz = dir.path().join("x.vcf.gz");
    let binary = dir.path().join("x.bcf");
    let text = "##fileformat=VCFv4.3
##contig=<ID=chr1,length=10000>
##FILTER=<ID=PASS,Description=\"All filters passed\">
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">
##INFO=<ID=AF,Number=A,Type=Float,Description=\"Frequency\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t100\tvar1\tN\t<DEL>\t30\tPASS\tEND=900;AF=0.12\tGT:AD\t0/1:8,7
";
    fs::write(&plain, text)?;
    let mut w = bgzf::io::Writer::new(File::create(&gz)?);
    w.write_all(text.as_bytes())?;
    w.finish()?;
    tabix::fs::write(dir.path().join("x.vcf.gz.tbi"), &vcf::fs::index(&gz)?)?;
    let mut r = vcf::io::Reader::new(text.as_bytes());
    let header = r.read_header()?;
    let mut bw = bcf::io::Writer::new(File::create(&binary)?);
    bw.write_header(&header)?;
    for rec in r.records() {
        bw.write_variant_record(&header, &rec?)?;
    }
    bw.try_finish()?;
    csi::fs::write(dir.path().join("x.bcf.csi"), &bcf::fs::index(&binary)?)?;
    for path in [plain, gz.clone(), binary] {
        let src = VariantSource::open(&path)?;
        assert!(src.query("chr1", 920, 1000)?.variants.is_empty());
        let result = src.query("1", 500, 600)?;
        assert_eq!(result.variants.len(), 1, "{}", path.display());
        let v = &result.variants[0];
        assert_eq!((v.pos, v.end, v.allele_freq), (100, 900, Some(0.12)));
        assert_eq!(v.genotypes[0].ad.as_deref(), Some("8,7"));
        assert_eq!(v.genotypes[0].gt_str, "0/1");
        assert!(v.info.iter().any(|(k, _)| k == "END"));
    }
    fs::write(dir.path().join("x.vcf.gz.tbi"), "broken")?;
    assert!(VariantSource::open(&gz)?.query("chr1", 1, 1000).is_err());
    assert_eq!(classify_gt("1/2"), GenotypeCall::Het);
    assert_eq!(classify_gt("0/."), GenotypeCall::NoCall);
    assert_eq!(classify_gt("2|2"), GenotypeCall::HomAlt);
    Ok(())
}

#[test]
fn depth_and_splices_ignore_sampling_but_respect_filters() -> anyhow::Result<()> {
    let dir = tempdir()?;
    let path = dir.path().join("sample.sam");
    let mut w = std::io::BufWriter::new(File::create(&path)?);
    writeln!(w, "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000")?;
    for i in 0..4050 {
        writeln!(
            w,
            "r{i}\t0\tchr1\t{}\t{}\t2M3N3M\t*\t0\t0\tAAAAA\tIIIII",
            if i < 4000 { 1 } else { 900 },
            if i < 4040 { 60 } else { 10 }
        )?;
    }
    drop(w);
    let a = AlignmentSource::open_sam(&path)?;
    let r = a.query("chr1", 1, 1000, &[], 4000)?;
    assert_eq!(
        (r.reads.len(), r.eligible, r.coverage[899].total),
        (4000, 4050, 50)
    );
    assert_eq!(r.junctions[1].count, 50);
    let opts = AlignmentDisplayOptions {
        min_mapq: 20,
        ..Default::default()
    };
    let filtered = a.query_filtered("1", 1, 1000, &[], 100, opts.filter())?;
    assert_eq!(
        (filtered.coverage[899].total, filtered.junctions[1].count),
        (40, 40)
    );
    Ok(())
}

#[test]
fn bad_bai_is_not_an_empty_interval() -> anyhow::Result<()> {
    let dir = tempdir()?;
    let path = dir.path().join("x.bam");
    let mut w = bam::io::Writer::new(File::create(&path)?);
    w.write_header(&sam::Header::default())?;
    w.try_finish()?;
    fs::write(dir.path().join("x.bam.bai"), "bad")?;
    assert!(
        AlignmentSource::open_bam(&path)?
            .query("1", 1, 10, &[], 4000)
            .unwrap_err()
            .to_string()
            .contains("BAI")
    );
    Ok(())
}

#[test]
fn dense_tracks_cover_whole_window() -> anyhow::Result<()> {
    let dir = tempdir()?;
    for ext in ["bed", "vcf"] {
        let path = dir.path().join(format!("sample.{ext}"));
        let mut w = std::io::BufWriter::new(File::create(&path)?);
        if ext == "vcf" {
            writeln!(
                w,
                "##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
            )?;
        }
        for n in 1..=12000 {
            if ext == "bed" {
                writeln!(w, "chr1\t{}\t{n}", n - 1)?;
            } else {
                writeln!(w, "chr1\t{n}\t.\tA\tC\t.\tPASS\t.")?;
            }
        }
        drop(w);
        let mut t = Track::open_file(1, &path, None)?;
        t.refresh("chr1", 1, 12000, &[]);
        let TrackCache::Density { bins, total } = t.cache else {
            panic!("expected density")
        };
        assert_eq!(total, 12000);
        assert!(bins.iter().all(|b| b.value == 12.0));
    }
    Ok(())
}

#[test]
fn demo_enter_and_cli_select_same_tp53_target() {
    use eframe::App;
    use egui::{Event, Key, Modifiers, Shape};
    use igv_rust::{
        core::color::ThemeMode,
        ui::app::{IgvApp, LaunchConfig},
    };
    for cli in [true, false] {
        let ctx = egui::Context::default();
        let mut app = IgvApp::new(
            &eframe::CreationContext::_new_kittest(ctx.clone()),
            LaunchConfig {
                genome: None,
                cytoband: None,
                tracks: vec![],
                locus: cli.then(|| "TP53".into()),
                port: 0,
                enable_socket: false,
                batch: None,
                load_demo: true,
                theme: ThemeMode::Light,
            },
        );
        let mut frame = eframe::Frame::_new_kittest();
        let mut run = |events: Vec<Event>| {
            let modifiers = match events.first() {
                Some(Event::Key { modifiers, .. }) => *modifiers,
                _ => Modifiers::NONE,
            };
            ctx.run(
                egui::RawInput {
                    screen_rect: Some(egui::Rect::from_min_size(
                        egui::Pos2::ZERO,
                        egui::vec2(1380., 700.),
                    )),
                    events,
                    modifiers,
                    ..Default::default()
                },
                |ctx| app.update(ctx, &mut frame),
            )
        };
        run(vec![]);
        run(vec![]);
        if !cli {
            let key = |key, modifiers| Event::Key {
                key,
                modifiers,
                physical_key: None,
                pressed: true,
                repeat: false,
            };
            run(vec![key(Key::L, Modifiers::COMMAND)]);
            run(vec![key(Key::A, Modifiers::COMMAND)]);
            run(vec![Event::Paste("TP53".to_string())]);
            run(vec![key(Key::Enter, Modifiers::NONE)]);
        }
        let out = run(vec![]);
        assert!(
            out.shapes
                .iter()
                .any(|s| matches!(&s.shape,Shape::Text(t) if t.galley.text()=="chr17:1,492-8,758")),
            "cli={cli}"
        );
    }
}

#[test]
fn queued_imports_and_snapshots_follow_batch_order() -> anyhow::Result<()> {
    use eframe::App;
    use igv_rust::{
        core::color::ThemeMode,
        ui::app::{IgvApp, LaunchConfig},
    };
    let dir = tempdir()?;
    let path = dir.path().join("marks.bed");
    fs::write(&path, "chr17\t100\t200\tLEFT\nchr17\t5000\t5200\tRIGHT\n")?;
    let script = dir.path().join("batch.txt");
    fs::write(
        &script,
        format!(
            "load {}\nsnapshotDirectory {}\ngoto chr17:1-350\nsnapshot a.svg\ngoto chr17:4800-5400\nsnapshot b.svg\n",
            path.display(),
            dir.path().display()
        ),
    )?;
    let ctx = egui::Context::default();
    let mut app = IgvApp::new(
        &eframe::CreationContext::_new_kittest(ctx.clone()),
        LaunchConfig {
            genome: None,
            cytoband: None,
            tracks: vec![],
            locus: None,
            port: 0,
            enable_socket: false,
            batch: Some(script),
            load_demo: false,
            theme: ThemeMode::Light,
        },
    );
    let mut frame = eframe::Frame::_new_kittest();
    let end = std::time::Instant::now() + std::time::Duration::from_secs(5);
    while !dir.path().join("b.svg").exists() && std::time::Instant::now() < end {
        let _ = ctx.run(Default::default(), |ctx| app.update(ctx, &mut frame));
        std::thread::sleep(std::time::Duration::from_millis(2));
    }
    let a = fs::read_to_string(dir.path().join("a.svg"))?;
    let b = fs::read_to_string(dir.path().join("b.svg"))?;
    assert!(a.contains("LEFT") && !a.contains("RIGHT"));
    assert!(b.contains("RIGHT") && !b.contains("LEFT"));
    Ok(())
}
