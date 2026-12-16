//! Run with cargo test --release --test viewport_bench -- --ignored --nocapture
use eframe::App;
use egui::{Event, Key, Modifiers, Shape};
use igv_rust::{
    core::color::ThemeMode,
    ui::app::{IgvApp, LaunchConfig},
};
use noodles::sam::alignment::io::Write as _;
use noodles::{bam, sam};
use std::{
    fs::File,
    io::Write,
    path::Path,
    time::{Duration, Instant},
};

fn measure(p: &Path) {
    let ctx = egui::Context::default();
    let mut app = IgvApp::new(
        &eframe::CreationContext::_new_kittest(ctx.clone()),
        LaunchConfig {
            genome: None,
            cytoband: None,
            tracks: vec![p.into()],
            locus: Some("chr1:450001-451000".into()),
            port: 0,
            enable_socket: false,
            batch: None,
            load_demo: false,
            theme: ThemeMode::Light,
        },
    );
    let mut frame = eframe::Frame::_new_kittest();
    let mut run = |events| {
        ctx.run(
            egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO,
                    egui::vec2(1380., 880.),
                )),
                events,
                ..Default::default()
            },
            |ctx| app.update(ctx, &mut frame),
        )
    };
    let mut input = Vec::new();
    let mut ready = Vec::new();
    for i in 0..=22 {
        let events = if i == 0 {
            vec![]
        } else {
            [true, false]
                .map(|pressed| Event::Key {
                    key: Key::ArrowRight,
                    physical_key: None,
                    modifiers: Modifiers::NONE,
                    repeat: false,
                    pressed,
                })
                .to_vec()
        };
        let start = Instant::now();
        let mut out = run(events);
        let feedback = start.elapsed();
        let expected =
            igv_rust::core::locus::GenomicLocus::new("chr1", 450001 + 200 * i, 451000 + 200 * i)
                .format_pretty();
        loop {
            let mut found = false;
            let mut counts = false;
            for s in &out.shapes {
                if let Shape::Text(t) = &s.shape {
                    let text = t.galley.text();
                    found |= text == expected;
                    counts |= text.contains("122 reads") || text.contains("123 reads");
                }
            }
            if found && counts {
                break;
            }
            assert!(
                start.elapsed() < Duration::from_secs(10),
                "timeout at {expected}"
            );
            std::thread::sleep(Duration::from_micros(50));
            out = run(vec![]);
        }
        if i > 1 {
            input.push(feedback);
            ready.push(start.elapsed());
        }
    }
    input.sort();
    ready.sort();
    println!(
        "input median {:?} p95 {:?}, data median {:?} p95 {:?}",
        input[10], input[19], ready[10], ready[19]
    );
}

#[test]
#[ignore = "synthetic 100k alignment performance check"]
fn navigation() -> anyhow::Result<()> {
    let dir = tempfile::tempdir()?;
    let d = dir.path();
    let sp = d.join("nav.sam");
    let bp = d.join("nav.bam");
    let ip = d.join("nav.bam.bai");
    let mut w = std::io::BufWriter::new(File::create(&sp)?);
    writeln!(w, "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000000")?;
    let seq = "ACGT".repeat(25);
    let qual = "I".repeat(100);
    for i in 0..100000 {
        writeln!(
            w,
            "r{i}\t0\tchr1\t{}\t60\t100M\t*\t0\t0\t{seq}\t{qual}",
            1 + i * 9
        )?;
    }
    drop(w);
    let mut r = sam::io::reader::Builder::default().build_from_path(&sp)?;
    let h = r.read_header()?;
    let mut bw = bam::io::Writer::new(File::create(&bp)?);
    bw.write_header(&h)?;
    for rec in r.record_bufs(&h) {
        bw.write_alignment_record(&h, &rec?)?;
    }
    bw.try_finish()?;
    drop(bw);
    println!("SAM");
    measure(&sp);
    println!("BAM nonindexed");
    measure(&bp);
    let index = bam::fs::index(&bp)?;
    bam::bai::fs::write(&ip, &index)?;
    println!("BAM indexed");
    measure(&bp);
    Ok(())
}
