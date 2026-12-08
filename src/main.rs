use clap::Parser;
use igv_rust::core::color::ThemeMode;
use igv_rust::ui::app::{IgvApp, LaunchConfig};
use std::path::PathBuf;

#[derive(Parser, Debug)]
#[command(
    name = "igv-rust",
    version,
    about = "Fast, pure-Rust Integrative Genomics Viewer (IGV) desktop client"
)]
struct Cli {
    /// Reference genome FASTA file (.fa, .fasta, .fa.gz)
    #[arg(short = 'g', long = "genome")]
    genome: Option<PathBuf>,

    /// UCSC CytoBand ideogram file (cytoBand.txt or cytoBandIdeo.txt.gz)
    #[arg(long = "cytoband")]
    cytoband: Option<PathBuf>,

    /// Track files to load (BAM, SAM, CRAM, VCF, BCF, BED, BigBed, GFF3, GTF, BigWig, BedGraph)
    #[arg(short = 't', long = "track")]
    tracks: Vec<PathBuf>,

    /// Positional track files (convenience shorthand)
    #[arg(value_name = "FILES")]
    files: Vec<PathBuf>,

    /// Initial genomic locus or gene name (e.g. chr17:4120-5960 or TP53)
    #[arg(short = 'l', long = "locus")]
    locus: Option<String>,

    /// Local TCP port for IGV-compatible remote commands
    #[arg(short = 'p', long = "port", default_value_t = 60151)]
    port: u16,

    /// Disable local TCP remote command socket
    #[arg(long = "no-socket")]
    no_socket: bool,

    /// Execute an IGV batch script on startup
    #[arg(short = 'b', long = "batch")]
    batch: Option<PathBuf>,

    /// Force loading the built-in TP53 Demo Dataset
    #[arg(long = "demo")]
    demo: bool,

    /// Start in dark theme
    #[arg(long = "dark")]
    dark: bool,
}

fn main() -> eframe::Result<()> {
    env_logger::init();
    let cli = Cli::parse();

    let mut all_tracks = cli.tracks;
    all_tracks.extend(cli.files);

    let cfg = LaunchConfig {
        genome: cli.genome,
        cytoband: cli.cytoband,
        tracks: all_tracks,
        locus: cli.locus,
        port: cli.port,
        enable_socket: !cli.no_socket,
        batch: cli.batch,
        load_demo: cli.demo,
        theme: if cli.dark {
            ThemeMode::Dark
        } else {
            ThemeMode::Light
        },
    };

    let mut viewport = egui::ViewportBuilder::default()
        .with_title("IGV-Rust — Integrative Genomics Viewer")
        .with_inner_size([1380.0, 880.0])
        .with_min_inner_size([840.0, 560.0])
        .with_drag_and_drop(true);

    if let Ok(icon) = eframe::icon_data::from_png_bytes(include_bytes!("../assets/icon_256.png")) {
        viewport = viewport.with_icon(icon);
    }

    let native_options = eframe::NativeOptions {
        viewport,
        ..Default::default()
    };

    eframe::run_native(
        "IGV-Rust",
        native_options,
        Box::new(move |cc| Ok(Box::new(IgvApp::new(cc, cfg)))),
    )
}
