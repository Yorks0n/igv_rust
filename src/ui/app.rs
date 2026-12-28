use super::loader::{Imports, Open, Opened};
use egui::{Align, Key, Layout, RichText, ScrollArea, SidePanel, TopBottomPanel};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use crate::core::blat::spawn_blat_search;
use crate::core::color::{IgvPalette, ThemeMode};
use crate::core::cytoband::CytoBandSet;
use crate::core::demo::build_demo_dataset;
use crate::core::genome::{ReferenceGenome, reverse_complement};
use crate::core::locus::{ChromosomeInfo, GenomicLocus, Viewport, format_bp_number, format_span};
use crate::export::{export_png_from_svg, export_svg_file, render_viewport_svg};
use crate::formats::alignment::DisplayMode;
use crate::formats::annotation::{AnnotationSource, SearchHit};
use crate::formats::{Track, TrackSource};
use crate::remote::{RemoteCommand, RemoteControlHandle, parse_batch_file, start_with_repaint};
use crate::session::{
    IgvSession, RegionBookmark, TrackSessionEntry, export_bookmarks_bed, import_bookmarks_bed,
};
use crate::ui::blat_panel::{
    BlatPanelAction, BlatPanelState, draw_blat_canvas_strip, draw_blat_panel,
};
use crate::ui::ideogram::{draw_ideogram, draw_reference_sequence, draw_ruler};
use crate::ui::inspector::{InspectedItem, InspectorAction, InspectorState, draw_inspector_panel};
use crate::ui::track_renderer::draw_track;

pub struct LaunchConfig {
    pub genome: Option<PathBuf>,
    pub cytoband: Option<PathBuf>,
    pub tracks: Vec<PathBuf>,
    pub locus: Option<String>,
    pub port: u16,
    pub enable_socket: bool,
    pub batch: Option<PathBuf>,
    pub load_demo: bool,
    pub theme: ThemeMode,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum LeftTab {
    Tracks,
    Bookmarks,
}

pub struct IgvApp {
    genome: Arc<ReferenceGenome>,
    loader: super::loader::Loader,
    imports: Imports,
    signal_pixels: usize,
    suggestions: Option<(String, Vec<u64>, Vec<SearchHit>)>,
    cytobands: CytoBandSet,
    viewport: Viewport,
    tracks: Vec<Track>,
    next_track_id: u64,
    ref_seq_cache: Vec<u8>,
    needs_refresh: bool,

    // UI state
    theme: ThemeMode,
    locus_input: String,
    focus_locus_input: bool,
    search_dropdown_open: bool,
    show_translation: bool,
    reverse_ref_strand: bool,
    show_center_line: bool,
    show_left_panel: bool,
    left_tab: LeftTab,
    show_inspector: bool,
    inspected: Option<InspectedItem>,
    inspector_state: InspectorState,
    ruler_drag_start: Option<f32>,
    show_shortcuts_modal: bool,
    left_header_width: f32,

    // Bookmarks / ROIs
    bookmarks: Vec<RegionBookmark>,
    new_bookmark_name: String,

    // Lightweight BLAT-like sequence alignment tool
    blat: BlatPanelState,

    // Remote control & snapshots
    remote: Option<RemoteControlHandle>,
    pending_commands: Vec<RemoteCommand>,
    snapshot_dir: PathBuf,
    status_message: String,
    hover_status: String,
}

impl IgvApp {
    pub fn new(cc: &eframe::CreationContext<'_>, cfg: LaunchConfig) -> Self {
        crate::ui::file_dialog::init_platform_menu();
        let mut next_track_id = 1u64;
        let mut status_message;

        let (genome, cytobands, tracks, initial_locus) = if cfg.load_demo {
            let demo = build_demo_dataset(&mut next_track_id);
            status_message =
                "Loaded built-in TP53 Demo Dataset (Drop FASTA/BAM/CRAM/VCF/BED/GFF/BigWig files anytime)"
                    .into();
            (demo.genome, demo.cytobands, demo.tracks, demo.initial_locus)
        } else {
            // Start with a clean empty workspace; Demo Dataset is available via File menu or `--demo`
            status_message =
                "Ready — Open a Reference FASTA / Track file, or drag & drop files into the window"
                    .into();
            (
                ReferenceGenome::from_in_memory("No Genome Loaded", Vec::new()),
                CytoBandSet::empty(),
                Vec::new(),
                GenomicLocus::new("", 1, 10_000),
            )
        };

        let chr_len = genome.chrom_length(&initial_locus.chrom).unwrap_or(10_000);
        let viewport = Viewport::new(initial_locus.clone(), chr_len);
        let locus_input = viewport.locus.format_pretty();

        let remote = if cfg.enable_socket {
            Some(start_with_repaint(cfg.port, Some(cc.egui_ctx.clone())))
        } else {
            None
        };

        let mut pending_commands = Vec::new();
        if !cfg.load_demo
            && let Some(ref q) = cfg.locus
        {
            pending_commands.push(RemoteCommand::Goto(q.clone()));
        }
        if let Some(ref bpath) = cfg.batch {
            match parse_batch_file(bpath) {
                Ok(cmds) => pending_commands.extend(cmds),
                Err(e) => status_message = format!("Batch script error: {}", e),
            }
        }

        let mut bookmarks = Vec::new();
        if cfg.load_demo {
            bookmarks.extend(default_demo_bookmarks());
        }

        let mut app = Self {
            genome: Arc::new(genome),
            loader: super::loader::Loader::new(&cc.egui_ctx),
            imports: Imports::default(),
            signal_pixels: 1000,
            suggestions: None,
            cytobands,
            viewport,
            tracks,
            next_track_id,
            ref_seq_cache: Vec::new(),
            needs_refresh: true,
            theme: cfg.theme,
            locus_input,
            focus_locus_input: false,
            search_dropdown_open: false,
            show_translation: true,
            reverse_ref_strand: false,
            show_center_line: true,
            show_left_panel: false,
            left_tab: LeftTab::Tracks,
            show_inspector: true,
            inspected: None,
            inspector_state: InspectorState::default(),
            ruler_drag_start: None,
            show_shortcuts_modal: false,
            left_header_width: 196.0,
            bookmarks,
            new_bookmark_name: String::new(),
            blat: BlatPanelState::default(),
            remote,
            pending_commands,
            snapshot_dir: std::env::current_dir().unwrap_or_else(|_| PathBuf::from(".")),
            status_message,
            hover_status: String::new(),
        };

        setup_fonts(&cc.egui_ctx);
        apply_egui_theme(&cc.egui_ctx, app.theme);
        if cfg.load_demo {
            if let Some(query) = cfg.locus.as_deref() {
                app.navigate_by_query(query);
            }
        } else {
            if let Some(path) = cfg.genome {
                app.open_genome_path(&path);
            }
            if let Some(path) = cfg.cytoband {
                app.open_cytoband_path(&path);
            }
            for p in cfg.tracks {
                app.open_track_path(&p);
            }
            app.imports.start(&cc.egui_ctx, app.next_track_id, None);
        }
        app.refresh_data();
        app
    }

    fn refresh_data(&mut self) {
        self.loader.request(
            self.genome.clone(),
            &self.viewport.locus,
            &mut self.tracks,
            self.signal_pixels,
            &mut self.ref_seq_cache,
        );
        self.locus_input = if self.viewport.locus.chrom.is_empty() {
            String::new()
        } else {
            self.viewport.locus.format_pretty()
        };
        self.needs_refresh = false;
    }

    fn navigate_to(&mut self, locus: GenomicLocus) {
        let chr_len = self
            .genome
            .chrom_length(&locus.chrom)
            .unwrap_or(locus.end.max(10_000));
        self.viewport.navigate(locus, chr_len);
        self.needs_refresh = true;
    }

    fn start_blat_search(&mut self, ctx: &egui::Context) {
        if let Some(prev) = self.blat.running.take() {
            prev.cancel();
        }
        self.blat.error_msg = None;
        let job = spawn_blat_search(
            self.genome.clone(),
            self.blat.query_text.clone(),
            self.blat.opts.clone(),
            self.viewport.locus.clone(),
            Some(ctx.clone()),
        );
        self.blat.running = Some(job);
        self.status_message = "Running sequence alignment (BLAT)...".into();
    }

    fn open_blat_and_run(&mut self, ctx: &egui::Context, name: &str, seq: &str) {
        let fasta_like = format!(">{name}\n{seq}");
        self.blat.open_with_query(fasta_like);
        self.start_blat_search(ctx);
    }

    fn prefetch_adjacent_blat_hits(&mut self) {
        let loci = self
            .blat
            .adjacent_prefetch_loci(&self.genome, self.viewport.locus.len());
        if !loci.is_empty() {
            self.loader.prefetch_loci(
                self.genome.clone(),
                &loci,
                &self.tracks,
                self.signal_pixels,
            );
        }
    }

    fn jump_to_blat_hit(&mut self, hit_id: usize, locus: GenomicLocus) {
        self.blat.selected_hit_id = Some(hit_id);
        self.navigate_to(locus);
        // Apply immediately so cached switches complete synchronously in the same frame!
        self.refresh_data();
        self.prefetch_adjacent_blat_hits();
        if let Some(hit) = self.blat.selected_hit() {
            self.status_message = format!(
                "BLAT hit {}:{}-{} ({}) · Id {:.1}% · Cov {:.1}% · Score {}",
                hit.chrom,
                format_bp_number(hit.start),
                format_bp_number(hit.end),
                hit.strand_char(),
                hit.identity_pct,
                hit.query_cov_pct,
                hit.score
            );
        }
    }

    fn poll_blat(&mut self) {
        let finished = match self.blat.running.as_mut() {
            Some(job) => job.poll(),
            None => return,
        };
        let Some(outcome) = finished else {
            return;
        };
        self.blat.running = None;
        match outcome {
            Ok(res) => {
                let n = res.hits.len();
                let ms = res.elapsed_ms;
                let cancelled = res.cancelled;
                self.blat.set_result(res);
                if cancelled {
                    self.status_message = "Sequence alignment cancelled".into();
                } else if n == 0 {
                    self.status_message = format!("BLAT: 0 hits found ({ms:.1} ms)");
                } else {
                    if let Some(top) = self.blat.selected_hit().cloned() {
                        let target = self
                            .blat
                            .target_locus_for_hit(&top, &self.genome, self.viewport.locus.len());
                        self.jump_to_blat_hit(top.id, target);
                    }
                    self.status_message = format!(
                        "BLAT: found {} hit{} in {:.1} ms (use F3 / Shift+F3 or Up/Down to switch)",
                        n,
                        if n == 1 { "" } else { "s" },
                        ms
                    );
                }
            }
            Err(err) => {
                self.blat.error_msg = Some(err.clone());
                self.status_message = format!("BLAT failed: {err}");
            }
        }
    }

    fn pin_blat_hits_as_track(&mut self) {
        let filtered = self.blat.filtered_hits();
        if filtered.is_empty() {
            return;
        }
        let qname = filtered[0].query_name.clone();
        let features = filtered
            .iter()
            .enumerate()
            .map(|(i, h)| h.to_annotation_feature(i + 1))
            .collect();
        let id = self.next_track_id;
        self.next_track_id += 1;
        let track_name = format!("BLAT: {} ({} hits)", qname, filtered.len());
        let track = Track::new_annotation(
            id,
            track_name.clone(),
            None,
            AnnotationSource::from_features(features),
        );
        self.tracks.insert(0, track);
        self.needs_refresh = true;
        self.status_message = format!("Pinned track '{track_name}'");
    }

    fn navigate_by_query(&mut self, query: &str) {
        let trimmed = query.trim();
        if trimmed.is_empty() {
            return;
        }
        // 1. Try genomic coordinate syntax first
        if let Some(locus) = GenomicLocus::parse(
            trimmed,
            &self.viewport.locus.chrom,
            &self.genome.chromosomes,
        ) {
            self.navigate_to(locus);
            self.search_dropdown_open = false;
            self.status_message = format!("Navigated to {}", self.viewport.locus.format_pretty());
            return;
        }
        // 2. Ranked fuzzy/partial gene name & ID lookup across all annotation tracks
        let hits = self.search_gene_suggestions(trimmed, 12);
        if let Some(best) = hits.into_iter().next() {
            let mut loc = best.locus;
            let span = loc.len();
            let pad = (span / 6).max(80);
            loc.start = loc.start.saturating_sub(pad).max(1);
            loc.end = loc.end.saturating_add(pad);
            self.navigate_to(loc);
            self.search_dropdown_open = false;
            self.status_message = if best.display.eq_ignore_ascii_case(&best.matched_key) {
                format!(
                    "Jumped to {} ({})",
                    best.display,
                    self.viewport.locus.format_pretty()
                )
            } else {
                format!(
                    "Jumped to {} [matched: {}] ({})",
                    best.display,
                    best.matched_key,
                    self.viewport.locus.format_pretty()
                )
            };
            return;
        }
        self.status_message = format!("Could not resolve locus, gene name, or ID '{}'", trimmed);
    }

    fn open_genome_path(&mut self, path: &Path) {
        self.imports.push(Open::Reference(path.into()));
    }

    fn poll_imports(&mut self, ctx: &egui::Context) {
        let Some(result) = self.imports.poll() else {
            return;
        };
        match result {
            Ok(Opened::Reference(g, bands)) => {
                let first = g.chromosomes.first().cloned().unwrap_or(ChromosomeInfo {
                    name: "chr1".into(),
                    length: 100_000,
                });
                let loc = GenomicLocus::new(first.name.clone(), 1, first.length.min(10_000));
                let fa_path = g.fasta_path().map(|p| p.to_path_buf());
                self.genome = Arc::new(g);
                self.cytobands = bands;
                self.inspected = None;
                self.inspector_state.invalidate();
                self.loader.clear_caches();
                self.blat.reset_for_new_genome();
                // Update any CRAM tracks with new reference path
                for t in &mut self.tracks {
                    if let TrackSource::Alignment(
                        src @ crate::formats::alignment::AlignmentSource::Cram { .. },
                    ) = t.source.as_ref()
                    {
                        let mut source = src.clone();
                        source.set_fasta_path(fa_path.clone());
                        t.source = Arc::new(TrackSource::Alignment(source));
                        t.window = Default::default();
                    }
                }
                self.viewport = Viewport::new(loc, first.length);
                self.status_message = format!(
                    "Loaded reference '{}' ({} contigs{})",
                    self.genome.name,
                    self.genome.chromosomes.len(),
                    if self.cytobands.is_empty() {
                        ""
                    } else {
                        ", cytoBand auto-loaded"
                    }
                );
                self.needs_refresh = true;
            }
            Ok(Opened::Bands(cb)) => {
                self.cytobands = cb;
                self.status_message = "Loaded chromosome bands".into();
            }
            Ok(Opened::Track(t)) => {
                self.next_track_id += 1;
                self.adopt_contigs(&t);
                self.status_message = format!("Loaded {} · {}", t.name, t.access_mode());
                self.tracks.push(*t);
                self.needs_refresh = true;
            }
            Ok(Opened::Session(session, g, bands, tracks)) => {
                self.genome = Arc::new(g);
                self.cytobands = bands;
                self.next_track_id += tracks.len() as u64;
                self.inspected = None;
                self.inspector_state.invalidate();
                self.loader.clear_caches();
                self.blat.reset_for_new_genome();
                for t in &tracks {
                    self.adopt_contigs(t);
                }
                self.tracks = tracks;
                self.theme = session.theme;
                apply_egui_theme(ctx, self.theme);
                self.bookmarks = session.bookmarks;
                let len = self
                    .genome
                    .chrom_length(&session.locus.chrom)
                    .unwrap_or(session.locus.end.max(10000));
                self.viewport = Viewport::new(session.locus, len);
                self.needs_refresh = true;
                self.status_message = "Session loaded".into();
            }
            Err(e) => {
                self.status_message = format!("Load failed: {e:#}");
                // Never run queued snapshots against a partially opened dataset.
                self.pending_commands.clear();
            }
        }
    }

    fn adopt_contigs(&mut self, t: &Track) {
        if !self.genome.chromosomes.is_empty() {
            return;
        }
        let chroms = match t.source.as_ref() {
            TrackSource::Alignment(src) => src.header_chroms(),
            TrackSource::Signal(crate::formats::signal::SignalSource::BigWig {
                chroms, ..
            }) => chroms.clone(),
            _ => Vec::new(),
        };
        if let Some((name, len)) = chroms.first() {
            self.viewport = Viewport::new(GenomicLocus::new(name, 1, (*len).min(10000)), *len);
            let mut g = ReferenceGenome::from_in_memory("Header Contigs (No FASTA)", Vec::new());
            g.chromosomes = chroms
                .into_iter()
                .map(|(name, length)| ChromosomeInfo { name, length })
                .collect();
            self.genome = Arc::new(g);
        } else if self.viewport.locus.chrom.is_empty() {
            if let Some(loc) = t.source.first_region() {
                self.viewport = Viewport::new(loc.clone(), loc.end.max(10000));
            } else {
                self.viewport = Viewport::new(GenomicLocus::new("chr1", 1, 10000), 10000);
            }
        }
    }

    fn open_cytoband_path(&mut self, path: &Path) {
        self.imports.push(Open::Bands(path.into()));
    }

    fn open_track_path(&mut self, path: &Path) {
        let lower = path.to_string_lossy().to_ascii_lowercase();
        if lower.ends_with(".fa")
            || lower.ends_with(".fasta")
            || lower.ends_with(".fna")
            || lower.ends_with(".fa.gz")
            || lower.ends_with(".fasta.gz")
        {
            self.open_genome_path(path);
            return;
        }
        if lower.contains("cytoband") && (lower.ends_with(".txt") || lower.ends_with(".txt.gz")) {
            self.open_cytoband_path(path);
            return;
        }
        self.imports.push(Open::Track(path.into()));
    }

    fn load_demo(&mut self) {
        self.imports = Imports::default();
        let demo = build_demo_dataset(&mut self.next_track_id);
        let chr_len = demo
            .genome
            .chrom_length(&demo.initial_locus.chrom)
            .unwrap_or(12_000);
        self.genome = Arc::new(demo.genome);
        self.cytobands = demo.cytobands;
        self.tracks = demo.tracks;
        self.bookmarks = default_demo_bookmarks();
        self.viewport = Viewport::new(demo.initial_locus, chr_len);
        self.inspected = None;
        self.inspector_state.invalidate();
        self.loader.clear_caches();
        self.blat.reset_for_new_genome();
        self.status_message = "Loaded built-in TP53 Demo Dataset".into();
        self.needs_refresh = true;
    }

    fn save_session(&mut self, path: &Path) {
        if self.imports.busy() {
            self.status_message = "Wait for files to finish opening".into();
            return;
        }
        let entries: Vec<TrackSessionEntry> = self
            .tracks
            .iter()
            .filter_map(|t| {
                t.path.as_ref().map(|p| TrackSessionEntry {
                    name: t.name.clone(),
                    path: p.clone(),
                    visible: t.visible,
                    height: t.height,
                    custom_color: t.custom_color,
                    collapsed: t.collapsed,
                    alignment_opts: t.alignment_opts.clone(),
                    signal_opts: t.signal_opts.clone(),
                })
            })
            .collect();

        let session = IgvSession {
            version: 1,
            genome_path: self.genome.path.clone(),
            locus: self.viewport.locus.clone(),
            theme: self.theme,
            tracks: entries,
            bookmarks: self.bookmarks.clone(),
        };
        match session.save_to_file(path) {
            Ok(()) => self.status_message = format!("Saved session to {}", path.display()),
            Err(e) => self.status_message = format!("Save session failed: {}", e),
        }
    }

    fn load_session(&mut self, path: &Path, _ctx: &egui::Context) {
        self.imports = Imports::default();
        self.imports.push(Open::Session(path.into()));
    }

    fn export_snapshot(&mut self, path: &Path) {
        if self.imports.busy() {
            self.status_message = "Wait for files to finish opening".into();
            return;
        }
        if self.needs_refresh {
            self.refresh_data();
        }
        self.loader
            .poll(&mut self.tracks, &mut self.ref_seq_cache, true);
        if let Some(e) = &self.loader.reference_error {
            self.status_message = format!("Snapshot failed: {e}");
            return;
        }
        if let Some((name, e)) =
            self.tracks
                .iter()
                .filter(|t| t.visible)
                .find_map(|t| match &t.cache {
                    crate::formats::TrackCache::Error(e) => Some((&t.name, e)),
                    _ => None,
                })
        {
            self.status_message = format!("Snapshot failed: {name}: {e}");
            return;
        }
        let pal = IgvPalette::for_mode(self.theme);
        let svg = render_viewport_svg(
            &self.viewport,
            &self.ref_seq_cache,
            &self.tracks,
            &self.bookmarks,
            &pal,
            1440.0,
        );
        let lower = path.to_string_lossy().to_ascii_lowercase();
        let res = if lower.ends_with(".svg") {
            export_svg_file(&svg, path)
        } else {
            export_png_from_svg(&svg, path, 2.0)
        };
        match res {
            Ok(()) => self.status_message = format!("Exported snapshot to {}", path.display()),
            Err(e) => self.status_message = format!("Snapshot failed: {}", e),
        }
    }

    fn process_remote_commands(&mut self, ctx: &egui::Context) {
        if let Some(ref remote) = self.remote {
            while let Ok(cmd) = remote.rx.try_recv() {
                self.pending_commands.push(cmd);
            }
        }
        if self.imports.busy() || self.pending_commands.is_empty() {
            return;
        }
        let mut cmds = std::mem::take(&mut self.pending_commands).into_iter();
        while let Some(cmd) = cmds.next() {
            match cmd {
                RemoteCommand::NewSession => {
                    self.tracks.clear();
                    self.inspected = None;
                    self.status_message = "Cleared session (remote)".into();
                    self.needs_refresh = true;
                }
                RemoteCommand::LoadGenome(p) => self.open_genome_path(&p),
                RemoteCommand::LoadTrack(p) => self.open_track_path(&p),
                RemoteCommand::Goto(q) => self.navigate_by_query(&q),
                RemoteCommand::SnapshotDirectory(dir) => {
                    self.snapshot_dir = dir;
                    self.status_message =
                        format!("Snapshot directory: {}", self.snapshot_dir.display());
                }
                RemoteCommand::Snapshot(filename) => {
                    let fname = filename.unwrap_or_else(|| {
                        format!(
                            "{}_{}_{}.png",
                            self.viewport.locus.chrom,
                            self.viewport.locus.start,
                            self.viewport.locus.end
                        )
                    });
                    let out_path = if Path::new(&fname).is_absolute() {
                        PathBuf::from(fname)
                    } else {
                        self.snapshot_dir.join(fname)
                    };
                    self.export_snapshot(&out_path);
                }
                RemoteCommand::SetDisplayMode(mode) => {
                    for t in &mut self.tracks {
                        t.alignment_opts.display_mode = mode;
                        t.collapsed = mode == DisplayMode::Collapsed;
                    }
                }
                RemoteCommand::Sort(sort_by) => {
                    for t in &mut self.tracks {
                        t.alignment_opts.sort_by = sort_by;
                    }
                }
                RemoteCommand::AddRegion { chrom, start, end } => {
                    self.bookmarks.push(RegionBookmark {
                        name: format!("{}:{}-{}", chrom, start, end),
                        locus: GenomicLocus::new(chrom, start, end),
                        description: "Added via remote command".into(),
                        color: [234, 179, 8],
                    });
                }
                RemoteCommand::Exit => {
                    ctx.send_viewport_cmd(egui::ViewportCommand::Close);
                }
            }
            if self.imports.busy() {
                self.pending_commands.extend(cmds);
                break;
            }
        }
    }

    fn search_gene_suggestions(&self, query: &str, limit: usize) -> Vec<SearchHit> {
        let trimmed = query.trim();
        if trimmed.len() < 2 {
            return Vec::new();
        }
        // Skip autocomplete only when input clearly looks like a coordinate (`chr1:1000-2000`),
        // while still allowing GFF3 prefixes like `gene:ENSG...` or `transcript:ENST...`!
        if let Some((_, rhs)) = trimmed.split_once(':').filter(|_| {
            GenomicLocus::parse(
                trimmed,
                &self.viewport.locus.chrom,
                &self.genome.chromosomes,
            )
            .is_some()
        }) {
            let rhs_t = rhs.trim();
            if !rhs_t.is_empty()
                && rhs_t
                    .chars()
                    .all(|c| c.is_ascii_digit() || c == ',' || c == '-' || c == '.')
            {
                return Vec::new();
            }
        }

        let mut results = Vec::new();
        for track in &self.tracks {
            if let TrackSource::Annotation(ann) = track.source.as_ref() {
                results.extend(ann.search_names(trimmed, limit));
            }
        }
        results.sort_by(|a, b| {
            a.rank
                .cmp(&b.rank)
                .then_with(|| a.matched_key.len().cmp(&b.matched_key.len()))
                .then_with(|| a.display.cmp(&b.display))
        });
        results.truncate(limit);
        results
    }
}

impl eframe::App for IgvApp {
    fn update(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        // 1. Drain remote socket / batch commands & async BLAT search
        self.poll_imports(ctx);
        self.poll_blat();
        self.process_remote_commands(ctx);

        // 2. Handle drag-and-drop files anywhere onto window
        let dropped: Vec<PathBuf> = ctx.input(|i| {
            i.raw
                .dropped_files
                .iter()
                .filter_map(|f| f.path.clone())
                .collect()
        });
        for path in dropped {
            self.open_track_path(&path);
        }

        // 3. Global keyboard shortcuts (when no text field has focus)
        let wants_kb = ctx.wants_keyboard_input();
        let mut blat_step_delta = 0isize;
        ctx.input(|i| {
            if (i.modifiers.command || i.modifiers.ctrl) && i.key_pressed(Key::L) {
                self.focus_locus_input = true;
            }
            if (i.modifiers.command || i.modifiers.ctrl) && i.key_pressed(Key::F) {
                self.blat.open = true;
                self.blat.query_collapsed = false;
                self.blat.focus_query_input = true;
            }
            if i.key_pressed(Key::F3) && self.blat.has_hits() {
                blat_step_delta = if i.modifiers.shift { -1 } else { 1 };
            }
            if (i.modifiers.command || i.modifiers.ctrl) && i.key_pressed(Key::B) {
                self.bookmarks.push(RegionBookmark {
                    name: format!("ROI {}", self.bookmarks.len() + 1),
                    locus: self.viewport.locus.clone(),
                    description: String::new(),
                    color: [234, 179, 8],
                });
                self.status_message = format!("Bookmarked {}", self.viewport.locus.format_pretty());
            }
            if !wants_kb {
                if i.key_pressed(Key::Equals) || i.key_pressed(Key::Plus) {
                    self.viewport.zoom(0.5, 0.5);
                    self.viewport.push_history_if_changed();
                    self.needs_refresh = true;
                }
                if i.key_pressed(Key::Minus) {
                    self.viewport.zoom(2.0, 0.5);
                    self.viewport.push_history_if_changed();
                    self.needs_refresh = true;
                }
                if i.key_pressed(Key::ArrowLeft) {
                    let frac = if i.modifiers.shift { 0.5 } else { 0.2 };
                    let delta = -((self.viewport.locus.len() as f64 * frac).max(1.0) as i64);
                    self.viewport.pan_bp(delta);
                    self.viewport.push_history_if_changed();
                    self.needs_refresh = true;
                }
                if i.key_pressed(Key::ArrowRight) {
                    let frac = if i.modifiers.shift { 0.5 } else { 0.2 };
                    let delta = (self.viewport.locus.len() as f64 * frac).max(1.0) as i64;
                    self.viewport.pan_bp(delta);
                    self.viewport.push_history_if_changed();
                    self.needs_refresh = true;
                }
            }
        });

        if blat_step_delta != 0 {
            if let Some((hit_id, locus)) =
                self.blat
                    .step_hit(blat_step_delta, &self.genome, self.viewport.locus.len())
            {
                self.jump_to_blat_hit(hit_id, locus);
            }
        }

        if self.needs_refresh {
            self.refresh_data();
        }

        self.loader
            .poll(&mut self.tracks, &mut self.ref_seq_cache, false);
        if let Some(e) = self.loader.reference_error.as_ref() {
            self.status_message = format!("Reference unavailable: {e}");
        }
        let palette = IgvPalette::for_mode(self.theme);

        // 4. Top Menu Bar + IGV Navigation Toolbar
        TopBottomPanel::top("top_chrome").show(ctx, |ui| {
            // Menu bar
            egui::menu::bar(ui, |ui| {
                ui.menu_button("File", |ui| {
                    if ui.button("Open Reference FASTA...").clicked() {
                        ui.close_menu();
                        if let Some(p) = crate::ui::file_dialog::FileDialog::new()
                            .add_filter("FASTA", &["fa", "fasta", "fna", "gz", "bgz"])
                            .pick_file()
                        {
                            self.open_genome_path(&p);
                        }
                    }
                    if ui
                        .button("Load CytoBand Ideogram (cytoBand.txt)...")
                        .clicked()
                    {
                        ui.close_menu();
                        if let Some(p) = crate::ui::file_dialog::FileDialog::new()
                            .add_filter("UCSC CytoBand", &["txt", "gz", "bed"])
                            .pick_file()
                        {
                            self.open_cytoband_path(&p);
                        }
                    }
                    if ui.button("Open Track(s)...").clicked() {
                        ui.close_menu();
                        if let Some(paths) = crate::ui::file_dialog::FileDialog::new()
                            .add_filter(
                                "Genomics Tracks",
                                &[
                                    "bam", "sam", "cram", "vcf", "bcf", "bed", "bb", "bigBed",
                                    "gff", "gff3", "gtf", "bw", "bigWig", "bedGraph", "bg", "gz",
                                ],
                            )
                            .pick_files()
                        {
                            for p in paths {
                                self.open_track_path(&p);
                            }
                        }
                    }
                    if ui.button("Load Demo Dataset (TP53)").clicked() {
                        ui.close_menu();
                        self.load_demo();
                    }
                    ui.separator();
                    if ui.button("Open Session (.json)...").clicked() {
                        ui.close_menu();
                        if let Some(p) = crate::ui::file_dialog::FileDialog::new()
                            .add_filter("IGV-Rust Session", &["json"])
                            .pick_file()
                        {
                            self.load_session(&p, ctx);
                        }
                    }
                    if ui.button("Save Session (.json)...").clicked() {
                        ui.close_menu();
                        if let Some(p) = crate::ui::file_dialog::FileDialog::new()
                            .set_file_name("igv_session.json")
                            .add_filter("IGV-Rust Session", &["json"])
                            .save_file()
                        {
                            self.save_session(&p);
                        }
                    }
                    ui.separator();
                    if ui.button("Export Snapshot (PNG HiDPI)...").clicked() {
                        ui.close_menu();
                        let default_name = format!(
                            "{}_{}_{}.png",
                            self.viewport.locus.chrom,
                            self.viewport.locus.start,
                            self.viewport.locus.end
                        );
                        if let Some(p) = crate::ui::file_dialog::FileDialog::new()
                            .set_file_name(default_name)
                            .add_filter("PNG Image", &["png"])
                            .save_file()
                        {
                            self.export_snapshot(&p);
                        }
                    }
                    if ui.button("Export Snapshot (Vector SVG)...").clicked() {
                        ui.close_menu();
                        let default_name = format!(
                            "{}_{}_{}.svg",
                            self.viewport.locus.chrom,
                            self.viewport.locus.start,
                            self.viewport.locus.end
                        );
                        if let Some(p) = crate::ui::file_dialog::FileDialog::new()
                            .set_file_name(default_name)
                            .add_filter("SVG Vector", &["svg"])
                            .save_file()
                        {
                            self.export_snapshot(&p);
                        }
                    }
                    ui.separator();
                    if ui.button("Clear All Tracks").clicked() {
                        ui.close_menu();
                        self.imports = Imports::default();
                        self.tracks.clear();
                        self.loader.clear_caches();
                        self.inspected = None;
                        self.status_message = "Cleared all tracks".into();
                    }
                    if ui.button("Quit").clicked() {
                        ctx.send_viewport_cmd(egui::ViewportCommand::Close);
                    }
                });

                ui.menu_button("View", |ui| {
                    let is_dark = self.theme == ThemeMode::Dark;
                    if ui.checkbox(&mut { is_dark }, "Dark Theme").clicked() {
                        self.theme = if is_dark {
                            ThemeMode::Light
                        } else {
                            ThemeMode::Dark
                        };
                        apply_egui_theme(ctx, self.theme);
                        ui.close_menu();
                    }
                    ui.checkbox(&mut self.show_translation, "3-Frame Amino Acid Translation");
                    ui.checkbox(&mut self.show_center_line, "Show Center Guide Line");
                    ui.separator();
                    ui.checkbox(&mut self.show_left_panel, "Sidebar (Tracks & Bookmarks)");
                    ui.checkbox(&mut self.show_inspector, "Inspector Panel");
                    ui.separator();
                    if ui.button("Expand All Alignments").clicked() {
                        for t in &mut self.tracks {
                            t.alignment_opts.display_mode = DisplayMode::Expanded;
                            t.collapsed = false;
                        }
                        ui.close_menu();
                    }
                    if ui.button("Squish All Alignments").clicked() {
                        for t in &mut self.tracks {
                            t.alignment_opts.display_mode = DisplayMode::Squished;
                            t.collapsed = false;
                        }
                        ui.close_menu();
                    }
                    if ui.button("Collapse All Tracks").clicked() {
                        for t in &mut self.tracks {
                            t.alignment_opts.display_mode = DisplayMode::Collapsed;
                            t.collapsed = true;
                        }
                        ui.close_menu();
                    }
                });

                ui.menu_button("Regions", |ui| {
                    if ui.button("Add Current View as ROI / Bookmark").clicked() {
                        self.bookmarks.push(RegionBookmark {
                            name: format!("ROI {}", self.bookmarks.len() + 1),
                            locus: self.viewport.locus.clone(),
                            description: String::new(),
                            color: [234, 179, 8],
                        });
                        self.show_left_panel = true;
                        self.left_tab = LeftTab::Bookmarks;
                        ui.close_menu();
                    }
                    if ui.button("Import ROIs from BED...").clicked() {
                        ui.close_menu();
                        if let Some(p) = crate::ui::file_dialog::FileDialog::new()
                            .add_filter("BED", &["bed"])
                            .pick_file()
                        {
                            match import_bookmarks_bed(&p) {
                                Ok(bms) => {
                                    let n = bms.len();
                                    self.bookmarks.extend(bms);
                                    self.show_left_panel = true;
                                    self.left_tab = LeftTab::Bookmarks;
                                    self.status_message = format!("Imported {} ROIs", n);
                                }
                                Err(e) => self.status_message = format!("Import failed: {}", e),
                            }
                        }
                    }
                    if ui.button("Export ROIs to BED...").clicked() {
                        ui.close_menu();
                        if let Some(p) = crate::ui::file_dialog::FileDialog::new()
                            .set_file_name("igv_regions.bed")
                            .add_filter("BED", &["bed"])
                            .save_file()
                        {
                            match export_bookmarks_bed(&self.bookmarks, &p) {
                                Ok(()) => {
                                    self.status_message =
                                        format!("Exported ROIs to {}", p.display())
                                }
                                Err(e) => self.status_message = format!("Export failed: {}", e),
                            }
                        }
                    }
                });

                ui.menu_button("Tools", |ui| {
                    if ui
                        .button("Sequence Alignment / BLAT... (Cmd/Ctrl+F)")
                        .clicked()
                    {
                        self.blat.open = true;
                        self.blat.query_collapsed = false;
                        self.blat.focus_query_input = true;
                        ui.close_menu();
                    }
                    ui.separator();
                    if ui
                        .add_enabled(
                            !self.ref_seq_cache.is_empty(),
                            egui::Button::new("Copy Reference Sequence (Forward)"),
                        )
                        .clicked()
                    {
                        ctx.copy_text(String::from_utf8_lossy(&self.ref_seq_cache).into_owned());
                        self.status_message =
                            format!("Copied {} bp forward sequence", self.ref_seq_cache.len());
                        ui.close_menu();
                    }
                    if ui
                        .add_enabled(
                            !self.ref_seq_cache.is_empty(),
                            egui::Button::new("Copy Reference Sequence (RevComp)"),
                        )
                        .clicked()
                    {
                        let rc = reverse_complement(&self.ref_seq_cache);
                        ctx.copy_text(String::from_utf8_lossy(&rc).into_owned());
                        self.status_message = format!("Copied {} bp reverse complement", rc.len());
                        ui.close_menu();
                    }
                    ui.separator();
                    if ui.button("Run IGV Batch Script...").clicked() {
                        ui.close_menu();
                        if let Some(p) = crate::ui::file_dialog::FileDialog::new()
                            .add_filter("Batch Script", &["txt", "bat", "igv"])
                            .pick_file()
                        {
                            match parse_batch_file(&p) {
                                Ok(cmds) => {
                                    let n = cmds.len();
                                    self.pending_commands.extend(cmds);
                                    self.status_message = format!("Queued {} batch commands", n);
                                }
                                Err(e) => self.status_message = format!("Batch error: {}", e),
                            }
                        }
                    }
                });

                ui.menu_button("Help", |ui| {
                    if ui.button("Keyboard Shortcuts & Socket Commands").clicked() {
                        self.show_shortcuts_modal = true;
                        ui.close_menu();
                    }
                });

                // Right-aligned genome indicator
                ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                    ui.label(
                        RichText::new(format!("Genome: {}", self.genome.name))
                            .small()
                            .weak(),
                    );
                });
            });

            ui.separator();

            // Classic IGV Navigation Toolbar
            ui.horizontal(|ui| {
                // Sidebar toggle
                let sb_btn = ui
                    .selectable_label(self.show_left_panel, "Tracks")
                    .on_hover_text("Toggle Tracks & Bookmarks sidebar");
                if sb_btn.clicked() {
                    self.show_left_panel = !self.show_left_panel;
                }

                // History Back / Forward
                if ui
                    .add_enabled(self.viewport.can_go_back(), egui::Button::new("<"))
                    .on_hover_text("Back in navigation history")
                    .clicked()
                {
                    if self.viewport.go_back(&self.genome.chromosomes) {
                        self.needs_refresh = true;
                    }
                }
                if ui
                    .add_enabled(self.viewport.can_go_forward(), egui::Button::new(">"))
                    .on_hover_text("Forward in navigation history")
                    .clicked()
                {
                    if self.viewport.go_forward(&self.genome.chromosomes) {
                        self.needs_refresh = true;
                    }
                }

                // Chromosome dropdown
                let cur_chr = self.viewport.locus.chrom.clone();
                egui::ComboBox::from_id_salt("chr_combo")
                    .selected_text(&cur_chr)
                    .width(92.0)
                    .show_ui(ui, |ui| {
                        for c in self.genome.chromosomes.clone() {
                            if ui
                                .selectable_label(
                                    c.name == cur_chr,
                                    format!("{} ({})", c.name, format_span(c.length)),
                                )
                                .clicked()
                            {
                                let next =
                                    GenomicLocus::new(c.name.clone(), 1, c.length.min(10_000));
                                self.navigate_to(next);
                            }
                        }
                    });

                // Locus / Gene / ID search input
                let locus_edit = ui.add(
                    egui::TextEdit::singleline(&mut self.locus_input)
                        .desired_width(255.0)
                        .hint_text("Locus, Gene Name, or ID (e.g. TP53, ENSG...)"),
                );
                if self.focus_locus_input {
                    locus_edit.request_focus();
                    self.focus_locus_input = false;
                }
                if locus_edit.changed() {
                    self.search_dropdown_open = true;
                }
                if locus_edit.has_focus() && ui.input(|i| i.key_pressed(Key::Escape)) {
                    self.search_dropdown_open = false;
                }
                if locus_edit.lost_focus() && ui.input(|i| i.key_pressed(Key::Enter)) {
                    let q = self.locus_input.clone();
                    self.navigate_by_query(&q);
                }
                if ui.button("Go").clicked() {
                    let q = self.locus_input.clone();
                    self.navigate_by_query(&q);
                }

                // Inline ranked autocomplete popover (stays alive during clicks so clicking a candidate always works!)
                if self.search_dropdown_open {
                    let ids: Vec<_> = self.tracks.iter().map(|t| t.id).collect();
                    if !self
                        .suggestions
                        .as_ref()
                        .is_some_and(|(q, old, _)| q == &self.locus_input && *old == ids)
                    {
                        self.suggestions = Some((
                            self.locus_input.clone(),
                            ids,
                            self.search_gene_suggestions(&self.locus_input, 12),
                        ));
                    }
                    let suggestions = self.suggestions.as_ref().unwrap().2.clone();
                    if !suggestions.is_empty() {
                        let area_resp = egui::Area::new(ui.id().with("gene_autocomplete"))
                            .order(egui::Order::Foreground)
                            .fixed_pos(locus_edit.rect.left_bottom() + egui::vec2(0.0, 2.0))
                            .show(ctx, |ui| {
                                egui::Frame::popup(ui.style()).show(ui, |ui| {
                                    ui.set_min_width(300.0);
                                    ScrollArea::vertical().max_height(240.0).show(ui, |ui| {
                                        for hit in suggestions {
                                            let label = if hit
                                                .display
                                                .eq_ignore_ascii_case(&hit.matched_key)
                                            {
                                                format!(
                                                    "{}   ({})",
                                                    hit.display,
                                                    hit.locus.format_pretty()
                                                )
                                            } else {
                                                format!(
                                                    "{}  [{}]   ({})",
                                                    hit.display,
                                                    hit.matched_key,
                                                    hit.locus.format_pretty()
                                                )
                                            };
                                            if ui.selectable_label(false, label).clicked() {
                                                let pad = (hit.locus.len() / 6).max(80);
                                                self.navigate_to(GenomicLocus::new(
                                                    hit.locus.chrom,
                                                    hit.locus.start.saturating_sub(pad).max(1),
                                                    hit.locus.end.saturating_add(pad),
                                                ));
                                                self.status_message = format!(
                                                    "Jumped to {} [{}]",
                                                    hit.display, hit.matched_key
                                                );
                                                self.search_dropdown_open = false;
                                            }
                                        }
                                    });
                                });
                            });

                        // Close dropdown if user clicked outside both input and popup
                        if !locus_edit.has_focus()
                            && ui.input(|i| i.pointer.any_released())
                            && !area_resp.response.contains_pointer()
                        {
                            self.search_dropdown_open = false;
                        }
                    } else if !locus_edit.has_focus() {
                        self.search_dropdown_open = false;
                    }
                }

                ui.separator();

                // Zoom controls
                if ui.button("-").on_hover_text("Zoom Out 2x (-)").clicked() {
                    self.viewport.zoom(2.0, 0.5);
                    self.viewport.push_history_if_changed();
                    self.needs_refresh = true;
                }
                if ui.button("+").on_hover_text("Zoom In 2x (+)").clicked() {
                    self.viewport.zoom(0.5, 0.5);
                    self.viewport.push_history_if_changed();
                    self.needs_refresh = true;
                }
                if ui
                    .button("100bp")
                    .on_hover_text("Zoom to single-base resolution (100 bp)")
                    .clicked()
                {
                    let c = self.viewport.locus.center();
                    self.navigate_to(GenomicLocus::new(
                        self.viewport.locus.chrom.clone(),
                        c.saturating_sub(50).max(1),
                        c + 49,
                    ));
                }
                if ui
                    .button("All")
                    .on_hover_text("Zoom out to full chromosome")
                    .clicked()
                {
                    self.navigate_to(GenomicLocus::new(
                        self.viewport.locus.chrom.clone(),
                        1,
                        self.viewport.chrom_len,
                    ));
                }

                ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                    let insp_btn = ui
                        .selectable_label(self.show_inspector, "Inspector")
                        .on_hover_text("Toggle Inspector Panel");
                    if insp_btn.clicked() {
                        self.show_inspector = !self.show_inspector;
                    }

                    let blat_label = if self.blat.is_running() {
                        "BLAT…".to_string()
                    } else if self.blat.has_hits() {
                        format!("BLAT ({})", self.blat.filtered_len())
                    } else {
                        "BLAT".to_string()
                    };
                    if ui
                        .selectable_label(self.blat.open, blat_label)
                        .on_hover_text("Lightweight Sequence Alignment / BLAT (Cmd/Ctrl+F)")
                        .clicked()
                    {
                        self.blat.open = !self.blat.open;
                        if self.blat.open && !self.blat.has_hits() {
                            self.blat.focus_query_input = true;
                        }
                    }

                    let theme_icon = if self.theme == ThemeMode::Dark {
                        "Light"
                    } else {
                        "Dark"
                    };
                    if ui
                        .button(theme_icon)
                        .on_hover_text("Switch Light / Dark theme")
                        .clicked()
                    {
                        self.theme = if self.theme == ThemeMode::Dark {
                            ThemeMode::Light
                        } else {
                            ThemeMode::Dark
                        };
                        apply_egui_theme(ctx, self.theme);
                    }

                    if ui
                        .button("PNG")
                        .on_hover_text("Export HiDPI PNG snapshot")
                        .clicked()
                    {
                        let default_name = format!(
                            "{}_{}_{}.png",
                            self.viewport.locus.chrom,
                            self.viewport.locus.start,
                            self.viewport.locus.end
                        );
                        if let Some(p) = crate::ui::file_dialog::FileDialog::new()
                            .set_file_name(default_name)
                            .add_filter("PNG Image", &["png"])
                            .save_file()
                        {
                            self.export_snapshot(&p);
                        }
                    }

                    if ui
                        .button("+ ROI")
                        .on_hover_text("Bookmark current region (Cmd/Ctrl+B)")
                        .clicked()
                    {
                        self.bookmarks.push(RegionBookmark {
                            name: format!("ROI {}", self.bookmarks.len() + 1),
                            locus: self.viewport.locus.clone(),
                            description: String::new(),
                            color: [234, 179, 8],
                        });
                        self.show_left_panel = true;
                        self.left_tab = LeftTab::Bookmarks;
                        self.status_message =
                            format!("Bookmarked {}", self.viewport.locus.format_pretty());
                    }
                });
            });
        });

        // 5. Left Sidebar: Track Manager + Bookmarks / ROI Manager
        if self.show_left_panel {
            SidePanel::left("left_sidebar")
                .resizable(true)
                .default_width(250.0)
                .width_range(200.0..=380.0)
                .show(ctx, |ui| {
                    ui.horizontal(|ui| {
                        ui.selectable_value(&mut self.left_tab, LeftTab::Tracks, "Tracks");
                        ui.selectable_value(
                            &mut self.left_tab,
                            LeftTab::Bookmarks,
                            format!("ROIs ({})", self.bookmarks.len()),
                        );
                    });
                    ui.separator();

                    match self.left_tab {
                        LeftTab::Tracks => self.draw_track_manager(ui),
                        LeftTab::Bookmarks => self.draw_bookmarks_manager(ui),
                    }
                });
        }

        // 6. Right Inspector Panel
        if self.show_inspector {
            SidePanel::right("right_inspector")
                .resizable(true)
                .default_width(310.0)
                .width_range(240.0..=540.0)
                .show(ctx, |ui| {
                    match draw_inspector_panel(
                        ui,
                        self.inspected.as_ref(),
                        &self.genome,
                        &mut self.inspector_state,
                        self.theme,
                    ) {
                        InspectorAction::None => {}
                        InspectorAction::Goto(loc) => self.navigate_to(loc),
                        InspectorAction::CopyText { text, label } => {
                            ctx.copy_text(text);
                            self.status_message = format!("Copied {}", label);
                        }
                        InspectorAction::SaveFasta {
                            default_name,
                            content,
                        } => {
                            if let Some(p) = crate::ui::file_dialog::FileDialog::new()
                                .set_file_name(default_name)
                                .add_filter("FASTA", &["fa", "fasta"])
                                .save_file()
                            {
                                match std::fs::write(&p, content) {
                                    Ok(()) => {
                                        self.status_message =
                                            format!("Saved FASTA to {}", p.display());
                                    }
                                    Err(e) => {
                                        self.status_message = format!("Save FASTA failed: {}", e);
                                    }
                                }
                            }
                        }
                        InspectorAction::BlatSequence { name, seq } => {
                            self.open_blat_and_run(ctx, &name, &seq);
                        }
                        InspectorAction::Close => {
                            self.show_inspector = false;
                        }
                    }
                });
        }

        // 7. Bottom Status Bar (outermost bottom)
        TopBottomPanel::bottom("status_bar").show(ctx, |ui| {
            ui.horizontal(|ui| {
                if self.imports.busy() {
                    ui.spinner();
                    ui.label("Opening files…");
                }
                let msg = if !self.hover_status.is_empty() {
                    &self.hover_status
                } else {
                    &self.status_message
                };
                ui.label(RichText::new(msg).small());

                ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                    if let Some(ref remote) = self.remote {
                        ui.label(RichText::new(&remote.status).small().weak());
                        ui.separator();
                    }
                    ui.label(
                        RichText::new(format!(
                            "{} tracks | {}",
                            self.tracks.len(),
                            format_span(self.viewport.locus.len())
                        ))
                        .small()
                        .weak(),
                    );
                });
            });
        });

        // 7b. Dockable Resizable BLAT Sequence Alignment Drawer
        if self.blat.open {
            let mut blat_action = BlatPanelAction::None;
            TopBottomPanel::bottom("blat_panel")
                .resizable(true)
                .default_height(265.0)
                .height_range(135.0..=520.0)
                .show(ctx, |ui| {
                    let genome_ref = &self.genome;
                    let loader_ref = &self.loader;
                    let tracks_ref = &self.tracks;
                    let sig_px = self.signal_pixels;
                    blat_action = draw_blat_panel(
                        ui,
                        &mut self.blat,
                        genome_ref,
                        &self.viewport,
                        !self.ref_seq_cache.is_empty(),
                        self.theme,
                        &palette,
                        |loc| loader_ref.is_locus_cached(genome_ref, loc, tracks_ref, sig_px),
                    );
                });

            match blat_action {
                BlatPanelAction::None => {}
                BlatPanelAction::RunSearch => self.start_blat_search(ctx),
                BlatPanelAction::CancelSearch => {
                    if let Some(job) = self.blat.running.as_ref() {
                        job.cancel();
                    }
                    self.status_message = "Cancelling sequence alignment...".into();
                }
                BlatPanelAction::JumpToHit { hit_id, locus } => {
                    self.jump_to_blat_hit(hit_id, locus);
                }
                BlatPanelAction::PrefetchRequested => {
                    self.prefetch_adjacent_blat_hits();
                }
                BlatPanelAction::AddRoi {
                    name,
                    locus,
                    description,
                } => {
                    self.bookmarks.push(RegionBookmark {
                        name: name.clone(),
                        locus,
                        description,
                        color: [16, 185, 129],
                    });
                    self.show_left_panel = true;
                    self.left_tab = LeftTab::Bookmarks;
                    self.status_message = format!("Added ROI '{name}'");
                }
                BlatPanelAction::PinAsTrack => {
                    self.pin_blat_hits_as_track();
                }
                BlatPanelAction::CopyText { text, label } => {
                    ctx.copy_text(text);
                    self.status_message = format!("Copied {label}");
                }
                BlatPanelAction::UseViewportSequence => {
                    let seq_str = String::from_utf8_lossy(&self.ref_seq_cache).into_owned();
                    let hdr = format!(
                        ">{}:{}-{}",
                        self.viewport.locus.chrom,
                        self.viewport.locus.start,
                        self.viewport.locus.end
                    );
                    self.blat.query_text = format!("{hdr}\n{seq_str}");
                    self.blat.query_collapsed = false;
                }
            }
        }

        // 8. Central IGV Viewport (Welcome screen if completely empty, else Ideogram + Ruler + Reference + Tracks)
        self.hover_status.clear();
        egui::CentralPanel::default()
            .frame(egui::Frame::NONE.fill(palette.canvas_bg))
            .show(ctx, |ui| {
                if self.genome.chromosomes.is_empty() && self.tracks.is_empty() {
                    ui.vertical_centered(|ui| {
                        ui.add_space(100.0);
                        ui.heading("IGV-Rust — Integrative Genomics Viewer");
                        ui.add_space(8.0);
                        ui.label(
                            RichText::new(
                                "Drag & drop FASTA, CytoBand, BAM, CRAM, SAM, VCF/BCF, BED, BigBed, GFF3/GTF, BigWig, or BedGraph files anywhere into this window",
                            )
                            .weak(),
                        );
                        ui.add_space(20.0);
                        ui.horizontal(|ui| {
                            let btn_row_w = 500.0;
                            let pad = ((ui.available_width() - btn_row_w) * 0.5).max(0.0);
                            ui.add_space(pad);
                            if ui.button("Open Reference FASTA...").clicked() {
                                if let Some(p) = crate::ui::file_dialog::FileDialog::new()
                                    .add_filter("FASTA", &["fa", "fasta", "fna", "gz", "bgz"])
                                    .pick_file()
                                {
                                    self.open_genome_path(&p);
                                }
                            }
                            if ui.button("Open Track(s)...").clicked() {
                                if let Some(paths) = crate::ui::file_dialog::FileDialog::new()
                                    .add_filter(
                                        "Genomics Tracks",
                                        &[
                                            "bam", "sam", "cram", "vcf", "bcf", "bed", "bb",
                                            "bigBed", "gff", "gff3", "gtf", "bw", "bigWig",
                                            "bedGraph", "bg", "gz",
                                        ],
                                    )
                                    .pick_files()
                                {
                                    for p in paths {
                                        self.open_track_path(&p);
                                    }
                                }
                            }
                            if ui.button("Open Session...").clicked() {
                                if let Some(p) = crate::ui::file_dialog::FileDialog::new()
                                    .add_filter("IGV-Rust Session", &["json"])
                                    .pick_file()
                                {
                                    self.load_session(&p, ctx);
                                }
                            }
                        });
                        ui.add_space(14.0);
                        if ui
                            .small_button("Load Built-in TP53 Demo Dataset")
                            .clicked()
                        {
                            self.load_demo();
                        }
                    });
                    return;
                }

                ui.spacing_mut().item_spacing = egui::vec2(0.0, 0.0);

                let hover_x = ui.input(|i| i.pointer.hover_pos()).map(|p| p.x);

                // Ideogram (with BLAT hit markers on current chromosome)
                let ideogram_markers = self
                    .blat
                    .ideogram_markers_for(&self.viewport.locus.chrom);
                if let Some(jump) = draw_ideogram(
                    ui,
                    &self.viewport,
                    &self.cytobands,
                    &palette,
                    self.left_header_width,
                    &ideogram_markers,
                ) {
                    self.navigate_to(jump);
                }

                // Ruler (with drag-to-zoom)
                if let Some(zoom_loc) = draw_ruler(
                    ui,
                    &self.viewport,
                    &palette,
                    self.left_header_width,
                    &mut self.ruler_drag_start,
                    hover_x,
                ) {
                    self.navigate_to(zoom_loc);
                }

                let pixels=((ui.available_width()-self.left_header_width).max(128.) as usize).div_ceil(128).min(16)*128;
                if self.signal_pixels!=pixels {
                    self.signal_pixels=pixels;
                    self.needs_refresh |= self.tracks.iter().any(|t|t.kind==crate::formats::TrackKind::Signal && t.visible);
                }
                if self.needs_refresh {self.refresh_data();}
                // Reference sequence + 3-frame translation
                let (_, copy_req) = draw_reference_sequence(
                    ui,
                    &self.viewport,
                    &self.ref_seq_cache,
                    &palette,
                    self.left_header_width,
                    self.show_translation,
                    &mut self.reverse_ref_strand,
                );
                if let Some(is_rev) = copy_req {
                    let seq = if is_rev {
                        reverse_complement(&self.ref_seq_cache)
                    } else {
                        self.ref_seq_cache.clone()
                    };
                    ctx.copy_text(String::from_utf8_lossy(&seq).into_owned());
                    self.status_message = format!(
                        "Copied {} bp ({})",
                        seq.len(),
                        if is_rev { "revcomp" } else { "forward" }
                    );
                }

                // Lightweight interactive BLAT Hits strip (when results exist & Canvas overlay enabled)
                let (blat_clicked, blat_hover) = draw_blat_canvas_strip(
                    ui,
                    &self.blat,
                    &self.viewport,
                    &palette,
                    self.left_header_width,
                    hover_x,
                );
                if let Some(hs) = blat_hover {
                    self.hover_status = hs;
                }
                if let Some(hit_id) = blat_clicked {
                    self.blat.selected_hit_id = Some(hit_id);
                    self.blat.scroll_to_selected = true;
                    self.blat.open = true;
                    self.prefetch_adjacent_blat_hits();
                }

                // Track Stack
                let mut remove_id = None;
                let mut move_up = None;
                let mut move_down = None;
                let mut pan_bp = 0i64;
                let mut zoom_ev = None;
                let mut drag_done = false;

                let active_blat_locus = if self.blat.show_on_canvas {
                    self.blat.selected_hit().map(|h| h.locus())
                } else {
                    None
                };

                if self.tracks.is_empty() {
                    ui.vertical_centered(|ui| {
                        ui.add_space(48.0);
                        ui.heading("No Tracks Loaded");
                        ui.add_space(6.0);
                        ui.label(
                            RichText::new(
                                "Drag & drop BAM / CRAM / SAM / VCF / BCF / BED / BigBed / GFF3 / GTF / BigWig / BedGraph files here",
                            )
                            .weak(),
                        );
                        ui.add_space(12.0);
                        if ui.button("Open Track(s)...").clicked() {
                            if let Some(paths) = crate::ui::file_dialog::FileDialog::new().pick_files() {
                                for p in paths {
                                    self.open_track_path(&p);
                                }
                            }
                        }
                    });
                } else {
                    ScrollArea::vertical()
                        .auto_shrink([false, false])
                        .show(ui, |ui| {
                            ui.spacing_mut().item_spacing = egui::vec2(0.0, 0.0);
                            for idx in 0..self.tracks.len() {
                                if !self.tracks[idx].visible {
                                    continue;
                                }
                                let inter = draw_track(
                                    ui,
                                    &mut self.tracks[idx],
                                    &self.viewport,
                                    &palette,
                                    &self.bookmarks,
                                    active_blat_locus.as_ref(),
                                    self.left_header_width,
                                    self.show_center_line,
                                    hover_x,
                                    idx,
                                );
                                self.needs_refresh |= inter.filter_changed;
                                if let Some(item) = inter.inspected {
                                    self.inspected = Some(item);
                                    self.show_inspector = true;
                                }
                                if let Some(hs) = inter.hover_status {
                                    self.hover_status = hs;
                                }
                                if inter.remove_track_id.is_some() {
                                    remove_id = inter.remove_track_id;
                                }
                                if inter.move_up_id.is_some() {
                                    move_up = inter.move_up_id;
                                }
                                if inter.move_down_id.is_some() {
                                    move_down = inter.move_down_id;
                                }
                                if inter.pan_delta_bp != 0 {
                                    pan_bp = inter.pan_delta_bp;
                                }
                                if inter.zoom_event.is_some() {
                                    zoom_ev = inter.zoom_event;
                                }
                                if inter.drag_finished {
                                    drag_done = true;
                                }
                            }
                        });
                }

                // Apply track list mutations & navigation events
                if let Some(id) = remove_id {
                    self.tracks.retain(|t| t.id != id);
                }
                if let Some(id) = move_up {
                    if let Some(pos) = self.tracks.iter().position(|t| t.id == id) {
                        if pos > 0 {
                            self.tracks.swap(pos, pos - 1);
                        }
                    }
                }
                if let Some(id) = move_down {
                    if let Some(pos) = self.tracks.iter().position(|t| t.id == id) {
                        if pos + 1 < self.tracks.len() {
                            self.tracks.swap(pos, pos + 1);
                        }
                    }
                }
                if pan_bp != 0 {
                    self.viewport.pan_bp(pan_bp);
                    self.needs_refresh = true;
                }
                if drag_done {
                    self.viewport.push_history_if_changed();
                }
                if let Some((factor, anchor)) = zoom_ev {
                    self.viewport.zoom(factor, anchor);
                    self.viewport.push_history_if_changed();
                    self.needs_refresh = true;
                }
            });

        if self.needs_refresh {
            self.refresh_data();
            ctx.request_repaint();
        }
        // 9. Shortcuts & Socket Help Modal
        if self.show_shortcuts_modal {
            egui::Window::new("IGV-Rust Guide & Remote Socket Control")
                .open(&mut self.show_shortcuts_modal)
                .resizable(false)
                .show(ctx, |ui| {
                    ui.heading("Navigation & Controls");
                    ui.label("• Drag horizontally on any track to pan");
                    ui.label("• Drag on the genomic ruler to zoom into a selected interval");
                    ui.label("• Double-click on a track to zoom in 2x at cursor");
                    ui.label("• Ctrl/Cmd + Mouse Wheel (or trackpad pinch) to zoom smoothly");
                    ui.label("• + / - keys to zoom in / out; Left / Right arrows to pan (Shift for 50%)");
                    ui.label("• Cmd/Ctrl + F to open Sequence Alignment (BLAT); F3 / Shift+F3 or Up/Down to switch hits");
                    ui.label("• Right-click any track for Color By, Sort By, Group By, Sashimi, Scale options");
                    ui.label("• Click any read, variant, gene, or coverage bar to open it in the Inspector");
                    ui.label("• Drag & drop FASTA/BAM/SAM/CRAM/VCF/BCF/BED/BigBed/GFF3/GTF/BigWig/BedGraph files");

                    ui.separator();
                    ui.heading("IGV-Compatible Local TCP Socket (Port 60151)");
                    ui.label("Send commands from terminal or scripts (e.g., nc 127.0.0.1 60151):");
                    ui.code(
                        "genome /path/to/hg38.fa\nload /path/to/sample.bam\ngoto chr17:4200-4600\nsort base\nexpand | squish | collapse\nsnapshotDirectory /tmp/snaps\nsnapshot tp53_exon5.png",
                    );
                });
        }

        self.imports
            .start(ctx, self.next_track_id, self.genome.path.clone());
        if !self.imports.busy() && !self.pending_commands.is_empty() {
            ctx.request_repaint();
        }
    }
}

impl IgvApp {
    fn draw_track_manager(&mut self, ui: &mut egui::Ui) {
        ui.horizontal(|ui| {
            if ui.small_button("+ Add Track").clicked() {
                if let Some(paths) = crate::ui::file_dialog::FileDialog::new().pick_files() {
                    for p in paths {
                        self.open_track_path(&p);
                    }
                }
            }
            if ui.small_button("Demo").clicked() {
                self.load_demo();
            }
        });
        ui.separator();

        let mut swap_pair: Option<(usize, usize)> = None;
        let mut remove_idx: Option<usize> = None;

        ScrollArea::vertical().show(ui, |ui| {
            let count = self.tracks.len();
            for i in 0..count {
                let t = &mut self.tracks[i];
                ui.group(|ui| {
                    ui.horizontal(|ui| {
                        let prev_vis = t.visible;
                        ui.checkbox(&mut t.visible, "");
                        if t.visible != prev_vis && t.visible {
                            self.needs_refresh = true;
                        }
                        ui.label(RichText::new(t.kind.badge()).monospace().small().strong());
                        ui.label(RichText::new(&t.name).small());
                    });
                    ui.horizontal(|ui| {
                        ui.label(RichText::new("H:").small().weak());
                        ui.add(egui::Slider::new(&mut t.height, 45.0..=500.0).show_value(false));
                        if i > 0 && ui.small_button("Up").clicked() {
                            swap_pair = Some((i, i - 1));
                        }
                        if i + 1 < count && ui.small_button("Dn").clicked() {
                            swap_pair = Some((i, i + 1));
                        }
                        if ui.small_button("X").clicked() {
                            remove_idx = Some(i);
                        }
                    });
                });
            }
        });

        if let Some((a, b)) = swap_pair {
            self.tracks.swap(a, b);
        }
        if let Some(idx) = remove_idx {
            self.tracks.remove(idx);
        }
    }

    fn draw_bookmarks_manager(&mut self, ui: &mut egui::Ui) {
        ui.horizontal(|ui| {
            ui.add(
                egui::TextEdit::singleline(&mut self.new_bookmark_name)
                    .desired_width(140.0)
                    .hint_text("ROI label..."),
            );
            if ui.small_button("+ Save").clicked() {
                let name = if self.new_bookmark_name.trim().is_empty() {
                    format!("ROI {}", self.bookmarks.len() + 1)
                } else {
                    self.new_bookmark_name.trim().to_string()
                };
                self.bookmarks.push(RegionBookmark {
                    name,
                    locus: self.viewport.locus.clone(),
                    description: String::new(),
                    color: [234, 179, 8],
                });
                self.new_bookmark_name.clear();
            }
        });
        ui.separator();

        let mut goto_loc: Option<GenomicLocus> = None;
        let mut del_idx: Option<usize> = None;

        ScrollArea::vertical().show(ui, |ui| {
            for (i, bm) in self.bookmarks.iter().enumerate() {
                ui.group(|ui| {
                    ui.horizontal(|ui| {
                        if ui.link(RichText::new(&bm.name).strong().small()).clicked() {
                            goto_loc = Some(bm.locus.clone());
                        }
                        ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                            if ui.small_button("X").clicked() {
                                del_idx = Some(i);
                            }
                        });
                    });
                    ui.label(
                        RichText::new(format!(
                            "{}:{}-{}",
                            bm.locus.chrom,
                            format_bp_number(bm.locus.start),
                            format_bp_number(bm.locus.end)
                        ))
                        .monospace()
                        .small()
                        .weak(),
                    );
                    if !bm.description.is_empty() {
                        ui.label(RichText::new(&bm.description).small());
                    }
                });
            }
        });

        if let Some(loc) = goto_loc {
            self.navigate_to(loc);
        }
        if let Some(idx) = del_idx {
            self.bookmarks.remove(idx);
        }
    }
}

fn setup_fonts(ctx: &egui::Context) {
    let mut fonts = egui::FontDefinitions::default();
    // Register optional macOS/system fallback fonts so CJK filenames & Unicode symbols never render as tofu boxes
    let candidates = [
        (
            "sys_unicode",
            "/System/Library/Fonts/Supplemental/Arial Unicode.ttf",
        ),
        ("sys_pingfang", "/System/Library/Fonts/PingFang.ttc"),
        ("sys_heiti", "/System/Library/Fonts/STHeiti Light.ttc"),
        ("sys_symbols", "/System/Library/Fonts/Apple Symbols.ttf"),
    ];
    let mut loaded_any = false;
    for (name, path) in candidates {
        if let Ok(bytes) = std::fs::read(path) {
            fonts
                .font_data
                .insert(name.to_owned(), egui::FontData::from_owned(bytes).into());
            fonts
                .families
                .entry(egui::FontFamily::Proportional)
                .or_default()
                .push(name.to_owned());
            fonts
                .families
                .entry(egui::FontFamily::Monospace)
                .or_default()
                .push(name.to_owned());
            loaded_any = true;
            if name == "sys_pingfang" {
                break;
            }
        }
    }
    if loaded_any {
        ctx.set_fonts(fonts);
    }
}

fn apply_egui_theme(ctx: &egui::Context, mode: ThemeMode) {
    match mode {
        ThemeMode::Light => ctx.set_visuals(egui::Visuals::light()),
        ThemeMode::Dark => ctx.set_visuals(egui::Visuals::dark()),
    }
}

fn default_demo_bookmarks() -> Vec<RegionBookmark> {
    vec![
        RegionBookmark {
            name: "TP53 Exon5 SNP (rs28934576)".into(),
            locus: GenomicLocus::new("chr17", 4330, 4445),
            description: "Heterozygous somatic SNV + 3bp inframe deletion".into(),
            color: [234, 179, 8],
        },
        RegionBookmark {
            name: "TP53 Exon6 SNP & 4bp INS".into(),
            locus: GenomicLocus::new("chr17", 5610, 5750),
            description: "Homozygous SNP rs1042522 + novel 4bp insertion".into(),
            color: [234, 179, 8],
        },
        RegionBookmark {
            name: "Full TP53 Locus + Sashimi".into(),
            locus: GenomicLocus::new("chr17", 2300, 8000),
            description: "Overview of TP53-201, TP53-202, and exon-skipping junctions".into(),
            color: [59, 130, 246],
        },
    ]
}
