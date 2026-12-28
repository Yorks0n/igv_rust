//! Lightweight BLAT-like sequence alignment panel & interactive in-viewport hit strip.
//!
//! Designed specifically for multi-locus alignment inspection:
//! - Collapsible query bar + chromosome hit-distribution pills + quick filters.
//! - Virtualized hit table (`ScrollArea::show_rows`) that stays O(visible rows) for 1,000+ hits.
//! - Color-coded query coverage minimap & lazily cached pairwise alignment viewer.
//! - Zero-flicker locus switching paired with `Loader`'s LRU cache & adjacent-hit prefetching.

use egui::text::{LayoutJob, TextFormat};
use egui::{Align, Align2, Color32, FontId, Key, Layout, Pos2, Rect, RichText, ScrollArea, Sense, Stroke, Ui, Vec2};
use std::collections::HashMap;

use crate::core::blat::{
    BlatHit, BlatJobHandle, BlatOptions, BlatSearchResult, BlatSensitivity, PairwiseAlignment,
    SearchScope, SearchStrand, build_pairwise_alignment,
};
use crate::core::color::{IgvPalette, ThemeMode};
use crate::core::genome::ReferenceGenome;
use crate::core::locus::{GenomicLocus, Viewport, format_bp_number, format_span};
use crate::formats::alignment::CigarOp;
use crate::formats::annotation::Strand;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HitSortBy {
    Score,
    Identity,
    Coverage,
    Position,
    Span,
}

impl HitSortBy {
    pub fn label(self) -> &'static str {
        match self {
            Self::Score => "Score",
            Self::Identity => "Identity %",
            Self::Coverage => "Query Cov %",
            Self::Position => "Position",
            Self::Span => "Span",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HitZoomMode {
    FitWithPad,
    Tight50,
    Context250,
    KeepSpan,
}

impl HitZoomMode {
    pub fn label(self) -> &'static str {
        match self {
            Self::FitWithPad => "Fit (±20%)",
            Self::Tight50 => "Tight (±50bp)",
            Self::Context250 => "Context (±250bp)",
            Self::KeepSpan => "Keep Zoom",
        }
    }
}

/// Marker passed to `draw_ideogram` so every BLAT hit on the active chromosome is visible
/// along the whole-chromosome bar.
#[derive(Debug, Clone, Copy)]
pub struct BlatIdeogramMarker {
    pub start: u64,
    pub end: u64,
    pub is_selected: bool,
    pub is_minus: bool,
}

pub enum BlatPanelAction {
    None,
    RunSearch,
    CancelSearch,
    JumpToHit {
        hit_id: usize,
        locus: GenomicLocus,
    },
    PrefetchRequested,
    AddRoi {
        name: String,
        locus: GenomicLocus,
        description: String,
    },
    PinAsTrack,
    CopyText {
        text: String,
        label: String,
    },
    UseViewportSequence,
}

pub struct BlatPanelState {
    pub open: bool,
    pub focus_query_input: bool,
    pub query_collapsed: bool,
    pub query_text: String,
    pub opts: BlatOptions,
    pub running: Option<BlatJobHandle>,
    pub result: Option<BlatSearchResult>,
    pub error_msg: Option<String>,
    pub selected_hit_id: Option<usize>,
    pub scroll_to_selected: bool,

    // Multi-hit display / filtering / switching controls
    pub sort_by: HitSortBy,
    pub chrom_filter: Option<String>,
    pub strand_filter: Option<Strand>,
    pub exact_only: bool,
    pub show_on_canvas: bool,
    pub zoom_mode: HitZoomMode,

    // Cached derived state (recomputed only when result or filter/sort changes)
    filtered_indices: Vec<usize>,
    chrom_counts: Vec<(String, usize)>,
    pairwise_cache: Option<(usize, Result<PairwiseAlignment, String>)>,
}

impl Default for BlatPanelState {
    fn default() -> Self {
        Self {
            open: false,
            focus_query_input: false,
            query_collapsed: false,
            query_text: String::new(),
            opts: BlatOptions::default(),
            running: None,
            result: None,
            error_msg: None,
            selected_hit_id: None,
            scroll_to_selected: false,
            sort_by: HitSortBy::Score,
            chrom_filter: None,
            strand_filter: None,
            exact_only: false,
            show_on_canvas: true,
            zoom_mode: HitZoomMode::FitWithPad,
            filtered_indices: Vec::new(),
            chrom_counts: Vec::new(),
            pairwise_cache: None,
        }
    }
}

impl BlatPanelState {
    pub fn is_running(&self) -> bool {
        self.running.is_some()
    }

    pub fn hit_count(&self) -> usize {
        self.result.as_ref().map_or(0, |r| r.hits.len())
    }

    pub fn filtered_len(&self) -> usize {
        self.filtered_indices.len()
    }

    pub fn has_hits(&self) -> bool {
        self.hit_count() > 0
    }

    /// Clear previous search results (e.g., when a new reference genome is loaded).
    pub fn reset_for_new_genome(&mut self) {
        if let Some(job) = self.running.take() {
            job.cancel();
        }
        self.result = None;
        self.error_msg = None;
        self.selected_hit_id = None;
        self.chrom_filter = None;
        self.filtered_indices.clear();
        self.chrom_counts.clear();
        self.pairwise_cache = None;
    }

    /// Pre-fill query text (e.g. from Inspector's "BLAT Seq" button) and open the panel.
    pub fn open_with_query(&mut self, query: String) {
        self.query_text = query;
        self.open = true;
        self.query_collapsed = false;
        self.focus_query_input = false;
        self.error_msg = None;
    }

    /// Install a finished search result and rebuild chromosome counts + filtered index list.
    pub fn set_result(&mut self, res: BlatSearchResult) {
        self.error_msg = None;
        let has_hits = !res.hits.is_empty();
        self.chrom_filter = None;
        self.strand_filter = None;
        self.exact_only = false;
        self.pairwise_cache = None;

        // Compute chromosome distribution pills (sorted by count desc, then chrom name)
        let mut counts: HashMap<String, usize> = HashMap::new();
        for h in &res.hits {
            *counts.entry(h.chrom.clone()).or_insert(0) += 1;
        }
        let mut cc: Vec<(String, usize)> = counts.into_iter().collect();
        cc.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
        self.chrom_counts = cc;

        self.result = Some(res);
        self.rebuild_filtered_indices();

        if has_hits {
            self.query_collapsed = true;
            self.selected_hit_id = self
                .filtered_indices
                .first()
                .and_then(|&idx| self.result.as_ref().map(|r| r.hits[idx].id));
            self.scroll_to_selected = true;
        } else {
            self.selected_hit_id = None;
            self.query_collapsed = false;
        }
    }

    pub fn rebuild_filtered_indices(&mut self) {
        self.filtered_indices.clear();
        let Some(ref res) = self.result else {
            return;
        };
        for (i, h) in res.hits.iter().enumerate() {
            if let Some(ref cf) = self.chrom_filter {
                if &h.chrom != cf {
                    continue;
                }
            }
            if let Some(sf) = self.strand_filter {
                if h.strand != sf {
                    continue;
                }
            }
            if self.exact_only && !h.is_exact() {
                continue;
            }
            self.filtered_indices.push(i);
        }

        let hits = &res.hits;
        match self.sort_by {
            HitSortBy::Score => {
                self.filtered_indices.sort_by(|&a, &b| {
                    hits[b]
                        .score
                        .cmp(&hits[a].score)
                        .then_with(|| {
                            hits[b]
                                .identity_pct
                                .partial_cmp(&hits[a].identity_pct)
                                .unwrap_or(std::cmp::Ordering::Equal)
                        })
                        .then_with(|| hits[a].id.cmp(&hits[b].id))
                });
            }
            HitSortBy::Identity => {
                self.filtered_indices.sort_by(|&a, &b| {
                    hits[b]
                        .identity_pct
                        .partial_cmp(&hits[a].identity_pct)
                        .unwrap_or(std::cmp::Ordering::Equal)
                        .then_with(|| hits[b].score.cmp(&hits[a].score))
                });
            }
            HitSortBy::Coverage => {
                self.filtered_indices.sort_by(|&a, &b| {
                    hits[b]
                        .query_cov_pct
                        .partial_cmp(&hits[a].query_cov_pct)
                        .unwrap_or(std::cmp::Ordering::Equal)
                        .then_with(|| hits[b].score.cmp(&hits[a].score))
                });
            }
            HitSortBy::Position => {
                self.filtered_indices.sort_by(|&a, &b| {
                    hits[a]
                        .chrom
                        .cmp(&hits[b].chrom)
                        .then_with(|| hits[a].start.cmp(&hits[b].start))
                });
            }
            HitSortBy::Span => {
                self.filtered_indices.sort_by(|&a, &b| {
                    hits[b]
                        .genomic_span()
                        .cmp(&hits[a].genomic_span())
                        .then_with(|| hits[b].score.cmp(&hits[a].score))
                });
            }
        }
    }

    pub fn filtered_hits(&self) -> Vec<&BlatHit> {
        let Some(ref res) = self.result else {
            return Vec::new();
        };
        self.filtered_indices
            .iter()
            .filter_map(|&idx| res.hits.get(idx))
            .collect()
    }

    pub fn selected_filtered_pos(&self) -> Option<usize> {
        let sel_id = self.selected_hit_id?;
        let res = self.result.as_ref()?;
        self.filtered_indices
            .iter()
            .position(|&idx| res.hits[idx].id == sel_id)
    }

    pub fn selected_hit(&self) -> Option<&BlatHit> {
        let sel_id = self.selected_hit_id?;
        let res = self.result.as_ref()?;
        res.hits.iter().find(|h| h.id == sel_id)
    }

    /// Compute the target viewport locus for a hit according to the user's `HitZoomMode`.
    pub fn target_locus_for_hit(
        &self,
        hit: &BlatHit,
        genome: &ReferenceGenome,
        current_span: u64,
    ) -> GenomicLocus {
        let chr_len = genome
            .chrom_length(&hit.chrom)
            .unwrap_or(hit.end.max(10_000));
        let span = hit.genomic_span();
        let mut loc = match self.zoom_mode {
            HitZoomMode::FitWithPad => {
                let pad = (span / 5).max(40);
                GenomicLocus::new(
                    hit.chrom.clone(),
                    hit.start.saturating_sub(pad).max(1),
                    hit.end.saturating_add(pad),
                )
            }
            HitZoomMode::Tight50 => {
                let pad = 50u64;
                GenomicLocus::new(
                    hit.chrom.clone(),
                    hit.start.saturating_sub(pad).max(1),
                    hit.end.saturating_add(pad),
                )
            }
            HitZoomMode::Context250 => {
                let pad = 250u64;
                GenomicLocus::new(
                    hit.chrom.clone(),
                    hit.start.saturating_sub(pad).max(1),
                    hit.end.saturating_add(pad),
                )
            }
            HitZoomMode::KeepSpan => {
                let keep = current_span.max(span + 20);
                let center = hit.start + span / 2;
                let half = keep / 2;
                GenomicLocus::new(
                    hit.chrom.clone(),
                    center.saturating_sub(half).max(1),
                    center.saturating_add(keep.saturating_sub(half).saturating_sub(1)),
                )
            }
        };
        loc.clamp(chr_len);
        loc
    }

    /// Return up to 4 neighboring hit loci (Next, Prev, Next+1, Prev-1) for low-priority prefetching.
    pub fn adjacent_prefetch_loci(
        &self,
        genome: &ReferenceGenome,
        current_span: u64,
    ) -> Vec<GenomicLocus> {
        let Some(ref res) = self.result else {
            return Vec::new();
        };
        let n = self.filtered_indices.len();
        if n == 0 {
            return Vec::new();
        }
        let mut order = Vec::with_capacity(4);
        if let Some(pos) = self.selected_filtered_pos() {
            if pos + 1 < n {
                order.push(pos + 1);
            }
            if pos > 0 {
                order.push(pos - 1);
            }
            if pos + 2 < n {
                order.push(pos + 2);
            }
            if pos > 1 {
                order.push(pos - 2);
            }
        } else {
            for p in 0..n.min(3) {
                order.push(p);
            }
        }
        order
            .into_iter()
            .filter_map(|p| res.hits.get(self.filtered_indices[p]))
            .map(|h| self.target_locus_for_hit(h, genome, current_span))
            .collect()
    }

    /// Step selection forward (`+1`) or backward (`-1`) with wrap-around, returning `(hit_id, target_locus)`.
    pub fn step_hit(
        &mut self,
        delta: isize,
        genome: &ReferenceGenome,
        current_span: u64,
    ) -> Option<(usize, GenomicLocus)> {
        let res = self.result.as_ref()?;
        let n = self.filtered_indices.len();
        if n == 0 {
            return None;
        }
        let next_pos = match self.selected_filtered_pos() {
            Some(p) => ((p as isize + delta).rem_euclid(n as isize)) as usize,
            None => {
                if delta >= 0 {
                    0
                } else {
                    n - 1
                }
            }
        };
        let hit = &res.hits[self.filtered_indices[next_pos]];
        let id = hit.id;
        let loc = self.target_locus_for_hit(hit, genome, current_span);
        self.selected_hit_id = Some(id);
        self.scroll_to_selected = true;
        Some((id, loc))
    }

    /// Collect ideogram hit markers for the currently displayed chromosome.
    pub fn ideogram_markers_for(&self, chrom: &str) -> Vec<BlatIdeogramMarker> {
        if !self.show_on_canvas {
            return Vec::new();
        }
        let Some(ref res) = self.result else {
            return Vec::new();
        };
        let sel_id = self.selected_hit_id;
        self.filtered_indices
            .iter()
            .filter_map(|&idx| res.hits.get(idx))
            .filter(|h| h.chrom == chrom)
            .map(|h| BlatIdeogramMarker {
                start: h.start,
                end: h.end,
                is_selected: Some(h.id) == sel_id,
                is_minus: h.strand == Strand::Minus,
            })
            .collect()
    }

    fn ensure_pairwise<'a>(
        &'a mut self,
        genome: &ReferenceGenome,
        hit_id: usize,
    ) -> Option<&'a Result<PairwiseAlignment, String>> {
        let need_build = self
            .pairwise_cache
            .as_ref()
            .is_none_or(|(cached_id, _)| *cached_id != hit_id);
        if need_build {
            let res = self.result.as_ref()?;
            let hit = res.hits.iter().find(|h| h.id == hit_id)?;
            let qseq = &res.queries.get(hit.query_index)?.seq;
            let built = build_pairwise_alignment(genome, hit, qseq, 56).map_err(|e| format!("{e:#}"));
            self.pairwise_cache = Some((hit_id, built));
        }
        self.pairwise_cache.as_ref().map(|(_, r)| r)
    }
}

/// Draw the dockable bottom BLAT sequence search & multi-hit results panel.
#[allow(clippy::too_many_arguments)]
pub fn draw_blat_panel<F>(
    ui: &mut Ui,
    state: &mut BlatPanelState,
    genome: &ReferenceGenome,
    viewport: &Viewport,
    has_ref_seq_in_view: bool,
    theme: ThemeMode,
    palette: &IgvPalette,
    is_locus_cached: F,
) -> BlatPanelAction
where
    F: Fn(&GenomicLocus) -> bool,
{
    let mut action = BlatPanelAction::None;
    let cur_span = viewport.locus.len();

    // 1. Compact Header & Quick Hit Stepper Bar
    ui.horizontal(|ui| {
        ui.label(RichText::new("Sequence Alignment (BLAT)").strong());

        if state.result.is_some() {
            let toggle_lbl = if state.query_collapsed {
                "Edit Query"
            } else {
                "Hide Query"
            };
            if ui.small_button(toggle_lbl).clicked() {
                state.query_collapsed = !state.query_collapsed;
            }
        }

        if let Some(ref res) = state.result {
            ui.separator();
            let shown = state.filtered_indices.len();
            let total = res.hits.len();
            let trunc = if res.truncated_hits { "+" } else { "" };
            let summary = if shown == total {
                format!(
                    "{total}{trunc} hit{} · {} chrom{} · {:.1} ms",
                    if total == 1 { "" } else { "s" },
                    state.chrom_counts.len(),
                    if state.chrom_counts.len() == 1 { "" } else { "s" },
                    res.elapsed_ms
                )
            } else {
                format!("{shown}/{total}{trunc} hits shown · {:.1} ms", res.elapsed_ms)
            };
            ui.label(RichText::new(summary).small().weak());

            if shown > 0 {
                ui.separator();
                if ui
                    .small_button("◀ Prev")
                    .on_hover_text("Previous hit (Shift+F3)")
                    .clicked()
                {
                    if let Some((hit_id, locus)) = state.step_hit(-1, genome, cur_span) {
                        action = BlatPanelAction::JumpToHit { hit_id, locus };
                    }
                }
                let pos_lbl = match state.selected_filtered_pos() {
                    Some(p) => format!("{} / {}", p + 1, shown),
                    None => format!("- / {}", shown),
                };
                ui.label(RichText::new(pos_lbl).monospace().small().strong());
                if ui
                    .small_button("Next ▶")
                    .on_hover_text("Next hit (F3)")
                    .clicked()
                {
                    if let Some((hit_id, locus)) = state.step_hit(1, genome, cur_span) {
                        action = BlatPanelAction::JumpToHit { hit_id, locus };
                    }
                }
            }
        }

        ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
            if ui.small_button("X").on_hover_text("Close BLAT panel").clicked() {
                state.open = false;
            }
            if state.has_hits() {
                if ui
                    .small_button("Pin Track")
                    .on_hover_text("Convert current hits into a permanent Annotation track (exportable to SVG/PNG)")
                    .clicked()
                {
                    action = BlatPanelAction::PinAsTrack;
                }
                ui.checkbox(&mut state.show_on_canvas, "Canvas");
                let prev_zoom = state.zoom_mode;
                egui::ComboBox::from_id_salt("blat_zoom_mode")
                    .selected_text(state.zoom_mode.label())
                    .width(105.0)
                    .show_ui(ui, |ui| {
                        for zm in [
                            HitZoomMode::FitWithPad,
                            HitZoomMode::Tight50,
                            HitZoomMode::Context250,
                            HitZoomMode::KeepSpan,
                        ] {
                            ui.selectable_value(&mut state.zoom_mode, zm, zm.label());
                        }
                    });
                if state.zoom_mode != prev_zoom {
                    if let Some(hit) = state.selected_hit().cloned() {
                        let locus = state.target_locus_for_hit(&hit, genome, cur_span);
                        action = BlatPanelAction::JumpToHit {
                            hit_id: hit.id,
                            locus,
                        };
                    } else {
                        action = BlatPanelAction::PrefetchRequested;
                    }
                }
            }
        });
    });

    // 2. Collapsible Query Input & Alignment Options
    if !state.query_collapsed || state.result.is_none() {
        ui.add_space(3.0);
        ui.horizontal_top(|ui| {
            let input_w = (ui.available_width() - 360.0).max(260.0);
            ui.vertical(|ui| {
                let te = ui.add(
                    egui::TextEdit::multiline(&mut state.query_text)
                        .font(egui::TextStyle::Monospace)
                        .desired_width(input_w)
                        .desired_rows(3)
                        .hint_text("Paste DNA/RNA sequence or multi-FASTA (>primer1 ...), min 8 bp. Cmd/Ctrl+Enter to align..."),
                );
                if state.focus_query_input {
                    te.request_focus();
                    state.focus_query_input = false;
                }
                if te.has_focus()
                    && ui.input(|i| (i.modifiers.command || i.modifiers.ctrl) && i.key_pressed(Key::Enter))
                    && !state.is_running()
                {
                    action = BlatPanelAction::RunSearch;
                }

                // Live sequence stats + quick actions
                ui.horizontal(|ui| {
                    let (bp_count, gc_pct) = quick_seq_stats(&state.query_text);
                    let stats = if bp_count > 0 {
                        format!("{bp_count} bp · GC {gc_pct:.1}%")
                    } else {
                        "0 bp".into()
                    };
                    ui.label(RichText::new(stats).small().weak().monospace());
                    if ui
                        .add_enabled(
                            has_ref_seq_in_view,
                            egui::Button::new(RichText::new("Use Viewport Seq").small()),
                        )
                        .on_hover_text("Copy visible reference sequence into query box")
                        .clicked()
                    {
                        action = BlatPanelAction::UseViewportSequence;
                    }
                    if !state.query_text.is_empty() && ui.small_button("Clear").clicked() {
                        state.query_text.clear();
                        state.error_msg = None;
                    }
                });
            });

            ui.add_space(6.0);

            // Right-side compact parameter grid & Align button
            ui.vertical(|ui| {
                ui.horizontal(|ui| {
                    ui.label(RichText::new("Scope:").small().weak());
                    egui::ComboBox::from_id_salt("blat_scope")
                        .selected_text(state.opts.scope.label())
                        .width(105.0)
                        .show_ui(ui, |ui| {
                            for sc in [
                                SearchScope::AllChromosomes,
                                SearchScope::CurrentChromosome,
                                SearchScope::CurrentViewportFlanked,
                            ] {
                                ui.selectable_value(&mut state.opts.scope, sc, sc.label());
                            }
                        });

                    ui.label(RichText::new("Strand:").small().weak());
                    egui::ComboBox::from_id_salt("blat_strand")
                        .selected_text(state.opts.strand.label())
                        .width(86.0)
                        .show_ui(ui, |ui| {
                            for st in [SearchStrand::Both, SearchStrand::Plus, SearchStrand::Minus] {
                                ui.selectable_value(&mut state.opts.strand, st, st.label());
                            }
                        });
                });

                ui.horizontal(|ui| {
                    ui.label(RichText::new("Mode:").small().weak());
                    egui::ComboBox::from_id_salt("blat_sens")
                        .selected_text(state.opts.sensitivity.label())
                        .width(82.0)
                        .show_ui(ui, |ui| {
                            for s in [
                                BlatSensitivity::Fast,
                                BlatSensitivity::Balanced,
                                BlatSensitivity::Sensitive,
                            ] {
                                ui.selectable_value(&mut state.opts.sensitivity, s, s.label());
                            }
                        });

                    ui.label(RichText::new("Id≥").small().weak());
                    ui.add(
                        egui::DragValue::new(&mut state.opts.min_identity_pct)
                            .range(50.0..=100.0)
                            .speed(1.0)
                            .suffix("%"),
                    );
                    ui.label(RichText::new("Cov≥").small().weak());
                    ui.add(
                        egui::DragValue::new(&mut state.opts.min_query_cov_pct)
                            .range(20.0..=100.0)
                            .speed(1.0)
                            .suffix("%"),
                    );
                });

                ui.horizontal(|ui| {
                    let mut allow_splice = state.opts.max_intron > 0;
                    if ui
                        .checkbox(&mut allow_splice, "Splice (cDNA)")
                        .on_hover_text("Chain multi-exon blocks across introns (up to 250 kb)")
                        .changed()
                    {
                        state.opts.max_intron = if allow_splice { 250_000 } else { 0 };
                    }
                    ui.add_space(6.0);
                    if state.is_running() {
                        if ui.button("Cancel").clicked() {
                            action = BlatPanelAction::CancelSearch;
                        }
                    } else {
                        let can_run = genome.has_sequence() && !state.query_text.trim().is_empty();
                        if ui
                            .add_enabled(
                                can_run,
                                egui::Button::new(RichText::new("Align / BLAT").strong()),
                            )
                            .clicked()
                        {
                            action = BlatPanelAction::RunSearch;
                        }
                    }
                });
            });
        });
    }

    // Progress bar / Error banner
    if let Some(ref job) = state.running {
        ui.add_space(2.0);
        ui.horizontal(|ui| {
            ui.spinner();
            if let Some(ref p) = job.latest_progress {
                let frac = if p.total_bp > 0 {
                    (p.scanned_bp as f32 / p.total_bp as f32).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                ui.add(
                    egui::ProgressBar::new(frac)
                        .desired_width(220.0)
                        .text(format!(
                            "{}/{} chroms · {} hits",
                            p.scanned_chroms, p.total_chroms, p.hits_so_far
                        )),
                );
                ui.label(
                    RichText::new(format!("Scanning {}...", p.current_chrom))
                        .small()
                        .weak(),
                );
            } else {
                ui.label(RichText::new("Indexing query k-mers...").small().weak());
            }
        });
    }
    if let Some(ref err) = state.error_msg {
        ui.label(RichText::new(err).color(Color32::from_rgb(220, 60, 60)).small());
    }

    // 3. Multi-hit Results Area (Left: Filter Pills + Virtualized Table | Right: Alignment Detail)
    if state.result.is_some() {
        ui.separator();

        // Filter & Chromosome distribution strip
        let mut filter_changed = false;
        ui.horizontal_wrapped(|ui| {
            // Chromosome distribution pills (essential for multi-locus awareness!)
            if state.chrom_counts.len() > 1 {
                let total_n = state.hit_count();
                if ui
                    .selectable_label(state.chrom_filter.is_none(), format!("All ({total_n})"))
                    .clicked()
                {
                    state.chrom_filter = None;
                    filter_changed = true;
                }
                for (cname, cnt) in state.chrom_counts.clone().iter().take(10) {
                    let active = state.chrom_filter.as_deref() == Some(cname.as_str());
                    if ui
                        .selectable_label(active, format!("{cname} ({cnt})"))
                        .clicked()
                    {
                        state.chrom_filter = if active { None } else { Some(cname.clone()) };
                        filter_changed = true;
                    }
                }
                if state.chrom_counts.len() > 10 {
                    ui.label(
                        RichText::new(format!("+{} more", state.chrom_counts.len() - 10))
                            .small()
                            .weak(),
                    );
                }
                ui.separator();
            }

            // Strand quick filter
            for (lbl, target) in [
                ("All ±", None),
                ("+", Some(Strand::Plus)),
                ("-", Some(Strand::Minus)),
            ] {
                if ui
                    .selectable_label(state.strand_filter == target, lbl)
                    .clicked()
                {
                    state.strand_filter = target;
                    filter_changed = true;
                }
            }

            ui.separator();
            if ui
                .checkbox(&mut state.exact_only, "Exact 100%")
                .changed()
            {
                filter_changed = true;
            }

            ui.separator();
            ui.label(RichText::new("Sort:").small().weak());
            let prev_sort = state.sort_by;
            egui::ComboBox::from_id_salt("blat_sort_by")
                .selected_text(state.sort_by.label())
                .width(90.0)
                .show_ui(ui, |ui| {
                    for s in [
                        HitSortBy::Score,
                        HitSortBy::Identity,
                        HitSortBy::Coverage,
                        HitSortBy::Position,
                        HitSortBy::Span,
                    ] {
                        ui.selectable_value(&mut state.sort_by, s, s.label());
                    }
                });
            if state.sort_by != prev_sort {
                filter_changed = true;
            }
        });

        if filter_changed {
            state.rebuild_filtered_indices();
            if matches!(action, BlatPanelAction::None) {
                action = BlatPanelAction::PrefetchRequested;
            }
        }

        // Keyboard Up/Down stepping when panel is open and no text input is focused
        if !ui.ctx().wants_keyboard_input() && !state.filtered_indices.is_empty() {
            let step = ui.input(|i| {
                if i.key_pressed(Key::ArrowDown) {
                    1isize
                } else if i.key_pressed(Key::ArrowUp) {
                    -1isize
                } else {
                    0isize
                }
            });
            if step != 0 {
                if let Some((hit_id, locus)) = state.step_hit(step, genome, cur_span) {
                    action = BlatPanelAction::JumpToHit { hit_id, locus };
                }
            }
        }

        if state.filtered_indices.is_empty() {
            ui.add_space(8.0);
            ui.label(
                RichText::new("No alignment hits match the current query/filters. Try lowering Min Identity/Coverage or switching to Sensitive mode.")
                    .weak()
                    .italics(),
            );
            return action;
        }

        let avail = ui.available_size();
        let detail_w = (avail.x * 0.42).clamp(300.0, 560.0);
        let table_w = (avail.x - detail_w - 10.0).max(320.0);
        let body_h = avail.y.max(100.0);

        ui.horizontal_top(|ui| {
            // LEFT: Virtualized Multi-Hit Table
            ui.allocate_ui_with_layout(
                Vec2::new(table_w, body_h),
                Layout::top_down(Align::LEFT),
                |ui| {
                    let multi_query = state
                        .result
                        .as_ref()
                        .is_some_and(|r| r.queries.len() > 1);

                    // Compact header row
                    ui.horizontal(|ui| {
                        ui.spacing_mut().item_spacing.x = 6.0;
                        col_hdr(ui, "#", 30.0);
                        if multi_query {
                            col_hdr(ui, "Query", 74.0);
                        }
                        col_hdr(ui, "Locus", 172.0);
                        col_hdr(ui, "Str", 24.0);
                        col_hdr(ui, "Score", 44.0);
                        col_hdr(ui, "Identity", 58.0);
                        col_hdr(ui, "Q.Cov", 48.0);
                        col_hdr(ui, "Span / Blks", 88.0);
                        col_hdr(ui, "Edits", 70.0);
                    });
                    ui.separator();

                    let row_h = 21.0;
                    let total_rows = state.filtered_indices.len();
                    let sel_id = state.selected_hit_id;
                    let selected_row_idx = state.selected_filtered_pos();
                    let scroll_to = state.scroll_to_selected.then_some(selected_row_idx).flatten();
                    state.scroll_to_selected = false;

                    let mut clicked_hit: Option<(usize, GenomicLocus)> = None;
                    let mut roi_hit: Option<(String, GenomicLocus, String)> = None;

                    let mut scroll = ScrollArea::vertical()
                        .id_salt("blat_hits_table")
                        .auto_shrink([false, false]);
                    if let Some(target_row) = scroll_to {
                        let target_y = target_row as f32 * (row_h + 2.0);
                        scroll = scroll.vertical_scroll_offset((target_y - body_h * 0.35).max(0.0));
                    }

                    scroll.show_rows(ui, row_h, total_rows, |ui, row_range| {
                        let Some(ref res) = state.result else {
                            return;
                        };
                        for row_idx in row_range {
                            let hit = &res.hits[state.filtered_indices[row_idx]];
                            let is_selected = sel_id == Some(hit.id);
                            let target_loc = state.target_locus_for_hit(hit, genome, cur_span);
                            let hot = is_locus_cached(&target_loc);

                            let (row_rect, row_resp) = ui.allocate_exact_size(
                                Vec2::new(ui.available_width(), row_h),
                                Sense::click(),
                            );

                            // Alternating / selected row background
                            let bg = if is_selected {
                                if theme == ThemeMode::Dark {
                                    Color32::from_rgba_unmultiplied(59, 130, 246, 70)
                                } else {
                                    Color32::from_rgba_unmultiplied(59, 130, 246, 36)
                                }
                            } else if row_resp.hovered() {
                                if theme == ThemeMode::Dark {
                                    Color32::from_rgba_unmultiplied(255, 255, 255, 14)
                                } else {
                                    Color32::from_rgba_unmultiplied(0, 0, 0, 10)
                                }
                            } else if row_idx % 2 == 1 {
                                palette.track_alt_bg
                            } else {
                                Color32::TRANSPARENT
                            };
                            if bg != Color32::TRANSPARENT {
                                ui.painter().rect_filled(row_rect, 2.0, bg);
                            }
                            if is_selected {
                                ui.painter().rect_filled(
                                    Rect::from_min_size(
                                        row_rect.left_top(),
                                        Vec2::new(3.0, row_h),
                                    ),
                                    0.0,
                                    Color32::from_rgb(59, 130, 246),
                                );
                            }

                            // Paint columns directly (super fast, zero widget overhead per cell!)
                            let p = ui.painter_at(row_rect);
                            let cy = row_rect.center().y;
                            let mut x = row_rect.left() + 6.0;
                            let mono = FontId::monospace(10.5);
                            let small = FontId::proportional(10.5);

                            // Rank + instant-cache dot
                            p.text(
                                Pos2::new(x, cy),
                                Align2::LEFT_CENTER,
                                format!("#{}", row_idx + 1),
                                mono.clone(),
                                if is_selected {
                                    palette.text_primary
                                } else {
                                    palette.text_muted
                                },
                            );
                            if hot {
                                p.circle_filled(
                                    Pos2::new(x + 25.0, cy),
                                    2.4,
                                    Color32::from_rgb(34, 197, 94),
                                );
                            }
                            x += 36.0;

                            if multi_query {
                                let qn = truncate_str(&hit.query_name, 10);
                                p.text(
                                    Pos2::new(x, cy),
                                    Align2::LEFT_CENTER,
                                    qn,
                                    small.clone(),
                                    palette.text_primary,
                                );
                                x += 80.0;
                            }

                            // Locus
                            let loc_str = format!(
                                "{}:{}-{}",
                                hit.chrom,
                                format_bp_number(hit.start),
                                format_bp_number(hit.end)
                            );
                            p.text(
                                Pos2::new(x, cy),
                                Align2::LEFT_CENTER,
                                truncate_str(&loc_str, 24),
                                mono.clone(),
                                palette.text_primary,
                            );
                            x += 178.0;

                            // Strand badge
                            let (s_col, s_txt) = match hit.strand {
                                Strand::Plus => (Color32::from_rgb(16, 163, 127), "+"),
                                Strand::Minus => (Color32::from_rgb(59, 130, 246), "-"),
                                Strand::Unknown => (palette.text_muted, "."),
                            };
                            p.text(
                                Pos2::new(x + 6.0, cy),
                                Align2::CENTER_CENTER,
                                s_txt,
                                FontId::monospace(11.5),
                                s_col,
                            );
                            x += 30.0;

                            // Score
                            p.text(
                                Pos2::new(x, cy),
                                Align2::LEFT_CENTER,
                                hit.score.to_string(),
                                mono.clone(),
                                palette.text_primary,
                            );
                            x += 50.0;

                            // Identity % color-coded
                            let id_col = if hit.identity_pct >= 98.0 {
                                Color32::from_rgb(22, 163, 74)
                            } else if hit.identity_pct >= 88.0 {
                                Color32::from_rgb(217, 119, 6)
                            } else {
                                Color32::from_rgb(220, 38, 38)
                            };
                            p.text(
                                Pos2::new(x, cy),
                                Align2::LEFT_CENTER,
                                format!("{:.1}%", hit.identity_pct),
                                mono.clone(),
                                id_col,
                            );
                            x += 64.0;

                            // Query coverage %
                            p.text(
                                Pos2::new(x, cy),
                                Align2::LEFT_CENTER,
                                format!("{:.0}%", hit.query_cov_pct),
                                mono.clone(),
                                palette.text_primary,
                            );
                            x += 54.0;

                            // Span / Blocks
                            let span_txt = if hit.blocks.len() > 1 {
                                format!("{}b · {}", hit.blocks.len(), format_span(hit.genomic_span()))
                            } else {
                                format_span(hit.genomic_span())
                            };
                            p.text(
                                Pos2::new(x, cy),
                                Align2::LEFT_CENTER,
                                span_txt,
                                small.clone(),
                                palette.text_muted,
                            );
                            x += 94.0;

                            // Edits summary
                            let edits_txt = format_edits(hit);
                            p.text(
                                Pos2::new(x, cy),
                                Align2::LEFT_CENTER,
                                edits_txt,
                                mono,
                                if hit.is_exact() {
                                    Color32::from_rgb(22, 163, 74)
                                } else {
                                    palette.text_muted
                                },
                            );

                            if row_resp.clicked() {
                                clicked_hit = Some((hit.id, target_loc.clone()));
                            }
                            row_resp.context_menu(|ui| {
                                if ui.button("Jump to Hit").clicked() {
                                    clicked_hit = Some((hit.id, target_loc.clone()));
                                    ui.close_menu();
                                }
                                if ui.button("Add Hit as ROI / Bookmark").clicked() {
                                    roi_hit = Some((
                                        format!(
                                            "BLAT #{} {} ({:.1}%)",
                                            row_idx + 1,
                                            hit.query_name,
                                            hit.identity_pct
                                        ),
                                        hit.locus(),
                                        format!(
                                            "Score {} | Id {:.1}% | Cov {:.1}% | {}",
                                            hit.score,
                                            hit.identity_pct,
                                            hit.query_cov_pct,
                                            hit.cigar_string()
                                        ),
                                    ));
                                    ui.close_menu();
                                }
                            });
                        }
                    });

                    if let Some((hit_id, locus)) = clicked_hit {
                        state.selected_hit_id = Some(hit_id);
                        action = BlatPanelAction::JumpToHit { hit_id, locus };
                    } else if let Some((name, locus, description)) = roi_hit {
                        action = BlatPanelAction::AddRoi {
                            name,
                            locus,
                            description,
                        };
                    }
                },
            );

            ui.separator();

            // RIGHT: Selected Hit Query-Coverage Minimap & Pairwise Alignment Detail
            ui.allocate_ui_with_layout(
                Vec2::new(detail_w, body_h),
                Layout::top_down(Align::LEFT),
                |ui| {
                    let Some(hit) = state.selected_hit().cloned() else {
                        ui.label(
                            RichText::new("Select a hit on the left to inspect its pairwise alignment.")
                                .weak()
                                .italics(),
                        );
                        return;
                    };

                    // Hit title + quick actions
                    ui.horizontal(|ui| {
                        ui.label(
                            RichText::new(format!(
                                "{}:{}-{} ({})",
                                hit.chrom,
                                format_bp_number(hit.start),
                                format_bp_number(hit.end),
                                hit.strand_char()
                            ))
                            .monospace()
                            .strong()
                            .small(),
                        );
                        ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                            if ui.small_button("+ ROI").clicked() {
                                action = BlatPanelAction::AddRoi {
                                    name: format!(
                                        "BLAT {} ({:.1}%)",
                                        hit.query_name, hit.identity_pct
                                    ),
                                    locus: hit.locus(),
                                    description: format!(
                                        "Score {} | CIGAR {}",
                                        hit.score,
                                        hit.cigar_string()
                                    ),
                                };
                            }
                            if ui.small_button("Zoom").clicked() {
                                let locus = state.target_locus_for_hit(&hit, genome, cur_span);
                                action = BlatPanelAction::JumpToHit {
                                    hit_id: hit.id,
                                    locus,
                                };
                            }
                        });
                    });

                    // Query coverage minimap bar
                    draw_query_minimap(ui, &hit, palette);

                    ui.horizontal_wrapped(|ui| {
                        ui.label(
                            RichText::new(format!(
                                "Query {}-{}/{} bp · Id {:.1}% · Cov {:.1}% · CIGAR {}",
                                hit.q_start,
                                hit.q_end,
                                hit.query_len,
                                hit.identity_pct,
                                hit.query_cov_pct,
                                truncate_str(&hit.cigar_string(), 32)
                            ))
                            .small()
                            .weak()
                            .monospace(),
                        );
                    });

                    // Lazily computed pairwise alignment view
                    let pw_clone = state.ensure_pairwise(genome, hit.id).cloned();
                    match pw_clone {
                        Some(Ok(pw)) => {
                            ui.horizontal(|ui| {
                                if ui.small_button("Copy Alignment").clicked() {
                                    action = BlatPanelAction::CopyText {
                                        text: pw.plain_text.clone(),
                                        label: "pairwise alignment".into(),
                                    };
                                }
                                if ui.small_button("Copy Ref Slice").clicked() {
                                    if let Ok(rseq) =
                                        genome.fetch_sequence(&hit.chrom, hit.start, hit.end)
                                    {
                                        action = BlatPanelAction::CopyText {
                                            text: String::from_utf8_lossy(&rseq).into_owned(),
                                            label: format!(
                                                "matched reference ({} bp)",
                                                rseq.len()
                                            ),
                                        };
                                    }
                                }
                            });

                            ScrollArea::vertical()
                                .id_salt("blat_pairwise_scroll")
                                .auto_shrink([false, false])
                                .show(ui, |ui| {
                                    let job = build_pairwise_layout_job(
                                        &pw,
                                        hit.strand_char(),
                                        palette,
                                        theme,
                                    );
                                    ui.label(job);
                                });
                        }
                        Some(Err(e)) => {
                            ui.label(
                                RichText::new(format!("Alignment preview error: {e}"))
                                    .color(Color32::from_rgb(220, 60, 60))
                                    .small(),
                            );
                        }
                        None => {}
                    }
                },
            );
        });
    }

    action
}

/// Draw a compact visual minimap showing which portion of the query sequence aligns,
/// including exon blocks, introns, and mismatch locations.
fn draw_query_minimap(ui: &mut Ui, hit: &BlatHit, palette: &IgvPalette) {
    let w = ui.available_width().max(120.0);
    let h = 14.0;
    let (rect, resp) = ui.allocate_exact_size(Vec2::new(w, h), Sense::hover());
    let painter = ui.painter_at(rect);

    let bg = if palette.mode == ThemeMode::Dark {
        Color32::from_rgb(36, 42, 54)
    } else {
        Color32::from_rgb(228, 233, 242)
    };
    painter.rect_filled(rect, 3.0, bg);

    let qlen = hit.query_len.max(1) as f32;
    let block_col = match hit.strand {
        Strand::Plus => Color32::from_rgb(16, 163, 127),
        Strand::Minus => Color32::from_rgb(59, 130, 246),
        Strand::Unknown => Color32::from_rgb(120, 130, 150),
    };

    // Draw aligned blocks mapped onto original 1..=query_len coordinates
    for blk in &hit.blocks {
        let (s1, e1) = if hit.strand == Strand::Minus {
            let s = hit.query_len.saturating_sub(blk.q_oriented_end) + 1;
            let e = hit.query_len.saturating_sub(blk.q_oriented_start) + 1;
            (s.min(e), s.max(e))
        } else {
            (blk.q_oriented_start, blk.q_oriented_end)
        };
        let x0 = rect.left() + ((s1.saturating_sub(1)) as f32 / qlen) * rect.width();
        let x1 = (rect.left() + (e1 as f32 / qlen) * rect.width()).max(x0 + 2.0);
        let r = Rect::from_min_max(
            Pos2::new(x0, rect.top() + 2.0),
            Pos2::new(x1, rect.bottom() - 2.0),
        );
        painter.rect_filled(r, 2.0, block_col);
    }

    // Draw subtle divider lines between blocks if spliced
    if hit.blocks.len() > 1 {
        for blk in hit.blocks.iter().skip(1) {
            let boundary = if hit.strand == Strand::Minus {
                hit.query_len.saturating_sub(blk.q_oriented_start) + 1
            } else {
                blk.q_oriented_start
            };
            let bx = rect.left() + ((boundary.saturating_sub(1)) as f32 / qlen) * rect.width();
            painter.line_segment(
                [Pos2::new(bx, rect.top()), Pos2::new(bx, rect.bottom())],
                Stroke::new(1.5, palette.canvas_bg),
            );
        }
    }

    painter.rect_stroke(
        rect,
        3.0,
        Stroke::new(0.8, palette.track_border),
        egui::StrokeKind::Inside,
    );

    resp.on_hover_text(format!(
        "Query coverage: {}-{} / {} bp ({:.1}%)\n{} aligned block(s), {} mismatches, {} ins, {} del",
        hit.q_start,
        hit.q_end,
        hit.query_len,
        hit.query_cov_pct,
        hit.blocks.len(),
        hit.mismatches,
        hit.insertions,
        hit.deletions
    ));
}

fn build_pairwise_layout_job(
    pw: &PairwiseAlignment,
    strand_char: char,
    palette: &IgvPalette,
    theme: ThemeMode,
) -> LayoutJob {
    let mut job = LayoutJob::default();
    let font = FontId::monospace(10.0);
    let muted = TextFormat {
        font_id: font.clone(),
        color: palette.text_muted,
        ..Default::default()
    };
    let normal = TextFormat {
        font_id: font.clone(),
        color: palette.text_primary,
        ..Default::default()
    };
    let match_bar = TextFormat {
        font_id: font.clone(),
        color: if theme == ThemeMode::Dark {
            Color32::from_rgb(100, 116, 139)
        } else {
            Color32::from_rgb(148, 163, 184)
        },
        ..Default::default()
    };
    let mismatch_fmt = TextFormat {
        font_id: font.clone(),
        color: Color32::WHITE,
        background: Color32::from_rgb(220, 38, 38),
        ..Default::default()
    };
    let gap_fmt = TextFormat {
        font_id: font.clone(),
        color: Color32::WHITE,
        background: Color32::from_rgb(147, 51, 234),
        ..Default::default()
    };
    let intron_fmt = TextFormat {
        font_id: font.clone(),
        color: Color32::from_rgb(217, 119, 6),
        ..Default::default()
    };

    for row in &pw.rows {
        if let Some(intron_bp) = row.is_intron_break {
            job.append(
                &format!(
                    "  --- Intron / Skip: {} bp ({}-{}) ---\n",
                    format_bp_number(intron_bp),
                    format_bp_number(row.r_label_start),
                    format_bp_number(row.r_label_end)
                ),
                0.0,
                intron_fmt.clone(),
            );
            continue;
        }
        job.append(
            &format!("Q({strand_char}) {:>6} ", row.q_label_start),
            0.0,
            muted.clone(),
        );
        let q_bytes = row.query_chars.as_bytes();
        let m_bytes = row.mid_chars.as_bytes();
        let r_bytes = row.ref_chars.as_bytes();

        for idx in 0..q_bytes.len() {
            let ch = q_bytes[idx] as char;
            let mc = m_bytes.get(idx).copied().unwrap_or(b' ');
            let fmt = if ch == '-' || r_bytes.get(idx) == Some(&b'-') {
                &gap_fmt
            } else if mc == b'.' {
                &mismatch_fmt
            } else {
                &normal
            };
            job.append(&ch.to_string(), 0.0, fmt.clone());
        }
        job.append(&format!(" {}\n", row.q_label_end), 0.0, muted.clone());

        job.append("           ", 0.0, muted.clone());
        job.append(&row.mid_chars, 0.0, match_bar.clone());
        job.append("\n", 0.0, muted.clone());

        job.append(
            &format!("R(+) {:>6} ", row.r_label_start),
            0.0,
            muted.clone(),
        );
        job.append(&row.ref_chars, 0.0, normal.clone());
        job.append(&format!(" {}\n\n", row.r_label_end), 0.0, muted.clone());
    }
    job
}

/// Interactive in-viewport BLAT hit track strip drawn directly beneath the Reference Sequence
/// whenever `state.show_on_canvas && state.has_hits()`.
/// Returns `(clicked_hit_id, hover_status)`.
pub fn draw_blat_canvas_strip(
    ui: &mut Ui,
    state: &BlatPanelState,
    viewport: &Viewport,
    palette: &IgvPalette,
    left_panel_w: f32,
    hover_x: Option<f32>,
) -> (Option<usize>, Option<String>) {
    if !state.show_on_canvas || !state.has_hits() {
        return (None, None);
    }
    let Some(ref res) = state.result else {
        return (None, None);
    };

    // Gather filtered hits overlapping the current viewport
    let mut visible: Vec<(usize, &BlatHit)> = Vec::new();
    for (rank0, &idx) in state.filtered_indices.iter().enumerate() {
        let h = &res.hits[idx];
        if h.chrom == viewport.locus.chrom
            && h.end >= viewport.locus.start
            && h.start <= viewport.locus.end
        {
            visible.push((rank0, h));
        }
    }

    // Pack overlapping visible hits into compact non-overlapping rows (max 4 rows)
    let mut rows: Vec<Vec<(usize, &BlatHit)>> = Vec::new();
    let mut row_ends: Vec<u64> = Vec::new();
    for (rank0, hit) in &visible {
        let mut placed = false;
        for (ri, r_end) in row_ends.iter_mut().enumerate() {
            if hit.start > *r_end + 2 {
                *r_end = hit.end;
                rows[ri].push((*rank0, *hit));
                placed = true;
                break;
            }
        }
        if !placed && rows.len() < 4 {
            row_ends.push(hit.end);
            rows.push(vec![(*rank0, *hit)]);
        }
    }

    let num_rows = rows.len().max(1);
    let row_h = 18.0;
    let total_h = (num_rows as f32 * row_h + 8.0).clamp(26.0, 82.0);
    let total_w = ui.available_width().max(left_panel_w + 200.0);
    let data_w = total_w - left_panel_w;

    let (full_rect, _) = ui.allocate_exact_size(Vec2::new(total_w, total_h), Sense::hover());
    let header_rect = Rect::from_min_max(
        full_rect.left_top(),
        Pos2::new(full_rect.left() + left_panel_w, full_rect.bottom()),
    );
    let data_rect = Rect::from_min_max(
        Pos2::new(full_rect.left() + left_panel_w, full_rect.top()),
        full_rect.right_bottom(),
    );

    let bg_painter = ui.painter_at(full_rect);
    bg_painter.rect_filled(header_rect, 0.0, palette.header_bg);
    let strip_bg = if palette.mode == ThemeMode::Dark {
        Color32::from_rgb(20, 27, 34)
    } else {
        Color32::from_rgb(242, 249, 247)
    };
    bg_painter.rect_filled(data_rect, 0.0, strip_bg);
    bg_painter.line_segment(
        [
            Pos2::new(header_rect.right(), full_rect.top()),
            Pos2::new(header_rect.right(), full_rect.bottom()),
        ],
        Stroke::new(1.0, palette.track_border),
    );
    bg_painter.line_segment(
        [full_rect.left_bottom(), full_rect.right_bottom()],
        Stroke::new(1.0, palette.track_border),
    );

    // Header label
    bg_painter.text(
        Pos2::new(header_rect.left() + 10.0, header_rect.top() + 9.0),
        Align2::LEFT_CENTER,
        "BLAT Hits",
        FontId::proportional(10.5),
        Color32::from_rgb(16, 163, 127),
    );
    bg_painter.text(
        Pos2::new(header_rect.left() + 10.0, header_rect.top() + 21.0),
        Align2::LEFT_CENTER,
        format!("{} in view / {}", visible.len(), state.filtered_indices.len()),
        FontId::proportional(9.5),
        palette.text_muted,
    );

    let data_resp = ui.interact(
        data_rect,
        ui.id().with("blat_canvas_strip"),
        Sense::click(),
    );
    let click_pos = if data_resp.clicked() {
        data_resp.interact_pointer_pos()
    } else {
        None
    };
    let pointer_hover = if data_resp.hovered() {
        ui.input(|i| i.pointer.hover_pos())
    } else {
        None
    };

    let painter = ui.painter_at(data_rect);
    let px_per_bp = viewport.px_per_bp(data_w);

    if visible.is_empty() {
        painter.text(
            data_rect.center(),
            Align2::CENTER_CENTER,
            format!(
                "No BLAT hits in current window ({} total hits across reference — click a hit below to jump)",
                state.filtered_indices.len()
            ),
            FontId::proportional(10.0),
            palette.text_muted,
        );
        return (None, None);
    }

    let mut clicked_id: Option<usize> = None;
    let mut hover_status: Option<String> = None;

    for (ri, row) in rows.iter().enumerate() {
        let y0 = data_rect.top() + 4.0 + ri as f32 * row_h;
        let y1 = y0 + row_h - 4.0;
        let cy = (y0 + y1) * 0.5;

        for &(rank0, hit) in row {
            let is_sel = state.selected_hit_id == Some(hit.id);
            let (hx0, hx1) =
                viewport.interval_to_x(hit.start, hit.end, data_rect.left(), data_w);
            let draw_x0 = hx0.max(data_rect.left());
            let draw_x1 = hx1.min(data_rect.right()).max(draw_x0 + 4.0);
            let hit_rect = Rect::from_min_max(Pos2::new(draw_x0, y0), Pos2::new(draw_x1, y1));

            let fill_col = match (hit.strand, is_sel) {
                (Strand::Plus, true) => Color32::from_rgb(16, 185, 129),
                (Strand::Plus, false) => Color32::from_rgba_unmultiplied(16, 163, 127, 175),
                (Strand::Minus, true) => Color32::from_rgb(59, 130, 246),
                (Strand::Minus, false) => Color32::from_rgba_unmultiplied(59, 130, 246, 175),
                (Strand::Unknown, _) => Color32::from_rgb(130, 140, 155),
            };

            // Intron connectors between consecutive blocks
            if hit.blocks.len() > 1 {
                for pair in hit.blocks.windows(2) {
                    let (_, ix0) =
                        viewport.interval_to_x(pair[0].ref_start, pair[0].ref_end, data_rect.left(), data_w);
                    let (ix1, _) =
                        viewport.interval_to_x(pair[1].ref_start, pair[1].ref_end, data_rect.left(), data_w);
                    let mid = (ix0 + ix1) * 0.5;
                    painter.line_segment(
                        [Pos2::new(ix0, cy), Pos2::new(mid, y0 + 2.0)],
                        Stroke::new(1.2, fill_col),
                    );
                    painter.line_segment(
                        [Pos2::new(mid, y0 + 2.0), Pos2::new(ix1, cy)],
                        Stroke::new(1.2, fill_col),
                    );
                }
            }

            // Aligned match blocks
            for blk in &hit.blocks {
                let (bx0, bx1) =
                    viewport.interval_to_x(blk.ref_start, blk.ref_end, data_rect.left(), data_w);
                if bx1 < data_rect.left() || bx0 > data_rect.right() {
                    continue;
                }
                let br = Rect::from_min_max(
                    Pos2::new(bx0.max(data_rect.left()), y0),
                    Pos2::new(bx1.min(data_rect.right()).max(bx0.max(data_rect.left()) + 3.0), y1),
                );
                painter.rect_filled(br, 2.0, fill_col);
                if is_sel {
                    painter.rect_stroke(
                        br.expand(0.8),
                        2.0,
                        Stroke::new(1.5, Color32::from_rgb(245, 158, 11)),
                        egui::StrokeKind::Outside,
                    );
                }
            }

            // Mismatch base overlays (classic IGV style!)
            if px_per_bp >= 0.5 {
                for mm in &hit.mismatch_positions {
                    if mm.ref_pos < viewport.locus.start || mm.ref_pos > viewport.locus.end {
                        continue;
                    }
                    let (mx0, mx1) =
                        viewport.interval_to_x(mm.ref_pos, mm.ref_pos, data_rect.left(), data_w);
                    let mr = Rect::from_min_max(
                        Pos2::new(mx0, y0),
                        Pos2::new(mx1.max(mx0 + 2.0), y1),
                    );
                    painter.rect_filled(mr, 0.0, palette.base_color(mm.query_base));
                    if px_per_bp >= 7.5 {
                        painter.text(
                            mr.center(),
                            Align2::CENTER_CENTER,
                            (mm.query_base as char).to_string(),
                            FontId::monospace(9.5),
                            Color32::WHITE,
                        );
                    }
                }
            }

            // Indel markers from CIGAR when zoomed in
            if px_per_bp >= 0.4 && (hit.insertions > 0 || hit.deletions > 0) {
                let mut rpos = hit.start;
                for &op in &hit.cigar {
                    match op {
                        CigarOp::Match(n) | CigarOp::Eq(n) | CigarOp::Diff(n) | CigarOp::Skip(n) => {
                            rpos += n as u64;
                        }
                        CigarOp::Ins(_) => {
                            if rpos >= viewport.locus.start && rpos <= viewport.locus.end {
                                let ix = viewport.bp_to_x(rpos, data_rect.left(), data_w);
                                painter.line_segment(
                                    [Pos2::new(ix, y0), Pos2::new(ix, y1)],
                                    Stroke::new(2.0, palette.read_insertion),
                                );
                            }
                        }
                        CigarOp::Del(n) => {
                            let d_end = rpos + n as u64 - 1;
                            if d_end >= viewport.locus.start && rpos <= viewport.locus.end {
                                let (dx0, dx1) =
                                    viewport.interval_to_x(rpos, d_end, data_rect.left(), data_w);
                                painter.line_segment(
                                    [Pos2::new(dx0, cy), Pos2::new(dx1.max(dx0 + 2.0), cy)],
                                    Stroke::new(2.0, palette.read_deletion),
                                );
                            }
                            rpos += n as u64;
                        }
                        _ => {}
                    }
                }
            }

            // Compact rank label
            let label = format!("#{} ({:.1}% {})", rank0 + 1, hit.identity_pct, hit.strand_char());
            if hit_rect.width() >= 76.0 {
                painter.text(
                    Pos2::new(hit_rect.left() + 4.0, cy),
                    Align2::LEFT_CENTER,
                    label,
                    FontId::monospace(9.5),
                    Color32::WHITE,
                );
            } else if hit_rect.right() + 72.0 <= data_rect.right() {
                painter.text(
                    Pos2::new(hit_rect.right() + 4.0, cy),
                    Align2::LEFT_CENTER,
                    label,
                    FontId::monospace(9.5),
                    palette.text_primary,
                );
            }

            if let Some(cp) = click_pos {
                if hit_rect.expand(2.0).contains(cp) {
                    clicked_id = Some(hit.id);
                }
            }
            if let Some(hp) = pointer_hover {
                if hit_rect.expand(2.0).contains(hp) {
                    hover_status = Some(format!(
                        "BLAT #{} {} · {}:{}-{} ({}) · Id {:.1}% · Cov {:.1}% · Score {} · {}",
                        rank0 + 1,
                        hit.query_name,
                        hit.chrom,
                        format_bp_number(hit.start),
                        format_bp_number(hit.end),
                        hit.strand_char(),
                        hit.identity_pct,
                        hit.query_cov_pct,
                        hit.score,
                        hit.cigar_string()
                    ));
                }
            }
        }
    }

    if let Some(hx) = hover_x {
        if hx >= data_rect.left() && hx <= data_rect.right() {
            painter.line_segment(
                [Pos2::new(hx, data_rect.top()), Pos2::new(hx, data_rect.bottom())],
                Stroke::new(1.0, palette.crosshair),
            );
        }
    }

    (clicked_id, hover_status)
}

fn col_hdr(ui: &mut Ui, label: &str, width: f32) {
    let (r, _) = ui.allocate_exact_size(Vec2::new(width, 16.0), Sense::hover());
    ui.painter().text(
        Pos2::new(r.left() + 2.0, r.center().y),
        Align2::LEFT_CENTER,
        label,
        FontId::proportional(10.0),
        ui.visuals().weak_text_color(),
    );
}

fn format_edits(hit: &BlatHit) -> String {
    if hit.is_exact() {
        return "Exact".into();
    }
    let mut parts = Vec::new();
    if hit.mismatches > 0 {
        parts.push(format!("{}mm", hit.mismatches));
    }
    if hit.insertions > 0 {
        parts.push(format!("{}I", hit.insertions));
    }
    if hit.deletions > 0 {
        parts.push(format!("{}D", hit.deletions));
    }
    if parts.is_empty() {
        format!("partial")
    } else {
        parts.join(" ")
    }
}

fn quick_seq_stats(input: &str) -> (usize, f32) {
    let mut total = 0usize;
    let mut gc = 0usize;
    for line in input.lines() {
        let t = line.trim();
        if t.starts_with('>') {
            continue;
        }
        for b in t.bytes() {
            match b.to_ascii_uppercase() {
                b'A' | b'T' | b'U' => total += 1,
                b'G' | b'C' => {
                    total += 1;
                    gc += 1;
                }
                b'N' => total += 1,
                _ => {}
            }
        }
    }
    let pct = if total > 0 {
        (gc as f32 / total as f32) * 100.0
    } else {
        0.0
    };
    (total, pct)
}

fn truncate_str(s: &str, max_chars: usize) -> String {
    if s.chars().count() <= max_chars {
        s.to_string()
    } else {
        let mut out: String = s.chars().take(max_chars.saturating_sub(1)).collect();
        out.push('…');
        out
    }
}
