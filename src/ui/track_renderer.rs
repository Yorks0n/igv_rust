use egui::{Align2, Color32, FontId, Pos2, Rect, Sense, Shape, Stroke, Ui, Vec2};

use crate::core::color::IgvPalette;
use crate::core::locus::{GenomicLocus, Viewport, format_bp_number};
use crate::export::pick_read_color;
use crate::formats::alignment::{
    AlignmentQueryResult, DisplayMode, ReadColorBy, ReadGroupBy, ReadSortBy,
};
use crate::formats::annotation::{AnnotationFeature, Strand, SubFeatureKind};
use crate::formats::signal::{SignalBin, SignalScaleMode, SignalStyle};
use crate::formats::variant::{GenotypeCall, VariantQueryResult, VariantType};
use crate::formats::{Track, TrackCache, TrackKind};
use crate::session::RegionBookmark;
use crate::ui::inspector::InspectedItem;

#[derive(Default)]
pub struct TrackInteraction {
    pub inspected: Option<InspectedItem>,
    pub remove_track_id: Option<u64>,
    pub move_up_id: Option<u64>,
    pub move_down_id: Option<u64>,
    pub hover_status: Option<String>,
    pub pan_delta_bp: i64,
    pub zoom_event: Option<(f64, f64)>, // (factor, anchor_frac)
    pub drag_finished: bool,
    pub filter_changed: bool,
}

/// Draw one track row (left header + right interactive 2D data canvas + bottom resize handle).
#[allow(clippy::too_many_arguments)]
pub fn draw_track(
    ui: &mut Ui,
    track: &mut Track,
    viewport: &Viewport,
    palette: &IgvPalette,
    bookmarks: &[RegionBookmark],
    active_blat_locus: Option<&GenomicLocus>,
    left_panel_w: f32,
    show_center_line: bool,
    hover_x: Option<f32>,
    track_idx: usize,
) -> TrackInteraction {
    let mut out = TrackInteraction::default();
    let total_w = ui.available_width().max(left_panel_w + 200.0);
    let data_w = total_w - left_panel_w;
    let th = track.height.clamp(42.0, 900.0);

    let (full_rect, _) = ui.allocate_exact_size(Vec2::new(total_w, th), Sense::hover());
    if !ui.is_rect_visible(full_rect) {
        return out;
    }
    let header_rect = Rect::from_min_max(
        full_rect.left_top(),
        Pos2::new(full_rect.left() + left_panel_w, full_rect.bottom()),
    );
    let data_rect = Rect::from_min_max(
        Pos2::new(full_rect.left() + left_panel_w, full_rect.top()),
        full_rect.right_bottom(),
    );

    let bg = if track_idx % 2 == 0 {
        palette.canvas_bg
    } else {
        palette.track_alt_bg
    };

    // Base backgrounds & borders
    let bg_painter = ui.painter_at(full_rect);
    bg_painter.rect_filled(header_rect, 0.0, palette.header_bg);
    bg_painter.rect_filled(data_rect, 0.0, bg);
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

    // Draw vertical grid ticks inside data canvas
    let data_painter = ui.painter_at(data_rect);
    let tick_step = viewport.tick_interval(data_w);
    let first_tick = ((viewport.locus.start + tick_step - 1) / tick_step) * tick_step;
    let mut t = first_tick;
    while t <= viewport.locus.end {
        let tx = viewport.bp_to_x(t, data_rect.left(), data_w);
        data_painter.line_segment(
            [
                Pos2::new(tx, data_rect.top()),
                Pos2::new(tx, data_rect.bottom()),
            ],
            Stroke::new(1.0, palette.grid_line),
        );
        t = t.saturating_add(tick_step);
    }

    // Draw ROI / Bookmark bands
    for bm in bookmarks {
        if bm.locus.chrom == viewport.locus.chrom
            && bm.locus.end >= viewport.locus.start
            && bm.locus.start <= viewport.locus.end
        {
            let (rx0, rx1) =
                viewport.interval_to_x(bm.locus.start, bm.locus.end, data_rect.left(), data_w);
            let r = Rect::from_min_max(
                Pos2::new(rx0.max(data_rect.left()), data_rect.top()),
                Pos2::new(
                    rx1.min(data_rect.right()).max(rx0 + 2.0),
                    data_rect.bottom(),
                ),
            );
            data_painter.rect_filled(r, 0.0, palette.roi_fill);
            data_painter.line_segment(
                [r.left_top(), r.left_bottom()],
                Stroke::new(1.0, palette.roi_border),
            );
            data_painter.line_segment(
                [r.right_top(), r.right_bottom()],
                Stroke::new(1.0, palette.roi_border),
            );
        }
    }

    // Subtle vertical guide band for the currently selected BLAT hit
    if let Some(hl) = active_blat_locus {
        if hl.chrom == viewport.locus.chrom
            && hl.end >= viewport.locus.start
            && hl.start <= viewport.locus.end
        {
            let (hx0, hx1) =
                viewport.interval_to_x(hl.start, hl.end, data_rect.left(), data_w);
            let hr = Rect::from_min_max(
                Pos2::new(hx0.max(data_rect.left()), data_rect.top()),
                Pos2::new(
                    hx1.min(data_rect.right()).max(hx0.max(data_rect.left()) + 2.0),
                    data_rect.bottom(),
                ),
            );
            data_painter.rect_filled(hr, 0.0, Color32::from_rgba_unmultiplied(16, 185, 129, 24));
            data_painter.line_segment(
                [hr.left_top(), hr.left_bottom()],
                Stroke::new(1.0, Color32::from_rgba_unmultiplied(16, 185, 129, 130)),
            );
            data_painter.line_segment(
                [hr.right_top(), hr.right_bottom()],
                Stroke::new(1.0, Color32::from_rgba_unmultiplied(16, 185, 129, 130)),
            );
        }
    }

    // Interact with data canvas for click / pan / wheel zoom
    let data_resp = ui.interact(
        data_rect,
        ui.id().with(("track_canvas", track.id)),
        Sense::click_and_drag(),
    );

    // Horizontal drag panning
    if data_resp.dragged_by(egui::PointerButton::Primary) {
        let dx = data_resp.drag_delta().x;
        if dx.abs() > 0.1 {
            let px_per_bp = viewport.px_per_bp(data_w).max(1e-9);
            let delta_bp = (-dx as f64 / px_per_bp).round() as i64;
            if delta_bp != 0 {
                out.pan_delta_bp = delta_bp;
            }
        }
    }
    if data_resp.drag_stopped() {
        out.drag_finished = true;
    }

    // Double-click to zoom in 2x centered at click point
    if data_resp.double_clicked() {
        if let Some(pos) = data_resp.interact_pointer_pos() {
            let anchor = ((pos.x - data_rect.left()) / data_w).clamp(0.0, 1.0) as f64;
            out.zoom_event = Some((0.5, anchor));
        }
    }

    // Ctrl/Cmd+scroll or pinch zooms genome smoothly; plain scroll scrolls track list vertically
    if data_resp.hovered() {
        let (scroll_y, zoom_delta, mods) =
            ui.input(|i| (i.smooth_scroll_delta.y, i.zoom_delta(), i.modifiers));
        if let Some(pos) = ui.input(|i| i.pointer.hover_pos()) {
            let anchor = ((pos.x - data_rect.left()) / data_w).clamp(0.0, 1.0) as f64;
            if (zoom_delta - 1.0).abs() > 0.005 {
                out.zoom_event = Some((1.0 / zoom_delta as f64, anchor));
            } else if (mods.ctrl || mods.command || mods.alt) && scroll_y.abs() > 0.5 {
                let factor = if scroll_y > 0.0 { 0.80 } else { 1.25 };
                out.zoom_event = Some((factor, anchor));
            }
        }
    }

    let click_pos = if !track.loading && data_resp.clicked() {
        data_resp.interact_pointer_pos()
    } else {
        None
    };
    let pointer_hover = if !track.loading && data_resp.hovered() {
        ui.input(|i| i.pointer.hover_pos())
    } else {
        None
    };

    track.update_layout(viewport.locus.center());
    // Render specific track content
    match &track.cache {
        TrackCache::Alignment(res) => {
            render_alignment_canvas(
                &data_painter,
                data_rect,
                res,
                track,
                viewport,
                palette,
                click_pos,
                pointer_hover,
                &mut out,
            );
        }
        TrackCache::Variant(res) => {
            render_variant_canvas(
                &data_painter,
                header_rect,
                &bg_painter,
                data_rect,
                res,
                track,
                viewport,
                palette,
                click_pos,
                pointer_hover,
                &mut out,
            );
        }
        TrackCache::Annotation(feats) => {
            render_annotation_canvas(
                &data_painter,
                data_rect,
                feats,
                track,
                viewport,
                palette,
                click_pos,
                pointer_hover,
                &mut out,
            );
        }
        TrackCache::Signal(bins) | TrackCache::Density { bins, .. } => {
            render_signal_canvas(
                &data_painter,
                data_rect,
                bins,
                track,
                viewport,
                palette,
                pointer_hover,
                &mut out,
            );
        }
        TrackCache::Empty if track.loading => {}
        TrackCache::Empty | TrackCache::Message(_) => {
            data_painter.text(
                data_rect.center(),
                Align2::CENTER_CENTER,
                match &track.cache {
                    TrackCache::Message(m) => m.as_str(),
                    _ => "No data loaded in region",
                },
                FontId::proportional(10.5),
                palette.text_muted,
            );
        }
        TrackCache::Error(err) => {
            data_painter.text(
                Pos2::new(data_rect.left() + 12.0, data_rect.top() + 18.0),
                Align2::LEFT_CENTER,
                format!("Error: {}", err),
                FontId::proportional(11.0),
                Color32::from_rgb(220, 38, 38),
            );
        }
    }

    if track.loading {
        data_painter.rect_filled(data_rect, 0., palette.canvas_bg.gamma_multiply(0.55));
        data_painter.text(
            data_rect.center(),
            Align2::CENTER_CENTER,
            "Loading…",
            FontId::proportional(12.),
            palette.text_primary,
        );
    }
    // Center guide line (classic IGV 1bp/center guide)
    if show_center_line {
        let cx = data_rect.center().x;
        data_painter.line_segment(
            [
                Pos2::new(cx, data_rect.top()),
                Pos2::new(cx, data_rect.bottom()),
            ],
            Stroke::new(1.0, Color32::from_rgba_unmultiplied(120, 120, 140, 85)),
        );
    }

    // Synchronized crosshair
    if let Some(hx) = hover_x {
        if hx >= data_rect.left() && hx <= data_rect.right() {
            data_painter.line_segment(
                [
                    Pos2::new(hx, data_rect.top()),
                    Pos2::new(hx, data_rect.bottom()),
                ],
                Stroke::new(1.0, palette.crosshair),
            );
        }
    }

    // Left Track Header Content + Context Menu
    let filter = track.alignment_opts.filter();
    draw_track_header(ui, header_rect, track, palette, &mut out);

    // Context menu on data canvas too
    data_resp.context_menu(|ui| {
        draw_track_context_menu(ui, track, &mut out);
    });

    out.filter_changed = filter != track.alignment_opts.filter();

    // Bottom resize grip
    let grip_rect = Rect::from_min_max(
        Pos2::new(full_rect.left(), full_rect.bottom() - 4.0),
        Pos2::new(full_rect.right(), full_rect.bottom() + 2.0),
    );
    let grip_resp = ui.interact(
        grip_rect,
        ui.id().with(("track_resize", track.id)),
        Sense::drag(),
    );
    if grip_resp.hovered() || grip_resp.dragged() {
        ui.ctx().set_cursor_icon(egui::CursorIcon::ResizeVertical);
    }
    if grip_resp.dragged() {
        track.height = (track.height + grip_resp.drag_delta().y).clamp(42.0, 900.0);
    }

    out
}

fn draw_track_header(
    ui: &mut Ui,
    header_rect: Rect,
    track: &mut Track,
    palette: &IgvPalette,
    out: &mut TrackInteraction,
) {
    let painter = ui.painter_at(header_rect);

    // Colored format badge pill
    let badge_col = match track.kind {
        TrackKind::Alignment => Color32::from_rgb(37, 99, 235),
        TrackKind::Variant => Color32::from_rgb(147, 51, 234),
        TrackKind::Annotation => Color32::from_rgb(13, 148, 136),
        TrackKind::Signal => Color32::from_rgb(217, 119, 6),
    };
    let badge_rect = Rect::from_min_size(
        Pos2::new(header_rect.left() + 8.0, header_rect.top() + 8.0),
        Vec2::new(34.0, 15.0),
    );
    painter.rect_filled(badge_rect, 3.0, badge_col);
    painter.text(
        badge_rect.center(),
        Align2::CENTER_CENTER,
        track.kind.badge(),
        FontId::monospace(8.5),
        Color32::WHITE,
    );

    // Track name (truncated nicely)
    let name_display = if track.name.chars().count() > 19 {
        let mut s: String = track.name.chars().take(18).collect();
        s.push('…');
        s
    } else {
        track.name.clone()
    };
    painter.text(
        Pos2::new(header_rect.left() + 47.0, header_rect.top() + 15.5),
        Align2::LEFT_CENTER,
        name_display,
        FontId::proportional(11.0),
        palette.text_primary,
    );

    // Subtitle metadata (read count / color mode / variant count)
    let subtitle = if track.loading {
        "Loading…".to_owned()
    } else {
        match &track.cache {
            TrackCache::Alignment(res) => format!(
                "{} / {} reads{}",
                res.reads.len(),
                res.eligible,
                if res.downsampled {
                    " (sampled)"
                } else if res.eligible < res.total_in_region {
                    " (filtered)"
                } else {
                    ""
                },
            ),
            TrackCache::Density { total, .. } => format!("{total} · density (zoom for detail)"),
            TrackCache::Message(_) => "Overview".into(),
            TrackCache::Variant(res) => format!("{} variants", res.variants.len()),
            TrackCache::Annotation(feats) => format!("{} features", feats.len()),
            TrackCache::Signal(bins) => {
                format!("{} bins | {:?}", bins.len(), track.signal_opts.style)
            }
            TrackCache::Empty => "Empty".into(),
            TrackCache::Error(_) => "Load Error".into(),
        }
    };
    painter.text(
        Pos2::new(header_rect.left() + 8.0, header_rect.top() + 31.0),
        Align2::LEFT_CENTER,
        subtitle,
        FontId::proportional(9.5),
        palette.text_muted,
    );

    if header_rect.height() >= 56.0 && track.kind != TrackKind::Variant {
        painter.text(
            Pos2::new(header_rect.left() + 8., header_rect.top() + 46.),
            Align2::LEFT_CENTER,
            track.access_mode(),
            FontId::proportional(9.5),
            palette.text_muted,
        );
    }
    let header_resp = ui.interact(
        header_rect,
        ui.id().with(("track_header", track.id)),
        Sense::click(),
    );
    header_resp.context_menu(|ui| {
        draw_track_context_menu(ui, track, out);
    });
    header_resp.on_hover_text(format!(
        "{}\n{}\nRight-click for track options",
        track.name,
        track.access_mode()
    ));
}

fn draw_track_context_menu(ui: &mut Ui, track: &mut Track, out: &mut TrackInteraction) {
    ui.label(egui::RichText::new(&track.name).strong());
    ui.separator();

    match track.kind {
        TrackKind::Alignment => {
            ui.menu_button("Display Mode", |ui| {
                ui.radio_value(
                    &mut track.alignment_opts.display_mode,
                    DisplayMode::Expanded,
                    "Expanded",
                );
                ui.radio_value(
                    &mut track.alignment_opts.display_mode,
                    DisplayMode::Squished,
                    "Squished",
                );
                ui.radio_value(
                    &mut track.alignment_opts.display_mode,
                    DisplayMode::Collapsed,
                    "Collapsed",
                );
            });

            ui.menu_button("Color Alignments By", |ui| {
                ui.radio_value(
                    &mut track.alignment_opts.color_by,
                    ReadColorBy::InsertSizeAndPairOrientation,
                    "Insert Size & Pair Orientation",
                );
                ui.radio_value(
                    &mut track.alignment_opts.color_by,
                    ReadColorBy::Strand,
                    "Read Strand",
                );
                ui.radio_value(
                    &mut track.alignment_opts.color_by,
                    ReadColorBy::FirstOfPairStrand,
                    "First-of-Pair Strand",
                );
                ui.radio_value(
                    &mut track.alignment_opts.color_by,
                    ReadColorBy::InsertSize,
                    "Insert Size",
                );
                ui.radio_value(
                    &mut track.alignment_opts.color_by,
                    ReadColorBy::PairOrientation,
                    "Pair Orientation",
                );
                ui.radio_value(
                    &mut track.alignment_opts.color_by,
                    ReadColorBy::ReadGroup,
                    "Read Group (RG)",
                );
                ui.radio_value(
                    &mut track.alignment_opts.color_by,
                    ReadColorBy::MapQ,
                    "Mapping Quality (MAPQ)",
                );
                ui.radio_value(
                    &mut track.alignment_opts.color_by,
                    ReadColorBy::Default,
                    "No Color (Gray)",
                );
            });

            ui.menu_button("Sort Alignments By", |ui| {
                ui.radio_value(
                    &mut track.alignment_opts.sort_by,
                    ReadSortBy::Start,
                    "Start Location",
                );
                ui.radio_value(
                    &mut track.alignment_opts.sort_by,
                    ReadSortBy::BaseAtCenter,
                    "Base at Center",
                );
                ui.radio_value(
                    &mut track.alignment_opts.sort_by,
                    ReadSortBy::Strand,
                    "Strand",
                );
                ui.radio_value(
                    &mut track.alignment_opts.sort_by,
                    ReadSortBy::MapQ,
                    "Mapping Quality",
                );
                ui.radio_value(
                    &mut track.alignment_opts.sort_by,
                    ReadSortBy::InsertSize,
                    "Insert Size",
                );
                ui.radio_value(
                    &mut track.alignment_opts.sort_by,
                    ReadSortBy::ReadGroup,
                    "Read Group",
                );
            });

            ui.menu_button("Group Alignments By", |ui| {
                ui.radio_value(
                    &mut track.alignment_opts.group_by,
                    ReadGroupBy::None,
                    "None",
                );
                ui.radio_value(
                    &mut track.alignment_opts.group_by,
                    ReadGroupBy::Strand,
                    "Read Strand",
                );
                ui.radio_value(
                    &mut track.alignment_opts.group_by,
                    ReadGroupBy::ReadGroup,
                    "Read Group (RG)",
                );
                ui.radio_value(
                    &mut track.alignment_opts.group_by,
                    ReadGroupBy::PairOrientation,
                    "Pair Orientation",
                );
                ui.radio_value(
                    &mut track.alignment_opts.group_by,
                    ReadGroupBy::FirstOfPairStrand,
                    "First-of-Pair Strand",
                );
            });

            ui.separator();
            ui.checkbox(&mut track.alignment_opts.view_as_pairs, "View as Pairs");
            ui.checkbox(
                &mut track.alignment_opts.show_coverage,
                "Show Coverage Histogram",
            );
            ui.checkbox(
                &mut track.alignment_opts.show_sashimi,
                "Show Splice Junctions (Sashimi)",
            );
            ui.checkbox(
                &mut track.alignment_opts.show_soft_clips,
                "Show Soft-Clipped Bases",
            );
            ui.checkbox(
                &mut track.alignment_opts.show_all_bases,
                "Show All Bases (High Zoom)",
            );
            ui.separator();
            ui.checkbox(
                &mut track.alignment_opts.hide_duplicates,
                "Filter PCR Duplicates",
            );
            ui.checkbox(
                &mut track.alignment_opts.hide_secondary,
                "Filter Secondary Alignments",
            );
            ui.checkbox(
                &mut track.alignment_opts.hide_supplementary,
                "Filter Supplementary",
            );
            ui.horizontal(|ui| {
                ui.label("Min MAPQ:");
                ui.add(egui::DragValue::new(&mut track.alignment_opts.min_mapq).range(0..=60));
            });
        }
        TrackKind::Signal => {
            ui.menu_button("Plot Style", |ui| {
                ui.radio_value(&mut track.signal_opts.style, SignalStyle::Area, "Area");
                ui.radio_value(&mut track.signal_opts.style, SignalStyle::Bar, "Bar");
                ui.radio_value(&mut track.signal_opts.style, SignalStyle::Line, "Line");
            });
            ui.menu_button("Y-Axis Scale", |ui| {
                if ui.button("Auto Scale").clicked() {
                    track.signal_opts.scale_mode = SignalScaleMode::Auto;
                    ui.close_menu();
                }
                if ui.button("Fixed [0, 50]").clicked() {
                    track.signal_opts.scale_mode = SignalScaleMode::Fixed {
                        min: 0.0,
                        max: 50.0,
                    };
                    ui.close_menu();
                }
                if ui.button("Fixed [-5, 5]").clicked() {
                    track.signal_opts.scale_mode = SignalScaleMode::Fixed {
                        min: -5.0,
                        max: 5.0,
                    };
                    ui.close_menu();
                }
                if ui.button("Log1p Scale").clicked() {
                    track.signal_opts.scale_mode = SignalScaleMode::Log;
                    ui.close_menu();
                }
            });
        }
        TrackKind::Annotation => {
            ui.checkbox(&mut track.collapsed, "Collapsed Mode");
        }
        TrackKind::Variant => {}
    }

    ui.separator();
    if ui.button("Move Track Up").clicked() {
        out.move_up_id = Some(track.id);
        ui.close_menu();
    }
    if ui.button("Move Track Down").clicked() {
        out.move_down_id = Some(track.id);
        ui.close_menu();
    }
    if ui.button("Remove Track").clicked() {
        out.remove_track_id = Some(track.id);
        ui.close_menu();
    }
}

#[allow(clippy::too_many_arguments)]
fn render_alignment_canvas(
    painter: &egui::Painter,
    rect: Rect,
    res: &AlignmentQueryResult,
    track: &Track,
    vp: &Viewport,
    pal: &IgvPalette,
    click_pos: Option<Pos2>,
    hover_pos: Option<Pos2>,
    out: &mut TrackInteraction,
) {
    let opts = &track.alignment_opts;
    let x_left = rect.left();
    let width = rect.width();
    let px_per_bp = vp.px_per_bp(width);
    let mut cur_y = rect.top();

    // 1. Coverage Pileup Histogram
    if opts.show_coverage && !res.coverage.is_empty() {
        let cov_h = (rect.height() * 0.23).clamp(32.0, 58.0);
        let cov_rect = Rect::from_min_max(
            Pos2::new(x_left, cur_y),
            Pos2::new(rect.right(), cur_y + cov_h),
        );
        let max_cov = res
            .coverage
            .iter()
            .map(|c| c.total)
            .max()
            .unwrap_or(1)
            .max(1);

        let len = res.coverage.len();
        let step = (len / 1200).max(1);
        for idx in (0..len).step_by(step) {
            let cell = &res.coverage[idx];
            if cell.total == 0 {
                continue;
            }
            let gp = res.coverage_start + idx as u64;
            let (x0, x1) = vp.interval_to_x(gp, gp + step as u64 - 1, x_left, width);
            let x1 = x1.max(x0 + 1.0);
            let bh = (cell.total as f32 / max_cov as f32) * (cov_h - 4.0);

            if cell.non_ref_fraction() >= opts.allele_freq_threshold {
                let mut stack_y = cov_rect.bottom();
                for (cnt, col) in [
                    (cell.a, pal.base_a),
                    (cell.c, pal.base_c),
                    (cell.g, pal.base_g),
                    (cell.t, pal.base_t),
                ] {
                    if cnt > 0 {
                        let sh = (cnt as f32 / max_cov as f32) * (cov_h - 4.0);
                        let top_y = stack_y - sh;
                        painter.rect_filled(
                            Rect::from_min_max(Pos2::new(x0, top_y), Pos2::new(x1, stack_y)),
                            0.0,
                            col,
                        );
                        stack_y = top_y;
                    }
                }
            } else {
                painter.rect_filled(
                    Rect::from_min_max(
                        Pos2::new(x0, cov_rect.bottom() - bh),
                        Pos2::new(x1, cov_rect.bottom()),
                    ),
                    0.0,
                    pal.coverage_gray,
                );
            }
        }

        // Scale label
        painter.text(
            Pos2::new(x_left + 4.0, cur_y + 7.0),
            Align2::LEFT_CENTER,
            format!("[0 - {}]", max_cov),
            FontId::monospace(8.5),
            pal.text_muted,
        );
        painter.line_segment(
            [cov_rect.left_bottom(), cov_rect.right_bottom()],
            Stroke::new(0.8, pal.track_border),
        );

        // Hover / click pileup inspection
        if let Some(hp) = hover_pos {
            if cov_rect.contains(hp) {
                let bp = vp.x_to_bp(hp.x, x_left, width);
                if bp >= res.coverage_start {
                    let ci = (bp - res.coverage_start) as usize;
                    if let Some(cell) = res.coverage.get(ci) {
                        out.hover_status = Some(format!(
                            "{}:{} | Depth: {} (A:{} C:{} G:{} T:{} DEL:{})",
                            vp.locus.chrom,
                            format_bp_number(bp),
                            cell.total,
                            cell.a,
                            cell.c,
                            cell.g,
                            cell.t,
                            cell.del
                        ));
                    }
                }
            }
        }
        if let Some(cp) = click_pos {
            if cov_rect.contains(cp) {
                let bp = vp.x_to_bp(cp.x, x_left, width);
                if bp >= res.coverage_start {
                    let ci = (bp - res.coverage_start) as usize;
                    if let Some(cell) = res.coverage.get(ci) {
                        out.inspected = Some(InspectedItem::Pileup {
                            track_name: track.name.clone(),
                            chrom: vp.locus.chrom.clone(),
                            pos: bp,
                            pileup: cell.clone(),
                        });
                    }
                }
            }
        }

        cur_y += cov_h + 2.0;
    }

    // 2. Sashimi / Splice Junction Arcs
    if opts.show_sashimi && !res.junctions.is_empty() {
        let sash_h = 34.0f32;
        let base_y = cur_y + sash_h;
        let max_j = res
            .junctions
            .iter()
            .map(|j| j.count)
            .max()
            .unwrap_or(1)
            .max(1);

        for j in &res.junctions {
            let x0 = vp.bp_to_x(j.start, x_left, width);
            let x1 = vp.bp_to_x(j.end, x_left, width);
            if x1 < x_left || x0 > rect.right() {
                continue;
            }
            let mid_x = (x0 + x1) * 0.5;
            let arc_h = ((j.count as f32 / max_j as f32) * (sash_h - 6.0)).max(9.0);
            let stroke_w = (1.0 + (j.count as f32 / max_j as f32) * 2.4).min(3.8);
            let col = if j.minus_count > j.plus_count {
                pal.junction_neg
            } else {
                pal.junction_pos
            };

            // Approximate quadratic Bezier curve with 16 segments
            let p0 = Pos2::new(x0, base_y);
            let ctrl = Pos2::new(mid_x, base_y - arc_h * 1.85);
            let p2 = Pos2::new(x1, base_y);
            let mut pts = Vec::with_capacity(17);
            for s in 0..=16 {
                let u = s as f32 / 16.0;
                let inv = 1.0 - u;
                let x = inv * inv * p0.x + 2.0 * inv * u * ctrl.x + u * u * p2.x;
                let y = inv * inv * p0.y + 2.0 * inv * u * ctrl.y + u * u * p2.y;
                pts.push(Pos2::new(x, y));
            }
            painter.add(Shape::line(pts, Stroke::new(stroke_w, col)));

            // Count badge at apex
            let apex = Pos2::new(mid_x, base_y - arc_h * 0.92);
            painter.text(
                apex,
                Align2::CENTER_CENTER,
                j.count.to_string(),
                FontId::monospace(8.5),
                col,
            );
        }
        painter.line_segment(
            [Pos2::new(x_left, base_y), Pos2::new(rect.right(), base_y)],
            Stroke::new(0.6, pal.track_border),
        );
        cur_y = base_y + 2.0;
    }

    // 3. Packed Reads Rows
    let groups = &track.layout.groups;
    let row_h = match opts.display_mode {
        DisplayMode::Expanded => 11.0f32,
        DisplayMode::Squished => 5.0f32,
        DisplayMode::Collapsed => 11.0f32,
    };
    let row_gap = match opts.display_mode {
        DisplayMode::Expanded => 2.0f32,
        DisplayMode::Squished => 1.0f32,
        DisplayMode::Collapsed => 2.0f32,
    };

    for group in groups {
        if cur_y + row_h > rect.bottom() {
            break;
        }
        if let Some(lbl) = &group.label {
            painter.line_segment(
                [
                    Pos2::new(x_left, cur_y + 1.0),
                    Pos2::new(rect.right(), cur_y + 1.0),
                ],
                Stroke::new(0.8, pal.track_border),
            );
            painter.text(
                Pos2::new(x_left + 4.0, cur_y + 7.5),
                Align2::LEFT_CENTER,
                lbl,
                FontId::proportional(9.0),
                pal.text_muted,
            );
            cur_y += 14.0;
        }

        for row in &group.rows {
            if cur_y + row_h > rect.bottom() {
                break;
            }
            let mid_y = cur_y + row_h * 0.5;

            for item in row {
                // Mate connector line when viewing as pairs
                if item.read_indices.len() >= 2 {
                    let r0 = &res.reads[item.read_indices[0]];
                    let r1 = &res.reads[*item.read_indices.last().unwrap()];
                    let (_, x0) = vp.interval_to_x(r0.start, r0.end, x_left, width);
                    let (x1, _) = vp.interval_to_x(r1.start, r1.end, x_left, width);
                    if x1 > x0 {
                        painter.line_segment(
                            [Pos2::new(x0, mid_y), Pos2::new(x1, mid_y)],
                            Stroke::new(1.0, pal.text_muted),
                        );
                    }
                }

                for &r_idx in &item.read_indices {
                    let read = &res.reads[r_idx];
                    let (rx0, rx1) = vp.interval_to_x(read.start, read.end, x_left, width);
                    if rx1 < x_left || rx0 > rect.right() {
                        continue;
                    }

                    let fill_col = pick_read_color(read, opts, pal);

                    // Splice lines (`N` CIGAR skips)
                    for &(js, je) in &read.splices {
                        let sx0 = vp.bp_to_x(js, x_left, width);
                        let sx1 = vp.bp_to_x(je + 1, x_left, width);
                        painter.line_segment(
                            [Pos2::new(sx0, mid_y), Pos2::new(sx1, mid_y)],
                            Stroke::new(1.0, pal.text_muted),
                        );
                    }

                    // Aligned blocks with directional arrow tip on the 3' end
                    let num_blocks = read.blocks.len();
                    for (bi, blk) in read.blocks.iter().enumerate() {
                        let (bx0, bx1) =
                            vp.interval_to_x(blk.ref_start, blk.ref_end, x_left, width);
                        let bx1 = bx1.max(bx0 + 1.2);
                        let b_rect = Rect::from_min_max(
                            Pos2::new(bx0, cur_y),
                            Pos2::new(bx1, cur_y + row_h),
                        );

                        let is_tip = (!read.is_reverse() && bi + 1 == num_blocks)
                            || (read.is_reverse() && bi == 0);
                        let arrow_w = if is_tip && row_h >= 7.0 && (bx1 - bx0) >= 8.0 {
                            4.5
                        } else {
                            0.0
                        };

                        if arrow_w > 0.0 {
                            let poly = if !read.is_reverse() {
                                vec![
                                    Pos2::new(bx0, cur_y),
                                    Pos2::new(bx1 - arrow_w, cur_y),
                                    Pos2::new(bx1, mid_y),
                                    Pos2::new(bx1 - arrow_w, cur_y + row_h),
                                    Pos2::new(bx0, cur_y + row_h),
                                ]
                            } else {
                                vec![
                                    Pos2::new(bx0 + arrow_w, cur_y),
                                    Pos2::new(bx1, cur_y),
                                    Pos2::new(bx1, cur_y + row_h),
                                    Pos2::new(bx0 + arrow_w, cur_y + row_h),
                                    Pos2::new(bx0, mid_y),
                                ]
                            };
                            painter.add(Shape::convex_polygon(poly, fill_col, Stroke::NONE));
                        } else {
                            painter.rect_filled(b_rect, 0.0, fill_col);
                        }

                        // Optional: draw all bases at high zoom
                        if opts.show_all_bases && px_per_bp >= 7.0 && row_h >= 9.0 {
                            let len = (blk.ref_end - blk.ref_start + 1) as usize;
                            for i in 0..len {
                                if let Some(&b) = read.seq.get(blk.read_offset + i) {
                                    let gp = blk.ref_start + i as u64;
                                    let (mx0, mx1) = vp.interval_to_x(gp, gp, x_left, width);
                                    if mx1 < x_left || mx0 > rect.right() {
                                        continue;
                                    }
                                    painter.text(
                                        Pos2::new((mx0 + mx1) * 0.5, mid_y),
                                        Align2::CENTER_CENTER,
                                        (b.to_ascii_uppercase() as char).to_string(),
                                        FontId::monospace(8.5),
                                        pal.text_primary,
                                    );
                                }
                            }
                        }
                    }

                    // Soft-clipped bases overlay
                    if opts.show_soft_clips {
                        for sc in &read.soft_clips {
                            let sc_len = sc.seq.len() as u64;
                            if sc_len == 0 {
                                continue;
                            }
                            let (sc_start, sc_end) = if sc.is_left {
                                (
                                    sc.ref_pos.saturating_sub(sc_len),
                                    sc.ref_pos.saturating_sub(1),
                                )
                            } else {
                                (sc.ref_pos, sc.ref_pos + sc_len - 1)
                            };
                            let (sx0, sx1) = vp.interval_to_x(sc_start, sc_end, x_left, width);
                            let sr = Rect::from_min_max(
                                Pos2::new(sx0, cur_y),
                                Pos2::new(sx1.max(sx0 + 1.5), cur_y + row_h),
                            );
                            if px_per_bp >= 2.5 {
                                for (i, &b) in sc.seq.iter().enumerate() {
                                    let gp = sc_start + i as u64;
                                    let (bx0, bx1) = vp.interval_to_x(gp, gp, x_left, width);
                                    let q = sc.qual.get(i).copied().unwrap_or(20);
                                    painter.rect_filled(
                                        Rect::from_min_max(
                                            Pos2::new(bx0, cur_y),
                                            Pos2::new(bx1.max(bx0 + 1.0), cur_y + row_h),
                                        ),
                                        0.0,
                                        pal.base_color_with_qual(b, q),
                                    );
                                }
                            } else {
                                painter.rect_filled(
                                    sr,
                                    0.0,
                                    Color32::from_rgba_unmultiplied(214, 51, 132, 160),
                                );
                            }
                            painter.line_segment(
                                [
                                    Pos2::new(if sc.is_left { sx1 } else { sx0 }, cur_y),
                                    Pos2::new(if sc.is_left { sx1 } else { sx0 }, cur_y + row_h),
                                ],
                                Stroke::new(1.2, pal.read_softclip_border),
                            );
                        }
                    }

                    // Mismatches overlay (classic IGV quality-shaded base colors)
                    for mm in &read.mismatches {
                        let (mx0, mx1) = vp.interval_to_x(mm.ref_pos, mm.ref_pos, x_left, width);
                        if mx1 < x_left || mx0 > rect.right() {
                            continue;
                        }
                        let mr = Rect::from_min_max(
                            Pos2::new(mx0, cur_y),
                            Pos2::new(mx1.max(mx0 + 1.4), cur_y + row_h),
                        );
                        painter.rect_filled(mr, 0.0, pal.base_color_with_qual(mm.base, mm.qual));
                        if px_per_bp >= 7.5 && row_h >= 9.0 {
                            painter.text(
                                mr.center(),
                                Align2::CENTER_CENTER,
                                (mm.base as char).to_string(),
                                FontId::monospace(8.5),
                                Color32::WHITE,
                            );
                        }
                    }

                    // Deletions (horizontal dark bar)
                    for del in &read.deletions {
                        let (dx0, dx1) = vp.interval_to_x(
                            del.ref_start,
                            del.ref_start + del.len as u64 - 1,
                            x_left,
                            width,
                        );
                        painter.rect_filled(
                            Rect::from_min_max(
                                Pos2::new(dx0, cur_y),
                                Pos2::new(dx1.max(dx0 + 1.2), cur_y + row_h),
                            ),
                            0.0,
                            pal.canvas_bg,
                        );
                        painter.line_segment(
                            [Pos2::new(dx0, mid_y), Pos2::new(dx1.max(dx0 + 1.5), mid_y)],
                            Stroke::new(1.5, pal.read_deletion),
                        );
                        if (dx1 - dx0) >= 12.0 && row_h >= 9.0 {
                            painter.text(
                                Pos2::new((dx0 + dx1) * 0.5, mid_y),
                                Align2::CENTER_CENTER,
                                format!("{}", del.len),
                                FontId::monospace(8.0),
                                pal.read_deletion,
                            );
                        }
                    }

                    // Insertions (classic IGV purple "I" bar)
                    for ins in &read.insertions {
                        let ix = vp.bp_to_x(ins.ref_pos, x_left, width);
                        if ix < x_left || ix > rect.right() {
                            continue;
                        }
                        painter.line_segment(
                            [Pos2::new(ix, cur_y), Pos2::new(ix, cur_y + row_h)],
                            Stroke::new(2.0, pal.read_insertion),
                        );
                        painter.line_segment(
                            [
                                Pos2::new(ix - 2.5, cur_y + 0.5),
                                Pos2::new(ix + 2.5, cur_y + 0.5),
                            ],
                            Stroke::new(1.5, pal.read_insertion),
                        );
                        painter.line_segment(
                            [
                                Pos2::new(ix - 2.5, cur_y + row_h - 0.5),
                                Pos2::new(ix + 2.5, cur_y + row_h - 0.5),
                            ],
                            Stroke::new(1.5, pal.read_insertion),
                        );
                    }

                    // Hit test for click & hover
                    let hit_rect = Rect::from_min_max(
                        Pos2::new(rx0, cur_y),
                        Pos2::new(rx1.max(rx0 + 3.0), cur_y + row_h),
                    );
                    if let Some(cp) = click_pos {
                        if hit_rect.contains(cp) {
                            out.inspected = Some(InspectedItem::Read {
                                track_name: track.name.clone(),
                                read: read.clone(),
                            });
                        }
                    }
                    if let Some(hp) = hover_pos {
                        if hit_rect.contains(hp) {
                            out.hover_status = Some(format!(
                                "Read {} | {}:{}-{} | CIGAR {} | MAPQ {} | TLEN {}",
                                read.qname,
                                read.chrom,
                                format_bp_number(read.start),
                                format_bp_number(read.end),
                                read.cigar_string(),
                                read.mapq,
                                read.tlen
                            ));
                        }
                    }
                }
            }
            cur_y += row_h + row_gap;
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn render_variant_canvas(
    painter: &egui::Painter,
    header_rect: Rect,
    header_painter: &egui::Painter,
    rect: Rect,
    res: &VariantQueryResult,
    track: &Track,
    vp: &Viewport,
    pal: &IgvPalette,
    click_pos: Option<Pos2>,
    hover_pos: Option<Pos2>,
    out: &mut TrackInteraction,
) {
    let x_left = rect.left();
    let width = rect.width();
    let site_h = 24.0f32;

    // Top site summary bar
    painter.line_segment(
        [
            Pos2::new(x_left, rect.top() + site_h),
            Pos2::new(rect.right(), rect.top() + site_h),
        ],
        Stroke::new(0.8, pal.track_border),
    );

    for v in &res.variants {
        let (x0, x1) = vp.interval_to_x(v.pos, v.end, x_left, width);
        let w = (x1 - x0).max(4.0);
        let af = v.allele_freq.unwrap_or(0.5).clamp(0.08, 1.0);
        let bh = af * (site_h - 4.0);
        let col = match v.variant_type {
            VariantType::Snv => pal.var_het,
            VariantType::Insertion | VariantType::Deletion | VariantType::Sv => pal.var_indel,
            VariantType::Mnv => pal.var_hom_alt,
        };
        let vr = Rect::from_min_max(
            Pos2::new(x0, rect.top() + site_h - bh),
            Pos2::new(x0 + w, rect.top() + site_h),
        );
        painter.rect_filled(vr, 1.0, col);

        // Full-column hit box for variant click/hover
        let col_hit = Rect::from_min_max(
            Pos2::new(x0 - 2.0, rect.top()),
            Pos2::new(x0 + w + 2.0, rect.bottom()),
        );
        if let Some(cp) = click_pos {
            if col_hit.contains(cp) {
                out.inspected = Some(InspectedItem::Variant {
                    track_name: track.name.clone(),
                    variant: v.clone(),
                });
            }
        }
        if let Some(hp) = hover_pos {
            if col_hit.contains(hp) {
                out.hover_status = Some(format!(
                    "Variant {} ({}:{}) {}>{} | ALT1 AF {} | {}",
                    v.id,
                    v.chrom,
                    format_bp_number(v.pos),
                    v.ref_allele,
                    v.alt_alleles.join(","),
                    v.allele_freq
                        .map_or_else(|| "unknown".to_owned(), |af| format!("{:.1}%", af * 100.)),
                    v.filter
                ));
            }
        }
    }

    // Per-sample genotype matrix
    if !res.samples.is_empty() {
        let start_y = rect.top() + site_h + 3.0;
        let avail_h = (rect.height() - site_h - 6.0).max(12.0);
        let row_h = (avail_h / res.samples.len() as f32).clamp(8.0, 18.0);

        for (si, sample) in res.samples.iter().enumerate() {
            let ry = start_y + si as f32 * row_h;
            if ry + row_h > rect.bottom() {
                break;
            }
            // Sample name in left track header (below subtitle)
            if ry + row_h * 0.5 > header_rect.top() + 38.0 {
                header_painter.text(
                    Pos2::new(header_rect.right() - 8.0, ry + row_h * 0.5),
                    Align2::RIGHT_CENTER,
                    sample,
                    FontId::monospace(8.5),
                    pal.text_muted,
                );
            }

            // Subtle row separator
            painter.line_segment(
                [
                    Pos2::new(x_left, ry + row_h),
                    Pos2::new(rect.right(), ry + row_h),
                ],
                Stroke::new(0.4, pal.grid_line),
            );

            for v in &res.variants {
                if let Some(gt) = v.genotypes.get(si) {
                    let (x0, x1) = vp.interval_to_x(v.pos, v.end, x_left, width);
                    let w = (x1 - x0).max(5.0);
                    let col = match gt.call {
                        GenotypeCall::HomRef => pal.var_hom_ref,
                        GenotypeCall::Het => pal.var_het,
                        GenotypeCall::HomAlt => pal.var_hom_alt,
                        GenotypeCall::NoCall => pal.var_no_call,
                    };
                    let gr = Rect::from_min_max(
                        Pos2::new(x0, ry + 1.5),
                        Pos2::new(x0 + w, ry + row_h - 1.5),
                    );
                    painter.rect_filled(gr, 1.0, col);
                }
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn render_annotation_canvas(
    painter: &egui::Painter,
    rect: Rect,
    feats: &[AnnotationFeature],
    track: &Track,
    vp: &Viewport,
    pal: &IgvPalette,
    click_pos: Option<Pos2>,
    hover_pos: Option<Pos2>,
    out: &mut TrackInteraction,
) {
    let x_left = rect.left();
    let width = rect.width();
    let rows = &track.layout.features;
    let row_h = 26.0f32;
    let mut cur_y = rect.top() + 6.0;

    for row in rows {
        if cur_y + 12.0 > rect.bottom() {
            break;
        }
        let mid_y = cur_y + 6.0;

        for &idx in row {
            let f = &feats[idx];
            let (x0, x1) = vp.interval_to_x(f.start, f.end, x_left, width);
            if x1 < x_left || x0 > rect.right() {
                continue;
            }
            let base_col = f
                .rgb
                .map(|[r, g, b]| Color32::from_rgb(r, g, b))
                .or_else(|| {
                    track
                        .custom_color
                        .map(|[r, g, b]| Color32::from_rgb(r, g, b))
                })
                .unwrap_or(pal.gene_cds);

            if f.subfeatures.is_empty() {
                // BED-style feature (with optional thickStart/thickEnd)
                let fr = Rect::from_min_max(
                    Pos2::new(x0, cur_y + 2.0),
                    Pos2::new(x1.max(x0 + 2.0), cur_y + 10.0),
                );
                painter.rect_filled(fr, 2.0, base_col);
                if let (Some(ts), Some(te)) = (f.thick_start, f.thick_end) {
                    let (tx0, tx1) = vp.interval_to_x(ts, te, x_left, width);
                    painter.rect_filled(
                        Rect::from_min_max(
                            Pos2::new(tx0, cur_y),
                            Pos2::new(tx1.max(tx0 + 2.0), cur_y + 12.0),
                        ),
                        2.0,
                        base_col,
                    );
                }
            } else {
                // Intron backbone line
                let line_x0 = x0.max(x_left);
                let line_x1 = x1.min(rect.right());
                painter.line_segment(
                    [Pos2::new(line_x0, mid_y), Pos2::new(line_x1, mid_y)],
                    Stroke::new(1.5, base_col),
                );

                // Directional strand chevrons along introns
                if f.strand != Strand::Unknown {
                    let step = 22.0f32;
                    let mut ax = line_x0 + 10.0;
                    while ax < line_x1 - 8.0 {
                        let dir = if f.strand == Strand::Plus { 3.5 } else { -3.5 };
                        painter.line_segment(
                            [Pos2::new(ax - dir, mid_y - 3.0), Pos2::new(ax, mid_y)],
                            Stroke::new(1.1, base_col),
                        );
                        painter.line_segment(
                            [Pos2::new(ax - dir, mid_y + 3.0), Pos2::new(ax, mid_y)],
                            Stroke::new(1.1, base_col),
                        );
                        ax += step;
                    }
                }

                // Draw UTRs first, then CDS/Exon boxes on top
                for pass in 0..2 {
                    for sub in &f.subfeatures {
                        let is_utr =
                            matches!(sub.kind, SubFeatureKind::Utr5 | SubFeatureKind::Utr3);
                        if (pass == 0 && !is_utr) || (pass == 1 && is_utr) {
                            continue;
                        }
                        let (sx0, sx1) = vp.interval_to_x(sub.start, sub.end, x_left, width);
                        let (sy0, sy1, scol) = if is_utr {
                            (cur_y + 3.0, cur_y + 9.0, pal.gene_utr)
                        } else {
                            (cur_y, cur_y + 12.0, base_col)
                        };
                        painter.rect_filled(
                            Rect::from_min_max(
                                Pos2::new(sx0, sy0),
                                Pos2::new(sx1.max(sx0 + 1.5), sy1),
                            ),
                            1.0,
                            scol,
                        );
                    }
                }
            }

            // Feature name label centered below glyph
            if !f.name.is_empty() && (x1 - x0) >= 14.0 {
                let lx = ((x0.max(x_left) + x1.min(rect.right())) * 0.5)
                    .clamp(x_left + 24.0, rect.right() - 24.0);
                let strand_tag = match f.strand {
                    Strand::Plus => " (+)",
                    Strand::Minus => " (-)",
                    Strand::Unknown => "",
                };
                painter.text(
                    Pos2::new(lx, cur_y + 19.0),
                    Align2::CENTER_CENTER,
                    format!("{}{}", f.name, strand_tag),
                    FontId::proportional(9.5),
                    pal.text_primary,
                );
            }

            let hit = Rect::from_min_max(
                Pos2::new(x0, cur_y - 1.0),
                Pos2::new(x1.max(x0 + 4.0), cur_y + 22.0),
            );
            if let Some(cp) = click_pos {
                if hit.contains(cp) {
                    out.inspected = Some(InspectedItem::Feature {
                        track_name: track.name.clone(),
                        feature: f.clone(),
                    });
                }
            }
            if let Some(hp) = hover_pos {
                if hit.contains(hp) {
                    out.hover_status = Some(format!(
                        "{} ({}) | {}:{}-{} | {} exons/blocks",
                        if f.name.is_empty() { &f.id } else { &f.name },
                        f.feature_type,
                        f.chrom,
                        format_bp_number(f.start),
                        format_bp_number(f.end),
                        f.subfeatures.len()
                    ));
                }
            }
        }
        cur_y += row_h;
    }
}

#[allow(clippy::too_many_arguments)]
fn render_signal_canvas(
    painter: &egui::Painter,
    rect: Rect,
    bins: &[SignalBin],
    track: &Track,
    vp: &Viewport,
    pal: &IgvPalette,
    hover_pos: Option<Pos2>,
    out: &mut TrackInteraction,
) {
    if bins.is_empty() {
        return;
    }
    let x_left = rect.left();
    let width = rect.width();

    let transform = |v: f32| -> f32 {
        if track.signal_opts.scale_mode == SignalScaleMode::Log {
            v.signum() * (1.0 + v.abs()).ln()
        } else {
            v
        }
    };

    let (min_v, mut max_v) = match track.signal_opts.scale_mode {
        SignalScaleMode::Fixed { min, max } => (min, max),
        SignalScaleMode::Auto | SignalScaleMode::Log => {
            let mn = bins
                .iter()
                .map(|b| transform(b.value))
                .fold(0.0f32, f32::min);
            let mx = bins
                .iter()
                .map(|b| transform(b.value))
                .fold(0.0f32, f32::max);
            (mn.min(0.0), mx.max(0.5))
        }
    };
    if (max_v - min_v).abs() < 1e-6 {
        max_v = min_v + 1.0;
    }

    let pad_t = 8.0f32;
    let pad_b = 5.0f32;
    let plot_h = (rect.height() - pad_t - pad_b).max(10.0);
    let val_to_y = |v: f32| -> f32 {
        let clamped = v.clamp(min_v, max_v);
        rect.top() + pad_t + (1.0 - (clamped - min_v) / (max_v - min_v)) * plot_h
    };
    let zero_y = val_to_y(0.0);

    // Zero baseline
    painter.line_segment(
        [Pos2::new(x_left, zero_y), Pos2::new(rect.right(), zero_y)],
        Stroke::new(0.8, pal.track_border),
    );

    let pos_col = track
        .custom_color
        .map(|[r, g, b]| Color32::from_rgb(r, g, b))
        .unwrap_or(pal.signal_pos);
    let neg_col = pal.signal_neg;

    match track.signal_opts.style {
        SignalStyle::Bar | SignalStyle::Area => {
            for b in bins {
                let (x0, x1) = vp.interval_to_x(b.start, b.end, x_left, width);
                if x1 < x_left || x0 > rect.right() {
                    continue;
                }
                let tv = transform(b.value);
                let vy = val_to_y(tv);
                let top = vy.min(zero_y);
                let bot = vy.max(zero_y);
                let col = if tv >= 0.0 { pos_col } else { neg_col };
                let x1 = if track.signal_opts.style == SignalStyle::Area {
                    x1.max(x0 + 1.2)
                } else {
                    (x1 - 0.6).max(x0 + 1.0)
                };
                painter.rect_filled(
                    Rect::from_min_max(Pos2::new(x0, top), Pos2::new(x1, bot.max(top + 0.8))),
                    0.0,
                    col,
                );
            }
        }
        SignalStyle::Line => {
            let mut pts = Vec::with_capacity(bins.len());
            for b in bins {
                let (x0, x1) = vp.interval_to_x(b.start, b.end, x_left, width);
                pts.push(Pos2::new((x0 + x1) * 0.5, val_to_y(transform(b.value))));
            }
            if pts.len() >= 2 {
                painter.add(Shape::line(pts, Stroke::new(1.6, pos_col)));
            }
        }
    }

    // Y-axis range label
    painter.text(
        Pos2::new(x_left + 4.0, rect.top() + 8.0),
        Align2::LEFT_CENTER,
        format!("[{:.1} - {:.1}]", min_v, max_v),
        FontId::monospace(8.5),
        pal.text_muted,
    );

    if let Some(hp) = hover_pos {
        if rect.contains(hp) {
            let bp = vp.x_to_bp(hp.x, x_left, width);
            if let Some(b) = bins.iter().find(|b| bp >= b.start && bp <= b.end) {
                out.hover_status = Some(format!(
                    "{} | {}:{} | Value: {:.3}",
                    track.name,
                    vp.locus.chrom,
                    format_bp_number(bp),
                    b.value
                ));
            }
        }
    }
}
