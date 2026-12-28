use egui::{Align2, Color32, FontId, Pos2, Rect, Response, Sense, Shape, Stroke, Ui, Vec2};

use crate::core::color::IgvPalette;
use crate::core::cytoband::{CytoBandSet, CytoStain};
use crate::core::genome::{complement_base, translate_slice_frame};
use crate::core::locus::{GenomicLocus, Viewport, format_bp_number, format_span};
use crate::ui::blat_panel::BlatIdeogramMarker;

pub struct IdeogramAction {
    pub jump_to: Option<GenomicLocus>,
    pub drag_zoom: Option<GenomicLocus>,
    pub toggle_reverse_seq: bool,
    pub copy_seq: Option<bool>, // Some(false) = forward, Some(true) = revcomp
}

/// Render the chromosome ideogram bar.
/// - If a UCSC `cytoBand.txt` is loaded for this chromosome, renders true cytogenetic Giemsa bands
///   (`gneg`, `gpos25..100`, red tapered `acen` centromere, `gvar`, `stalk`) with band tooltips.
/// - If no CytoBand file is loaded, renders a clean, neutral chromosome bar with proportional scale
///   ticks (never showing fake centromeres or fake bands).
pub fn draw_ideogram(
    ui: &mut Ui,
    viewport: &Viewport,
    cytobands: &CytoBandSet,
    palette: &IgvPalette,
    left_panel_w: f32,
    blat_markers: &[BlatIdeogramMarker],
) -> Option<GenomicLocus> {
    let total_w = ui.available_width().max(left_panel_w + 200.0);
    let height = 26.0;
    let (rect, _) = ui.allocate_exact_size(Vec2::new(total_w, height), Sense::hover());

    let painter = ui.painter_at(rect);
    painter.rect_filled(rect, 0.0, palette.header_bg);
    painter.line_segment(
        [rect.left_bottom(), rect.right_bottom()],
        Stroke::new(1.0, palette.track_border),
    );

    // Left chromosome title
    painter.text(
        Pos2::new(rect.left() + 10.0, rect.center().y),
        Align2::LEFT_CENTER,
        format!(
            "{} ({})",
            viewport.locus.chrom,
            format_span(viewport.chrom_len)
        ),
        FontId::proportional(11.5),
        palette.text_primary,
    );

    let bar_rect = Rect::from_min_max(
        Pos2::new(rect.left() + left_panel_w + 8.0, rect.top() + 5.0),
        Pos2::new(rect.right() - 8.0, rect.bottom() - 5.0),
    );
    let response = ui.interact(
        bar_rect,
        ui.id().with("ideogram_bar"),
        Sense::click_and_drag(),
    );
    let chr_len = viewport.chrom_len.max(1) as f64;
    let mut hover_tip: Option<String> = None;

    if let Some(bands) = cytobands.bands_for(&viewport.locus.chrom) {
        // Real cytogenetic Giemsa banding!
        let mut acen_seen = 0usize;
        let pointer_x = if response.hovered() {
            ui.input(|i| i.pointer.hover_pos()).map(|p| p.x)
        } else {
            None
        };

        for band in bands {
            let f0 = ((band.start.saturating_sub(1)) as f64 / chr_len).clamp(0.0, 1.0) as f32;
            let f1 = (band.end as f64 / chr_len).clamp(0.0, 1.0) as f32;
            let bx0 = bar_rect.left() + f0 * bar_rect.width();
            let bx1 = (bar_rect.left() + f1 * bar_rect.width()).max(bx0 + 0.8);

            if let Some(px) = pointer_x {
                if px >= bx0 && px <= bx1 {
                    hover_tip = Some(format!(
                        "{}{}  |  {}-{}\nStain: {}",
                        viewport.locus.chrom,
                        band.name,
                        format_bp_number(band.start),
                        format_bp_number(band.end),
                        band.stain.label()
                    ));
                }
            }

            if band.stain == CytoStain::Acen {
                // Classic tapered red centromere triangles meeting at constriction
                let col = Color32::from_rgb(192, 57, 43);
                let cy = bar_rect.center().y;
                let poly = if acen_seen == 0 {
                    vec![
                        Pos2::new(bx0, bar_rect.top()),
                        Pos2::new(bx1, cy),
                        Pos2::new(bx0, bar_rect.bottom()),
                    ]
                } else {
                    vec![
                        Pos2::new(bx0, cy),
                        Pos2::new(bx1, bar_rect.top()),
                        Pos2::new(bx1, bar_rect.bottom()),
                    ]
                };
                acen_seen += 1;
                painter.add(Shape::convex_polygon(poly, col, Stroke::NONE));
            } else {
                let shade = match band.stain {
                    CytoStain::Gneg => Color32::from_rgb(242, 245, 250),
                    CytoStain::Gpos25 => Color32::from_rgb(198, 206, 218),
                    CytoStain::Gpos50 => Color32::from_rgb(144, 154, 170),
                    CytoStain::Gpos75 => Color32::from_rgb(94, 104, 120),
                    CytoStain::Gpos100 => Color32::from_rgb(48, 56, 68),
                    CytoStain::Gvar => Color32::from_rgb(160, 178, 206),
                    CytoStain::Stalk => Color32::from_rgb(180, 198, 224),
                    CytoStain::Unknown => Color32::from_rgb(212, 218, 228),
                    CytoStain::Acen => unreachable!(),
                };
                let r = Rect::from_min_max(
                    Pos2::new(bx0, bar_rect.top()),
                    Pos2::new(bx1, bar_rect.bottom()),
                );
                painter.rect_filled(r, 0.0, shade);
            }
        }
    } else {
        // Honest neutral chromosome bar (no fake bands or centromeres)
        let fill = if palette.mode == crate::core::color::ThemeMode::Light {
            Color32::from_rgb(228, 233, 242)
        } else {
            Color32::from_rgb(44, 52, 66)
        };
        painter.rect_filled(bar_rect, 4.0, fill);

        // Subtle 10% proportional coordinate tick marks along chromosome
        for step in 1..10 {
            let tx = bar_rect.left() + (step as f32 / 10.0) * bar_rect.width();
            painter.line_segment(
                [
                    Pos2::new(tx, bar_rect.top() + 3.0),
                    Pos2::new(tx, bar_rect.bottom() - 3.0),
                ],
                Stroke::new(0.8, palette.track_border),
            );
        }

        if response.hovered() {
            if let Some(pos) = ui.input(|i| i.pointer.hover_pos()) {
                let frac = ((pos.x - bar_rect.left()) / bar_rect.width()).clamp(0.0, 1.0) as f64;
                let bp = (frac * chr_len).round().max(1.0) as u64;
                hover_tip = Some(format!(
                    "{}:{} (click/drag to navigate)\nNo CytoBand file loaded -- use File -> Load CytoBand... for cytogenetic G-bands",
                    viewport.locus.chrom,
                    format_bp_number(bp)
                ));
            }
        }
    }

    // Outer border of chromosome capsule
    painter.rect_stroke(
        bar_rect,
        4.0,
        Stroke::new(1.0, palette.track_border),
        egui::StrokeKind::Inside,
    );

    // BLAT alignment hit markers along this chromosome (unselected first, then active on top)
    for selected_pass in [false, true] {
        for m in blat_markers {
            if m.is_selected != selected_pass {
                continue;
            }
            let mf0 = ((m.start.saturating_sub(1)) as f64 / chr_len).clamp(0.0, 1.0) as f32;
            let mf1 = (m.end as f64 / chr_len).clamp(0.0, 1.0) as f32;
            let mx0 = bar_rect.left() + mf0 * bar_rect.width();
            let mx1 = (bar_rect.left() + mf1 * bar_rect.width()).max(mx0 + if m.is_selected { 3.0 } else { 2.0 });
            let mr = Rect::from_min_max(
                Pos2::new(
                    mx0.clamp(bar_rect.left(), bar_rect.right() - 2.0),
                    bar_rect.top() - if m.is_selected { 1.5 } else { 0.0 },
                ),
                Pos2::new(
                    mx1.clamp(bar_rect.left() + 2.0, bar_rect.right()),
                    bar_rect.bottom() + if m.is_selected { 1.5 } else { 0.0 },
                ),
            );
            let col = if m.is_selected {
                Color32::from_rgb(245, 158, 11)
            } else if m.is_minus {
                Color32::from_rgba_unmultiplied(59, 130, 246, 210)
            } else {
                Color32::from_rgba_unmultiplied(16, 185, 129, 210)
            };
            painter.rect_filled(mr, 1.0, col);
        }
    }

    // Viewport red box indicator
    let f0 = ((viewport.locus.start - 1) as f64 / chr_len) as f32;
    let f1 = (viewport.locus.end as f64 / chr_len) as f32;
    let vx0 = bar_rect.left() + f0 * bar_rect.width();
    let vx1 = (bar_rect.left() + f1 * bar_rect.width()).max(vx0 + 4.0);
    let vp_rect = Rect::from_min_max(
        Pos2::new(
            vx0.clamp(bar_rect.left(), bar_rect.right() - 4.0),
            bar_rect.top() - 2.0,
        ),
        Pos2::new(
            vx1.clamp(bar_rect.left() + 4.0, bar_rect.right()),
            bar_rect.bottom() + 2.0,
        ),
    );
    painter.rect_filled(
        vp_rect,
        1.5,
        Color32::from_rgba_unmultiplied(239, 68, 68, 70),
    );
    painter.rect_stroke(
        vp_rect,
        1.5,
        Stroke::new(1.8, Color32::from_rgb(220, 38, 38)),
        egui::StrokeKind::Outside,
    );

    if let Some(tip) = hover_tip {
        response.clone().on_hover_text(tip);
    }

    // Click or drag on ideogram to jump center there
    if response.clicked() || response.dragged() {
        if let Some(pos) = response.interact_pointer_pos() {
            let frac = ((pos.x - bar_rect.left()) / bar_rect.width()).clamp(0.0, 1.0) as f64;
            let center = (frac * chr_len).round().max(1.0) as u64;
            let half = viewport.locus.len() / 2;
            let mut next = GenomicLocus::new(
                viewport.locus.chrom.clone(),
                center.saturating_sub(half).max(1),
                center.saturating_add(half).max(1),
            );
            next.clamp(viewport.chrom_len);
            return Some(next);
        }
    }

    None
}

/// Render the genomic coordinate ruler with drag-to-zoom selection.
pub fn draw_ruler(
    ui: &mut Ui,
    viewport: &Viewport,
    palette: &IgvPalette,
    left_panel_w: f32,
    ruler_drag_start: &mut Option<f32>,
    hover_x: Option<f32>,
) -> Option<GenomicLocus> {
    let total_w = ui.available_width().max(left_panel_w + 200.0);
    let data_w = total_w - left_panel_w;
    let height = 28.0;
    let (rect, _) = ui.allocate_exact_size(Vec2::new(total_w, height), Sense::hover());
    let data_rect = Rect::from_min_max(
        Pos2::new(rect.left() + left_panel_w, rect.top()),
        rect.right_bottom(),
    );
    let response = ui.interact(
        data_rect,
        ui.id().with("genomic_ruler"),
        Sense::click_and_drag(),
    );

    let painter = ui.painter_at(rect);
    painter.rect_filled(rect, 0.0, palette.header_bg);
    painter.line_segment(
        [rect.left_bottom(), rect.right_bottom()],
        Stroke::new(1.0, palette.track_border),
    );
    painter.line_segment(
        [
            Pos2::new(rect.left() + left_panel_w, rect.top()),
            Pos2::new(rect.left() + left_panel_w, rect.bottom()),
        ],
        Stroke::new(1.0, palette.track_border),
    );

    // Span badge on the left
    painter.text(
        Pos2::new(rect.left() + 10.0, rect.center().y),
        Align2::LEFT_CENTER,
        format!("Window: {}", format_span(viewport.locus.len())),
        FontId::proportional(10.5),
        palette.text_muted,
    );

    // Major ticks
    let tick_step = viewport.tick_interval(data_w);
    let first_tick = ((viewport.locus.start + tick_step - 1) / tick_step) * tick_step;
    let mut t = first_tick;
    while t <= viewport.locus.end {
        let tx = viewport.bp_to_x(t, data_rect.left(), data_w);
        if tx >= data_rect.left() && tx <= data_rect.right() {
            painter.line_segment(
                [
                    Pos2::new(tx, rect.bottom() - 7.0),
                    Pos2::new(tx, rect.bottom()),
                ],
                Stroke::new(1.0, palette.ruler_tick),
            );
            painter.text(
                Pos2::new(tx, rect.top() + 9.0),
                Align2::CENTER_CENTER,
                format_bp_number(t),
                FontId::monospace(9.5),
                palette.text_primary,
            );
        }
        t = t.saturating_add(tick_step);
    }

    // Drag-to-zoom selection
    let mut zoom_locus = None;
    if response.drag_started() {
        *ruler_drag_start = response.interact_pointer_pos().map(|p| p.x);
    }
    if let Some(start_x) = *ruler_drag_start {
        if let Some(cur_pos) = ui.input(|i| i.pointer.hover_pos()) {
            let x0 = start_x
                .min(cur_pos.x)
                .clamp(data_rect.left(), data_rect.right());
            let x1 = start_x
                .max(cur_pos.x)
                .clamp(data_rect.left(), data_rect.right());
            let sel_rect =
                Rect::from_min_max(Pos2::new(x0, rect.top()), Pos2::new(x1, rect.bottom()));
            painter.rect_filled(sel_rect, 0.0, palette.highlight_region);
            painter.rect_stroke(
                sel_rect,
                0.0,
                Stroke::new(1.2, Color32::from_rgb(235, 59, 90)),
                egui::StrokeKind::Inside,
            );
            if response.drag_stopped() {
                if (x1 - x0) >= 6.0 {
                    let b0 = viewport.x_to_bp(x0, data_rect.left(), data_w);
                    let b1 = viewport.x_to_bp(x1, data_rect.left(), data_w);
                    if b1 > b0 {
                        zoom_locus = Some(GenomicLocus::new(viewport.locus.chrom.clone(), b0, b1));
                    }
                }
                *ruler_drag_start = None;
            }
        } else if response.drag_stopped() {
            *ruler_drag_start = None;
        }
    }

    // Hover crosshair tick
    if let Some(hx) = hover_x {
        if hx >= data_rect.left() && hx <= data_rect.right() {
            painter.line_segment(
                [Pos2::new(hx, rect.top()), Pos2::new(hx, rect.bottom())],
                Stroke::new(1.0, palette.crosshair),
            );
        }
    }

    response.on_hover_text("Drag horizontally on ruler to zoom into region");
    zoom_locus
}

/// Render the Reference Sequence strip + optional 3-frame amino acid translation.
#[allow(clippy::too_many_arguments)]
pub fn draw_reference_sequence(
    ui: &mut Ui,
    viewport: &Viewport,
    ref_seq: &[u8],
    palette: &IgvPalette,
    left_panel_w: f32,
    show_translation: bool,
    reverse_strand: &mut bool,
) -> (Response, Option<bool>) {
    let total_w = ui.available_width().max(left_panel_w + 200.0);
    let data_w = total_w - left_panel_w;
    let px_per_bp = viewport.px_per_bp(data_w);
    let show_aa = show_translation && px_per_bp >= 3.0 && !ref_seq.is_empty();
    let seq_h = 20.0;
    let aa_row_h = 13.0;
    let height = if show_aa {
        seq_h + 3.0 * aa_row_h + 4.0
    } else {
        seq_h + 4.0
    };

    let (rect, response) = ui.allocate_exact_size(Vec2::new(total_w, height), Sense::click());
    let data_rect = Rect::from_min_max(
        Pos2::new(rect.left() + left_panel_w, rect.top()),
        rect.right_bottom(),
    );

    let painter = ui.painter_at(rect);
    painter.rect_filled(rect, 0.0, palette.canvas_bg);
    painter.rect_filled(
        Rect::from_min_max(
            rect.left_top(),
            Pos2::new(rect.left() + left_panel_w, rect.bottom()),
        ),
        0.0,
        palette.header_bg,
    );
    painter.line_segment(
        [rect.left_bottom(), rect.right_bottom()],
        Stroke::new(1.0, palette.track_border),
    );
    painter.line_segment(
        [
            Pos2::new(rect.left() + left_panel_w, rect.top()),
            Pos2::new(rect.left() + left_panel_w, rect.bottom()),
        ],
        Stroke::new(1.0, palette.track_border),
    );

    // Left label & strand flip click target
    let strand_badge = if *reverse_strand {
        "Sequence (-)"
    } else {
        "Sequence (+)"
    };
    let label_rect = Rect::from_min_size(
        Pos2::new(rect.left() + 6.0, rect.top() + 2.0),
        Vec2::new(left_panel_w - 12.0, 18.0),
    );
    let label_resp = ui.interact(
        label_rect,
        ui.id().with("seq_strand_toggle"),
        Sense::click(),
    );
    painter.text(
        Pos2::new(rect.left() + 10.0, rect.top() + 11.0),
        Align2::LEFT_CENTER,
        strand_badge,
        FontId::proportional(10.5),
        palette.text_primary,
    );
    if label_resp.clicked() {
        *reverse_strand = !*reverse_strand;
    }
    label_resp.on_hover_text("Click to flip reference sequence strand (+ / -)");

    if show_aa {
        for f in 0..3 {
            let fy = rect.top() + seq_h + 2.0 + f as f32 * aa_row_h + aa_row_h * 0.5;
            painter.text(
                Pos2::new(rect.left() + 16.0, fy),
                Align2::LEFT_CENTER,
                format!("Frame {}", f + 1),
                FontId::monospace(9.0),
                palette.text_muted,
            );
        }
    }

    let data_painter = ui.painter_at(data_rect);
    if !ref_seq.is_empty() && px_per_bp >= 1.2 {
        let base_top = rect.top() + 2.0;
        let base_bot = rect.top() + seq_h - 1.0;

        for (i, &raw_b) in ref_seq.iter().enumerate() {
            let b = if *reverse_strand {
                complement_base(raw_b)
            } else {
                raw_b
            };
            let bp = viewport.locus.start + i as u64;
            let (x0, x1) = viewport.interval_to_x(bp, bp, data_rect.left(), data_w);
            if x1 < data_rect.left() || x0 > data_rect.right() {
                continue;
            }
            let r = Rect::from_min_max(
                Pos2::new(x0, base_top),
                Pos2::new(x1.max(x0 + 1.0), base_bot),
            );
            data_painter.rect_filled(r, 0.0, palette.base_color(b));
            if px_per_bp >= 7.5 {
                data_painter.text(
                    r.center(),
                    Align2::CENTER_CENTER,
                    (b as char).to_string(),
                    FontId::monospace(10.0),
                    Color32::WHITE,
                );
            }
        }

        // 3-frame translation strips
        if show_aa {
            for frame in 0..3u64 {
                let fy0 = rect.top() + seq_h + 2.0 + frame as f32 * aa_row_h;
                let fy1 = fy0 + aa_row_h - 1.0;
                let codons =
                    translate_slice_frame(ref_seq, viewport.locus.start, frame, *reverse_strand);
                for (idx, (codon_pos, aa)) in codons.into_iter().enumerate() {
                    let (cx0, cx1) =
                        viewport.interval_to_x(codon_pos, codon_pos + 2, data_rect.left(), data_w);
                    if cx1 < data_rect.left() || cx0 > data_rect.right() {
                        continue;
                    }
                    let cr = Rect::from_min_max(Pos2::new(cx0, fy0), Pos2::new(cx1, fy1));
                    let bg = palette.amino_acid_color(aa, idx);
                    data_painter.rect_filled(cr, 0.0, bg);
                    if (cx1 - cx0) >= 8.0 {
                        let fg = if aa == 'M' || aa == '*' {
                            Color32::WHITE
                        } else {
                            palette.text_primary
                        };
                        data_painter.text(
                            cr.center(),
                            Align2::CENTER_CENTER,
                            aa.to_string(),
                            FontId::monospace(9.0),
                            fg,
                        );
                    }
                }
            }
        }
    } else {
        data_painter.text(
            data_rect.center(),
            Align2::CENTER_CENTER,
            "Zoom in (< 800 bp) to view reference sequence & 3-frame translation",
            FontId::proportional(10.0),
            palette.text_muted,
        );
    }

    let mut copy_req = None;
    response.context_menu(|ui| {
        if ui.button("Flip Strand (+ / -)").clicked() {
            *reverse_strand = !*reverse_strand;
            ui.close_menu();
        }
        if ui
            .add_enabled(
                !ref_seq.is_empty(),
                egui::Button::new("Copy Reference Sequence (Forward)"),
            )
            .clicked()
        {
            copy_req = Some(false);
            ui.close_menu();
        }
        if ui
            .add_enabled(
                !ref_seq.is_empty(),
                egui::Button::new("Copy Reverse Complement"),
            )
            .clicked()
        {
            copy_req = Some(true);
            ui.close_menu();
        }
    });

    (response, copy_req)
}
