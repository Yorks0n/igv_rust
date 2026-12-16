use anyhow::{Context, Result, anyhow};
use std::fmt::Write as FmtWrite;
use std::fs;
use std::path::Path;

use crate::core::color::{IgvPalette, color_to_hex, color_to_svg_rgba};
use crate::core::locus::{Viewport, format_bp_number, format_span};
use crate::formats::alignment::{DisplayMode, PairOrientation, ReadColorBy, pack_alignments};
use crate::formats::annotation::{Strand, SubFeatureKind, pack_features};
use crate::formats::signal::{SignalScaleMode, SignalStyle};
use crate::formats::variant::GenotypeCall;
use crate::formats::{Track, TrackCache};
use crate::session::RegionBookmark;

/// Render the entire current IGV canvas (header, ruler, reference sequence, all visible tracks, ROIs)
/// into crisp publication-grade SVG markup.
#[allow(clippy::too_many_arguments)]
pub fn render_viewport_svg(
    viewport: &Viewport,
    ref_seq: &[u8],
    tracks: &[Track],
    bookmarks: &[RegionBookmark],
    palette: &IgvPalette,
    canvas_width: f32,
) -> String {
    let left_panel_w = 190.0f32;
    let data_w = (canvas_width - left_panel_w).max(400.0);
    let total_w = left_panel_w + data_w;

    let ruler_h = 34.0f32;
    let ref_h = 26.0f32;
    let track_gap = 2.0f32;

    let visible_tracks: Vec<&Track> = tracks.iter().filter(|t| t.visible).collect();
    let total_h: f32 = ruler_h
        + ref_h
        + visible_tracks
            .iter()
            .map(|t| t.height + track_gap)
            .sum::<f32>()
        + 12.0;

    let mut svg = String::with_capacity(64 * 1024);
    let bg_hex = color_to_hex(palette.canvas_bg);
    let header_hex = color_to_hex(palette.header_bg);
    let border_hex = color_to_hex(palette.track_border);
    let text_hex = color_to_hex(palette.text_primary);
    let muted_hex = color_to_hex(palette.text_muted);

    let _ = writeln!(
        svg,
        r#"<svg xmlns="http://www.w3.org/2000/svg" width="{:.0}" height="{:.0}" viewBox="0 0 {:.0} {:.0}">"#,
        total_w, total_h, total_w, total_h
    );
    let _ = writeln!(
        svg,
        r#"<style>text {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif; }}</style>"#
    );
    let _ = writeln!(
        svg,
        r#"<rect x="0" y="0" width="{:.1}" height="{:.1}" fill="{}"/>"#,
        total_w, total_h, bg_hex
    );

    // Clip path for data area
    let _ = writeln!(
        svg,
        r#"<defs><clipPath id="data-clip"><rect x="{:.1}" y="0" width="{:.1}" height="{:.1}"/></clipPath></defs>"#,
        left_panel_w, data_w, total_h
    );

    // 1. Ruler band
    let _ = writeln!(
        svg,
        r#"<rect x="0" y="0" width="{:.1}" height="{:.1}" fill="{}" stroke="{}" stroke-width="1"/>"#,
        total_w, ruler_h, header_hex, border_hex
    );
    let _ = writeln!(
        svg,
        r#"<text x="10" y="15" font-size="11" font-weight="bold" fill="{}">{}</text>"#,
        text_hex,
        xml_escape(&viewport.locus.format_pretty())
    );
    let _ = writeln!(
        svg,
        r#"<text x="10" y="28" font-size="9.5" fill="{}">Span: {}</text>"#,
        muted_hex,
        format_span(viewport.locus.len())
    );

    let tick_step = viewport.tick_interval(data_w);
    let first_tick = ((viewport.locus.start + tick_step - 1) / tick_step) * tick_step;
    let mut t = first_tick;
    while t <= viewport.locus.end {
        let tx = viewport.bp_to_x(t, left_panel_w, data_w);
        let _ = writeln!(
            svg,
            r#"<line x1="{:.1}" y1="{:.1}" x2="{:.1}" y2="{:.1}" stroke="{}" stroke-width="1"/>"#,
            tx,
            ruler_h - 8.0,
            tx,
            ruler_h,
            color_to_hex(palette.ruler_tick)
        );
        let _ = writeln!(
            svg,
            r#"<line x1="{:.1}" y1="{:.1}" x2="{:.1}" y2="{:.1}" stroke="{}" stroke-opacity="0.25" stroke-width="1"/>"#,
            tx, ruler_h, tx, total_h, border_hex
        );
        let _ = writeln!(
            svg,
            r#"<text x="{:.1}" y="19" font-size="9.5" fill="{}" text-anchor="middle">{}</text>"#,
            tx,
            muted_hex,
            format_bp_number(t)
        );
        t = t.saturating_add(tick_step);
    }

    // 2. Reference sequence band
    let mut y = ruler_h;
    let _ = writeln!(
        svg,
        r#"<rect x="0" y="{:.1}" width="{:.1}" height="{:.1}" fill="{}" stroke="{}" stroke-width="0.8"/>"#,
        y, left_panel_w, ref_h, header_hex, border_hex
    );
    let _ = writeln!(
        svg,
        r#"<text x="10" y="{:.1}" font-size="10" font-weight="bold" fill="{}">Reference</text>"#,
        y + 16.5,
        text_hex
    );
    let _ = writeln!(
        svg,
        r#"<rect x="{:.1}" y="{:.1}" width="{:.1}" height="{:.1}" fill="{}" stroke="{}" stroke-width="0.8"/>"#,
        left_panel_w, y, data_w, ref_h, bg_hex, border_hex
    );

    let px_per_bp = viewport.px_per_bp(data_w);
    if !ref_seq.is_empty() && px_per_bp >= 1.5 {
        let _ = writeln!(svg, r#"<g clip-path="url(#data-clip)">"#);
        for (i, &b) in ref_seq.iter().enumerate() {
            let bp = viewport.locus.start + i as u64;
            let (x0, x1) = viewport.interval_to_x(bp, bp, left_panel_w, data_w);
            let w = (x1 - x0).max(1.0);
            let col = color_to_hex(palette.base_color(b));
            let _ = writeln!(
                svg,
                r#"<rect x="{:.2}" y="{:.1}" width="{:.2}" height="{:.1}" fill="{}"/>"#,
                x0,
                y + 3.0,
                w,
                ref_h - 6.0,
                col
            );
            if px_per_bp >= 8.0 {
                let _ = writeln!(
                    svg,
                    r##"<text x="{:.2}" y="{:.1}" font-size="10" font-weight="bold" fill="#ffffff" text-anchor="middle">{}</text>"##,
                    (x0 + x1) * 0.5,
                    y + 16.5,
                    b as char
                );
            }
        }
        let _ = writeln!(svg, "</g>");
    } else {
        let _ = writeln!(
            svg,
            r#"<text x="{:.1}" y="{:.1}" font-size="9.5" fill="{}" text-anchor="middle">Zoom in (&lt; 600 bp) to view reference nucleotides</text>"#,
            left_panel_w + data_w * 0.5,
            y + 16.0,
            muted_hex
        );
    }

    y += ref_h + track_gap;

    // 3. Render ROI vertical bands behind tracks
    let tracks_top_y = y;
    let tracks_bot_y = total_h - 8.0;
    let (roi_fill, roi_alpha) = color_to_svg_rgba(palette.roi_fill);
    let (roi_stroke, _) = color_to_svg_rgba(palette.roi_border);
    for bm in bookmarks {
        if bm.locus.chrom == viewport.locus.chrom
            && bm.locus.end >= viewport.locus.start
            && bm.locus.start <= viewport.locus.end
        {
            let (x0, x1) =
                viewport.interval_to_x(bm.locus.start, bm.locus.end, left_panel_w, data_w);
            let rx = x0.max(left_panel_w);
            let rw = (x1.min(total_w) - rx).max(1.5);
            let _ = writeln!(
                svg,
                r#"<rect x="{:.1}" y="{:.1}" width="{:.1}" height="{:.1}" fill="{}" fill-opacity="{:.2}" stroke="{}" stroke-width="0.8"/>"#,
                rx,
                tracks_top_y,
                rw,
                tracks_bot_y - tracks_top_y,
                roi_fill,
                roi_alpha,
                roi_stroke
            );
        }
    }

    // 4. Render each visible track
    for track in visible_tracks {
        let th = track.height;
        // Left label box
        let _ = writeln!(
            svg,
            r#"<rect x="0" y="{:.1}" width="{:.1}" height="{:.1}" fill="{}" stroke="{}" stroke-width="0.8"/>"#,
            y, left_panel_w, th, header_hex, border_hex
        );
        let _ = writeln!(
            svg,
            r#"<text x="10" y="{:.1}" font-size="10.5" font-weight="bold" fill="{}">{}</text>"#,
            y + 16.0,
            text_hex,
            xml_escape(&truncate_label(&track.name, 24))
        );
        let _ = writeln!(
            svg,
            r#"<text x="10" y="{:.1}" font-size="9" fill="{}">{}</text>"#,
            y + 29.0,
            muted_hex,
            match &track.cache {
                TrackCache::Density{total,..}=>format!("{} · {} records (density)",track.kind.badge(),total),
                TrackCache::Alignment(r) if r.downsampled=>format!("{} / {} reads (sampled)",r.reads.len(),r.eligible),
                _=>track.kind.badge().to_owned(),
            }
        );

        // Data canvas box
        let _ = writeln!(
            svg,
            r#"<rect x="{:.1}" y="{:.1}" width="{:.1}" height="{:.1}" fill="{}" stroke="{}" stroke-width="0.8"/>"#,
            left_panel_w, y, data_w, th, bg_hex, border_hex
        );

        let _ = writeln!(svg, r#"<g clip-path="url(#data-clip)">"#);
        match &track.cache {
            TrackCache::Alignment(res) => {
                svg_render_alignment(
                    &mut svg,
                    res,
                    track,
                    viewport,
                    palette,
                    left_panel_w,
                    y,
                    data_w,
                    th,
                );
            }
            TrackCache::Variant(res) => {
                svg_render_variants(&mut svg, res, viewport, palette, left_panel_w, y, data_w, th);
            }
            TrackCache::Annotation(feats) => {
                svg_render_annotations(
                    &mut svg,
                    feats,
                    track,
                    viewport,
                    palette,
                    left_panel_w,
                    y,
                    data_w,
                    th,
                );
            }
            TrackCache::Signal(bins) | TrackCache::Density{bins,..} => {
                svg_render_signal(
                    &mut svg,
                    bins,
                    track,
                    viewport,
                    palette,
                    left_panel_w,
                    y,
                    data_w,
                    th,
                );
            }
            TrackCache::Empty => {}
            TrackCache::Error(e) | TrackCache::Message(e) => {
                let _ = writeln!(
                    svg,
                    r##"<text x="{:.1}" y="{:.1}" font-size="10" fill="#dc2626">Error: {}</text>"##,
                    left_panel_w + 10.0,
                    y + 20.0,
                    xml_escape(e)
                );
            }
        }
        let _ = writeln!(svg, "</g>");

        y += th + track_gap;
    }

    let _ = writeln!(svg, "</svg>");
    svg
}

/// Export SVG directly to file.
pub fn export_svg_file(svg: &str, path: &Path) -> Result<()> {
    fs::write(path, svg).with_context(|| format!("Failed writing SVG to {}", path.display()))?;
    Ok(())
}

/// Rasterize SVG into a crisp HiDPI PNG (`scale` = 2.0 for Retina quality) using `resvg` + `tiny-skia`.
pub fn export_png_from_svg(svg: &str, path: &Path, scale: f32) -> Result<()> {
    let mut opt = usvg::Options::default();
    opt.fontdb_mut().load_system_fonts();
    let tree = usvg::Tree::from_str(svg, &opt)
        .map_err(|e| anyhow!("SVG parse error during PNG export: {}", e))?;

    let size = tree.size();
    let px_w = ((size.width() * scale).ceil() as u32).max(1);
    let px_h = ((size.height() * scale).ceil() as u32).max(1);

    let mut pixmap = tiny_skia::Pixmap::new(px_w, px_h)
        .ok_or_else(|| anyhow!("Failed allocating {}x{} PNG pixmap", px_w, px_h))?;
    let transform = tiny_skia::Transform::from_scale(scale, scale);
    resvg::render(&tree, transform, &mut pixmap.as_mut());
    pixmap
        .save_png(path)
        .with_context(|| format!("Failed saving PNG to {}", path.display()))?;
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn svg_render_alignment(
    svg: &mut String,
    res: &crate::formats::alignment::AlignmentQueryResult,
    track: &Track,
    vp: &Viewport,
    pal: &IgvPalette,
    x_left: f32,
    y_top: f32,
    width: f32,
    height: f32,
) {
    let opts = &track.alignment_opts;
    let mut cur_y = y_top;

    // Coverage sub-track
    if opts.show_coverage && !res.coverage.is_empty() {
        let cov_h = (height * 0.24).clamp(32.0, 56.0);
        let max_cov = res.coverage.iter().map(|c| c.total).max().unwrap_or(1).max(1);
        let cov_hex = color_to_hex(pal.coverage_gray);
        let len = res.coverage.len();
        let step = (len / 900).max(1);
        for idx in (0..len).step_by(step) {
            let cell = &res.coverage[idx];
            if cell.total == 0 {
                continue;
            }
            let gp = res.coverage_start + idx as u64;
            let (x0, x1) = vp.interval_to_x(gp, gp + step as u64 - 1, x_left, width);
            let bh = (cell.total as f32 / max_cov as f32) * (cov_h - 4.0);
            let bw = (x1 - x0).max(1.0);
            if cell.non_ref_fraction() >= opts.allele_freq_threshold {
                let mut stack_y = cur_y + cov_h;
                for (cnt, col) in [
                    (cell.a, pal.base_a),
                    (cell.c, pal.base_c),
                    (cell.g, pal.base_g),
                    (cell.t, pal.base_t),
                ] {
                    if cnt > 0 {
                        let sh = (cnt as f32 / max_cov as f32) * (cov_h - 4.0);
                        stack_y -= sh;
                        let _ = writeln!(
                            svg,
                            r#"<rect x="{:.1}" y="{:.1}" width="{:.1}" height="{:.1}" fill="{}"/>"#,
                            x0,
                            stack_y,
                            bw,
                            sh,
                            color_to_hex(col)
                        );
                    }
                }
            } else {
                let _ = writeln!(
                    svg,
                    r#"<rect x="{:.1}" y="{:.1}" width="{:.1}" height="{:.1}" fill="{}"/>"#,
                    x0,
                    cur_y + cov_h - bh,
                    bw,
                    bh,
                    cov_hex
                );
            }
        }
        let _ = writeln!(
            svg,
            r#"<text x="{:.1}" y="{:.1}" font-size="8.5" fill="{}">[0 - {}]</text>"#,
            x_left + 4.0,
            cur_y + 10.0,
            color_to_hex(pal.text_muted),
            max_cov
        );
        cur_y += cov_h + 2.0;
    }

    // Sashimi splice junction arcs
    if opts.show_sashimi && !res.junctions.is_empty() {
        let sash_h = 34.0f32;
        let max_j = res.junctions.iter().map(|j| j.count).max().unwrap_or(1).max(1);
        for j in &res.junctions {
            let x0 = vp.bp_to_x(j.start, x_left, width);
            let x1 = vp.bp_to_x(j.end, x_left, width);
            let mid_x = (x0 + x1) * 0.5;
            let arc_h = ((j.count as f32 / max_j as f32) * (sash_h - 8.0)).max(8.0);
            let stroke_w = (1.0 + (j.count as f32 / max_j as f32) * 2.5).min(4.0);
            let col = if j.minus_count > j.plus_count {
                color_to_hex(pal.junction_neg)
            } else {
                color_to_hex(pal.junction_pos)
            };
            let base_y = cur_y + sash_h;
            let _ = writeln!(
                svg,
                r#"<path d="M {:.1} {:.1} Q {:.1} {:.1} {:.1} {:.1}" fill="none" stroke="{}" stroke-width="{:.1}" stroke-opacity="0.8"/>"#,
                x0,
                base_y,
                mid_x,
                base_y - arc_h * 1.8,
                x1,
                base_y,
                col,
                stroke_w
            );
            let _ = writeln!(
                svg,
                r#"<text x="{:.1}" y="{:.1}" font-size="8.5" fill="{}" text-anchor="middle">{}</text>"#,
                mid_x,
                base_y - arc_h * 0.9,
                col,
                j.count
            );
        }
        cur_y += sash_h + 2.0;
    }

    // Packed reads
    let groups = pack_alignments(&res.reads, opts, vp.locus.center());
    let row_h = match opts.display_mode {
        DisplayMode::Expanded => 10.0f32,
        DisplayMode::Squished => 5.0f32,
        DisplayMode::Collapsed => 10.0f32,
    };
    let row_gap = match opts.display_mode {
        DisplayMode::Expanded => 2.0f32,
        DisplayMode::Squished => 1.0f32,
        DisplayMode::Collapsed => 2.0f32,
    };

    for group in groups {
        if let Some(lbl) = &group.label {
            let _ = writeln!(
                svg,
                r#"<text x="{:.1}" y="{:.1}" font-size="9" font-weight="bold" fill="{}">{}</text>"#,
                x_left + 4.0,
                cur_y + 10.0,
                color_to_hex(pal.text_muted),
                xml_escape(lbl)
            );
            cur_y += 13.0;
        }
        for row in group.rows {
            if cur_y + row_h > y_top + height {
                break;
            }
            for item in row {
                // Draw mate connector if pair is linked
                if item.read_indices.len() >= 2 {
                    let r0 = &res.reads[item.read_indices[0]];
                    let r1 = &res.reads[*item.read_indices.last().unwrap()];
                    let (_, x0) = vp.interval_to_x(r0.start, r0.end, x_left, width);
                    let (x1, _) = vp.interval_to_x(r1.start, r1.end, x_left, width);
                    let mid_y = cur_y + row_h * 0.5;
                    let _ = writeln!(
                        svg,
                        r#"<line x1="{:.1}" y1="{:.1}" x2="{:.1}" y2="{:.1}" stroke="{}" stroke-width="1"/>"#,
                        x0,
                        mid_y,
                        x1,
                        mid_y,
                        color_to_hex(pal.text_muted)
                    );
                }

                for r_idx in item.read_indices {
                    let read = &res.reads[r_idx];
                    let fill_col = pick_read_color(read, opts, pal);
                    let fill_hex = color_to_hex(fill_col);

                    // Draw splice connector lines between blocks
                    for &(js, je) in &read.splices {
                        let x0 = vp.bp_to_x(js, x_left, width);
                        let x1 = vp.bp_to_x(je + 1, x_left, width);
                        let mid_y = cur_y + row_h * 0.5;
                        let _ = writeln!(
                            svg,
                            r#"<line x1="{:.1}" y1="{:.1}" x2="{:.1}" y2="{:.1}" stroke="{}" stroke-width="1"/>"#,
                            x0,
                            mid_y,
                            x1,
                            mid_y,
                            color_to_hex(pal.text_muted)
                        );
                    }

                    // Draw aligned blocks
                    for blk in &read.blocks {
                        let (x0, x1) = vp.interval_to_x(blk.ref_start, blk.ref_end, x_left, width);
                        let bw = (x1 - x0).max(1.0);
                        let _ = writeln!(
                            svg,
                            r#"<rect x="{:.1}" y="{:.1}" width="{:.1}" height="{:.1}" fill="{}"/>"#,
                            x0, cur_y, bw, row_h, fill_hex
                        );
                    }

                    // Mismatches
                    for mm in &read.mismatches {
                        let (mx0, mx1) = vp.interval_to_x(mm.ref_pos, mm.ref_pos, x_left, width);
                        let mw = (mx1 - mx0).max(1.2);
                        let (mhex, ma) = color_to_svg_rgba(pal.base_color_with_qual(mm.base, mm.qual));
                        let _ = writeln!(
                            svg,
                            r#"<rect x="{:.1}" y="{:.1}" width="{:.1}" height="{:.1}" fill="{}" fill-opacity="{:.2}"/>"#,
                            mx0, cur_y, mw, row_h, mhex, ma
                        );
                    }

                    // Deletions
                    for del in &read.deletions {
                        let (dx0, dx1) = vp.interval_to_x(
                            del.ref_start,
                            del.ref_start + del.len as u64 - 1,
                            x_left,
                            width,
                        );
                        let mid_y = cur_y + row_h * 0.5;
                        let _ = writeln!(
                            svg,
                            r#"<line x1="{:.1}" y1="{:.1}" x2="{:.1}" y2="{:.1}" stroke="{}" stroke-width="1.5"/>"#,
                            dx0,
                            mid_y,
                            dx1,
                            mid_y,
                            color_to_hex(pal.read_deletion)
                        );
                    }

                    // Insertions (purple I bar)
                    let ins_hex = color_to_hex(pal.read_insertion);
                    for ins in &read.insertions {
                        let ix = vp.bp_to_x(ins.ref_pos, x_left, width);
                        let _ = writeln!(
                            svg,
                            r#"<line x1="{:.1}" y1="{:.1}" x2="{:.1}" y2="{:.1}" stroke="{}" stroke-width="2"/>"#,
                            ix,
                            cur_y,
                            ix,
                            cur_y + row_h,
                            ins_hex
                        );
                    }
                }
            }
            cur_y += row_h + row_gap;
        }
    }
}

pub fn pick_read_color(
    read: &crate::formats::alignment::AlignedRead,
    opts: &crate::formats::alignment::AlignmentDisplayOptions,
    pal: &IgvPalette,
) -> egui::Color32 {
    if read.mapq == 0 {
        return pal.read_mapq_zero;
    }
    match opts.color_by {
        ReadColorBy::Default => pal.read_default,
        ReadColorBy::Strand => {
            if read.is_reverse() {
                pal.read_reverse
            } else {
                pal.read_forward
            }
        }
        ReadColorBy::FirstOfPairStrand => {
            let first_rev = if read.is_read1() {
                read.is_reverse()
            } else {
                read.is_mate_reverse()
            };
            if first_rev {
                pal.read_reverse
            } else {
                pal.read_forward
            }
        }
        ReadColorBy::PairOrientation => match read.pair_orientation() {
            PairOrientation::LL => pal.read_pair_ll,
            PairOrientation::RR => pal.read_pair_rr,
            PairOrientation::RL => pal.read_pair_rl,
            PairOrientation::InterChromosomal => pal.read_mate_other_chr,
            _ => pal.read_default,
        },
        ReadColorBy::InsertSize => {
            let abs_tlen = read.tlen.abs();
            if read.is_paired() && abs_tlen > opts.insert_size_max {
                pal.read_insert_large
            } else if read.is_paired() && abs_tlen > 0 && abs_tlen < opts.insert_size_min {
                pal.read_insert_small
            } else {
                pal.read_default
            }
        }
        ReadColorBy::InsertSizeAndPairOrientation => match read.pair_orientation() {
            PairOrientation::LL => pal.read_pair_ll,
            PairOrientation::RR => pal.read_pair_rr,
            PairOrientation::RL => pal.read_pair_rl,
            PairOrientation::InterChromosomal => pal.read_mate_other_chr,
            _ => {
                let abs_tlen = read.tlen.abs();
                if read.is_paired() && abs_tlen > opts.insert_size_max {
                    pal.read_insert_large
                } else if read.is_paired() && abs_tlen > 0 && abs_tlen < opts.insert_size_min {
                    pal.read_insert_small
                } else {
                    pal.read_default
                }
            }
        },
        ReadColorBy::ReadGroup => {
            let rg = read.read_group().unwrap_or("default");
            let hash = rg.bytes().fold(0u32, |a, b| a.wrapping_mul(31).wrapping_add(b as u32));
            let swatches = [
                egui::Color32::from_rgb(122, 166, 218),
                egui::Color32::from_rgb(224, 152, 122),
                egui::Color32::from_rgb(132, 198, 156),
                egui::Color32::from_rgb(196, 146, 214),
                egui::Color32::from_rgb(218, 196, 118),
            ];
            swatches[(hash as usize) % swatches.len()]
        }
        ReadColorBy::MapQ => {
            let q = (read.mapq as f32 / 60.0).clamp(0.15, 1.0);
            let v = (225.0 - q * 115.0) as u8;
            egui::Color32::from_rgb(v, v + 5, (v as u16 + 20).min(255) as u8)
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn svg_render_variants(
    svg: &mut String,
    res: &crate::formats::variant::VariantQueryResult,
    vp: &Viewport,
    pal: &IgvPalette,
    x_left: f32,
    y_top: f32,
    width: f32,
    height: f32,
) {
    let site_h = 22.0f32;
    for v in &res.variants {
        let (x0, x1) = vp.interval_to_x(v.pos, v.end, x_left, width);
        let w = (x1 - x0).max(3.0);
        let af = v.allele_freq.unwrap_or(0.5).clamp(0.05, 1.0);
        let bh = af * (site_h - 4.0);
        let col = match v.variant_type {
            crate::formats::variant::VariantType::Snv => color_to_hex(pal.var_het),
            _ => color_to_hex(pal.var_indel),
        };
        let _ = writeln!(
            svg,
            r#"<rect x="{:.1}" y="{:.1}" width="{:.1}" height="{:.1}" fill="{}"/>"#,
            x0,
            y_top + site_h - bh,
            w,
            bh,
            col
        );
    }

    if !res.samples.is_empty() {
        let sample_area_y = y_top + site_h + 4.0;
        let avail_h = (height - site_h - 6.0).max(10.0);
        let row_h = (avail_h / res.samples.len() as f32).clamp(6.0, 16.0);
        for (si, _) in res.samples.iter().enumerate() {
            let ry = sample_area_y + si as f32 * row_h;
            if ry + row_h > y_top + height {
                break;
            }
            for v in &res.variants {
                if let Some(gt) = v.genotypes.get(si) {
                    let (x0, x1) = vp.interval_to_x(v.pos, v.end, x_left, width);
                    let w = (x1 - x0).max(3.5);
                    let col = match gt.call {
                        GenotypeCall::HomRef => pal.var_hom_ref,
                        GenotypeCall::Het => pal.var_het,
                        GenotypeCall::HomAlt => pal.var_hom_alt,
                        GenotypeCall::NoCall => pal.var_no_call,
                    };
                    let _ = writeln!(
                        svg,
                        r#"<rect x="{:.1}" y="{:.1}" width="{:.1}" height="{:.1}" fill="{}"/>"#,
                        x0,
                        ry + 1.0,
                        w,
                        (row_h - 2.0).max(3.0),
                        color_to_hex(col)
                    );
                }
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn svg_render_annotations(
    svg: &mut String,
    feats: &[crate::formats::annotation::AnnotationFeature],
    track: &Track,
    vp: &Viewport,
    pal: &IgvPalette,
    x_left: f32,
    y_top: f32,
    width: f32,
    height: f32,
) {
    let rows = pack_features(feats, track.collapsed);
    let row_h = 24.0f32;
    let mut cur_y = y_top + 6.0;

    for row in rows {
        if cur_y + 14.0 > y_top + height {
            break;
        }
        for idx in row {
            let f = &feats[idx];
            let (x0, x1) = vp.interval_to_x(f.start, f.end, x_left, width);
            let col = f
                .rgb
                .map(|[r, g, b]| egui::Color32::from_rgb(r, g, b))
                .or_else(|| {
                    track
                        .custom_color
                        .map(|[r, g, b]| egui::Color32::from_rgb(r, g, b))
                })
                .unwrap_or(pal.gene_cds);
            let hex = color_to_hex(col);
            let mid_y = cur_y + 6.0;

            if f.subfeatures.is_empty() {
                let w = (x1 - x0).max(2.0);
                let _ = writeln!(
                    svg,
                    r#"<rect x="{:.1}" y="{:.1}" width="{:.1}" height="10" rx="1.5" fill="{}"/>"#,
                    x0,
                    cur_y + 1.0,
                    w,
                    hex
                );
            } else {
                // Intron backbone
                let _ = writeln!(
                    svg,
                    r#"<line x1="{:.1}" y1="{:.1}" x2="{:.1}" y2="{:.1}" stroke="{}" stroke-width="1.5"/>"#,
                    x0, mid_y, x1, mid_y, hex
                );
                for sub in &f.subfeatures {
                    let (sx0, sx1) = vp.interval_to_x(sub.start, sub.end, x_left, width);
                    let sw = (sx1 - sx0).max(1.5);
                    let (sy, sh, scol) = match sub.kind {
                        SubFeatureKind::Cds | SubFeatureKind::Exon | SubFeatureKind::Block => {
                            (cur_y + 0.5, 11.0, hex.as_str())
                        }
                        SubFeatureKind::Utr5 | SubFeatureKind::Utr3 => (cur_y + 3.0, 6.0, hex.as_str()),
                    };
                    let _ = writeln!(
                        svg,
                        r#"<rect x="{:.1}" y="{:.1}" width="{:.1}" height="{:.1}" fill="{}"/>"#,
                        sx0, sy, sw, sh, scol
                    );
                }
            }

            if !f.name.is_empty() {
                let arrow = match f.strand {
                    Strand::Plus => " →",
                    Strand::Minus => " ←",
                    Strand::Unknown => "",
                };
                let label_x = ((x0 + x1) * 0.5).clamp(x_left + 30.0, x_left + width - 30.0);
                let _ = writeln!(
                    svg,
                    r#"<text x="{:.1}" y="{:.1}" font-size="9" fill="{}" text-anchor="middle">{}{}</text>"#,
                    label_x,
                    cur_y + 21.0,
                    color_to_hex(pal.text_primary),
                    xml_escape(&f.name),
                    arrow
                );
            }
        }
        cur_y += row_h;
    }
}

#[allow(clippy::too_many_arguments)]
fn svg_render_signal(
    svg: &mut String,
    bins: &[crate::formats::signal::SignalBin],
    track: &Track,
    vp: &Viewport,
    pal: &IgvPalette,
    x_left: f32,
    y_top: f32,
    width: f32,
    height: f32,
) {
    if bins.is_empty() {
        return;
    }
    let (min_v, mut max_v) = match track.signal_opts.scale_mode {
        SignalScaleMode::Fixed { min, max } => (min, max),
        SignalScaleMode::Auto | SignalScaleMode::Log => {
            let mn = bins.iter().map(|b| b.value).fold(0.0f32, f32::min);
            let mx = bins.iter().map(|b| b.value).fold(0.0f32, f32::max);
            (mn.min(0.0), mx.max(1.0))
        }
    };
    if (max_v - min_v).abs() < 1e-6 {
        max_v = min_v + 1.0;
    }

    let pad_t = 6.0f32;
    let pad_b = 4.0f32;
    let plot_h = (height - pad_t - pad_b).max(10.0);
    let val_to_y = |v: f32| -> f32 {
        let clamped = v.clamp(min_v, max_v);
        y_top + pad_t + (1.0 - (clamped - min_v) / (max_v - min_v)) * plot_h
    };
    let zero_y = val_to_y(0.0);

    // Zero baseline
    let _ = writeln!(
        svg,
        r#"<line x1="{:.1}" y1="{:.1}" x2="{:.1}" y2="{:.1}" stroke="{}" stroke-width="0.8"/>"#,
        x_left,
        zero_y,
        x_left + width,
        zero_y,
        color_to_hex(pal.track_border)
    );

    let pos_hex = track
        .custom_color
        .map(|[r, g, b]| color_to_hex(egui::Color32::from_rgb(r, g, b)))
        .unwrap_or_else(|| color_to_hex(pal.signal_pos));
    let neg_hex = color_to_hex(pal.signal_neg);

    match track.signal_opts.style {
        SignalStyle::Bar | SignalStyle::Area => {
            for b in bins {
                let (x0, x1) = vp.interval_to_x(b.start, b.end, x_left, width);
                let bw = (x1 - x0).max(1.0);
                let vy = val_to_y(b.value);
                let top = vy.min(zero_y);
                let h = (vy - zero_y).abs().max(0.5);
                let hex = if b.value >= 0.0 { &pos_hex } else { &neg_hex };
                let _ = writeln!(
                    svg,
                    r#"<rect x="{:.1}" y="{:.1}" width="{:.1}" height="{:.1}" fill="{}"/>"#,
                    x0, top, bw, h, hex
                );
            }
        }
        SignalStyle::Line => {
            let mut pts = String::new();
            for b in bins {
                let (x0, x1) = vp.interval_to_x(b.start, b.end, x_left, width);
                let _ = write!(pts, "{:.1},{:.1} ", (x0 + x1) * 0.5, val_to_y(b.value));
            }
            let _ = writeln!(
                svg,
                r#"<polyline points="{}" fill="none" stroke="{}" stroke-width="1.5"/>"#,
                pts, pos_hex
            );
        }
    }

    let _ = writeln!(
        svg,
        r#"<text x="{:.1}" y="{:.1}" font-size="8.5" fill="{}">[{:.1} - {:.1}]</text>"#,
        x_left + 4.0,
        y_top + 11.0,
        color_to_hex(pal.text_muted),
        min_v,
        max_v
    );
}

fn xml_escape(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}

fn truncate_label(s: &str, max_chars: usize) -> String {
    if s.chars().count() <= max_chars {
        s.to_string()
    } else {
        let mut out: String = s.chars().take(max_chars.saturating_sub(1)).collect();
        out.push('…');
        out
    }
}
