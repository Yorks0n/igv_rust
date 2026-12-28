use egui::text::{LayoutJob, TextFormat};
use egui::{Color32, FontId, RichText, ScrollArea, Ui};

use crate::core::color::ThemeMode;
use crate::core::feature_seq::{
    ExtractedFeatureSeq, FeatureSeqMode, FeatureSeqOptions, SeqSegmentKind,
    extract_feature_sequence, extract_single_subfeature,
};
use crate::core::genome::ReferenceGenome;
use crate::core::locus::{GenomicLocus, format_bp_number};
use crate::formats::alignment::{AlignedRead, PileupBase};
use crate::formats::annotation::{AnnotationFeature, SubFeatureKind};
use crate::formats::variant::VariantRecord;

#[derive(Debug, Clone)]
pub enum InspectedItem {
    Read {
        track_name: String,
        read: AlignedRead,
    },
    Variant {
        track_name: String,
        variant: VariantRecord,
    },
    Feature {
        track_name: String,
        feature: AnnotationFeature,
    },
    Pileup {
        track_name: String,
        chrom: String,
        pos: u64,
        pileup: PileupBase,
    },
}

pub enum InspectorAction {
    None,
    Goto(GenomicLocus),
    CopyText { text: String, label: String },
    SaveFasta { default_name: String, content: String },
    BlatSequence { name: String, seq: String },
    Close,
}

/// Persistent UI state for the Inspector's JBrowse-style Feature Sequence viewer.
pub struct InspectorState {
    pub seq_opts: FeatureSeqOptions,
    cached_key: Option<(String, u64, u64, FeatureSeqMode, bool, u64, u64, bool)>,
    cached_result: Option<Result<ExtractedFeatureSeq, String>>,
    last_feature_id: Option<String>,
}

impl Default for InspectorState {
    fn default() -> Self {
        Self {
            seq_opts: FeatureSeqOptions::default(),
            cached_key: None,
            cached_result: None,
            last_feature_id: None,
        }
    }
}

impl InspectorState {
    pub fn invalidate(&mut self) {
        self.cached_key = None;
        self.cached_result = None;
    }

    fn get_or_extract(
        &mut self,
        genome: &ReferenceGenome,
        feature: &AnnotationFeature,
    ) -> &Result<ExtractedFeatureSeq, String> {
        // When user clicks a brand-new feature, pick the most natural initial mode for it
        let feat_sig = format!("{}:{}:{}-{}", feature.id, feature.chrom, feature.start, feature.end);
        if self.last_feature_id.as_deref() != Some(feat_sig.as_str()) {
            self.last_feature_id = Some(feat_sig);
            let has_cds = feature
                .subfeatures
                .iter()
                .any(|s| s.kind == SubFeatureKind::Cds)
                || feature.thick_start.is_some();
            let has_exons = !feature.subfeatures.is_empty();
            if matches!(self.seq_opts.mode, FeatureSeqMode::Cds | FeatureSeqMode::Protein)
                && !has_cds
            {
                self.seq_opts.mode = if has_exons {
                    FeatureSeqMode::Cdna
                } else {
                    FeatureSeqMode::Genomic
                };
            }
        }

        let key = (
            feature.id.clone(),
            feature.start,
            feature.end,
            self.seq_opts.mode,
            self.seq_opts.strand_aware,
            self.seq_opts.flank_bp,
            self.seq_opts.intron_bp,
            self.seq_opts.case_by_region,
        );

        if self.cached_key.as_ref() != Some(&key) {
            let res = extract_feature_sequence(genome, feature, &self.seq_opts)
                .map_err(|e| e.to_string());
            self.cached_key = Some(key);
            self.cached_result = Some(res);
        }
        self.cached_result.as_ref().unwrap()
    }
}

/// Draw the right-side Inspector Panel with rich details for the clicked Read, Variant, Gene/Feature, or Pileup position.
pub fn draw_inspector_panel(
    ui: &mut Ui,
    item: Option<&InspectedItem>,
    genome: &ReferenceGenome,
    state: &mut InspectorState,
    theme: ThemeMode,
) -> InspectorAction {
    let mut action = InspectorAction::None;

    ui.horizontal(|ui| {
        ui.heading("Inspector");
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            if ui.small_button("X").on_hover_text("Close inspector").clicked() {
                action = InspectorAction::Close;
            }
        });
    });
    ui.separator();

    let Some(item) = item else {
        ui.add_space(12.0);
        ui.label(
            RichText::new("Click any read, variant, gene/feature, or coverage bar to inspect details and extract sequences here.")
                .italics()
                .weak(),
        );
        return action;
    };

    ScrollArea::vertical().auto_shrink([false, false]).show(ui, |ui| match item {
        InspectedItem::Read { track_name, read } => {
            ui.label(RichText::new(track_name).small().weak());
            ui.label(RichText::new(&read.qname).strong().monospace());
            ui.add_space(4.0);

            ui.horizontal(|ui| {
                if ui.small_button("Zoom to Read").clicked() {
                    let pad = 30u64;
                    action = InspectorAction::Goto(GenomicLocus::new(
                        read.chrom.clone(),
                        read.start.saturating_sub(pad).max(1),
                        read.end + pad,
                    ));
                }
                if let (Some(mc), Some(ms)) = (&read.mate_chrom, read.mate_start) {
                    if ui.small_button("Jump to Mate").clicked() {
                        action = InspectorAction::Goto(GenomicLocus::new(
                            mc.clone(),
                            ms.saturating_sub(200).max(1),
                            ms + 300,
                        ));
                    }
                }
                if ui.small_button("Copy Seq").clicked() {
                    action = InspectorAction::CopyText {
                        text: String::from_utf8_lossy(&read.seq).into_owned(),
                        label: format!("read sequence ({} bp)", read.seq.len()),
                    };
                }
                if !read.seq.is_empty()
                    && ui
                        .small_button("BLAT Seq")
                        .on_hover_text("Align this read sequence against the loaded reference genome")
                        .clicked()
                {
                    action = InspectorAction::BlatSequence {
                        name: read.qname.clone(),
                        seq: String::from_utf8_lossy(&read.seq).into_owned(),
                    };
                }
            });
            ui.separator();

            egui::Grid::new("read_info_grid")
                .num_columns(2)
                .striped(true)
                .show(ui, |ui| {
                    kv_row(
                        ui,
                        "Location",
                        &format!(
                            "{}:{}-{}",
                            read.chrom,
                            format_bp_number(read.start),
                            format_bp_number(read.end)
                        ),
                    );
                    kv_row(
                        ui,
                        "Strand",
                        if read.is_reverse() { "Reverse (-)" } else { "Forward (+)" },
                    );
                    kv_row(ui, "MAPQ", &read.mapq.to_string());
                    kv_row(ui, "CIGAR", &read.cigar_string());
                    kv_row(ui, "Read Len", &format!("{} bp", read.seq.len()));
                    kv_row(ui, "Insert (TLEN)", &read.tlen.to_string());
                    kv_row(ui, "Pair Orient", &format!("{:?}", read.pair_orientation()));
                    if let (Some(mc), Some(ms)) = (&read.mate_chrom, read.mate_start) {
                        kv_row(ui, "Mate", &format!("{}:{}", mc, format_bp_number(ms)));
                    }
                    kv_row(ui, "FLAG", &format!("{} (0x{:x})", read.flag, read.flag));
                });

            ui.add_space(6.0);
            ui.label(RichText::new("Decoded Flags").strong().small());
            let mut flags = Vec::new();
            if read.is_paired() { flags.push("PAIRED"); }
            if read.is_proper_pair() { flags.push("PROPER_PAIR"); }
            if read.is_reverse() { flags.push("REVERSE"); }
            if read.is_mate_reverse() { flags.push("MATE_REVERSE"); }
            if read.is_read1() { flags.push("READ1"); }
            if read.is_read2() { flags.push("READ2"); }
            if read.is_secondary() { flags.push("SECONDARY"); }
            if read.is_duplicate() { flags.push("DUPLICATE"); }
            if read.is_supplementary() { flags.push("SUPPLEMENTARY"); }
            ui.label(RichText::new(flags.join(" | ")).monospace().small());

            if !read.mismatches.is_empty() {
                ui.add_space(6.0);
                ui.label(
                    RichText::new(format!("Mismatches ({})", read.mismatches.len()))
                        .strong()
                        .small(),
                );
                for mm in read.mismatches.iter().take(20) {
                    ui.label(
                        RichText::new(format!(
                            "  pos {} -> {} (Q{})",
                            format_bp_number(mm.ref_pos),
                            mm.base as char,
                            mm.qual
                        ))
                        .monospace()
                        .small(),
                    );
                }
            }

            if !read.insertions.is_empty() {
                ui.add_space(6.0);
                ui.label(RichText::new("Insertions").strong().small());
                for ins in &read.insertions {
                    ui.label(
                        RichText::new(format!(
                            "  @{} +{} ({})",
                            format_bp_number(ins.ref_pos),
                            ins.seq.len(),
                            String::from_utf8_lossy(&ins.seq)
                        ))
                        .monospace()
                        .small()
                        .color(Color32::from_rgb(168, 85, 247)),
                    );
                }
            }

            if !read.deletions.is_empty() {
                ui.add_space(6.0);
                ui.label(RichText::new("Deletions").strong().small());
                for del in &read.deletions {
                    ui.label(
                        RichText::new(format!(
                            "  @{} -{} bp",
                            format_bp_number(del.ref_start),
                            del.len
                        ))
                        .monospace()
                        .small(),
                    );
                }
            }

            if !read.tags.is_empty() {
                ui.add_space(6.0);
                ui.label(RichText::new("SAM Tags").strong().small());
                egui::Grid::new("read_tags_grid").num_columns(2).striped(true).show(ui, |ui| {
                    for (k, v) in &read.tags {
                        kv_row(ui, k, v);
                    }
                });
            }

            ui.add_space(6.0);
            ui.label(RichText::new("Sequence").strong().small());
            ui.label(
                RichText::new(String::from_utf8_lossy(&read.seq))
                    .monospace()
                    .small(),
            );
        }

        InspectedItem::Variant { track_name, variant } => {
            ui.label(RichText::new(track_name).small().weak());
            ui.label(
                RichText::new(format!(
                    "{}:{}  {} -> {}",
                    variant.chrom,
                    format_bp_number(variant.pos),
                    variant.ref_allele,
                    variant.alt_alleles.join(",")
                ))
                .strong()
                .monospace(),
            );
            ui.add_space(4.0);
            if ui.small_button("Zoom to Variant (±60 bp)").clicked() {
                action = InspectorAction::Goto(GenomicLocus::new(
                    variant.chrom.clone(),
                    variant.pos.saturating_sub(60).max(1),
                    variant.end + 60,
                ));
            }
            ui.separator();

            egui::Grid::new("var_info_grid")
                .num_columns(2)
                .striped(true)
                .show(ui, |ui| {
                    kv_row(ui, "ID", &variant.id);
                    kv_row(ui, "Type", &format!("{:?}", variant.variant_type));
                    kv_row(ui, "REF", &variant.ref_allele);
                    kv_row(ui, "ALT", &variant.alt_alleles.join(", "));
                    kv_row(
                        ui,
                        "QUAL",
                        &variant
                            .qual
                            .map(|q| format!("{:.1}", q))
                            .unwrap_or_else(|| ".".into()),
                    );
                    kv_row(ui, "FILTER", &variant.filter);
                    if let Some(af) = variant.allele_freq {
                        let label=if variant.info.iter().any(|(k,v)|k=="AF" && v.split(',').next().is_some_and(|x|x.parse::<f32>().is_ok())) {"ALT1 AF (INFO)"} else {"ALT1 AF (GT)"};
                        kv_row(ui, label, &format!("{:.1}%", af * 100.0));
                    }
                });

            if !variant.genotypes.is_empty() {
                ui.add_space(8.0);
                ui.label(RichText::new("Sample Genotypes").strong().small());
                egui::Grid::new("var_gt_grid")
                    .num_columns(4)
                    .striped(true)
                    .show(ui, |ui| {
                        ui.label(RichText::new("Sample").strong().small());
                        ui.label(RichText::new("GT").strong().small());
                        ui.label(RichText::new("DP").strong().small());
                        ui.label(RichText::new("AD").strong().small());
                        ui.end_row();
                        for gt in &variant.genotypes {
                            ui.label(RichText::new(&gt.sample).small());
                            ui.label(RichText::new(&gt.gt_str).monospace().small());
                            ui.label(
                                RichText::new(
                                    gt.dp
                                        .map(|d| d.to_string())
                                        .unwrap_or_else(|| "-".into()),
                                )
                                .monospace()
                                .small(),
                            );
                            ui.label(
                                RichText::new(gt.ad.as_deref().unwrap_or("-"))
                                    .monospace()
                                    .small(),
                            );
                            ui.end_row();
                        }
                    });
            }

            if !variant.info.is_empty() {
                ui.add_space(8.0);
                ui.label(RichText::new("INFO Fields").strong().small());
                egui::Grid::new("var_info_kv")
                    .num_columns(2)
                    .striped(true)
                    .show(ui, |ui| {
                        for (k, v) in &variant.info {
                            kv_row(ui, k, v);
                        }
                    });
            }
        }

        InspectedItem::Feature { track_name, feature } => {
            ui.label(RichText::new(track_name).small().weak());
            let disp_name = if feature.name.is_empty() {
                &feature.id
            } else {
                &feature.name
            };
            ui.label(RichText::new(disp_name).strong());
            ui.add_space(4.0);
            if ui.small_button("Zoom to Feature").clicked() {
                let span = feature.end.saturating_sub(feature.start) + 1;
                let pad = (span / 6).max(40);
                action = InspectorAction::Goto(GenomicLocus::new(
                    feature.chrom.clone(),
                    feature.start.saturating_sub(pad).max(1),
                    feature.end + pad,
                ));
            }
            ui.separator();

            egui::Grid::new("feat_grid")
                .num_columns(2)
                .striped(true)
                .show(ui, |ui| {
                    kv_row(ui, "ID", &feature.id);
                    kv_row(ui, "Type", &feature.feature_type);
                    kv_row(
                        ui,
                        "Locus",
                        &format!(
                            "{}:{}-{}",
                            feature.chrom,
                            format_bp_number(feature.start),
                            format_bp_number(feature.end)
                        ),
                    );
                    kv_row(
                        ui,
                        "Span",
                        &format!("{} bp", format_bp_number(feature.end - feature.start + 1)),
                    );
                    kv_row(ui, "Strand", &format!("{:?}", feature.strand));
                    if let Some(sc) = feature.score {
                        kv_row(ui, "Score", &format!("{:.1}", sc));
                    }
                    kv_row(ui, "Subfeatures", &feature.subfeatures.len().to_string());
                });

            // ------------------------------------------------------------
            // JBrowse 2-style Feature Sequence Panel
            // ------------------------------------------------------------
            ui.add_space(10.0);
            ui.separator();
            ui.label(RichText::new("Feature Sequence (JBrowse Style)").strong());
            ui.add_space(4.0);

            // Sequence mode dropdown
            egui::ComboBox::from_id_salt("feature_seq_mode")
                .selected_text(state.seq_opts.mode.label())
                .width(ui.available_width().min(260.0))
                .show_ui(ui, |ui| {
                    for mode in [
                        FeatureSeqMode::Cds,
                        FeatureSeqMode::Protein,
                        FeatureSeqMode::Cdna,
                        FeatureSeqMode::ExonsIndividual,
                        FeatureSeqMode::Genomic,
                        FeatureSeqMode::GenomicFlanked,
                        FeatureSeqMode::GenomicIntronCollapsed,
                    ] {
                        ui.selectable_value(&mut state.seq_opts.mode, mode, mode.label());
                    }
                });

            ui.add_space(4.0);
            ui.horizontal_wrapped(|ui| {
                ui.checkbox(&mut state.seq_opts.strand_aware, "5'->3' Strand-aware")
                    .on_hover_text("Automatically reverse-complement minus-strand (-) features");
                if matches!(
                    state.seq_opts.mode,
                    FeatureSeqMode::Genomic
                        | FeatureSeqMode::GenomicFlanked
                        | FeatureSeqMode::GenomicIntronCollapsed
                ) {
                    ui.checkbox(&mut state.seq_opts.case_by_region, "UPPER exon / lower intron");
                }
            });

            if matches!(
                state.seq_opts.mode,
                FeatureSeqMode::GenomicFlanked | FeatureSeqMode::GenomicIntronCollapsed
            ) {
                ui.horizontal(|ui| {
                    ui.label(RichText::new("Flank (±bp):").small());
                    ui.add(
                        egui::DragValue::new(&mut state.seq_opts.flank_bp)
                            .speed(10)
                            .range(0..=50_000),
                    );
                    for preset in [0u64, 100, 500, 2000] {
                        if ui.small_button(format!("{}", preset)).clicked() {
                            state.seq_opts.flank_bp = preset;
                        }
                    }
                });
            }

            if state.seq_opts.mode == FeatureSeqMode::GenomicIntronCollapsed {
                ui.horizontal(|ui| {
                    ui.label(RichText::new("Intron edge (bp):").small());
                    ui.add(
                        egui::DragValue::new(&mut state.seq_opts.intron_bp)
                            .speed(1)
                            .range(0..=2_000),
                    );
                });
            }

            ui.add_space(4.0);

            // Extract & display sequence
            let extracted = state.get_or_extract(genome, feature).clone();
            match extracted {
                Ok(ref seq_data) => {
                    // Action buttons: Copy Plain, Copy FASTA, Save .fa
                    ui.horizontal_wrapped(|ui| {
                        if ui
                            .small_button("Copy Seq")
                            .on_hover_text("Copy plain sequence (no FASTA header)")
                            .clicked()
                        {
                            action = InspectorAction::CopyText {
                                text: seq_data.plain_sequence.clone(),
                                label: format!(
                                    "{} {} ({} {})",
                                    disp_name,
                                    state.seq_opts.mode.short_tag(),
                                    format_bp_number(seq_data.length as u64),
                                    seq_data.unit
                                ),
                            };
                        }
                        if ui
                            .small_button("Copy FASTA")
                            .on_hover_text("Copy 60-bp wrapped FASTA with genomic header")
                            .clicked()
                        {
                            action = InspectorAction::CopyText {
                                text: seq_data.fasta.clone(),
                                label: format!(
                                    "{} {} FASTA ({} {})",
                                    disp_name,
                                    state.seq_opts.mode.short_tag(),
                                    format_bp_number(seq_data.length as u64),
                                    seq_data.unit
                                ),
                            };
                        }
                        if ui
                            .small_button("Save .fa")
                            .on_hover_text("Save extracted sequence as FASTA file")
                            .clicked()
                        {
                            let safe_name: String = disp_name
                                .chars()
                                .map(|c| if c.is_ascii_alphanumeric() || c == '-' || c == '_' { c } else { '_' })
                                .collect();
                            action = InspectorAction::SaveFasta {
                                default_name: format!(
                                    "{}_{}.fa",
                                    safe_name,
                                    state.seq_opts.mode.short_tag().to_lowercase()
                                ),
                                content: seq_data.fasta.clone(),
                            };
                        }
                        if state.seq_opts.mode != FeatureSeqMode::Protein
                            && seq_data.length >= crate::core::blat::MIN_QUERY_LEN
                            && ui
                                .small_button("BLAT Seq")
                                .on_hover_text("Align extracted nucleotide sequence against the reference genome")
                                .clicked()
                        {
                            action = InspectorAction::BlatSequence {
                                name: format!(
                                    "{}_{}",
                                    disp_name,
                                    state.seq_opts.mode.short_tag()
                                ),
                                seq: seq_data.plain_sequence.clone(),
                            };
                        }
                    });

                    // Length & extraction summary
                    ui.horizontal_wrapped(|ui| {
                        ui.label(
                            RichText::new(format!(
                                "Length: {} {}",
                                format_bp_number(seq_data.length as u64),
                                seq_data.unit
                            ))
                            .strong()
                            .small(),
                        );
                        if let Some(ref note) = seq_data.note {
                            ui.label(RichText::new(format!("• {}", note)).small().weak());
                        }
                    });

                    // Compact JBrowse-style color legend
                    ui.horizontal_wrapped(|ui| {
                        legend_chip(ui, "CDS", seg_bg_color(SeqSegmentKind::Cds, theme), theme);
                        legend_chip(ui, "UTR", seg_bg_color(SeqSegmentKind::Utr5, theme), theme);
                        legend_chip(ui, "Exon", seg_bg_color(SeqSegmentKind::Exon, theme), theme);
                        legend_chip(ui, "Flank", seg_bg_color(SeqSegmentKind::Upstream, theme), theme);
                        legend_chip(ui, "Intron", seg_bg_color(SeqSegmentKind::Intron, theme), theme);
                    });

                    // Color-coded scrollable sequence box
                    ui.add_space(3.0);
                    egui::Frame::group(ui.style())
                        .inner_margin(egui::Margin::same(6))
                        .show(ui, |ui| {
                            ScrollArea::vertical()
                                .id_salt("feature_seq_preview")
                                .max_height(165.0)
                                .auto_shrink([false, false])
                                .show(ui, |ui| {
                                    let job = build_sequence_layout_job(seq_data, theme);
                                    ui.add(egui::Label::new(job).wrap().selectable(true));
                                });
                        });

                    // Individual Subfeatures (Exons / CDS / UTRs) with per-row Copy & Zoom!
                    if !seq_data.subfeature_list.is_empty() {
                        ui.add_space(8.0);
                        egui::CollapsingHeader::new(format!(
                            "Subfeatures ({}) — Copy Individual Exon / CDS / UTR",
                            seq_data.subfeature_list.len()
                        ))
                        .default_open(true)
                        .show(ui, |ui| {
                            egui::Grid::new("subfeat_copy_grid")
                                .num_columns(4)
                                .striped(true)
                                .spacing([6.0, 3.0])
                                .show(ui, |ui| {
                                    ui.label(RichText::new("Part").strong().small());
                                    ui.label(RichText::new("Coords").strong().small());
                                    ui.label(RichText::new("Len").strong().small());
                                    ui.label(RichText::new("Copy").strong().small());
                                    ui.end_row();

                                    for sub in &seq_data.subfeature_list {
                                        let kind_col = match sub.kind {
                                            SubFeatureKind::Cds => Color32::from_rgb(217, 119, 6),
                                            SubFeatureKind::Utr5 | SubFeatureKind::Utr3 => {
                                                Color32::from_rgb(37, 99, 235)
                                            }
                                            _ => Color32::from_rgb(13, 148, 136),
                                        };
                                        ui.label(RichText::new(&sub.label).small().strong().color(kind_col));
                                        if ui
                                            .link(
                                                RichText::new(format!(
                                                    "{}-{}",
                                                    format_bp_number(sub.start),
                                                    format_bp_number(sub.end)
                                                ))
                                                .monospace()
                                                .small(),
                                            )
                                            .on_hover_text("Click to zoom to this subfeature")
                                            .clicked()
                                        {
                                            let pad = (sub.len / 4).max(20);
                                            action = InspectorAction::Goto(GenomicLocus::new(
                                                feature.chrom.clone(),
                                                sub.start.saturating_sub(pad).max(1),
                                                sub.end + pad,
                                            ));
                                        }
                                        ui.label(
                                            RichText::new(format!("{}bp", sub.len))
                                                .monospace()
                                                .small(),
                                        );
                                        ui.horizontal(|ui| {
                                            ui.spacing_mut().item_spacing.x = 3.0;
                                            if ui
                                                .small_button("Seq")
                                                .on_hover_text(format!("Copy {} plain sequence", sub.label))
                                                .clicked()
                                            {
                                                if let Ok((plain, _)) = extract_single_subfeature(
                                                    genome,
                                                    feature,
                                                    sub,
                                                    state.seq_opts.strand_aware,
                                                ) {
                                                    action = InspectorAction::CopyText {
                                                        text: plain,
                                                        label: format!("{} ({} bp)", sub.label, sub.len),
                                                    };
                                                }
                                            }
                                            if ui
                                                .small_button("FA")
                                                .on_hover_text(format!("Copy {} as FASTA", sub.label))
                                                .clicked()
                                            {
                                                if let Ok((_, fa)) = extract_single_subfeature(
                                                    genome,
                                                    feature,
                                                    sub,
                                                    state.seq_opts.strand_aware,
                                                ) {
                                                    action = InspectorAction::CopyText {
                                                        text: fa,
                                                        label: format!("{} FASTA ({} bp)", sub.label, sub.len),
                                                    };
                                                }
                                            }
                                        });
                                        ui.end_row();
                                    }
                                });
                        });
                    }
                }
                Err(err) => {
                    ui.label(RichText::new(err).small().color(Color32::from_rgb(220, 38, 38)));
                    if state.seq_opts.mode != FeatureSeqMode::Genomic {
                        if ui.small_button("Switch to Genomic Mode").clicked() {
                            state.seq_opts.mode = FeatureSeqMode::Genomic;
                        }
                    }
                }
            }

            if !feature.attributes.is_empty() {
                ui.add_space(8.0);
                egui::CollapsingHeader::new(format!("Attributes ({})", feature.attributes.len()))
                    .default_open(false)
                    .show(ui, |ui| {
                        egui::Grid::new("feat_attr_grid")
                            .num_columns(2)
                            .striped(true)
                            .show(ui, |ui| {
                                for (k, v) in &feature.attributes {
                                    kv_row(ui, k, v);
                                }
                            });
                    });
            }
        }

        InspectedItem::Pileup {
            track_name,
            chrom,
            pos,
            pileup,
        } => {
            ui.label(RichText::new(track_name).small().weak());
            ui.label(
                RichText::new(format!("{}:{}", chrom, format_bp_number(*pos)))
                    .strong()
                    .monospace(),
            );
            ui.separator();

            let total = pileup.total.max(1) as f32;
            egui::Grid::new("pileup_grid")
                .num_columns(3)
                .striped(true)
                .show(ui, |ui| {
                    kv_row3(ui, "Total Depth", &pileup.total.to_string(), "100%");
                    kv_row3(
                        ui,
                        "Ref Base",
                        &(if pileup.ref_base == 0 {
                            'N'
                        } else {
                            pileup.ref_base as char
                        })
                        .to_string(),
                        "",
                    );
                    kv_row3(ui, "A", &pileup.a.to_string(), &format!("{:.1}%", pileup.a as f32 / total * 100.0));
                    kv_row3(ui, "C", &pileup.c.to_string(), &format!("{:.1}%", pileup.c as f32 / total * 100.0));
                    kv_row3(ui, "G", &pileup.g.to_string(), &format!("{:.1}%", pileup.g as f32 / total * 100.0));
                    kv_row3(ui, "T", &pileup.t.to_string(), &format!("{:.1}%", pileup.t as f32 / total * 100.0));
                    kv_row3(ui, "N", &pileup.n.to_string(), &format!("{:.1}%", pileup.n as f32 / total * 100.0));
                    kv_row3(ui, "DEL", &pileup.del.to_string(), "");
                });
        }
    });

    action
}

fn seg_bg_color(kind: SeqSegmentKind, theme: ThemeMode) -> Color32 {
    match theme {
        ThemeMode::Light => match kind {
            SeqSegmentKind::Cds => Color32::from_rgb(254, 240, 138),       // JBrowse yellow
            SeqSegmentKind::Utr5 | SeqSegmentKind::Utr3 => Color32::from_rgb(191, 219, 254), // blue
            SeqSegmentKind::Exon => Color32::from_rgb(167, 243, 208),      // teal-green
            SeqSegmentKind::Upstream | SeqSegmentKind::Downstream => Color32::from_rgb(254, 202, 202), // red/rose
            SeqSegmentKind::Intron => Color32::TRANSPARENT,
            SeqSegmentKind::Protein => Color32::from_rgb(233, 213, 255),
            SeqSegmentKind::Header => Color32::from_rgb(226, 232, 240),
            SeqSegmentKind::Ellipsis => Color32::from_rgb(229, 231, 235),
        },
        ThemeMode::Dark => match kind {
            SeqSegmentKind::Cds => Color32::from_rgb(113, 88, 18),
            SeqSegmentKind::Utr5 | SeqSegmentKind::Utr3 => Color32::from_rgb(30, 64, 118),
            SeqSegmentKind::Exon => Color32::from_rgb(17, 94, 89),
            SeqSegmentKind::Upstream | SeqSegmentKind::Downstream => Color32::from_rgb(127, 29, 29),
            SeqSegmentKind::Intron => Color32::TRANSPARENT,
            SeqSegmentKind::Protein => Color32::from_rgb(88, 28, 135),
            SeqSegmentKind::Header => Color32::from_rgb(51, 65, 85),
            SeqSegmentKind::Ellipsis => Color32::from_rgb(55, 65, 81),
        },
    }
}

fn legend_chip(ui: &mut Ui, label: &str, bg: Color32, theme: ThemeMode) {
    let fg = if theme == ThemeMode::Light {
        Color32::from_rgb(30, 41, 59)
    } else {
        Color32::from_rgb(235, 240, 248)
    };
    let fill = if bg == Color32::TRANSPARENT {
        if theme == ThemeMode::Light {
            Color32::from_rgb(241, 245, 249)
        } else {
            Color32::from_rgb(38, 44, 56)
        }
    } else {
        bg
    };
    egui::Frame::NONE
        .fill(fill)
        .corner_radius(3.0)
        .inner_margin(egui::Margin::symmetric(5, 1))
        .show(ui, |ui| {
            ui.label(RichText::new(label).small().color(fg));
        });
}

fn build_sequence_layout_job(seq_data: &ExtractedFeatureSeq, theme: ThemeMode) -> LayoutJob {
    let mut job = LayoutJob::default();
    let font = FontId::monospace(10.5);
    let fg_main = if theme == ThemeMode::Light {
        Color32::from_rgb(15, 23, 42)
    } else {
        Color32::from_rgb(241, 245, 249)
    };
    let fg_muted = if theme == ThemeMode::Light {
        Color32::from_rgb(100, 116, 139)
    } else {
        Color32::from_rgb(148, 163, 184)
    };

    const MAX_PREVIEW_CHARS: usize = 12_000;
    let mut shown = 0usize;
    let mut truncated = false;

    for seg in &seq_data.segments {
        if shown >= MAX_PREVIEW_CHARS {
            truncated = true;
            break;
        }
        let remain = MAX_PREVIEW_CHARS - shown;
        let slice = if seg.text.len() > remain {
            truncated = true;
            &seg.text[..seg.text.floor_char_boundary(remain)]
        } else {
            seg.text.as_str()
        };
        shown += slice.len();

        let color = match seg.kind {
            SeqSegmentKind::Intron | SeqSegmentKind::Ellipsis => fg_muted,
            _ => fg_main,
        };
        let bg = seg_bg_color(seg.kind, theme);
        job.append(
            slice,
            0.0,
            TextFormat {
                font_id: font.clone(),
                color,
                background: bg,
                ..Default::default()
            },
        );
    }

    if truncated {
        job.append(
            "\n... [Preview truncated at 12,000 chars — Copy / FASTA / Save exports FULL sequence]",
            0.0,
            TextFormat {
                font_id: FontId::proportional(9.5),
                color: fg_muted,
                ..Default::default()
            },
        );
    }
    job
}

fn kv_row(ui: &mut Ui, k: &str, v: &str) {
    ui.label(RichText::new(k).weak().small());
    ui.label(RichText::new(v).monospace().small());
    ui.end_row();
}

fn kv_row3(ui: &mut Ui, a: &str, b: &str, c: &str) {
    ui.label(RichText::new(a).weak().small());
    ui.label(RichText::new(b).monospace().small());
    ui.label(RichText::new(c).monospace().small());
    ui.end_row();
}
