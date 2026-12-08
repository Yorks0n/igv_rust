use egui::Color32;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum ThemeMode {
    Light,
    Dark,
}

/// Complete color palette modeled on classic IGV with modern Light & Dark variants.
#[derive(Debug, Clone)]
pub struct IgvPalette {
    pub mode: ThemeMode,
    pub canvas_bg: Color32,
    pub track_alt_bg: Color32,
    pub header_bg: Color32,
    pub track_border: Color32,
    pub grid_line: Color32,
    pub text_primary: Color32,
    pub text_muted: Color32,
    pub ruler_tick: Color32,
    pub highlight_region: Color32,
    pub crosshair: Color32,
    pub roi_fill: Color32,
    pub roi_border: Color32,

    // Classic IGV nucleotide colors
    pub base_a: Color32,
    pub base_c: Color32,
    pub base_g: Color32,
    pub base_t: Color32,
    pub base_n: Color32,

    // Alignment read colors
    pub read_default: Color32,
    pub read_forward: Color32,
    pub read_reverse: Color32,
    pub read_insert_large: Color32,
    pub read_insert_small: Color32,
    pub read_pair_ll: Color32,
    pub read_pair_rr: Color32,
    pub read_pair_rl: Color32,
    pub read_mate_other_chr: Color32,
    pub read_mapq_zero: Color32,
    pub read_insertion: Color32,
    pub read_deletion: Color32,
    pub read_softclip_border: Color32,
    pub coverage_gray: Color32,
    pub junction_pos: Color32,
    pub junction_neg: Color32,

    // Variant genotype colors
    pub var_hom_ref: Color32,
    pub var_het: Color32,
    pub var_hom_alt: Color32,
    pub var_no_call: Color32,
    pub var_indel: Color32,

    // Annotation / Gene colors
    pub gene_blue: Color32,
    pub gene_cds: Color32,
    pub gene_utr: Color32,
    pub bed_default: Color32,

    // Signal track
    pub signal_pos: Color32,
    pub signal_neg: Color32,
}

impl IgvPalette {
    pub fn for_mode(mode: ThemeMode) -> Self {
        match mode {
            ThemeMode::Light => Self {
                mode,
                canvas_bg: Color32::from_rgb(252, 253, 255),
                track_alt_bg: Color32::from_rgb(246, 248, 251),
                header_bg: Color32::from_rgb(238, 241, 246),
                track_border: Color32::from_rgb(206, 212, 222),
                grid_line: Color32::from_rgba_unmultiplied(160, 170, 185, 45),
                text_primary: Color32::from_rgb(26, 32, 44),
                text_muted: Color32::from_rgb(100, 112, 130),
                ruler_tick: Color32::from_rgb(90, 100, 115),
                highlight_region: Color32::from_rgba_unmultiplied(235, 59, 90, 40),
                crosshair: Color32::from_rgba_unmultiplied(60, 130, 246, 130),
                roi_fill: Color32::from_rgba_unmultiplied(250, 204, 21, 35),
                roi_border: Color32::from_rgba_unmultiplied(217, 119, 6, 170),

                // Classic IGV nucleotides: A=Green, C=Blue, G=Orange/Brown, T=Red
                base_a: Color32::from_rgb(0, 168, 54),
                base_c: Color32::from_rgb(0, 88, 214),
                base_g: Color32::from_rgb(209, 113, 0),
                base_t: Color32::from_rgb(218, 34, 34),
                base_n: Color32::from_rgb(150, 150, 150),

                read_default: Color32::from_rgb(196, 200, 208),
                read_forward: Color32::from_rgb(232, 165, 165),
                read_reverse: Color32::from_rgb(156, 184, 232),
                read_insert_large: Color32::from_rgb(205, 58, 58),
                read_insert_small: Color32::from_rgb(48, 104, 198),
                read_pair_ll: Color32::from_rgb(24, 154, 154),
                read_pair_rr: Color32::from_rgb(38, 122, 186),
                read_pair_rl: Color32::from_rgb(32, 156, 78),
                read_mate_other_chr: Color32::from_rgb(148, 72, 196),
                read_mapq_zero: Color32::from_rgb(235, 237, 240),
                read_insertion: Color32::from_rgb(148, 0, 211),
                read_deletion: Color32::from_rgb(30, 30, 30),
                read_softclip_border: Color32::from_rgb(214, 51, 132),
                coverage_gray: Color32::from_rgb(174, 180, 192),
                junction_pos: Color32::from_rgba_unmultiplied(196, 62, 62, 185),
                junction_neg: Color32::from_rgba_unmultiplied(46, 108, 196, 185),

                var_hom_ref: Color32::from_rgb(216, 224, 234),
                var_het: Color32::from_rgb(56, 132, 226),
                var_hom_alt: Color32::from_rgb(56, 190, 212),
                var_no_call: Color32::from_rgb(242, 242, 242),
                var_indel: Color32::from_rgb(166, 74, 210),

                gene_blue: Color32::from_rgb(24, 58, 138),
                gene_cds: Color32::from_rgb(29, 78, 184),
                gene_utr: Color32::from_rgb(86, 126, 210),
                bed_default: Color32::from_rgb(24, 96, 158),

                signal_pos: Color32::from_rgb(37, 99, 205),
                signal_neg: Color32::from_rgb(215, 62, 62),
            },
            ThemeMode::Dark => Self {
                mode,
                canvas_bg: Color32::from_rgb(18, 21, 28),
                track_alt_bg: Color32::from_rgb(23, 27, 36),
                header_bg: Color32::from_rgb(29, 34, 46),
                track_border: Color32::from_rgb(52, 60, 76),
                grid_line: Color32::from_rgba_unmultiplied(130, 145, 170, 38),
                text_primary: Color32::from_rgb(228, 234, 244),
                text_muted: Color32::from_rgb(142, 154, 174),
                ruler_tick: Color32::from_rgb(160, 172, 192),
                highlight_region: Color32::from_rgba_unmultiplied(244, 63, 94, 55),
                crosshair: Color32::from_rgba_unmultiplied(96, 165, 250, 150),
                roi_fill: Color32::from_rgba_unmultiplied(250, 204, 21, 30),
                roi_border: Color32::from_rgba_unmultiplied(245, 158, 11, 180),

                base_a: Color32::from_rgb(34, 197, 94),
                base_c: Color32::from_rgb(59, 130, 246),
                base_g: Color32::from_rgb(245, 158, 11),
                base_t: Color32::from_rgb(239, 68, 68),
                base_n: Color32::from_rgb(130, 138, 150),

                read_default: Color32::from_rgb(92, 102, 120),
                read_forward: Color32::from_rgb(178, 102, 108),
                read_reverse: Color32::from_rgb(96, 130, 186),
                read_insert_large: Color32::from_rgb(224, 78, 78),
                read_insert_small: Color32::from_rgb(72, 134, 230),
                read_pair_ll: Color32::from_rgb(45, 184, 184),
                read_pair_rr: Color32::from_rgb(66, 152, 224),
                read_pair_rl: Color32::from_rgb(52, 190, 104),
                read_mate_other_chr: Color32::from_rgb(176, 102, 228),
                read_mapq_zero: Color32::from_rgb(54, 60, 72),
                read_insertion: Color32::from_rgb(192, 84, 252),
                read_deletion: Color32::from_rgb(235, 238, 244),
                read_softclip_border: Color32::from_rgb(244, 114, 182),
                coverage_gray: Color32::from_rgb(104, 116, 136),
                junction_pos: Color32::from_rgba_unmultiplied(238, 98, 98, 190),
                junction_neg: Color32::from_rgba_unmultiplied(92, 156, 244, 190),

                var_hom_ref: Color32::from_rgb(64, 74, 92),
                var_het: Color32::from_rgb(76, 152, 245),
                var_hom_alt: Color32::from_rgb(56, 208, 224),
                var_no_call: Color32::from_rgb(42, 46, 56),
                var_indel: Color32::from_rgb(192, 108, 242),

                gene_blue: Color32::from_rgb(96, 165, 250),
                gene_cds: Color32::from_rgb(59, 130, 246),
                gene_utr: Color32::from_rgb(78, 116, 178),
                bed_default: Color32::from_rgb(56, 152, 218),

                signal_pos: Color32::from_rgb(74, 144, 242),
                signal_neg: Color32::from_rgb(238, 88, 88),
            },
        }
    }

    pub fn base_color(&self, base: u8) -> Color32 {
        match base.to_ascii_uppercase() {
            b'A' => self.base_a,
            b'C' => self.base_c,
            b'G' => self.base_g,
            b'T' | b'U' => self.base_t,
            _ => self.base_n,
        }
    }

    /// Shade nucleotide color according to Phred base quality (classic IGV behavior: Q5..Q20 ramps opacity).
    pub fn base_color_with_qual(&self, base: u8, qual: u8) -> Color32 {
        let c = self.base_color(base);
        let alpha = if qual <= 5 {
            70u8
        } else if qual >= 20 {
            255u8
        } else {
            (70.0 + ((qual - 5) as f32 / 15.0) * 185.0) as u8
        };
        Color32::from_rgba_unmultiplied(c.r(), c.g(), c.b(), alpha)
    }

    pub fn amino_acid_color(&self, aa: char, alt_index: usize) -> Color32 {
        match aa {
            'M' => Color32::from_rgb(46, 160, 67),  // Start codon
            '*' => Color32::from_rgb(218, 54, 51),  // Stop codon
            _ => {
                if self.mode == ThemeMode::Light {
                    if alt_index % 2 == 0 {
                        Color32::from_rgb(214, 224, 240)
                    } else {
                        Color32::from_rgb(192, 206, 230)
                    }
                } else if alt_index % 2 == 0 {
                    Color32::from_rgb(46, 56, 76)
                } else {
                    Color32::from_rgb(58, 70, 94)
                }
            }
        }
    }
}

pub fn color_to_hex(c: Color32) -> String {
    format!("#{:02x}{:02x}{:02x}", c.r(), c.g(), c.b())
}

pub fn color_to_svg_rgba(c: Color32) -> (String, f32) {
    (
        format!("#{:02x}{:02x}{:02x}", c.r(), c.g(), c.b()),
        c.a() as f32 / 255.0,
    )
}
