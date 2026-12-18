//! The read details window's map of a read's template, as Spindle draws it: the read as aligned
//! (its strand a tip), its soft clips either side (dashed, `109S` over them), its mate (dashed:
//! where it starts is known, its length is not, so it is worked out from TLEN or taken as the
//! read's) with the template length on the line between them, and its split parts (SA) on a
//! lane below. A mate overlapping the read (an insert shorter than the two reads) gets a lane of
//! its own under the read, the overlap shaded across both. All to scale on the read's contig; a mate or part on another contig, or too far
//! to share the scale, sits past a break (`//`) on the right with its place written under it.
//! Over it, the pair's class as a pill (proper pair, orientation, insert size); under it, what
//! each box is. Clicking the mate or a part goes there.

use eframe::egui::{self, Color32, CornerRadius, FontId, Rect, Sense, Shape, Stroke, Ui, pos2, vec2};
use ggv_layout::{
    AlignedRead,
    classify::{PairClass, pair_class},
};

use super::details::{self, Pill, Tone};
use crate::{theme, util::commas};

/// What a box of the map is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Read,
    Clip,
    Mate,
    Split,
}

/// One box: what it is, where (0-based, half-open, on `contig`) and its strand.
#[derive(Clone, Debug, PartialEq)]
pub struct Piece {
    pub kind: Kind,
    pub contig: String,
    pub start: u64,
    pub end: u64,
    pub reverse: bool,
    /// Drawn inside the box when it fits (clips: over it).
    pub label: String,
}

/// A box placed in the map, on its lane (0: the read, its clips and mate; then the mate when it
/// overlaps the read; then split parts).
#[derive(Clone, Debug, PartialEq)]
pub struct Placed {
    pub piece: Piece,
    pub lane: usize,
    pub rect: Rect,
    /// Past the break: on another contig, or too far for the scale.
    pub far: bool,
}

/// A box's height.
const BOX_H: f32 = 16.0;
/// Room over the lanes (clip lengths) and under each (where its boxes start).
const ABOVE: f32 = 14.0;
const BELOW: f32 = 14.0;
/// The gap between lanes: the first lane's positions.
const LANE_GAP: f32 = BELOW;
/// The share of the width the scaled part keeps when something sits past the break.
const LOCAL_SHARE: f32 = 0.68;
/// The strand's tip, in points.
const TIP: f32 = 6.0;
const SMALL: f32 = 10.0;

/// `R1` or `R2` for a pair's reads, from the flags; empty otherwise.
fn which(flags: u16) -> &'static str {
    match (flags & 0x40 != 0, flags & 0x80 != 0) {
        (true, false) => "R1 ",
        (false, true) => "R2 ",
        _ => "",
    }
}

fn strand(reverse: bool) -> &'static str {
    if reverse { "−" } else { "+" }
}

/// How many reference bases a CIGAR covers (M, D, N, = and X).
pub fn cigar_ref_len(cigar: &str) -> u64 {
    let mut n = 0u64;
    let mut total = 0u64;
    for c in cigar.chars() {
        if let Some(d) = c.to_digit(10) {
            n = n * 10 + u64::from(d);
        } else {
            if matches!(c, 'M' | 'D' | 'N' | '=' | 'X') {
                total += n;
            }
            n = 0;
        }
    }
    total
}

/// The boxes of `r`'s template: the read on `contig`, its soft clips, its mate (on `contigs`'s
/// contig by the header's index) and its split parts.
pub fn pieces(r: &AlignedRead, contig: &str, contigs: &[String]) -> Vec<Piece> {
    let piece = |kind, contig: &str, start, end, reverse, label: String| Piece { kind, contig: contig.to_owned(), start, end, reverse, label };
    let mut out = vec![piece(Kind::Read, contig, r.start, r.end.max(r.start + 1), r.reverse, format!("THIS ({}{})", which(r.flags), strand(r.reverse)))];
    if r.soft_clip_left > 0 {
        let n = u64::from(r.soft_clip_left);
        out.push(piece(Kind::Clip, contig, r.start.saturating_sub(n), r.start, r.reverse, format!("{n}S")));
    }
    if r.soft_clip_right > 0 {
        let n = u64::from(r.soft_clip_right);
        out.push(piece(Kind::Clip, contig, r.end, r.end + n, r.reverse, format!("{n}S")));
    }
    if let Some(m) = r.mate
        && m.pos >= 0
        && let Some(mate_contig) = usize::try_from(m.contig_id).ok().and_then(|i| contigs.get(i))
    {
        let start = m.pos as u64;
        let len = r.end.saturating_sub(r.start).max(1);
        // The template ends at this read's start + |TLEN| when this read is its left end; else
        // the mate's length is unknown and taken as this read's.
        let tlen = u64::from(r.template_length.unsigned_abs());
        let end = if m.same_contig && r.start <= start && tlen > 0 && r.start + tlen > start { r.start + tlen } else { start + len };
        let mate_which = match which(r.flags) {
            "R1 " => "R2 ",
            "R2 " => "R1 ",
            _ => "",
        };
        out.push(piece(Kind::Mate, mate_contig, start, end, m.reverse, format!("MATE ({mate_which}{})", strand(m.reverse))));
    }
    for sa in &r.supplementary {
        let len = cigar_ref_len(&sa.cigar).max(1);
        out.push(piece(Kind::Split, &sa.contig, sa.pos, sa.pos + len, sa.reverse, format!("SPLIT ({})", strand(sa.reverse))));
    }
    out
}

/// How far from the read something may be and still share its scale: twenty read lengths, at
/// least 2 kb.
fn near_limit(read_len: u64) -> u64 {
    (20 * read_len).max(2_000)
}

/// Whether the mate overlaps the read or its clips on the read's contig: it then takes a lane
/// of its own, under the read.
fn mate_overlaps(pieces: &[Piece]) -> bool {
    let Some(read) = pieces.iter().find(|p| p.kind == Kind::Read) else { return false };
    let own = || pieces.iter().filter(|p| matches!(p.kind, Kind::Read | Kind::Clip));
    let (lo, hi) = (own().map(|p| p.start).min().unwrap_or(read.start), own().map(|p| p.end).max().unwrap_or(read.end));
    pieces.iter().any(|p| p.kind == Kind::Mate && p.contig == read.contig && p.start < hi && lo < p.end)
}

/// Each piece's lane: the read and its clips on 0, the mate there too unless it overlaps them
/// (then 1), split parts on the next.
fn lane_of(kind: Kind, mate_own_lane: bool) -> usize {
    match kind {
        Kind::Read | Kind::Clip => 0,
        Kind::Mate => usize::from(mate_own_lane),
        Kind::Split => 1 + usize::from(mate_own_lane),
    }
}

/// How many lanes the map of `pieces` takes.
pub fn lanes(pieces: &[Piece]) -> usize {
    let own = mate_overlaps(pieces);
    pieces.iter().map(|p| lane_of(p.kind, own) + 1).max().unwrap_or(1)
}

/// Where the read and its mate overlap (0-based, half-open), when the mate has a lane of its own.
pub fn overlap(pieces: &[Piece]) -> Option<(u64, u64)> {
    if !mate_overlaps(pieces) {
        return None;
    }
    let read = pieces.iter().find(|p| p.kind == Kind::Read)?;
    let mate = pieces.iter().find(|p| p.kind == Kind::Mate)?;
    let (a, b) = (read.start.max(mate.start), read.end.min(mate.end));
    (a < b).then_some((a, b))
}

/// Places `pieces` in `area` (lanes from its top): the read's neighbourhood to scale, the rest
/// past a break. Returns the boxes and where the break is, if there is one.
pub fn place(pieces: &[Piece], area: Rect) -> (Vec<Placed>, Option<f32>) {
    let Some(read) = pieces.iter().find(|p| p.kind == Kind::Read) else { return (Vec::new(), None) };
    let limit = near_limit(read.end - read.start);
    let near = |p: &Piece| p.contig == read.contig && p.start.abs_diff(read.start) <= limit && p.end.abs_diff(read.end) <= limit;
    let mate_own_lane = mate_overlaps(pieces);
    let lane = |p: &Piece| lane_of(p.kind, mate_own_lane);
    let lane_y = |p: &Piece| area.top() + lane(p) as f32 * (BOX_H + LANE_GAP);

    let far: Vec<&Piece> = pieces.iter().filter(|p| !near(p)).collect();
    let local_right = if far.is_empty() { area.right() } else { area.left() + area.width() * LOCAL_SHARE };
    let lo = pieces.iter().filter(|p| near(p)).map(|p| p.start).min().unwrap_or(read.start);
    let hi = pieces.iter().filter(|p| near(p)).map(|p| p.end).max().unwrap_or(read.end);
    // A little room either side, so the tips and dashes are not on the edge.
    let pad = (hi - lo) as f32 * 0.03;
    let scale = (local_right - area.left()) / ((hi - lo) as f32 + 2.0 * pad).max(1.0);
    let x = |pos: u64| area.left() + ((pos - lo) as f32 + pad) * scale;

    let mut out = Vec::new();
    for p in pieces.iter().filter(|p| near(p)) {
        let (mut x0, mut x1) = (x(p.start), x(p.end));
        if x1 - x0 < 3.0 {
            let c = (x0 + x1) / 2.0;
            (x0, x1) = (c - 1.5, c + 1.5);
        }
        out.push(Placed { piece: p.clone(), lane: lane(p), rect: Rect::from_min_max(pos2(x0, lane_y(p)), pos2(x1, lane_y(p) + BOX_H)), far: false });
    }
    if far.is_empty() {
        return (out, None);
    }
    // Past the break: each lane's boxes side by side, equal widths.
    let brk = local_right + 10.0;
    let from = brk + 10.0;
    for l in 0..lanes(pieces) {
        let row: Vec<&&Piece> = far.iter().filter(|p| lane(p) == l).collect();
        let n = row.len() as f32;
        let w = ((area.right() - from - 6.0 * (n - 1.0).max(0.0)) / n.max(1.0)).max(8.0);
        for (k, p) in row.into_iter().enumerate() {
            let x0 = from + k as f32 * (w + 6.0);
            out.push(Placed { piece: (*p).clone(), lane: l, rect: Rect::from_min_max(pos2(x0, lane_y(p)), pos2(x0 + w, lane_y(p) + BOX_H)), far: true });
        }
    }
    (out, Some(brk))
}

/// The pair's class as a pill: proper pair, orientation and insert size (against `bounds`, the
/// view's usual insert sizes), or that it is unpaired or its mate unmapped.
pub fn pair_pill(r: &AlignedRead, bounds: Option<(u32, u32)>) -> Pill {
    if r.flags & 0x1 == 0 {
        return Pill::new("Unpaired", Tone::Neutral);
    }
    if r.mate.is_none() {
        return Pill::new("Mate unmapped", Tone::Warn);
    }
    match pair_class(r, bounds) {
        None if r.flags & 0x2 != 0 => Pill::new("Proper pair (→ ←)", Tone::Good).hover("Flag 0x2: both mapped as the aligner expects"),
        None => Pill::new("Pair (→ ←)", Tone::Neutral).hover("Facing each other, but not flagged proper (0x2)"),
        Some(PairClass::OtherContig) => Pill::new("Mate on another contig", Tone::Bad),
        Some(PairClass::RightLeft) => Pill::new("Outward (← →)", Tone::Warn).hover("Facing away: duplications, circular templates"),
        Some(PairClass::LeftLeft) => Pill::new("Both forward (→ →)", Tone::Warn).hover("Same strand: inversions"),
        Some(PairClass::RightRight) => Pill::new("Both reverse (← ←)", Tone::Warn).hover("Same strand: inversions"),
        Some(PairClass::Large) => Pill::new("Insert too large", Tone::Warn).hover("Larger than nearly all pairs here: deletions"),
        Some(PairClass::Small) => Pill::new("Insert too small", Tone::Warn).hover("Smaller than nearly all pairs here: insertions"),
    }
}

/// Each kind's colour on this theme.
fn color(kind: Kind, ui: &Ui) -> Color32 {
    let dark = ui.visuals().dark_mode;
    let pick = |d: [u8; 3], l: [u8; 3]| {
        let [r, g, b] = if dark { d } else { l };
        Color32::from_rgb(r, g, b)
    };
    match kind {
        Kind::Read => theme::palette(ui).accent,
        Kind::Clip => pick([244, 114, 182], [219, 39, 119]),
        Kind::Mate => pick([248, 113, 113], [220, 38, 38]),
        Kind::Split => pick([192, 132, 252], [147, 51, 234]),
    }
}

/// The TLEN line's colour.
fn link_color(ui: &Ui) -> Color32 {
    if ui.visuals().dark_mode { Color32::from_rgb(74, 222, 128) } else { Color32::from_rgb(22, 163, 74) }
}

/// A rectangle's outline in dashes.
fn dashed_rect(painter: &egui::Painter, r: Rect, stroke: Stroke) {
    let pts = [r.left_top(), r.right_top(), r.right_bottom(), r.left_bottom(), r.left_top()];
    painter.extend(Shape::dashed_line(&pts, stroke, 3.0, 2.0));
}

/// Draws the map for `r` (on `contig`; `contigs` names the header's contigs). Returns where a
/// click on the mate or a split part asks to go.
pub fn show(ui: &mut Ui, r: &AlignedRead, contig: &str, contigs: &[String], bounds: Option<(u32, u32)>) -> Option<(String, u64)> {
    let p = theme::palette(ui);
    let pieces = pieces(r, contig, contigs);
    let overlap = overlap(&pieces);
    ui.horizontal(|ui| {
        details::pill(ui, &pair_pill(r, bounds));
        if r.mate.is_some_and(|m| m.same_contig) && r.template_length != 0 {
            ui.label(egui::RichText::new(format!("TLEN {:+} bp", r.template_length)).font(FontId::monospace(SMALL + 1.0)).color(link_color(ui)));
        }
        if let Some((a, b)) = overlap {
            ui.label(egui::RichText::new(format!("mates overlap {} bp", commas(b - a))).font(FontId::monospace(SMALL + 1.0)).color(p.text_muted))
                .on_hover_text("The insert is shorter than the two reads: the mates read the same bases (estimated from TLEN)");
        }
    });
    let lanes = lanes(&pieces) as f32;
    let height = ABOVE + lanes * BOX_H + (lanes - 1.0) * LANE_GAP + BELOW;
    let (rect, resp) = ui.allocate_exact_size(vec2(ui.available_width(), height), Sense::click());
    let lanes_area = Rect::from_min_max(pos2(rect.left() + 2.0, rect.top() + ABOVE), pos2(rect.right() - TIP - 2.0, rect.bottom() - BELOW));
    let (placed, brk) = place(&pieces, lanes_area);
    let painter = ui.painter_at(rect.expand(2.0));
    let font = FontId::monospace(SMALL);

    // The template line: from the read to its mate, TLEN over it when there is room.
    let read = placed.iter().find(|x| x.piece.kind == Kind::Read);
    let mate = placed.iter().find(|x| x.piece.kind == Kind::Mate);
    if let (Some(read), Some(mate)) = (read, mate)
        && read.lane == mate.lane
    {
        let y = read.rect.center().y;
        let (a, b) = if mate.rect.left() >= read.rect.right() {
            (read.rect.right() + if read.piece.reverse { 0.0 } else { TIP }, mate.rect.left())
        } else {
            (mate.rect.right(), read.rect.left() - if read.piece.reverse { TIP } else { 0.0 })
        };
        if b - a > 4.0 {
            painter.extend(Shape::dashed_line(&[pos2(a, y), pos2(b, y)], Stroke::new(1.0, link_color(ui)), 4.0, 3.0));
        }
    }
    // The overlap of the read and its mate (on lanes of their own): shaded across both.
    if let (Some(read), Some(mate), Some((a, b))) = (read, mate, overlap) {
        let to_x = |pos: u64| read.rect.left() + (pos - read.piece.start) as f32 / (read.piece.end - read.piece.start).max(1) as f32 * read.rect.width();
        let band = Rect::from_min_max(pos2(to_x(a), read.rect.top() - 3.0), pos2(to_x(b), mate.rect.bottom() + 3.0));
        painter.rect_filled(band, CornerRadius::same(2), link_color(ui).gamma_multiply(0.12));
        for x in [band.left(), band.right()] {
            painter.extend(Shape::dashed_line(&[pos2(x, band.top()), pos2(x, band.bottom())], Stroke::new(1.0, link_color(ui)), 3.0, 2.0));
        }
    }
    // The break: a gap marked `//` on lane 0's line.
    if let Some(x) = brk {
        let y = lanes_area.top() + BOX_H / 2.0;
        for dx in [-3.0, 3.0] {
            painter.line_segment([pos2(x + dx - 3.0, y + 6.0), pos2(x + dx + 3.0, y - 6.0)], Stroke::new(1.2, p.text_muted));
        }
    }

    let mut under_right = vec![f32::NEG_INFINITY; lanes as usize];
    for x in &placed {
        let c = color(x.piece.kind, ui);
        let r0 = x.rect;
        match x.piece.kind {
            Kind::Read => {
                painter.rect_filled(r0, CornerRadius::same(2), c);
                // The strand's tip past the aligned end.
                let (tip_x, base_x) = if x.piece.reverse { (r0.left() - TIP, r0.left()) } else { (r0.right() + TIP, r0.right()) };
                painter.add(Shape::convex_polygon(vec![pos2(base_x, r0.top()), pos2(tip_x, r0.center().y), pos2(base_x, r0.bottom())], c, Stroke::NONE));
            }
            Kind::Clip | Kind::Mate | Kind::Split => {
                painter.rect_filled(r0, CornerRadius::same(2), c.gamma_multiply(0.14));
                dashed_rect(&painter, r0, Stroke::new(1.0, c));
            }
        }
        // The label inside when it fits; a clip's length over it.
        let ink = if x.piece.kind == Kind::Read { p.on_accent } else { c };
        let galley = painter.layout_no_wrap(x.piece.label.clone(), font.clone(), ink);
        if x.piece.kind == Kind::Clip {
            painter.galley(pos2(r0.center().x - galley.size().x / 2.0, r0.top() - galley.size().y - 1.0), galley, ink);
        } else if galley.size().x + 6.0 <= r0.width() {
            painter.galley(r0.center() - galley.size() / 2.0, galley, ink);
        }
        // Where it starts, under it (with the contig past the break), unless that would run
        // into the previous one on its lane.
        if x.piece.kind != Kind::Clip {
            let lane = x.lane;
            let text = if x.far { format!("{}:{}", x.piece.contig, commas(x.piece.start + 1)) } else { commas(x.piece.start + 1) };
            let g = painter.layout_no_wrap(text, font.clone(), p.text_muted);
            let lx = r0.left().max(rect.left()).min(rect.right() - g.size().x);
            if lx > under_right[lane] + 6.0 {
                under_right[lane] = lx + g.size().x;
                painter.galley(pos2(lx, r0.bottom() + 2.0), g, p.text_muted);
            }
        }
    }

    // Hover: what the box is; a click on the mate or a part goes there.
    let under = resp.hover_pos().and_then(|at| placed.iter().find(|x| x.rect.expand(2.0).contains(at)));
    let mut go = None;
    if let Some(x) = under {
        let place = format!("{}:{}-{}", x.piece.contig, commas(x.piece.start + 1), commas(x.piece.end));
        let text = match x.piece.kind {
            Kind::Read => format!("This read ({}), {place}", strand(x.piece.reverse)),
            Kind::Clip => format!("Soft clip, {} bases where they would align: {place}", x.piece.end - x.piece.start),
            Kind::Mate => format!("Mate ({}) from {}:{} (its end estimated)\nClick to go there", strand(x.piece.reverse), x.piece.contig, commas(x.piece.start + 1)),
            Kind::Split => format!("Split part (SA, {}) {place}\nClick to go there", strand(x.piece.reverse)),
        };
        let clickable = matches!(x.piece.kind, Kind::Mate | Kind::Split);
        let resp = if clickable { resp.clone().on_hover_cursor(egui::CursorIcon::PointingHand) } else { resp.clone() };
        if resp.clicked() && clickable {
            go = Some((x.piece.contig.clone(), x.piece.start));
        }
        resp.on_hover_text(text);
    }

    // What the boxes are.
    let kinds: Vec<Kind> = [Kind::Read, Kind::Clip, Kind::Mate, Kind::Split].into_iter().filter(|k| pieces.iter().any(|x| x.kind == *k)).collect();
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing.x = 10.0;
        for k in kinds {
            let c = color(k, ui);
            ui.horizontal(|ui| {
                ui.spacing_mut().item_spacing.x = 4.0;
                let (r0, _) = ui.allocate_exact_size(vec2(12.0, 8.0), Sense::hover());
                if k == Kind::Read {
                    ui.painter().rect_filled(r0, CornerRadius::same(1), c);
                } else {
                    ui.painter().rect_filled(r0, CornerRadius::same(1), c.gamma_multiply(0.14));
                    dashed_rect(ui.painter(), r0, Stroke::new(1.0, c));
                }
                let label = match k {
                    Kind::Read => "This read",
                    Kind::Clip => "Soft clip",
                    Kind::Mate => "Mate (click to go)",
                    Kind::Split => "Split part (SA)",
                };
                ui.label(egui::RichText::new(label).small().color(p.text_muted));
            });
        }
    });
    go
}

#[cfg(test)]
mod tests {
    use super::*;
    use ggv_layout::{Mate, SplitAlignment};

    fn read(start: u64, end: u64, flags: u16) -> AlignedRead {
        AlignedRead {
            name: "r".into(),
            start,
            end,
            reverse: false,
            mapq: 60,
            flags,
            blocks: vec![],
            deletions: vec![],
            ref_skips: vec![],
            insertions: vec![],
            mismatches: vec![],
            soft_clip_left: 0,
            soft_clip_right: 0,
            terminal_soft_clips: [false; 2],
            clip_mismatches: vec![],
            haplotype: None,
            read_group: None,
            template_length: 0,
            mate: None,
            supplementary: vec![],
            mods: vec![],
            low_quality: vec![],
            tag: None,
            bases: None,
        }
    }

    fn area() -> Rect {
        Rect::from_min_size(egui::Pos2::ZERO, vec2(400.0, 38.0))
    }

    #[test]
    fn cigar_spans_count_reference_bases() {
        assert_eq!(cigar_ref_len("42M109S"), 42);
        assert_eq!(cigar_ref_len("10S20M5D3I7M2N1="), 20 + 5 + 7 + 2 + 1);
        assert_eq!(cigar_ref_len("*"), 0);
    }

    /// A proper pair: the read, its right clip and its mate to scale, left to right, the mate
    /// ending where TLEN says; no break.
    #[test]
    fn a_pair_to_scale() {
        let mut r = read(1_000, 1_042, 0x1 | 0x2 | 0x40 | 0x20);
        r.soft_clip_right = 109;
        r.template_length = 327;
        r.mate = Some(Mate { same_contig: true, contig_id: 0, pos: 1_176, reverse: true });
        let contigs = vec!["chr17".to_owned()];
        let pieces = pieces(&r, "chr17", &contigs);
        assert_eq!(pieces.iter().map(|p| p.kind).collect::<Vec<_>>(), [Kind::Read, Kind::Clip, Kind::Mate]);
        assert_eq!(pieces[0].label, "THIS (R1 +)");
        assert_eq!((pieces[1].start, pieces[1].end, pieces[1].label.as_str()), (1_042, 1_151, "109S"));
        assert_eq!((pieces[2].start, pieces[2].end, pieces[2].label.as_str()), (1_176, 1_327, "MATE (R2 −)"));
        let (placed, brk) = place(&pieces, area());
        assert!(brk.is_none());
        let [read, clip, mate] = &placed[..] else { panic!() };
        assert!(read.rect.right() <= clip.rect.left() + 0.01 && clip.rect.right() < mate.rect.left());
        // To scale: the clip is 109/42 of the read.
        assert!((clip.rect.width() / read.rect.width() - 109.0 / 42.0).abs() < 0.01);
        assert!(mate.rect.right() <= area().right() && read.rect.left() >= area().left());
        assert_eq!(pair_pill(&r, None).tone, Tone::Good);
    }

    /// A mate on another contig and a far split part go past the break, each with its place.
    #[test]
    fn far_pieces_go_past_the_break() {
        let mut r = read(5_000, 5_150, 0x1 | 0x40);
        r.mate = Some(Mate { same_contig: false, contig_id: 1, pos: 77, reverse: false });
        r.supplementary = vec![SplitAlignment { contig: "chr1".into(), pos: 9_000_000, reverse: true, mapq: 30, cigar: "100S50M".into() }];
        let contigs = vec!["chr1".to_owned(), "chr9".to_owned()];
        let pieces = pieces(&r, "chr1", &contigs);
        let (placed, brk) = place(&pieces, area());
        let brk = brk.expect("a break");
        let far: Vec<_> = placed.iter().filter(|p| p.far).collect();
        assert_eq!(far.len(), 2);
        assert!(far.iter().all(|p| p.rect.left() > brk && p.rect.right() <= area().right() + 0.01));
        let near: Vec<_> = placed.iter().filter(|p| !p.far).collect();
        assert!(near.iter().all(|p| p.rect.right() < brk));
        assert_eq!(pair_pill(&r, None).tone, Tone::Bad);
        assert_eq!(pieces.iter().find(|p| p.kind == Kind::Mate).unwrap().contig, "chr9");
    }

    /// A short insert: the mate overlaps the read, so it goes on a lane of its own under it,
    /// the overlap marked; a split part moves down a lane.
    #[test]
    fn an_overlapping_mate_gets_its_own_lane() {
        let mut r = read(80_209_554, 80_209_653, 0x1 | 0x2 | 0x20 | 0x40);
        r.template_length = 99;
        r.mate = Some(Mate { same_contig: true, contig_id: 0, pos: 80_209_554, reverse: true });
        let contigs = vec!["chr17".to_owned()];
        let mut ps = pieces(&r, "chr17", &contigs);
        assert_eq!((lanes(&ps), overlap(&ps)), (2, Some((80_209_554, 80_209_653))));
        let (placed, _) = place(&ps, area());
        let [read, mate] = &placed[..] else { panic!() };
        assert_eq!((read.lane, mate.lane), (0, 1));
        assert!(mate.rect.top() >= read.rect.bottom());
        ps.push(Piece { kind: Kind::Split, contig: "chr17".into(), start: 80_210_000, end: 80_210_050, reverse: false, label: String::new() });
        assert_eq!(lanes(&ps), 3);
        assert_eq!(place(&ps, area()).0.iter().find(|p| p.piece.kind == Kind::Split).unwrap().lane, 2);

        // Apart, the mate shares the read's lane.
        r.mate = Some(Mate { same_contig: true, contig_id: 0, pos: 80_209_800, reverse: true });
        r.template_length = 345;
        let ps = pieces(&r, "chr17", &contigs);
        assert_eq!((lanes(&ps), overlap(&ps)), (1, None));
    }

    #[test]
    fn unpaired_and_unmapped_mates() {
        assert_eq!(pair_pill(&read(0, 100, 0), None).text, "Unpaired");
        assert_eq!(pair_pill(&read(0, 100, 0x1 | 0x8), None).text, "Mate unmapped");
        assert_eq!(pieces(&read(0, 100, 0), "c", &[]).len(), 1);
    }
}
