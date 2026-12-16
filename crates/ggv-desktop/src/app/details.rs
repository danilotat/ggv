//! The body of every details window (a variant's, a read's), inside the frame they all share
//! ([`super::tool_window::ToolWindow`]): a summary card on top (what it is, a headline, status
//! pills), label/value rows (the label muted on the left, the value monospace on the right),
//! sections with a count that fold away when they are long, and fields as wrapping
//! `KEY=value` chips. One look, so a read's window reads like a variant's.

use eframe::egui::{self, Align, Color32, CornerRadius, FontId, Frame, Id, Layout, Margin, Response, RichText, Sense, Shape, Stroke, Ui, pos2, vec2};
use egui::collapsing_header::CollapsingState;

use crate::theme;

/// Small text: a card's kind, a section's title, a pill, a chip.
const SMALL: f32 = 10.5;
/// A section title's size.
const SECTION_TITLE: f32 = 12.0;
/// A section's title row.
const SECTION_H: f32 = 18.0;
/// The most characters of a chip's value shown; the rest is on its hover.
const CHIP_CHARS: usize = 48;
/// A chip's padding.
const CHIP_PAD: egui::Vec2 = vec2(5.0, 2.0);

/// What a pill's colour says.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Tone {
    Good,
    Warn,
    Bad,
    Neutral,
    Rgb([u8; 3]),
}

impl Tone {
    fn color(self, ui: &Ui) -> Color32 {
        let dark = ui.visuals().dark_mode;
        // Tailwind's 400s on dark, 600s on light.
        let pick = |d: [u8; 3], l: [u8; 3]| {
            let [r, g, b] = if dark { d } else { l };
            Color32::from_rgb(r, g, b)
        };
        match self {
            Tone::Good => pick([0x4A, 0xDE, 0x80], [0x16, 0xA3, 0x4A]),
            Tone::Warn => pick([0xFB, 0xBF, 0x24], [0xD9, 0x77, 0x06]),
            Tone::Bad => pick([0xF8, 0x71, 0x71], [0xDC, 0x26, 0x26]),
            Tone::Neutral => theme::palette(ui).text_muted,
            Tone::Rgb([r, g, b]) => Color32::from_rgb(r, g, b),
        }
    }
}

/// A status pill: its text, colour and, optionally, what its hover says.
pub struct Pill {
    pub text: String,
    pub tone: Tone,
    pub hover: Option<String>,
}

impl Pill {
    pub fn new(text: impl Into<String>, tone: Tone) -> Self {
        Self { text: text.into(), tone, hover: None }
    }

    pub fn hover(mut self, hover: impl Into<String>) -> Self {
        self.hover = Some(hover.into());
        self
    }
}

/// A small uppercase label (a card's kind, a section's title): Inter SemiBold, spaced out a
/// little, as Spindle sets them.
fn caps(text: &str, size: f32, color: Color32) -> egui::text::LayoutJob {
    let mut job = egui::text::LayoutJob::default();
    job.append(
        &text.to_uppercase(),
        0.0,
        egui::TextFormat { font_id: FontId::new(size, crate::fonts::semibold()), color, extra_letter_spacing: size * crate::fonts::CAPS_TRACKING, ..Default::default() },
    );
    job
}

/// The monospace font at `size`.
fn mono(size: f32) -> FontId {
    FontId::monospace(size)
}

/// The monospace body size.
fn mono_size(ui: &Ui) -> f32 {
    egui::TextStyle::Monospace.resolve(ui.style()).size
}

/// A pill: small bold text on a tint of its colour.
pub fn pill(ui: &mut Ui, p: &Pill) -> Response {
    let c = p.tone.color(ui);
    let r = Frame::new()
        .fill(c.gamma_multiply(0.14))
        .stroke(Stroke::new(1.0, c.gamma_multiply(0.6)))
        .corner_radius(CornerRadius::same(4))
        .inner_margin(Margin::symmetric(6, 1))
        .show(ui, |ui| ui.add(egui::Label::new(RichText::new(&p.text).font(mono(SMALL)).strong().color(c)).extend()))
        .response;
    match &p.hover {
        Some(h) => r.on_hover_text(h),
        None => r,
    }
}

/// The summary on top: `kind` small and muted with `pills` on its right, the `headline` below
/// in the accent, then whatever `add` puts under it.
pub fn card<R>(ui: &mut Ui, kind: &str, pills: &[Pill], headline: &str, add: impl FnOnce(&mut Ui) -> R) -> R {
    let p = theme::palette(ui);
    let size = mono_size(ui);
    Frame::new()
        .fill(p.accent_soft)
        .stroke(Stroke::new(1.0, p.accent_soft_border))
        .corner_radius(CornerRadius::same(theme::RADIUS))
        .inner_margin(Margin::symmetric(10, 8))
        .show(ui, |ui| {
            ui.set_width(ui.available_width());
            ui.spacing_mut().item_spacing.y = 4.0;
            ui.horizontal(|ui| {
                ui.label(caps(kind, SMALL, p.text_muted));
                ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                    ui.spacing_mut().item_spacing.x = 4.0;
                    for x in pills.iter().rev() {
                        pill(ui, x);
                    }
                });
            });
            ui.add(egui::Label::new(RichText::new(headline).font(mono(size)).strong().color(p.accent_text)).wrap());
            add(ui)
        })
        .inner
}

/// A row: `label` muted on the left, what `add` draws on the right. Returns the label's
/// response (for a hover) and `add`'s.
pub fn row<R>(ui: &mut Ui, label: &str, add: impl FnOnce(&mut Ui) -> R) -> (Response, R) {
    let muted = theme::palette(ui).text_muted;
    ui.horizontal_top(|ui| {
        let l = ui.add(egui::Label::new(RichText::new(label).color(muted)).extend());
        let r = ui.with_layout(Layout::right_to_left(Align::Min), add).inner;
        (l, r)
    })
    .inner
}

/// A row whose value is text: monospace, right-aligned, wrapping when long.
pub fn kv(ui: &mut Ui, label: &str, value: &str) -> (Response, Response) {
    let size = mono_size(ui);
    row(ui, label, |ui| ui.add(egui::Label::new(RichText::new(value).font(mono(size))).wrap()))
}

/// Whether a section folds away, and when it starts folded.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Fold {
    /// Always shown.
    Never,
    /// Folds; starts folded when it has more than this many items.
    Above(usize),
}

/// A section: its `title` in caps a step above the card's (it heads the rows below), `count` on the right; folded or not (see [`Fold`]),
/// remembered per title (and per long or short, so a long one folded stays folded while a
/// short one stays open). Returns `add`'s result while open.
pub fn section<R>(ui: &mut Ui, title: &str, count: Option<usize>, fold: Fold, add: impl FnOnce(&mut Ui) -> R) -> Option<R> {
    let p = theme::palette(ui);
    let (foldable, long) = match fold {
        Fold::Never => (false, false),
        Fold::Above(n) => (true, count.is_some_and(|c| c > n)),
    };
    let id = Id::unique(("details-section", title, long));
    let mut state = CollapsingState::load_with_default_open(ui.ctx(), id, !long);
    ui.add_space(2.0);
    let (rect, resp) = ui.allocate_exact_size(vec2(ui.available_width(), SECTION_H), if foldable { Sense::click() } else { Sense::hover() });
    if foldable && resp.clicked() {
        state.toggle(ui);
    }
    let open = !foldable || state.is_open();
    resp.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, foldable, format!("{title}{}", if open { "" } else { " (folded)" })));
    let ink = if foldable && resp.hovered() { p.accent } else { p.text };
    let painter = ui.painter();
    let mut x = rect.left();
    if foldable {
        // A small triangle: right when folded, down when open.
        let c = pos2(x + 4.0, rect.center().y);
        let pts = if open { vec![c + vec2(-3.5, -2.0), c + vec2(3.5, -2.0), c + vec2(0.0, 2.5)] } else { vec![c + vec2(-2.0, -3.5), c + vec2(2.5, 0.0), c + vec2(-2.0, 3.5)] };
        painter.add(Shape::convex_polygon(pts, ink, Stroke::NONE));
        x += 12.0;
    }
    let galley = ui.fonts_mut(|f| f.layout_job(caps(title, SECTION_TITLE, ink)));
    painter.galley(pos2(x, rect.center().y - galley.size().y / 2.0), galley, ink);
    if let Some(n) = count {
        painter.text(rect.right_center(), egui::Align2::RIGHT_CENTER, n.to_string(), mono(SMALL), p.text_muted);
    }
    if foldable {
        resp.on_hover_cursor(egui::CursorIcon::PointingHand).on_hover_text(if open { "Fold" } else { "Show" });
        state.show_body_unindented(ui, add).map(|r| r.inner)
    } else {
        Some(add(ui))
    }
}

/// Fields as wrapping `KEY=value` chips, in order: a flag (empty value) is its key alone, a
/// long value is cut with the rest on the chip's hover, the key's `describe` (a header's
/// Description) is on its hover too, and a click copies `KEY=value`.
pub fn chips<'a>(ui: &mut Ui, fields: impl IntoIterator<Item = (&'a str, &'a str)>, describe: impl Fn(&str) -> Option<&'a str>) {
    let p = theme::palette(ui);
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing = vec2(4.0, 4.0);
        let max_w = (ui.max_rect().width() - 2.0 * CHIP_PAD.x).max(40.0);
        for (k, v) in fields {
            let cut = v.chars().count() > CHIP_CHARS;
            let shown: String = if cut { format!("{}…", v.chars().take(CHIP_CHARS - 1).collect::<String>()) } else { v.to_owned() };
            let mut job = egui::text::LayoutJob::default();
            job.append(k, 0.0, egui::TextFormat { font_id: FontId::new(SMALL, egui::FontFamily::Monospace), color: p.accent_text, ..Default::default() });
            if !v.is_empty() {
                job.append(&format!("={shown}"), 0.0, egui::TextFormat { font_id: mono(SMALL), color: p.text, ..Default::default() });
            }
            job.wrap = egui::text::TextWrapping::truncate_at_width(max_w);
            let galley = ui.fonts_mut(|f| f.layout_job(job));
            let elided = cut || galley.elided;
            let (rect, resp) = ui.allocate_exact_size(galley.size() + 2.0 * CHIP_PAD, Sense::click());
            if ui.is_rect_visible(rect) {
                let fill = if resp.hovered() { p.hover } else { p.surface };
                ui.painter().rect(rect, CornerRadius::same(4), fill, Stroke::new(1.0, p.border), egui::StrokeKind::Inside);
                ui.painter().galley(rect.min + CHIP_PAD, galley, p.text);
            }
            let text = if v.is_empty() { k.to_owned() } else { format!("{k}={v}") };
            resp.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, true, text.clone()));
            if resp.clicked() {
                ui.ctx().copy_text(text.clone());
            }
            let desc = describe(k);
            resp.on_hover_ui(|ui| {
                ui.set_max_width(420.0);
                if let Some(d) = desc {
                    ui.label(d);
                }
                if elided {
                    ui.add(egui::Label::new(RichText::new(v).monospace()).wrap());
                }
                ui.label(RichText::new("Click to copy").weak());
            });
        }
    });
}

/// A row of small buttons (a window's actions), wrapping when narrow.
pub fn actions<R>(ui: &mut Ui, add: impl FnOnce(&mut Ui) -> R) -> R {
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing = vec2(4.0, 4.0);
        ui.spacing_mut().button_padding = vec2(6.0, 1.0);
        ui.style_mut().override_font_id = Some(FontId::proportional(SMALL + 1.0));
        add(ui)
    })
    .inner
}

#[cfg(test)]
mod tests {
    use super::*;

    fn run(ctx: &egui::Context, add: impl FnMut(&mut Ui)) {
        let raw = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, vec2(600.0, 600.0))), ..Default::default() };
        let mut add = add;
        ctx.run_ui(raw, |ui| add(ui)).textures_delta.clear();
    }

    /// A long section starts folded, a short one open; each remembers its own state.
    #[test]
    fn long_sections_start_folded() {
        let ctx = egui::Context::default();
        let (mut short, mut long) = (false, false);
        for _ in 0..3 {
            run(&ctx, |ui| {
                short = section(ui, "INFO", Some(5), Fold::Above(20), |_| ()).is_some();
                long = section(ui, "INFO", Some(80), Fold::Above(20), |_| ()).is_some();
            });
        }
        assert!(short && !long);
        let mut never = false;
        run(&ctx, |ui| never = section(ui, "Samples", Some(500), Fold::Never, |_| ()).is_some());
        assert!(never, "an unfoldable section is always shown");
    }

    /// Chips wrap within the width they are given, however many and however long.
    #[test]
    fn chips_wrap_inside_their_width() {
        let ctx = egui::Context::default();
        let long = "A".repeat(400);
        let fields: Vec<(String, String)> = (0..40).map(|i| (format!("K{i}"), if i == 7 { long.clone() } else { format!("{i},{i}") })).collect();
        let mut used = egui::Rect::NOTHING;
        run(&ctx, |ui| {
            ui.set_max_width(300.0);
            ui.scope(|ui| {
                ui.set_max_width(300.0);
                chips(ui, fields.iter().map(|(k, v)| (k.as_str(), v.as_str())), |_| None);
                used = ui.min_rect();
            });
        });
        assert!(used.width() <= 300.5, "{used:?}");
        assert!(used.height() > 3.0 * SMALL, "several rows: {used:?}");
    }
}
