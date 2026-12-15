//! The demo (real HG002 long reads, 4.3 MB, downloaded once), the welcome shown when nothing is open,
//! and a short tour: a deletion on one haplotype, SV View, Evidence at a base, methylation, variant review,
//! the command palette and agents, then what your own files need.

use eframe::egui::{self, Align2, Rect, RichText, Vec2};
use ggv_io::demo;

use super::App;
use crate::session::Session;

/// The demo's name among downloads: finishing opens it with the tour.
pub(super) const DEMO_ID: &str = "the demo";

/// The tour's steps: a title, what to look at, and what "Show me" does.
const STEPS: &[(&str, &str)] = &[
    ("A deletion on one haplotype", ""),
    (
        "Follow molecules in SV View",
        "Both panes show a breakpoint of HG002’s 6.8 kb deletion, pbsv.DEL.567. Shared molecules line up across the panes. Hover an alignment to see its partner and allele evidence. Switch to Hide background to isolate deletion evidence while keeping coverage visible.",
    ),
    ("Evidence at one base", ""),
    ("Methylation on each haplotype", ""),
    (
        "Review variants",
        "Variant review steps through the calls: mark each real, artifact or unsure (keys 1, 2, 3; N and P step) with an optional note. Decisions are saved as you go, beside the VCF.",
    ),
    (
        "Every command, and agents",
        "Ctrl+K finds every command, gene, bookmark and recent file by a few letters; ? lists the keys. An AI agent can look at this window with you: started as `ggv mcp --attach`, it answers about what you see (the outlined base, the selection, the view), so \"is this variant real?\" needs no coordinates.",
    ),
    (
        "Your own data",
        "Open alignments (BAM or CRAM) with their index (.bai, .csi or .crai; GGV offers to build a missing one), and a reference: a FASTA with its .fai, or a built-in genome from Reference (it downloads once). CRAM needs the reference it was made with. Add variants (VCF or BCF, indexed .tbi or .csi), genes (GTF, GFF3 or BED) and signals (bigWig, bedGraph, SEG). Drag files onto the window, or use the toolbar.",
    ),
];

/// The width the tour's text wraps to.
const TOUR_WIDTH: f32 = 320.0;

/// What step `k` says: its own text, or its stop's in the demo.
fn step_text(k: usize) -> &'static str {
    match k {
        0 => demo::STOPS[0].1,
        2 => demo::STOPS[1].1,
        3 => demo::STOPS[2].1,
        _ => STEPS[k].1,
    }
}

/// The step whose button opens the command palette. It and the step after it open something
/// (the palette, a file dialog) instead of moving the view, so they do it on their button, not
/// on arriving: Next used to put a file dialog in front of someone still reading the tour.
const PALETTE_STEP: usize = 5;
const SV_STEP: usize = 1;

/// The tour window's distance from the right and bottom edges of the tracks.
const TOUR_MARGIN: Vec2 = Vec2::new(12.0, 12.0);

impl App {
    /// Opens the demo at the tour's first stop, with the tour; downloads it first (once, in the
    /// background, shown in the status bar) if needed.
    pub(super) fn open_demo(&mut self, ctx: &egui::Context) {
        let Some(d) = demo::cached() else {
            self.start_download(DEMO_ID.to_owned(), demo::SIZE, ctx, |progress| demo::fetch(progress).map(|d| d.files()));
            return;
        };
        let s = Session {
            version: crate::session::VERSION,
            bams: vec![d.bam.clone()],
            vcfs: d.vcfs.clone(),
            genes: vec![d.genes.clone()],
            reference: Some(d.reference.clone()),
            locus: Some(demo::STOPS[0].0.to_owned()),
            group: "haplotype".into(),
            ..Default::default()
        };
        self.apply_session(s, false, ctx);
        self.tour = Some(0);
    }

    /// Does what tour step `k` shows.
    fn tour_show(&mut self, k: usize, ctx: &egui::Context) {
        use crate::tracks::ColorBy;
        use ggv_layout::GroupBy;
        match k {
            0 => {
                self.style.group = GroupBy::Haplotype;
                self.style.color = ColorBy::None;
                self.pending_goto = Some(demo::STOPS[0].0.into());
            }
            SV_STEP => self.open_demo_sv(),
            2 => {
                self.show_evidence = true;
                self.pending_goto = Some(demo::STOPS[1].0.into());
            }
            3 => {
                self.style.group = GroupBy::Haplotype;
                self.style.color = ColorBy::BaseMods;
                self.pending_goto = Some(demo::STOPS[2].0.into());
            }
            4 => {
                self.style.color = ColorBy::None;
                if !self.variants.is_empty() {
                    self.start_review(0);
                }
            }
            PALETTE_STEP => self.run(super::actions::Action::Palette, ctx),
            _ => self.run(super::actions::Action::AddBam, ctx),
        }
    }

    pub(crate) fn open_demo_sv(&mut self) {
        use crate::sv::{Endpoint, VariantContext};
        use ggv_query::{SvKind, SvSite};

        let left = Endpoint { contig: "chr20".into(), pos: 31_170_827, forward: None };
        let right = Endpoint { contig: "chr20".into(), pos: 31_177_629, forward: None };
        let site = SvSite { kind: SvKind::Deletion, start: left.pos, end: right.pos, len: right.pos - left.pos };
        self.style.group = ggv_layout::GroupBy::Haplotype;
        self.style.color = crate::tracks::ColorBy::Haplotype;
        self.show_evidence = false;
        self.inspect_breakpoints(VariantContext {
            label: "pbsv.DEL.567 · ALT 1".into(), left, right: Some(right), site: Some(site),
        }, true);
    }

    /// Moves the tour to step `n`, showing its place when it has one (the steps before
    /// [`PALETTE_STEP`]).
    fn tour_go(&mut self, n: usize, ctx: &egui::Context) {
        if self.tour == Some(SV_STEP) && n != SV_STEP {
            self.sv_view.finish_tour_stop = true;
        }
        self.tour = Some(n);
        if n < PALETTE_STEP {
            self.tour_show(n, ctx);
        }
    }

    pub(super) fn tour_window(&mut self, ctx: &egui::Context) {
        let Some(k) = self.tour else { return };
        let k = k.min(STEPS.len() - 1);
        let title = STEPS[k].0;
        let text = step_text(k);
        let mut open = true;
        let mut go = None;
        let mut show = false;
        // At the tracks' bottom, where their right edge is with the side column open: clear of
        // the column, whose panels (Evidence, Variant review) are what the steps talk about, of
        // the tracks' headers at the top, and of the bottom left, where the gene track says
        // what is there; and in the same place whether the column is open at a step or not, so
        // Next stays under the pointer. It can be dragged away, and is put back when that
        // corner moves (the window resized, the column widened or put below the tracks).
        let pane = self.pane_rect(ctx);
        let right = pane.right().min(ctx.content_rect().right() - super::SIDE_COLUMN).max(pane.left() + TOUR_WIDTH);
        let spot = (egui::pos2(right, pane.bottom()) - TOUR_MARGIN, Align2::RIGHT_BOTTOM);
        let id = egui::Id::unique(("tour", self.reference_slot));
        let corner = id.with("tracks-corner");
        let before = ctx.data(|d| d.get_temp::<egui::Pos2>(corner));
        if before.is_some_and(|b| b.distance(spot.0) > 1.0) {
            super::inspector::place_again(ctx, id);
        }
        ctx.data_mut(|d| d.insert_temp(corner, spot.0));
        super::inspector::placed(ctx, egui::Window::new("Tour"), id, spot, self.pane_settled())
            .resizable(false)
            .collapsible(true)
            .open(&mut open)
            .show(ctx, |ui| {
                ui.set_max_width(TOUR_WIDTH);
                ui.label(RichText::new(format!("{} of {}  ·  {title}", k + 1, STEPS.len())).strong());
                ui.add_space(4.0);
                // Every step gets the room of the longest: the window is put by its bottom
                // corner only as it first opens, and a later, longer step grew it down over the
                // status bar.
                let font = egui::TextStyle::Body.resolve(ui.style());
                let color = ui.visuals().text_color();
                let tallest = (0..STEPS.len()).map(|i| ui.painter().layout(step_text(i).to_owned(), font.clone(), color, TOUR_WIDTH).size().y).fold(0.0, f32::max);
                ui.allocate_ui_with_layout(Vec2::new(TOUR_WIDTH, tallest), egui::Layout::top_down(egui::Align::LEFT), |ui| {
                    ui.set_min_height(tallest);
                    ui.label(text);
                });
                ui.add_space(6.0);
                ui.horizontal(|ui| {
                    let label = match k {
                        _ if k + 1 == STEPS.len() => "Open my files…",
                        PALETTE_STEP => "Open the palette",
                        _ => "Show me",
                    };
                    if ui.button(label).clicked() {
                        show = true;
                    }
                    if ui.add_enabled(k > 0, egui::Button::new("< Back")).clicked() {
                        go = Some(k - 1);
                    }
                    if ui.add_enabled(k + 1 < STEPS.len(), egui::Button::new("Next >")).clicked() {
                        go = Some(k + 1);
                    }
                });
                ui.label(RichText::new("The data: PacBio Revio HiFi reads of GIAB HG002 on GRCh38 chr20, public.").weak().small());
            });
        if show {
            self.tour_show(k, ctx);
        }
        if let Some(n) = go {
            self.tour_go(n, ctx);
        }
        if !open {
            self.tour = None;
        }
    }

    /// With nothing open: what GGV is, the demo, and what your own files need.
    pub(super) fn welcome(&mut self, ui: &mut egui::Ui, rect: Rect) {
        if !self.tracks.is_empty() || !self.genes.is_empty() || !self.variants.is_empty() || !self.signals.is_empty() || self.pending_genome.is_some() {
            return;
        }
        let ctx = ui.ctx().clone();
        let area = Rect::from_center_size(rect.center(), Vec2::new(rect.width().min(560.0), rect.height().min(360.0)));
        let mut child = ui.new_child(egui::UiBuilder::new().max_rect(area));
        child.vertical_centered(|ui| {
            ui.heading("GGV");
            ui.label("A fast genome viewer for people and agents.");
            ui.add_space(14.0);
            let downloading = self.downloads.iter().any(|d| d.id == DEMO_ID);
            if ui
                .add_enabled(!downloading, egui::Button::new(RichText::new(if downloading { "Downloading the demo…" } else { "Open the demo" }).size(16.0)))
                .on_hover_text("Real PacBio HiFi reads of GIAB HG002 with a short tour (4.3 MB, downloaded once and kept)")
                .clicked()
            {
                self.open_demo(&ctx);
            }
            ui.add_space(10.0);
            ui.horizontal(|ui| {
                let w = 2.0 * 150.0 + ui.spacing().item_spacing.x;
                ui.add_space(((ui.available_width() - w) / 2.0).max(0.0));
                if ui.add_sized([150.0, 22.0], egui::Button::new("Open alignments…")).clicked() {
                    self.run(super::actions::Action::AddBam, &ctx);
                }
                if ui.add_sized([150.0, 22.0], egui::Button::new("Open session…")).clicked() {
                    self.run(super::actions::Action::OpenSession, &ctx);
                }
            });
            ui.add_space(14.0);
            ui.label(RichText::new(STEPS[STEPS.len() - 1].1).weak());
            ui.add_space(6.0);
            ui.label(RichText::new("Ctrl+K: every command  ·  ?: keyboard shortcuts").weak().small());
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tour_visits_the_demo_deletion_in_sv_view() {
        let data = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/hg002-revio");
        let ctx = egui::Context::default();
        let mut app = App::new(&ctx, super::super::Args {
            bams: vec![data.join("HG002.revio.slices.bam")],
            ..Default::default()
        }).unwrap();
        app.tour_go(SV_STEP, &ctx);
        let request = app.sv_view.request.take().expect("the tour requests SV View on arrival");
        assert!(request.tour);
        let variant = request.variant.unwrap();
        let mut vcf = ggv_io::VariantFile::open(data.join("HG002.revio.pbsv.vcf.gz")).unwrap();
        let region = ggv_model::Region { contig: "chr20".into(), start: 31_170_327, end: 31_171_327 };
        let records = vcf.query(&region, false).unwrap();
        let record = records.iter().find(|r| r.id == "pbsv.DEL.567").unwrap();
        assert_eq!(crate::sv::VariantContext::from_allele("chr20", record, 0).unwrap(), variant);
        app.tour_go(SV_STEP + 1, &ctx);
        assert!(app.sv_view.finish_tour_stop);
        assert!(app.show_evidence);
        assert_eq!(app.pending_goto.as_deref(), Some(demo::STOPS[1].0));
    }

    /// Next and Back only move the view: the palette and the file dialog wait for their button.
    #[test]
    fn arriving_at_a_step_opens_nothing() {
        let ctx = egui::Context::default();
        let mut app = App::new(&ctx, super::super::Args::default()).unwrap();
        for n in PALETTE_STEP..STEPS.len() {
            app.tour_go(n, &ctx);
            assert_eq!(app.tour, Some(n));
            assert!(app.palette.is_none() && app.dialog.is_none(), "step {} opened something on arrival", n + 1);
        }
        // Its button is what opens the palette.
        app.tour_show(PALETTE_STEP, &ctx);
        assert!(app.palette.is_some());
    }
}
