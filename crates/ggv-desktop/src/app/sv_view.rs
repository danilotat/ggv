use std::collections::HashMap;

use ggv_layout::sv::Molecule;
use ggv_model::Region;

use super::{App, Layout, Rect, Pos2, READS_TOP};
use crate::{sv, tracks};

#[derive(Default)]
pub(crate) struct Pane {
    pub active: bool,
    pub coordinated: bool,
    pub resized: bool,
    pub shared_height: Option<f32>,
    pub visible: Vec<sv::Visible>,
    pub selection: Option<Option<sv::Selection>>,
    pub request: Option<Request>,
    pub finish_tour_stop: bool,
    saved_scroll: HashMap<u64, f32>,
}

pub(crate) struct Request {
    pub primary: Option<String>,
    pub partner: Option<String>,
    pub variant: Option<sv::VariantContext>,
    pub selection: Option<sv::Selection>,
    pub tour: bool,
}

impl App {
    pub(crate) fn sv_pane_id(&self) -> u64 {
        self.reference_slot
    }

    pub(crate) fn sv_layout_height(&self) -> Option<f32> {
        self.canvas_rect.is_positive().then(|| Self::split_overview(self.canvas_rect).1.height())
    }

    pub(crate) fn sv_viewport_width(&self) -> f64 {
        let (start, end) = self.visible();
        end - start
    }

    pub(crate) fn set_sv_active(&mut self, active: bool) {
        if self.sv_view.active == active {
            return;
        }
        self.sv_view.active = active;
        for t in &mut self.tracks {
            if active {
                self.sv_view.saved_scroll.insert(t.id, t.scroll_y);
                t.scroll_y = 0.0;
            } else {
                t.sv = None;
                if let Some(scroll) = self.sv_view.saved_scroll.remove(&t.id) {
                    t.scroll_y = scroll;
                }
            }
        }
        if !active {
            self.sv_view.visible.clear();
            self.sv_view.shared_height = None;
            self.sv_view.selection = None;
            self.sv_view.saved_scroll.clear();
        }
    }

    fn sv_stamp(&self, t: &crate::track::Track) -> Option<sv::Stamp> {
        let cur = t.current.as_ref()?;
        let (vs, ve) = self.visible();
        let contig = t.contig_name(&self.contigs.get(self.contig)?.name)?;
        let start = vs.floor().max(0.0) as u64;
        let end = (ve.ceil() as u64).min(contig.length);
        if start >= end || ve - vs > super::read_window() as f64
            || cur.view.region.contig != contig.name || cur.view.region.start > start
            || cur.view.region.end < end || cur.style != self.track_style(&t.loader.bam_path)
            || cur.span.filter != Some(cur.style.filter) || cur.span.tag != cur.style.tag()
            || cur.view.reads.is_none()
        {
            return None;
        }
        Some(sv::Stamp {
            pane: self.sv_pane_id(), track: t.id, source: t.loader.bam_path.clone(),
            generation: cur.instances.generation,
            viewport: Region { contig: contig.name.clone(), start, end },
        })
    }

    pub(crate) fn sv_inputs(&self) -> impl Iterator<Item = sv::Input> + '_ {
        self.tracks.iter().filter_map(|t| {
            let stamp = self.sv_stamp(t)?;
            let cur = t.current.as_ref()?;
            Some(sv::Input { stamp, view: cur.view.clone(), coverage: cur.coverage.clone(), style: cur.style })
        })
    }

    pub(crate) fn sv_sources(&self) -> impl Iterator<Item = &std::path::Path> + '_ {
        self.tracks.iter().map(|t| t.loader.bam_path.as_path())
    }

    pub(crate) fn sv_loading(&self) -> bool {
        self.pending_goto.is_some() || self.tracks.iter().any(|t| t.is_loading())
    }

    pub(crate) fn sv_stack(&self) -> usize {
        self.stack_first
    }

    pub(crate) fn set_sv_stack(&mut self, stack: usize) {
        self.stack_first = stack;
    }

    pub(crate) fn sv_scroll(&self) -> impl Iterator<Item = (&std::path::Path, f32, f32)> + '_ {
        self.tracks.iter().filter(|t| t.sv.is_some()).map(|t| {
            (t.loader.bam_path.as_path(), t.scroll_y, t.max_scroll(self.style, t.view_h))
        })
    }

    pub(crate) fn set_sv_scroll(&mut self, source: &std::path::Path, scroll: f32) {
        if let Some(t) = self.tracks.iter_mut().find(|t| t.loader.bam_path == source && t.sv.is_some()) {
            t.scroll_y = scroll;
        }
    }

    pub(crate) fn clear_sv_draws(&mut self) {
        for t in &mut self.tracks {
            t.sv = None;
        }
    }

    pub(crate) fn install_sv_draw(&mut self, mut draw: sv::Draw) -> bool {
        let Some(i) = self.tracks.iter().position(|t| t.id == draw.stamp.track && self.sv_stamp(t).as_ref() == Some(&draw.stamp)) else { return false };
        self.generation += 1;
        draw.instances.generation = self.generation;
        self.tracks[i].sv = Some(draw);
        true
    }

    pub(super) fn validate_sv_draws(&mut self) {
        if !self.sv_view.active { return; }
        for i in 0..self.tracks.len() {
            let t = &self.tracks[i];
            if t.sv.as_ref().is_some_and(|draw| self.sv_stamp(t).as_ref() != Some(&draw.stamp)) {
                self.tracks[i].sv = None;
            }
        }
    }

    pub(super) fn sv_selection(&self, i: usize, read: &ggv_layout::AlignedRead) -> Option<sv::Selection> {
        Some(sv::Selection { molecule: Molecule::of(read)?, source: self.tracks.get(i)?.loader.bam_path.clone() })
    }

    pub(super) fn collect_sv_visible(&mut self, layout: &Layout, rect: Rect, pointer: Option<Pos2>) {
        if !self.sv_view.active { return; }
        let (vs, ve) = self.visible();
        for (i, section) in layout.sections.iter().copied().enumerate() {
            let t = &self.tracks[i];
            let Some(draw) = &t.sv else { continue };
            let Some(cur) = &t.current else { continue };
            let Some((reads, _)) = &cur.view.reads else { continue };
            let clip = Rect::from_min_max(Pos2::new(section.left(), section.top() + READS_TOP), section.max).intersect(rect);
            if !clip.is_positive() { continue; }
            let packed = &draw.rows.packed;
            let rl = tracks::row_layout(packed, cur.style);
            let first = (t.scroll_y / rl.pitch).floor() as usize;
            let last = ((t.scroll_y + clip.height()) / rl.pitch).ceil() as usize;
            let mut links = draw.rows.linked.iter().peekable();
            for row in first..last.min(packed.rows.len()) {
                while links.peek().is_some_and(|link| link.row < row) { links.next(); }
                let relationship = links.peek().filter(|link| link.row == row).map(|link| link.relationship);
                let y = section.top() + READS_TOP + row as f32 * rl.pitch - t.scroll_y;
                for &index in &packed.rows[row] {
                    let r = &reads[index];
                    let (start, end) = ggv_layout::extent(r, cur.style.soft_clips);
                    if start as f64 >= ve || end as f64 <= vs { continue; }
                    let Some(key) = self.sv_selection(i, r) else { continue };
                    let bounds = Rect::from_min_max(
                        Pos2::new(self.x_of(section, vs, start as f64), y),
                        Pos2::new(self.x_of(section, vs, end as f64), y + rl.row_h),
                    ).intersect(clip);
                    if bounds.is_positive() {
                        self.sv_view.visible.push(sv::Visible {
                            key, relationship, row, bounds, clip,
                            hovered: pointer.is_some_and(|pos| bounds.contains(pos)),
                            dim: draw.dim && !draw.rows.prominent.contains(&index),
                        });
                    }
                }
            }
        }
    }

    fn endpoint_locus(&self, endpoint: &sv::Endpoint) -> Option<String> {
        let contig = self.contigs.iter().find(|c| c.name == endpoint.contig)
            .or_else(|| self.contigs.iter().find(|c| ggv_layout::sv::same_contig(&c.name, &endpoint.contig)))?;
        if contig.length == 0 || endpoint.pos > contig.length { return None; }
        let start = endpoint.pos.saturating_sub(500).min(contig.length - 1);
        let end = endpoint.pos.saturating_add(500).min(contig.length).max(start + 1);
        Some(format!("{}:{}-{end}", contig.name, start + 1))
    }

    pub(super) fn inspect_breakpoints(&mut self, mut variant: sv::VariantContext, tour: bool) {
        let Some(primary) = self.endpoint_locus(&variant.left) else {
            self.notify(format!("Could not resolve breakpoint on {}", variant.left.contig));
            return;
        };
        let partner = variant.right.as_ref().and_then(|end| self.endpoint_locus(end));
        if partner.is_none() && !variant.site.is_some_and(|site| site.kind == ggv_query::SvKind::Insertion) {
            self.notify("Partner breakpoint unavailable. Inspecting the local locus.");
            variant.site = None;
        }
        self.sv_view.request = Some(Request { primary: Some(primary), partner, variant: Some(variant), selection: None, tour });
    }

    pub(super) fn open_read_in_sv(&mut self, i: usize, read: &ggv_layout::AlignedRead, contig: &str, pos: u64) {
        let endpoint = sv::Endpoint { contig: contig.into(), pos, forward: None };
        let Some(partner) = self.endpoint_locus(&endpoint) else {
            self.notify(format!("Could not resolve alignment on {contig}"));
            return;
        };
        let selection = self.sv_selection(i, read);
        self.sv_view.request = Some(Request { primary: None, partner: Some(partner), variant: None, selection, tour: false });
    }

    pub(crate) fn sv_goto(&mut self, locus: &str) {
        self.pending_goto = Some(locus.to_owned());
    }
}
