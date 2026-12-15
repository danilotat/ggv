//! Window-level SV state and asynchronous packing of cached alignment snapshots.

use std::{collections::HashSet, path::PathBuf, sync::{Arc, mpsc}};

use eframe::egui;
use ggv_io::Variant;
use ggv_layout::{ViewData, sv::{self, Background, Molecule, PaneRows, Relationship}};
use ggv_model::Region;
use ggv_query::{SvKind, SvSite};

use crate::{gpu::InstanceSet, tracks::{self, Style}};

#[derive(Clone, Debug, Default, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct Settings {
    /// Pane positions in the saved workspace. Runtime snapshots use stable IDs.
    pub panes: Vec<usize>,
    pub background: Background,
    pub variant: Option<VariantContext>,
}

#[derive(Clone, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct Endpoint {
    pub contig: String,
    pub pos: u64,
    pub forward: Option<bool>,
}

#[derive(Clone, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct VariantContext {
    pub label: String,
    pub left: Endpoint,
    pub right: Option<Endpoint>,
    pub site: Option<SvSite>,
}

fn breakend(alt: &str) -> Option<(bool, Endpoint)> {
    let a = alt.find(['[', ']'])?;
    let bracket = alt.as_bytes()[a] as char;
    let (contig, pos) = ggv_io::breakend_mate(alt)?;
    if contig.is_empty() { return None; }
    Some((a != 0, Endpoint { contig: contig.into(), pos: pos.checked_sub(1)?, forward: Some(bracket == '[') }))
}

impl VariantContext {
    pub fn from_allele(contig: &str, var: &Variant, index: usize) -> Option<Self> {
        let alt = var.alts.get(index)?;
        let symbolic = alt.strip_prefix('<').and_then(|a| a.strip_suffix('>')).and_then(|a| a.split(':').next());
        let delta = alt.len() as i64 - var.reference.len() as i64;
        if alt == "*" || alt == "." {
            return None;
        }
        let alt_kind = var.alt_kind(alt);
        let kind = symbolic.unwrap_or(&alt_kind);
        let label = if var.id.is_empty() || var.id == "." {
            format!("{kind} · ALT {}", index + 1)
        } else {
            format!("{} · ALT {}", var.id, index + 1)
        };
        let mut left = Endpoint { contig: contig.into(), pos: var.start, forward: None };
        if kind == "BND" {
            let right = breakend(alt).map(|(forward, endpoint)| {
                left.forward = Some(forward);
                endpoint
            });
            return Some(Self { label, left, right, site: None });
        }
        let kind = match kind {
            "DEL" => SvKind::Deletion,
            "DUP" => SvKind::Duplication,
            "INV" => SvKind::Rearrangement,
            "INS" => SvKind::Insertion,
            _ => return None,
        };
        let explicit = symbolic.is_none() && delta != 0;
        let len = if explicit { Some(delta.unsigned_abs()) } else {
            var.svlen_of(index).filter(|&n| n > 0)
        };
        if explicit {
            let prefix = var.reference.bytes().zip(alt.bytes()).take_while(|(a, b)| a.eq_ignore_ascii_case(b)).count();
            left.pos = var.start + prefix as u64;
        } else {
            left.pos = left.pos.checked_add(1)?; // POS is the anchor before the event.
        }
        let end = match kind {
            SvKind::Insertion => Some(left.pos),
            SvKind::Deletion if explicit => left.pos.checked_add(delta.unsigned_abs()),
            _ => var.info_value("END").and_then(|value| value.parse::<u64>().ok())
                .filter(|&end| end > left.pos).or_else(|| len.and_then(|n| left.pos.checked_add(n))),
        };
        let strands = var.info_value("STRANDS").and_then(|text| text.split(',').nth(index)).map(str::as_bytes);
        let direction = |i| strands.and_then(|s| match s.get(i) {
            Some(b'+') => Some(true),
            Some(b'-') => Some(false),
            _ => None,
        });
        left.forward = direction(0);
        let right = if kind == SvKind::Insertion {
            var.info_value("CHR2").zip(var.info_value("POS2")).and_then(|(contig, pos)| {
                let pos = pos.parse::<u64>().ok()?.checked_sub(1)?;
                (!contig.is_empty() && contig != "." && !(sv::same_contig(&left.contig, contig) && left.pos == pos))
                    .then(|| Endpoint { contig: contig.into(), pos, forward: direction(1) })
            })
        } else {
            end.filter(|&pos| pos > left.pos).map(|pos| Endpoint { contig: contig.into(), pos, forward: direction(1) })
        };
        let site = end.and_then(|end| {
            let len = len.unwrap_or(end - left.pos);
            (len > 0).then_some(SvSite { kind, start: left.pos, end, len })
        });
        Some(Self { label, left, right, site })
    }
}

/// A track and its exact backing data generation and viewport.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Stamp {
    pub pane: u64,
    pub track: u64,
    pub source: PathBuf,
    pub generation: u64,
    pub viewport: Region,
}

pub struct Input {
    pub stamp: Stamp,
    pub view: Arc<ViewData>,
    pub coverage: Arc<ggv_layout::Coverage>,
    pub style: Style,
}

#[derive(Clone, PartialEq)]
pub struct RequestKey {
    pub tracks: Vec<Stamp>,
    pub background: Background,
    pub variant: Option<VariantContext>,
}

pub struct Draw {
    pub stamp: Stamp,
    pub rows: PaneRows,
    pub instances: InstanceSet,
    pub dim: bool,
}

pub struct Finished {
    pub key: RequestKey,
    pub draws: Vec<Draw>,
}

pub fn start(ctx: egui::Context, key: RequestKey, inputs: Vec<Input>) -> mpsc::Receiver<Finished> {
    let (tx, rx) = mpsc::channel();
    std::thread::spawn(move || {
        let eligible: Vec<_> = inputs.iter().map(|i| tracks::filtered(&i.view, i.style)).collect();
        let mut sources = std::collections::BTreeMap::new();
        let snapshots: Vec<_> = inputs.iter().zip(&eligible).map(|(i, eligible)| {
            let next = sources.len() as u64;
            let source = *sources.entry(&i.stamp.source).or_insert(next);
            sv::Snapshot {
                pane: i.stamp.pane, source, version: i.stamp.generation,
                viewport: &i.stamp.viewport, view: &i.view, eligible,
                packing: ggv_layout::PackOptions { contig_names: Some(i.view.contig_names.clone()), ..i.style.pack_options() },
            }
        }).collect();
        let allele = match &key.variant {
            Some(v) => v.site.as_ref().map_or(sv::Allele::Unresolved, |site| sv::Allele::Site(&v.left.contig, site)),
            None => sv::Allele::Explore,
        };
        let dim = key.background == Background::Dim;
        let rows = sv::plan(&snapshots, key.background, allele);
        let draws = inputs.into_iter().zip(rows).map(|(i, rows)| {
            let prominence = dim.then_some(&rows.prominent);
            let instances = tracks::build_sv(&i.view, &i.coverage, &rows.packed, i.style, prominence);
            Draw { stamp: i.stamp, rows, instances: InstanceSet { generation: 0, instances: Arc::new(instances) }, dim }
        }).collect();
        let _ = tx.send(Finished { key, draws });
        ctx.request_repaint();
    });
    rx
}

#[derive(Clone, PartialEq, Eq, Hash)]
pub struct Selection {
    pub source: PathBuf,
    pub molecule: Molecule,
}

pub struct Visible {
    pub key: Selection,
    pub relationship: Option<Relationship>,
    pub row: usize,
    pub bounds: egui::Rect,
    pub clip: egui::Rect,
    pub hovered: bool,
    pub dim: bool,
}

pub fn paint(ui: &egui::Ui, left: &[Visible], right: &[Visible], selected: Option<&Selection>) {
    if ui.ctx().any_popup_open() {
        return;
    }
    let hovered: HashSet<_> = left.iter().chain(right).filter(|v| v.hovered).map(|v| &v.key).collect();
    let highlight = |v: &Visible| hovered.contains(&v.key) || selected == Some(&v.key);
    let mut ends = std::collections::HashMap::new();
    for b in right.iter().filter(|v| v.relationship.is_some()) {
        ends.entry((&b.key, b.row)).and_modify(|x: &mut &Visible| {
            if b.bounds.left() < x.bounds.left() { *x = b; }
        }).or_insert(b);
    }
    let mut starts = std::collections::HashMap::new();
    for a in left.iter().filter(|v| v.relationship.is_some()) {
        starts.entry((&a.key, a.row)).and_modify(|x: &mut &Visible| {
            if a.bounds.right() > x.bounds.right() { *x = a; }
        }).or_insert(a);
    }
    let ink = ui.visuals().text_color();
    let accent = ui.visuals().selection.stroke.color;
    for selected_pass in [false, true] {
        for (key, a) in &starts {
            let Some(b) = ends.get(key) else { continue };
            if highlight(a) != selected_pass || (a.bounds.center().y - b.bounds.center().y).abs() > 0.75 {
                continue;
            }
            let start = a.bounds.right_center();
            let end = b.bounds.left_center();
            if end.x <= start.x {
                continue;
            }
            let stroke = egui::Stroke::new(
                if selected_pass { 2.0 } else { 1.0 },
                if selected_pass { accent } else { ink.gamma_multiply(if a.dim || b.dim { 0.22 } else { 0.60 }) },
            );
            match a.relationship.unwrap() {
                Relationship::Split => { ui.painter().line_segment([start, end], stroke); }
                relation => {
                    let dash = match relation {
                        Relationship::Paired => 6.0,
                        Relationship::Spanning => 12.0,
                        _ => 2.0,
                    };
                    let stroke = if relation == Relationship::Unresolved && !selected_pass {
                        egui::Stroke::new(stroke.width, stroke.color.gamma_multiply(0.55))
                    } else { stroke };
                    ui.painter().extend(egui::Shape::dashed_line(&[start, end], stroke, dash, 4.0));
                }
            }
        }
    }
    for v in left.iter().chain(right).filter(|v| highlight(v)) {
        ui.painter().with_clip_rect(v.clip).rect_stroke(v.bounds, 0.0, egui::Stroke::new(1.5, accent), egui::StrokeKind::Inside);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ggv_layout::sv::Background;

    #[test]
    fn all_breakend_orientations_and_unresolved_partner() {
        for (alt, left, right) in [
            ("N[chr2:200[", true, true),
            ("N]chr2:200]", true, false),
            ("[chr2:200[N", false, true),
            ("]chr2:200]N", false, false),
        ] {
            let v = Variant { start: 99, reference: "N".into(), alts: vec![alt.into()], ..Default::default() };
            let context = VariantContext::from_allele("chr1", &v, 0).unwrap();
            assert_eq!(context.left, Endpoint { contig: "chr1".into(), pos: 99, forward: Some(left) });
            assert_eq!(context.right, Some(Endpoint { contig: "chr2".into(), pos: 199, forward: Some(right) }));
            assert!(context.site.is_none());
        }
        let v = Variant { start: 99, reference: "N".into(), alts: vec!["N.".into()], ..Default::default() };
        let single = VariantContext::from_allele("chr1", &v, 0).unwrap();
        assert!(single.right.is_none() && single.site.is_none());
    }

    #[test]
    fn allele_breakpoints_respect_anchor_and_alt_index() {
        let v = Variant {
            start: 99, end: 402, reference: "AGT".into(),
            alts: vec!["A".into(), "AGTAAAA".into(), "<DUP>".into(), "<INV>".into(), "<DEL>".into()],
            info: "END=402;STRANDS=.,.,+-,-+,+-".into(),
            svlen: vec![Some(-2), Some(4), Some(302), Some(302), Some(-302)], ..Default::default()
        };
        let inspect = |i| VariantContext::from_allele("chr1", &v, i).unwrap();
        assert_eq!(inspect(0).site, Some(SvSite { kind: SvKind::Deletion, start: 100, end: 102, len: 2 }));
        let insert = inspect(1);
        assert!(insert.right.is_none());
        assert_eq!(insert.site, Some(SvSite { kind: SvKind::Insertion, start: 102, end: 102, len: 4 }));
        assert_eq!(inspect(2).site.unwrap().kind, SvKind::Duplication);
        assert_eq!(inspect(3).left.forward, Some(false));
        assert_eq!(inspect(3).right.unwrap().forward, Some(true));
        assert_eq!(inspect(4).site.unwrap().end, 402);
    }

    #[test]
    fn old_session_and_sv_round_trip() {
        let mut session: crate::session::Session = serde_json::from_str(r#"{"version":1,"linked":true}"#).unwrap();
        assert!(session.sv.is_none());
        session.sv = Some(Settings { panes: vec![0, 1], background: Background::Hide, variant: None });
        let saved = serde_json::to_string(&session).unwrap();
        assert_eq!(serde_json::from_str::<crate::session::Session>(&saved).unwrap(), session);
    }
}
