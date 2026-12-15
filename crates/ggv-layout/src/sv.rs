//! Shared molecule rows for immutable, filtered alignment snapshots.

use std::{collections::{BTreeMap, HashMap, HashSet}, hash::Hash};

use ggv_model::{Region, contig_aliases};
use ggv_query::{SvAlignment, SvEvidence, SvSite, cigar_reference_span, classify_alignment};

use crate::{AlignedRead, PackOptions, Packed, ViewData, extent, pack_indices};

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Molecule {
    pub name: String,
    pub read_group: Option<Box<str>>,
}

impl Molecule {
    pub fn of(read: &AlignedRead) -> Option<Self> {
        (!matches!(read.name.as_str(), "" | "*")).then(|| Self {
            name: read.name.clone(), read_group: read.read_group.clone(),
        })
    }
}

/// A pane-local view of one alignment source. `version` identifies the backing read list.
pub struct Snapshot<'a> {
    pub pane: u64,
    pub source: u64,
    pub version: u64,
    pub viewport: &'a Region,
    pub view: &'a ViewData,
    pub eligible: &'a [usize],
    pub packing: PackOptions,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Relationship {
    Split,
    Paired,
    Spanning,
    Unresolved,
}

impl Relationship {
    pub fn label(self) -> &'static str {
        match self {
            Self::Split => "Split alignment",
            Self::Paired => "Paired ends",
            Self::Spanning => "Same alignment in both windows",
            Self::Unresolved => "Shared name · relationship unresolved",
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum Background {
    Show,
    #[default]
    Dim,
    Hide,
}

#[derive(Default)]
pub struct PaneRows {
    pub pane: u64,
    pub source: u64,
    pub version: u64,
    pub packed: Packed,
    pub shared: usize,
    pub displayed: usize,
    pub supporting_shared: usize,
    pub supporting_alignments: Option<usize>,
    pub scroll_rows: usize,
    pub linked: Vec<Linked>,
    pub prominent: HashSet<usize>,
    pub evidence: HashMap<usize, SvEvidence>,
}

pub struct Linked {
    pub molecule: Molecule,
    pub relationship: Relationship,
    pub row: usize,
}

pub enum Allele<'a> {
    Explore,
    Site(&'a str, &'a SvSite),
    Unresolved,
}

pub fn same_contig(a: &str, b: &str) -> bool {
    a == b || contig_aliases(a).iter().any(|alias| alias == b)
}

fn reads<'a>(s: &Snapshot<'a>) -> &'a [AlignedRead] {
    s.view.reads.as_ref().map_or(&[], |(reads, _)| reads)
}

fn overlaps(start: u64, end: u64, viewport: &Region) -> bool {
    start < end && start < viewport.end && viewport.start < end
}

fn sa_end(sa: &crate::SplitAlignment) -> Option<u64> {
    sa.pos.checked_add(cigar_reference_span(&sa.cigar)?)
}

pub fn evidence(read: &AlignedRead, contig: &str, site: &SvSite) -> SvEvidence {
    classify_alignment(SvAlignment {
        start: read.start, end: read.end,
        deletions: read.deletions.iter().map(|d| (d.pos, d.len)).collect(),
        insertions: read.insertions.iter().map(|d| (d.pos, d.len)).collect(),
        clip_left: if read.terminal_soft_clips[0] { read.soft_clip_left } else { 0 },
        clip_right: if read.terminal_soft_clips[1] { read.soft_clip_right } else { 0 },
        others: read.supplementary.iter().filter(|sa| same_contig(&sa.contig, contig))
            .filter_map(|sa| Some((sa.pos, sa_end(sa)?))).collect(),
    }, site)
}

fn alignment_key(r: &AlignedRead) -> impl Eq + Hash + '_ {
    (r.start, r.end, r.flags, r.reverse, &r.blocks, &r.deletions, &r.insertions,
        &r.ref_skips, r.soft_clip_left, r.soft_clip_right)
}

fn relationship(
    snapshots: &[&Snapshot<'_>],
    members: &BTreeMap<usize, Vec<usize>>,
    names: &HashMap<&str, usize>,
) -> Relationship {
    let contig_id = |name: &str| names.get(name).copied().or_else(|| {
        contig_aliases(name).iter().find_map(|alias| names.get(alias.as_str()).copied())
    });
    let mut identities = HashMap::new();
    let mut segments = HashMap::new();
    let mut ends = [None::<(usize, usize)>, None];
    let mut spanning = false;
    for (&pane, indices) in members {
        let s = snapshots[pane];
        for &i in indices {
            let r = &reads(s)[i];
            let contig = contig_id(&s.view.region.contig);
            let key = (contig, alignment_key(r));
            spanning |= identities.insert(key, pane).is_some_and(|p| p != pane);
            let mate_bits = r.flags & 0xc0;
            segments.entry((contig, r.start, r.end, r.reverse, mate_bits))
                .and_modify(|range: &mut (usize, usize)| range.1 = pane)
                .or_insert((pane, pane));
            if r.flags & 1 != 0 {
                match mate_bits {
                    0x40 => { ends[0].get_or_insert((pane, pane)).1 = pane; }
                    0x80 => { ends[1].get_or_insert((pane, pane)).1 = pane; }
                    _ => {}
                }
            }
        }
    }
    for (&pane, indices) in members {
        let s = snapshots[pane];
        for &i in indices {
            let r = &reads(s)[i];
            if r.supplementary.iter().any(|sa| {
                contig_id(&sa.contig).zip(sa_end(sa)).is_some_and(|(contig, end)| {
                    segments.get(&(Some(contig), sa.pos, end, sa.reverse, r.flags & 0xc0))
                        .is_some_and(|&(first, last)| first != pane || last != pane)
                })
            }) {
                return Relationship::Split;
            }
        }
    }
    if matches!(ends, [Some((a, z)), Some((b, y))] if a != y || b != z) {
        Relationship::Paired
    } else if spanning {
        Relationship::Spanning
    } else {
        Relationship::Unresolved
    }
}

fn candidate(r: &AlignedRead, s: &Snapshot<'_>, peers: &[&Snapshot<'_>]) -> bool {
    r.deletions.iter().chain(&r.insertions).any(|event| event.len >= 50)
        || r.flags & 0x800 != 0
        || (r.flags & 1 != 0 && r.flags & 0xa == 0)
        || peers.iter().filter(|p| p.pane != s.pane).any(|peer| {
            let mut viewport = peer.viewport.clone();
            let pad = viewport.len().clamp(500, 2000);
            viewport.start = viewport.start.saturating_sub(pad);
            viewport.end = viewport.end.saturating_add(pad);
            r.mate.is_some_and(|mate| {
                usize::try_from(mate.contig_id).ok().and_then(|id| s.view.contig_names.get(id))
                    .is_some_and(|name| same_contig(name, &viewport.contig))
                    && u64::try_from(mate.pos).is_ok_and(|pos| (viewport.start..viewport.end).contains(&pos))
            }) || r.supplementary.iter().any(|sa| same_contig(&sa.contig, &viewport.contig)
                && sa_end(sa).is_some_and(|end| overlaps(sa.pos, end, &viewport)))
        })
}

/// Returns one packing per input snapshot in input order. Corresponding sources reserve
/// identical bands, including empty rows where a molecule has no record. Overlapping
/// segments use the minimum number of nonoverlapping subrows needed in each pane.
pub fn plan(snapshots: &[Snapshot<'_>], background: Background, allele: Allele<'_>) -> Vec<PaneRows> {
    let mut sources = BTreeMap::<u64, Vec<usize>>::new();
    let mut result: Vec<_> = snapshots.iter().map(|s| PaneRows {
        pane: s.pane, source: s.source, version: s.version, ..Default::default()
    }).collect();
    for (i, s) in snapshots.iter().enumerate() {
        sources.entry(s.source).or_default().push(i);
    }
    for indices in sources.values() {
        let peers: Vec<_> = indices.iter().map(|&i| &snapshots[i]).collect();
        let limit = peers.iter().map(|s| s.packing.max_rows).min().unwrap_or(0);
        let mut molecules = BTreeMap::<Molecule, BTreeMap<usize, Vec<usize>>>::new();
        let mut omitted = vec![HashSet::new(); peers.len()];
        let mut visible = vec![Vec::new(); peers.len()];
        for (p, s) in peers.iter().enumerate() {
            let out = &mut result[indices[p]];
            let data = reads(s);
            let mut seen = HashSet::new();
            if !same_contig(&s.viewport.contig, &s.view.region.contig) {
                continue;
            }
            let mut eligible = s.eligible.to_vec();
            if !eligible.is_sorted() {
                eligible.sort_unstable();
            }
            eligible.dedup();
            for i in eligible {
                let r = &data[i];
                let (start, end) = extent(r, s.packing.clips);
                if !overlaps(start, end, s.viewport) {
                    continue;
                }
                if let Some(key) = Molecule::of(r) {
                    if !seen.insert((&r.name, &r.read_group, alignment_key(r))) {
                        omitted[p].insert(i);
                        continue;
                    }
                    molecules.entry(key).or_default().entry(p).or_default().push(i);
                }
                visible[p].push(i);
                let foreground = match allele {
                    Allele::Explore => candidate(r, s, &peers),
                    Allele::Site(contig, site) if same_contig(contig, &s.viewport.contig) => {
                        let ev = evidence(r, &s.view.region.contig, site);
                        out.evidence.insert(i, ev);
                        ev.supports()
                    }
                    _ => {
                        out.evidence.insert(i, SvEvidence::Unresolved);
                        candidate(r, s, &peers)
                    }
                };
                if foreground {
                    out.prominent.insert(i);
                }
            }
        }
        let mut shared: Vec<_> = molecules.into_iter().filter(|(_, panes)| panes.len() >= 2).collect();
        let phases: Vec<_> = peers.iter().map(|s| {
            (s.packing.group == crate::GroupBy::Alleles).then(|| crate::phase::phase(reads(s), s.eligible))
        }).collect();
        shared.sort_by_cached_key(|(key, panes)| {
            let (&p, members) = panes.first_key_value().unwrap();
            let s = peers[p];
            let first = members.iter().map(|&i| {
                let r = &reads(s)[i];
                (crate::pack::group_for_read(reads(s), i, s.packing.group, phases[p].as_ref()),
                    s.packing.sort.map(|(pos, by)| crate::pack::read_sort_key(r, pos, by)),
                    r.start, r.end, r.flags)
            }).min();
            (p, first, key.clone())
        });
        let mut names: HashMap<_, _> = peers[0].view.contig_names.iter().enumerate().map(|(i, name)| (name.as_ref(), i)).collect();
        for peer in &peers {
            let contig = peer.view.region.contig.as_str();
            if !names.contains_key(contig) && !contig_aliases(contig).iter().any(|a| names.contains_key(a.as_str())) {
                names.insert(contig, names.len());
            }
        }
        let mut used = 0;
        let mut displayed = 0;
        let mut supporting_shared = 0;
        for (key, panes) in &shared {
            let foreground = matches!(allele, Allele::Explore | Allele::Unresolved) || panes.iter().any(|(&p, members)| {
                members.iter().any(|i| result[indices[p]].prominent.contains(i))
            });
            let relationship = relationship(&peers, panes, &names);
            let mut bands = Vec::new();
            let mut height = 0;
            for (&p, members) in panes {
                let s = peers[p];
                let data = reads(s);
                let mut ordered = members.clone();
                ordered.sort_by_key(|&i| (extent(&data[i], s.packing.clips), data[i].flags, i));
                let mut rows: Vec<Vec<usize>> = Vec::new();
                let mut ends = std::collections::BinaryHeap::<std::cmp::Reverse<(u64, usize)>>::new();
                for i in ordered {
                    omitted[p].insert(i);
                    if foreground {
                        result[indices[p]].prominent.insert(i);
                    }
                    let (start, end) = extent(&data[i], s.packing.clips);
                    let free = ends.peek().filter(|last| (last.0).0.saturating_add(s.packing.min_gap) <= start);
                    let row = if free.is_some() {
                        (ends.pop().unwrap().0).1
                    } else {
                        rows.push(Vec::new());
                        rows.len() - 1
                    };
                    ends.push(std::cmp::Reverse((end, row)));
                    rows[row].push(i);
                }
                height = height.max(rows.len());
                bands.push((p, rows));
            }
            if background == Background::Hide && !foreground {
                continue;
            }
            if height > limit - used {
                for (p, rows) in bands {
                    result[indices[p]].packed.hidden_reads += rows.iter().map(Vec::len).sum::<usize>();
                }
                continue;
            }
            for &idx in indices {
                result[idx].packed.rows.resize_with(used + height, Vec::new);
            }
            for (p, rows) in bands {
                let out = &mut result[indices[p]];
                for (r, row) in rows.into_iter().enumerate() {
                    out.packed.rows[used + r] = row;
                    out.linked.push(Linked { molecule: key.clone(), relationship, row: used + r });
                }
            }
            used += height;
            displayed += 1;
            if matches!(allele, Allele::Site(..)) && foreground {
                supporting_shared += 1;
            }
        }
        for (p, &idx) in indices.iter().enumerate() {
            let s = peers[p];
            let out = &mut result[idx];
            out.shared = shared.len();
            out.displayed = displayed;
            out.supporting_shared = supporting_shared;
            let order = visible[p].iter().copied().filter(|i| {
                !omitted[p].contains(i) && (background != Background::Hide || out.prominent.contains(i))
            }).collect();
            let gap = usize::from(used > 0 && used < s.packing.max_rows);
            let mut rest = pack_indices(reads(s), order, &PackOptions {
                max_rows: s.packing.max_rows - used - gap, ..s.packing.clone()
            });
            if gap > 0 && !rest.rows.is_empty() {
                out.packed.rows.push(Vec::new());
            }
            let offset = out.packed.rows.len();
            for group in &mut rest.groups {
                group.first_row += offset;
            }
            out.packed.rows.append(&mut rest.rows);
            out.packed.groups = rest.groups;
            out.packed.hidden_reads += rest.hidden_reads;
            if matches!(allele, Allele::Site(contig, _) if same_contig(contig, &s.viewport.contig)) {
                out.supporting_alignments = Some(out.packed.rows.iter().flatten()
                    .filter(|i| out.evidence.get(i).is_some_and(|ev| ev.supports())).count());
            }
        }
        let scroll_rows = indices.iter().map(|&i| result[i].packed.rows.len()).max().unwrap_or(0);
        for &i in indices {
            result[i].scroll_rows = scroll_rows;
        }
    }
    result
}
