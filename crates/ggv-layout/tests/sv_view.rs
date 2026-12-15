use std::{collections::{BTreeMap, BTreeSet}, path::PathBuf};

use ggv_io::{BamFile, pasta::pileup::Read};
use ggv_layout::{
    AlignedRead, Coverage, GroupBy, PackOptions, SortBy, SplitAlignment, ViewData, ViewOptions, load_view,
    sv::{Allele, Background, Relationship, Snapshot, evidence, plan},
};
use ggv_model::Region;
use ggv_query::{PileupOptions, SvEvidence, SvKind, SvSite};

fn region(contig: &str, start: u64, end: u64) -> Region {
    Region { contig: contig.into(), start, end }
}

fn fixture() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/hg002-revio")
}

#[test]
fn hg002_pbsv_del_567_shared_names_and_allele_support() {
    let dir = fixture();
    let mut bam = BamFile::open(dir.join("HG002.revio.slices.bam")).unwrap();
    let mut vcf = ggv_io::VariantFile::open(dir.join("HG002.revio.pbsv.vcf.gz")).unwrap();
    let mut fasta = ggv_io::ReferenceFasta::open(dir.join("GRCh38.chr20.slices.fa.gz")).unwrap();
    let windows = [region("chr20", 31_170_327, 31_171_327), region("chr20", 31_177_129, 31_178_129)];
    let site = SvSite { kind: SvKind::Deletion, start: 31_170_827, end: 31_177_629, len: 6802 };
    let variants = vcf.query(&windows[0], false).unwrap();
    let record = variants.iter().find(|var| var.id == "pbsv.DEL.567").unwrap();
    assert_eq!(record.start + 1, site.start);
    assert_eq!(record.end, site.end);
    let mut exact = BTreeSet::new();
    let names = windows.each_ref().map(|window| {
        let mut names = BTreeSet::new();
        bam.for_each_record(window, |raw| {
            let r = Read::new(raw.as_ref().to_vec())?;
            if r.flags() & 0x704 != 0 { return Ok(()); }
            let start = r.position() as u64;
            let mut end = start;
            let mut carries = false;
            for &op in r.cigar() {
                let len = u64::from(op >> 4);
                if op & 0xf == 2 && end == site.start && len == site.len { carries = true; }
                if matches!(op & 0xf, 0 | 2 | 3 | 7 | 8) { end += len; }
            }
            if start < window.end && end > window.start {
                names.insert(r.name().to_vec());
                if carries { exact.insert(r.name().to_vec()); }
            }
            Ok(())
        }).unwrap();
        names
    });
    let shared: BTreeSet<_> = names[0].intersection(&names[1]).cloned().collect();
    assert_eq!(names[0].union(&names[1]).count(), 56);
    assert_eq!(shared.len(), 22);
    assert_eq!(shared.intersection(&exact).count(), 11);

    let opts = ViewOptions { filters: PileupOptions { exclude_flags: 0x704, min_mapping_quality: 0, ..Default::default() }, max_rows: usize::MAX, downsample: None, ..Default::default() };
    let views = windows.each_ref().map(|window| {
        let reference = fasta.fetch(window).unwrap();
        load_view(&mut bam, window, Some(reference), "HG002".into(), &opts).unwrap()
    });
    let eligible = views.each_ref().map(|v| (0..v.reads.as_ref().unwrap().0.len()).collect::<Vec<_>>());
    let snapshots: Vec<_> = (0..2).map(|p| Snapshot {
        pane: p as u64, source: 0, version: 1, viewport: &windows[p], view: &views[p], eligible: &eligible[p],
        packing: PackOptions { max_rows: usize::MAX, clips: false, ..Default::default() },
    }).collect();
    let shown = plan(&snapshots, Background::Dim, Allele::Site("chr20", &site));
    let hidden = plan(&snapshots, Background::Hide, Allele::Site("chr20", &site));
    assert_eq!(shown[0].shared, 22);
    assert_eq!(shown[1].displayed, 22);
    assert_eq!(hidden[0].displayed, shown[0].supporting_shared);
    let classes: BTreeMap<_, _> = views.iter().flat_map(|v| &v.reads.as_ref().unwrap().0)
        .filter(|r| shared.contains(r.name.as_bytes()) && !exact.contains(r.name.as_bytes()))
        .map(|r| (r.name.clone(), evidence(r, "chr20", &site))).collect();
    assert_eq!(classes.len(), 11);
    assert_eq!(classes.values().filter(|&&e| e == SvEvidence::Reference).count(), 10);
    assert_eq!(classes.values().filter(|&&e| e == SvEvidence::Clipped).count(), 1);
    assert_eq!(shown[0].supporting_shared, 11);
    let support = ggv_query::sv_support(&mut bam, "chr20", &site, &opts.filters).unwrap();
    assert_eq!((support.in_cigar, support.split, support.reference, support.clipped), (11, 0, 10, 28));
}

fn read(name: &str, start: u64, end: u64) -> AlignedRead {
    AlignedRead {
        name: name.into(), start, end, reverse: false, mapq: 60, flags: 0, blocks: vec![],
        deletions: vec![], ref_skips: vec![], insertions: vec![], mismatches: vec![],
        soft_clip_left: 0, soft_clip_right: 0, terminal_soft_clips: [false; 2], clip_mismatches: vec![], haplotype: None,
        read_group: None, template_length: 0, mate: None, supplementary: vec![], mods: vec![],
        low_quality: vec![], tag: None, bases: None,
    }
}

fn view(contig: &str, reads: Vec<AlignedRead>) -> ViewData {
    ViewData {
        region: region(contig, 0, 1000), reference: None, coverage: Coverage::Unavailable,
        reads: Some((reads, Default::default())), read_counts: Default::default(), label: String::new(),
        downsampled: vec![], reads_left_out: 0, contig_names: ["chr1", "chr2", "chr3"].map(Box::from).into(),
    }
}

#[test]
fn shared_rows_respect_viewports_sources_read_groups_and_caps() {
    let a = read("a", 100, 400);
    let mut b = read("b", 170, 390);
    b.haplotype = Some(1);
    let mut different_group = read("collision", 120, 400);
    different_group.read_group = Some("group2".into());
    let views = [
        view("chr1", vec![a.clone(), b.clone(), b.clone(), read("*", 100, 400), read("offscreen", 300, 450), read("collision", 100, 400), read("b", 180, 400)]),
        view("chr1", vec![a.clone(), read("*", 100, 400), read("offscreen", 300, 450), different_group]),
        view("chr2", vec![b.clone(), read("a", 100, 400)]),
        view("chr1", vec![a]),
    ];
    let windows = [region("chr1", 100, 200), region("chr1", 110, 210), region("chr2", 100, 200), region("chr1", 100, 200)];
    let eligible = [vec![6, 5, 4, 3, 2, 1, 0], vec![0, 1, 2, 3], vec![0, 1], vec![0]];
    let mut snapshots: Vec<_> = (0..4).map(|p| Snapshot {
        pane: p as u64, source: u64::from(p == 3), version: 7, viewport: &windows[p],
        view: &views[p], eligible: &eligible[p],
        packing: PackOptions { max_rows: 10, group: GroupBy::Haplotype, sort: Some((175, SortBy::Start)), ..Default::default() },
    }).collect();
    let result = plan(&snapshots, Background::Hide, Allele::Explore);
    assert_eq!(result[0].shared, 2);
    assert_eq!(result[3].shared, 0);
    assert_eq!(result[0].packed.rows[..3], [vec![1], vec![6], vec![0]]);
    assert_eq!(result[1].packed.rows[..3], [vec![], vec![], vec![0]]);
    assert_eq!(result[2].packed.rows[..3], [vec![0], vec![], vec![1]]);
    assert_eq!(result[0].linked[2].relationship, Relationship::Spanning);
    assert_eq!(result[0].version, 7);
    snapshots[0].packing.max_rows = 2;
    let capped = plan(&snapshots, Background::Hide, Allele::Explore);
    assert_eq!(capped[0].displayed, 1);
    assert_eq!(capped[0].packed.hidden_reads, 1);
    snapshots[2].eligible = &[1];
    let filtered = plan(&snapshots, Background::Hide, Allele::Explore);
    assert_eq!(filtered[0].displayed, 1);
    assert_eq!(filtered[0].linked[0].molecule.name, "a");
}

#[test]
fn splits_pairs_and_one_sided_hints_remain_distinct() {
    let mut split = read("split", 100, 150);
    split.supplementary.push(SplitAlignment { contig: "2".into(), pos: 100, reverse: true, mapq: 60, cigar: "50M".into() });
    let hint = AlignedRead { name: "hint".into(), ..split.clone() };
    let unknown = AlignedRead { name: "unknown".into(), supplementary: vec![SplitAlignment { contig: "missing".into(), ..split.supplementary[0].clone() }], ..split.clone() };
    let first = AlignedRead { flags: 0x41, mate: Some(ggv_layout::Mate { same_contig: false, contig_id: 1, pos: 100, reverse: true }), ..read("pair", 100, 150) };
    let second = AlignedRead { flags: 0x81, ..read("pair", 100, 150) };
    let views = [
        view("chr1", vec![split, first, hint, unknown]),
        view("chr2", vec![AlignedRead { reverse: true, flags: 0x800, ..read("split", 100, 150) }, second]),
    ];
    let windows = [region("chr1", 100, 150), region("chr2", 100, 150)];
    let snapshots: Vec<_> = (0..2).map(|p| Snapshot {
        pane: p as u64, source: 1, version: 1, viewport: &windows[p], view: &views[p],
        eligible: if p == 0 { &[0, 1, 2, 3] } else { &[0, 1] },
        packing: PackOptions { max_rows: 10, ..Default::default() },
    }).collect();
    let result = plan(&snapshots, Background::Hide, Allele::Explore);
    assert_eq!(result[0].shared, 2);
    assert_eq!(result[0].linked.iter().map(|link| link.relationship).collect::<Vec<_>>(), [Relationship::Split, Relationship::Paired]);
    assert!(result[0].packed.rows.iter().flatten().any(|&i| i == 2));
    assert!(!result[0].packed.rows.iter().flatten().any(|&i| i == 3));
}
