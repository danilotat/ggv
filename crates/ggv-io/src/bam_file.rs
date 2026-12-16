use std::{
    collections::HashMap,
    io,
    path::{Path, PathBuf},
    sync::{Arc, Mutex},
};

use ggv_model::{Contig, Locus, Region};
use pasta::{
    bam::{self, bai},
    bgzf, cram, csi, fasta,
    core::{Position, Region as PastaRegion},
    sam,
    sam::header::record::value::map::read_group::tag as rg_tag,
};

use crate::{
    Result,
    error::{Error, IoContext},
    remote::{self, Source},
    resolve_locus,
};

/// An indexed BAM or CRAM file opened for region queries. Both yield the same encoded
/// records, so everything downstream (pileup, layout, depth) is format-agnostic.
pub struct BamFile {
    path: PathBuf,
    /// The FASTA a CRAM decodes against (kept to reopen it).
    reference_path: Option<PathBuf>,
    index_path: PathBuf,
    inner: Inner,
    header: sam::Header,
    contigs: Vec<Contig>,
    /// The file's size when opened (a BAM's index must point inside it).
    len: u64,
    /// A BAM without the BGZF end-of-file marker: probably cut short.
    missing_eof: bool,
    /// [`BamFile::index_density`] per contig, worked out once (for a remote BAM it reads a few
    /// block headers), shared with reopened handles.
    density: Arc<Mutex<HashMap<usize, Option<(u64, Vec<f64>)>>>>,
    /// Compressed bytes per base of read sequence, from the first records (see
    /// [`calibrate_bytes_per_bp`]): turns index bytes into depth in [`BamFile::index_coverage`].
    bytes_per_bp: f64,
}

/// The empty BGZF block every complete BAM ends with.
const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00, 0x1b, 0x00, 0x03, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

fn ends_with_eof_marker(path: &Path, len: u64) -> bool {
    use std::io::{Read, Seek, SeekFrom};
    let mut tail = [0u8; 28];
    len >= 28
        && Source::open(path).and_then(|mut f| {
            f.seek(SeekFrom::Start(len - 28))?;
            f.read_exact(&mut tail)
        }).is_ok()
        && tail == BGZF_EOF
}

enum Inner {
    /// The index is shared between handles on the same file ([`BamFile::reopen`]).
    Bam { reader: bam::io::Reader<bgzf::io::Reader<Source>>, index: std::sync::Arc<bam::Index> },
    /// `has_reference`: records can't be decoded without it (the header can).
    Cram { reader: cram::io::Reader<Source>, index: cram::crai::Index, has_reference: bool },
}

fn is_cram(path: &Path) -> bool {
    remote::file_name(path).to_ascii_lowercase().ends_with(".cram")
}

/// Opens a local file or URL, failing for a folder.
fn open_source(path: &Path) -> Result<Source> {
    if !remote::is_remote(path) && std::fs::metadata(path).at(path)?.is_dir() {
        return Err(Error::Io { path: path.to_owned(), cause: std::io::Error::other("is a folder, not an alignment file") });
    }
    Source::open(path).at(path)
}

fn contigs_of(header: &sam::Header) -> Vec<Contig> {
    header.reference_sequences().iter().map(|(name, rs)| Contig { name: name.to_string(), length: rs.length().get() as u64 }).collect()
}

fn info_of(path: &Path, index: String, header: &sam::Header) -> BamInfo {
    let read_groups = header
        .read_groups()
        .iter()
        .map(|(id, rg)| ReadGroup {
            id: id.to_string(),
            sample: rg.other_fields().get(&rg_tag::SAMPLE).map(|v| v.to_string()),
            platform: rg.other_fields().get(&rg_tag::PLATFORM).map(|v| v.to_string()),
        })
        .collect();
    BamInfo { path: remote::display(path), index, contigs: contigs_of(header), read_groups }
}

/// What an agent or UI needs to know about a BAM before querying it.
#[derive(Clone, Debug, serde::Serialize)]
pub struct BamInfo {
    pub path: String,
    pub index: String,
    pub contigs: Vec<Contig>,
    pub read_groups: Vec<ReadGroup>,
}

#[derive(Clone, Debug, serde::Serialize)]
pub struct ReadGroup {
    pub id: String,
    pub sample: Option<String>,
    pub platform: Option<String>,
}

impl BamFile {
    /// Opens a BAM and its index. The index is looked for at `x.bam.bai`, `x.bam.csi` and
    /// `x.bai`, the same places samtools and IGV look.
    pub fn open(path: impl AsRef<Path>) -> Result<Self> {
        Self::open_with_reference(path, None::<&Path>)
    }

    /// Opens a BAM, or a CRAM with the indexed FASTA it was compressed against (`.crai` index
    /// next to it). The reference is ignored for BAM. Either may be a URL ([`crate::remote`]).
    pub fn open_with_reference(path: impl AsRef<Path>, reference: Option<impl AsRef<Path>>) -> Result<Self> {
        Self::open_with_index(path, None::<&Path>, reference)
    }

    /// [`Self::open_with_reference`] with the index at `index` instead of next to the file:
    /// for a presigned URL or a portal that keeps the index elsewhere (IGV's "index URL").
    pub fn open_with_index(path: impl AsRef<Path>, index: Option<impl AsRef<Path>>, reference: Option<impl AsRef<Path>>) -> Result<Self> {
        let path = path.as_ref().to_owned();
        let registered = crate::index_for(&path);
        let index = index.as_ref().map(AsRef::as_ref).or(registered.as_deref());
        // The file itself first: a missing BAM is not a missing index.
        let source = open_source(&path)?;
        let len = source.len().at(&path)?;
        if is_cram(&path) {
            return Self::open_cram(path, source, index, reference.as_ref().map(AsRef::as_ref));
        }
        // The header before the index: a file that isn't a BAM at all is told so, not asked
        // for an index it could never have.
        let mut reader = bam::io::Reader::new(source);
        let header = reader.read_header().map_err(|cause| Error::NotAlignments { hint: other_kind(&path), path: path.clone(), cause })?;
        let (index, index_path) = match index {
            Some(i) => (read_bam_index(i)?, i.to_owned()),
            None => read_index(&path)?,
        };
        let bytes_per_bp = calibrate_bytes_per_bp(&mut reader);
        let mut file = Self::new(path, index_path, Inner::Bam { reader, index: std::sync::Arc::new(index) }, header);
        file.len = len;
        file.bytes_per_bp = bytes_per_bp;
        file.missing_eof = !ends_with_eof_marker(&file.path, file.len);
        Ok(file)
    }

    fn open_cram(path: PathBuf, source: Source, index: Option<&Path>, reference: Option<&Path>) -> Result<Self> {
        if let Some(r) = reference.filter(|r| remote::file_name(r).to_ascii_lowercase().ends_with(".2bit")) {
            return Err(Error::Io { path: r.to_owned(), cause: std::io::Error::other("CRAM decoding needs the reference as FASTA (.fa with .fai); a .2bit works for BAM") });
        }
        let (index, index_path) = match index {
            Some(i) => (read_crai(i)?, i.to_owned()),
            None => {
                let candidates = [remote::with_added_extension(&path, "crai"), remote::with_extension(&path, "crai")];
                let mut found = None;
                for c in &candidates {
                    match read_crai(c) {
                        Ok(ix) => {
                            found = Some((ix, c.clone()));
                            break;
                        }
                        Err(Error::Io { cause, .. }) if is_missing(&cause) => continue,
                        Err(e) => return Err(e),
                    }
                }
                found.ok_or_else(|| Error::MissingIndex { path: path.clone(), tried: "x.cram.crai, x.crai".into(), how: index_how(&path) })?
            }
        };
        let repository = match reference {
            Some(r) => fasta::Repository::new(fasta::repository::adapters::IndexedReader::new(crate::reference::indexed_fasta(r)?)),
            None => fasta::Repository::default(),
        };
        let mut reader = cram::io::reader::Builder::default().set_reference_sequence_repository(repository).build_from_reader(source);
        let header = reader.read_header().at(&path)?;
        let mut file = Self::new(path, index_path, Inner::Cram { reader, index, has_reference: reference.is_some() }, header);
        file.reference_path = reference.map(Path::to_owned);
        Ok(file)
    }

    fn new(path: PathBuf, index_path: PathBuf, inner: Inner, header: sam::Header) -> Self {
        let contigs = contigs_of(&header);
        Self { path, reference_path: None, index_path, inner, header, contigs, len: 0, missing_eof: false, density: Arc::default(), bytes_per_bp: DEFAULT_BYTES_PER_BP }
    }

    pub fn path(&self) -> &Path {
        &self.path
    }

    /// Whether the file is read over HTTP(S) ([`crate::remote`]).
    pub fn is_remote(&self) -> bool {
        remote::is_remote(&self.path)
    }

    /// A warning when the file looks cut short (a BAM without its end-of-file marker). Reads
    /// the index places past the end are an error when queried; this flags the rest.
    pub fn warning(&self) -> Option<String> {
        self.missing_eof.then(|| format!("{}: no BGZF end-of-file marker; the file may be truncated (an incomplete download or copy?)", remote::display(&self.path)))
    }

    /// The same file opened again (with the same reference): another handle for another
    /// thread, since a reader keeps its own position.
    pub fn reopen(&self) -> Result<Self> {
        // A BAM's parsed index and header are shared, not read again: chunked passes reopen the
        // file for every thread on every wide load, and a whole-genome index is tens of MB.
        if let Inner::Bam { index, .. } = &self.inner {
            let mut reader = Source::open(&self.path).map(bam::io::Reader::new).at(&self.path)?;
            reader.read_header().at(&self.path)?; // positions the reader past the header
            return Ok(Self {
                path: self.path.clone(),
                reference_path: self.reference_path.clone(),
                index_path: self.index_path.clone(),
                inner: Inner::Bam { reader, index: index.clone() },
                header: self.header.clone(),
                contigs: self.contigs.clone(),
                len: self.len,
                missing_eof: self.missing_eof,
                density: self.density.clone(),
                bytes_per_bp: self.bytes_per_bp,
            });
        }
        Self::open_with_index(&self.path, Some(&self.index_path), self.reference_path.as_ref())
    }

    pub fn header(&self) -> &sam::Header {
        &self.header
    }

    pub fn contigs(&self) -> &[Contig] {
        &self.contigs
    }

    pub fn resolve(&self, locus: &Locus) -> Result<Region> {
        resolve_locus(&self.contigs, locus)
    }

    /// Parses and resolves locus text; see [`crate::resolve_locus_str`].
    pub fn resolve_str(&self, text: &str) -> Result<Region> {
        crate::resolve_locus_str(&self.contigs, text)
    }

    pub fn info(&self) -> BamInfo {
        info_of(&self.path, remote::display(&self.index_path), &self.header)
    }

    /// [`Self::info`] from the header alone, with index `none`: for a file without an index
    /// (unaligned or unsorted reads can't have one), which [`Self::open`] refuses.
    pub fn header_info(path: impl AsRef<Path>) -> Result<BamInfo> {
        let path = path.as_ref();
        let source = open_source(path)?;
        let header = if is_cram(path) {
            cram::io::reader::Builder::default().build_from_reader(source).read_header().at(path)?
        } else {
            let mut reader = bam::io::Reader::new(source);
            reader.read_header().map_err(|cause| Error::NotAlignments { hint: other_kind(path), path: path.to_owned(), cause })?
        };
        Ok(info_of(path, "none".into(), &header))
    }

    /// Approximate bytes of alignment data per window of `contig`, read from the index alone
    /// (no records are decoded), as `(window length, bytes per window)`. BAI/CSI: the distance
    /// between the first record offsets of consecutive windows; CRAI: each slice's size spread
    /// over the span it covers. Proportional to read density, so it gives whole-chromosome
    /// coverage at a glance; calibrate it with a small real sample to get depth.
    pub fn index_density(&self, contig: &str) -> Option<(u64, Vec<f64>)> {
        let id = self.header.reference_sequences().get_index_of(contig.as_bytes())?;
        let mut cache = self.density.lock().unwrap_or_else(std::sync::PoisonError::into_inner);
        cache.entry(id).or_insert_with(|| self.compute_density(id)).clone()
    }

    /// Bytes of alignment data the index places in `region` (see [`BamFile::index_density`]),
    /// counting the windows it overlaps; `None` when the index can't tell.
    pub fn index_bytes(&self, region: &Region) -> Option<f64> {
        let (window, bytes) = self.index_density(&region.contig)?;
        let w0 = (region.start / window) as usize;
        let w1 = (region.end.div_ceil(window) as usize).min(bytes.len());
        Some(bytes.get(w0..w1.max(w0)).map_or(0.0, |b| b.iter().sum()))
    }

    /// Depth over `contig` estimated from the index alone, without reading a record or any
    /// byte of the file, as `(window length, depth per window)`: what a view too wide to read
    /// shows for a remote file. Ported from Spindle (`BaiIndex::estimate_region_coverage` and
    /// `CraiIndex::estimate_region_coverage`, github.com/google/spindle, Apache-2.0).
    ///
    /// BAI/CSI: each window's compressed bytes run from its first record's offset (the linear
    /// index, or its leaf bin's first chunk if later) to the next window's, shared evenly by
    /// windows that start at the same offset, and divided by the bytes per base measured on
    /// the file's first records when it was opened. CRAI: each slice's size spread over the
    /// span it covers, at 0.22 bytes per base.
    pub fn index_coverage(&self, contig: &str) -> Option<(u64, Vec<f64>)> {
        let id = self.header.reference_sequences().get_index_of(contig.as_bytes())?;
        let len = self.contigs.get(id)?.length.max(1);
        let (window, bytes, bytes_per_bp) = match &self.inner {
            Inner::Bam { index, .. } => {
                let (window, bytes) = index_window_bytes(index, id, len, self.len)?;
                (window, bytes, self.bytes_per_bp)
            }
            // The CRAI density reads nothing but the index.
            Inner::Cram { .. } => {
                let (window, bytes) = self.index_density(contig)?;
                (window, bytes, CRAM_BYTES_PER_BP)
            }
        };
        let depth = bytes
            .iter()
            .enumerate()
            .map(|(k, &b)| {
                let start = k as u64 * window;
                let bp = (((k as u64 + 1) * window).min(len).saturating_sub(start)).max(1) as f64;
                (b / (bytes_per_bp * bp)).max(0.0)
            })
            .collect();
        Some((window, depth))
    }

    fn compute_density(&self, id: usize) -> Option<(u64, Vec<f64>)> {
        let len = self.contigs.get(id)?.length;
        match &self.inner {
            Inner::Bam { index, .. } => {
                use csi::BinningIndex;
                let (min_shift, depth) = (index.min_shift(), index.depth());
                let window = 1u64 << min_shift;
                let n = len.div_ceil(window) as usize;
                let virtual_offsets: Vec<bgzf::VirtualPosition> = match &**index {
                    bam::Index::Bai(ix) => {
                        let rs = ix.reference_sequences().get(id)?;
                        (0..=n).map(|w| rs.min_offset(min_shift, depth, Position::try_from(w * window as usize + 1).expect(">= 1"))).collect()
                    }
                    bam::Index::Csi(ix) => {
                        let rs = ix.reference_sequences().get(id)?;
                        (0..=n).map(|w| rs.min_offset(min_shift, depth, Position::try_from(w * window as usize + 1).expect(">= 1"))).collect()
                    }
                };
                // A virtual offset in compressed bytes: the block's start plus the offset within
                // the block scaled by this file's compression ratio. Windows inside one block
                // differ only in the second part, so the ratio must be the file's own.
                let ratio = compression_ratio(&self.path, &virtual_offsets).unwrap_or(0.3);
                let at = |v: &bgzf::VirtualPosition| v.compressed() as f64 + f64::from(v.uncompressed()) * ratio;
                let offsets: Vec<f64> = virtual_offsets.iter().map(at).collect();
                // Windows past the last record point back at offset 0 (or stay put): no data.
                Some((window, offsets.windows(2).map(|w| (w[1] - w[0]).max(0.0)).collect()))
            }
            Inner::Cram { index, .. } => {
                const WINDOW: u64 = 1 << 14;
                let mut bytes = vec![0.0; len.div_ceil(WINDOW) as usize];
                for r in index.iter().filter(|r| r.reference_sequence_id() == Some(id)) {
                    let Some(start) = r.alignment_start() else { continue };
                    let s = usize::from(start) as u64 - 1;
                    let e = (s + r.alignment_span() as u64).min(len).max(s + 1);
                    let per_base = r.slice_length() as f64 / (e - s) as f64;
                    let mut w = s / WINDOW;
                    while w * WINDOW < e && (w as usize) < bytes.len() {
                        let (a, b) = ((w * WINDOW).max(s), ((w + 1) * WINDOW).min(e));
                        bytes[w as usize] += per_base * (b - a) as f64;
                        w += 1;
                    }
                }
                Some((WINDOW, bytes))
            }
        }
    }

    /// Calls `f` with every record that overlaps `region`, in coordinate order. The record
    /// buffer is reused between calls; copy out what you need to keep.
    pub fn for_each_record(
        &mut self,
        region: &Region,
        mut f: impl FnMut(&bam::Record) -> io::Result<()>,
    ) -> Result<()> {
        let start = Position::try_from(region.start as usize + 1).expect("start is >= 1");
        let end = Position::try_from(region.end as usize).expect("end is >= 1");
        let pasta_region = PastaRegion::new(region.contig.as_str(), start..=end);

        let path = self.path.clone();
        let mut record = bam::Record::default();
        match &mut self.inner {
            Inner::Bam { reader, index } => {
                check_chunks(&path, self.len, &self.header, index, &pasta_region)?;
                // A remote file is told which bytes the query will read, so it can fetch them
                // several requests at a time rather than one block after another.
                let source = reader.get_mut().get_mut();
                if source.is_remote() {
                    source.set_plan(&chunk_ranges(&self.header, index, &pasta_region));
                }
                let result = (|| -> Result<()> {
                    let mut query = reader.query(&self.header, &**index, &pasta_region).at(&path)?;
                    while query.read_record(&mut record).at(&path)? != 0 {
                        f(&record).at(&path)?;
                    }
                    Ok(())
                })();
                reader.get_mut().get_mut().set_plan(&[]);
                result?;
            }
            Inner::Cram { has_reference: false, .. } => {
                return Err(Error::Io {
                    path,
                    cause: io::Error::other("CRAM needs the reference FASTA it was made with to decode reads: open it (in the app, Open > Reference; on the command line, -f)"),
                });
            }
            Inner::Cram { reader, index, .. } => {
                let mut query = reader.query(&self.header, index, &pasta_region).at(&path)?;
                while query.read_record(&mut record).at(&path)? != 0 {
                    f(&record).at(&path)?;
                }
            }
        }
        Ok(())
    }
}

impl BamFile {
    /// One record as a SAM line (no trailing newline), with this file's header for names.
    pub fn sam_line(&self, record: &bam::Record) -> io::Result<String> {
        use sam::alignment::io::Write as _;
        let mut writer = sam::io::Writer::new(Vec::new());
        writer.write_alignment_record(&self.header, record)?;
        let line = String::from_utf8_lossy(&writer.into_inner()).into_owned();
        Ok(line.trim_end_matches(['\n', '\r']).to_owned())
    }

    /// SAM lines for records overlapping `region` that `keep` accepts, at most `limit`.
    pub fn sam_lines(&mut self, region: &Region, limit: usize, mut keep: impl FnMut(&bam::Record) -> bool) -> Result<Vec<String>> {
        let mut out = Vec::new();
        let mut lines = Vec::new();
        let result = self.for_each_record(region, |r| {
            if keep(r) {
                lines.push(r.clone());
                if lines.len() >= limit {
                    return Err(io::Error::other(STOP));
                }
            }
            Ok(())
        });
        stopped_ok(result)?;
        for r in &lines {
            out.push(self.sam_line(r).at(&self.path)?);
        }
        Ok(out)
    }

    /// The first record named `name` in `region`, as a SAM line. Checks `cancel` every 64k
    /// records so a long scan can be stopped.
    pub fn find_by_name(&mut self, region: &Region, name: &str, cancel: &std::sync::atomic::AtomicBool) -> Result<Option<String>> {
        use std::sync::atomic::Ordering;
        let mut found = None;
        let mut n = 0u32;
        let result = self.for_each_record(region, |r| {
            n = n.wrapping_add(1);
            if n & 0xffff == 0 && cancel.load(Ordering::Relaxed) {
                return Err(io::Error::other(STOP));
            }
            if r.name().is_some_and(|x| <[u8]>::eq(x.as_ref(), name.as_bytes())) {
                found = Some(r.clone());
                return Err(io::Error::other(STOP));
            }
            Ok(())
        });
        stopped_ok(result)?;
        found.map(|r| self.sam_line(&r).at(&self.path)).transpose()
    }
}

/// Fails when the index places `region`'s records past the end of the file: reading would
/// stop at the end and quietly return fewer reads (or none) instead of an error.
fn check_chunks(path: &Path, len: u64, header: &sam::Header, index: &bam::Index, region: &PastaRegion) -> Result<()> {
    use csi::BinningIndex;
    let Some(id) = header.reference_sequences().get_index_of(region.name()) else { return Ok(()) };
    let Ok(chunks) = index.query(id, region.interval()) else { return Ok(()) };
    // A chunk ends at the start of the block after its last record: the end of the file at most.
    let past = |v: bgzf::VirtualPosition| v.compressed() > len || (v.compressed() == len && v.uncompressed() > 0);
    if chunks.iter().any(|c| c.start().compressed() >= len || past(c.end())) {
        return Err(Error::Io {
            path: path.to_owned(),
            cause: io::Error::new(
                io::ErrorKind::UnexpectedEof,
                format!("the index places reads past the end of the file ({len} bytes): the file is truncated, or the index belongs to another file"),
            ),
        });
    }
    Ok(())
}

/// The compressed byte ranges an index query for `region` reads. A chunk ends at the start of
/// the BGZF block holding its last record, so each range runs a whole block (64 KiB at most)
/// past it.
fn chunk_ranges(header: &sam::Header, index: &bam::Index, region: &PastaRegion) -> Vec<(u64, u64)> {
    use csi::BinningIndex;
    const MAX_BGZF_BLOCK: u64 = 64 * 1024;
    let Some(id) = header.reference_sequences().get_index_of(region.name()) else { return Vec::new() };
    let Ok(chunks) = index.query(id, region.interval()) else { return Vec::new() };
    chunks.iter().map(|c| (c.start().compressed(), c.end().compressed() + MAX_BGZF_BLOCK)).collect()
}

/// Bytes per base when the first records can't tell (Spindle's default).
const DEFAULT_BYTES_PER_BP: f64 = 0.55;
/// Compressed CRAM bytes per base of aligned sequence at 1x (Spindle's constant).
const CRAM_BYTES_PER_BP: f64 = 0.22;

/// Compressed bytes per base of read sequence, measured on up to 48 records after the header,
/// within 180 KiB of the first: data already fetched with the header, so a remote file
/// costs no extra request for it. Ported from Spindle (`calibrate_bai_from_initial_records`).
/// Leaves `reader` past those records (queries seek).
fn calibrate_bytes_per_bp<R: io::Read>(reader: &mut bam::io::Reader<bgzf::io::Reader<R>>) -> f64 {
    let start = u64::from(reader.get_ref().virtual_position());
    let last_block = (start >> 16).saturating_add(180 * 1024);
    let mut record = bam::Record::default();
    let (mut total_bytes, mut primary_bytes, mut primary_bp, mut mapped) = (0u64, 0u64, 0u64, 0u64);
    for _ in 0..48 {
        if u64::from(reader.get_ref().virtual_position()) >> 16 > last_block {
            break;
        }
        if !matches!(reader.read_record(&mut record), Ok(n) if n > 0) {
            break;
        }
        let raw = record.as_ref();
        let record_bytes = 4 + raw.len() as u64;
        total_bytes += record_bytes;
        if raw.len() < 32 {
            continue;
        }
        let name_len = usize::from(raw[8]);
        let n_cigar = usize::from(u16::from_le_bytes([raw[12], raw[13]]));
        let flags = u16::from_le_bytes([raw[14], raw[15]]);
        let seq_len = i32::from_le_bytes([raw[16], raw[17], raw[18], raw[19]]).max(0) as u64;
        // Unmapped, secondary and supplementary records don't count.
        if flags & 0x4 != 0 || flags & 0x900 != 0 {
            continue;
        }
        let cigar = raw.get(32 + name_len..32 + name_len + 4 * n_cigar).unwrap_or(&[]);
        let ref_span: u64 = cigar
            .chunks_exact(4)
            .map(|op| u32::from_le_bytes([op[0], op[1], op[2], op[3]]))
            .filter(|op| matches!(op & 0xf, 0 | 2 | 7 | 8))
            .map(|op| u64::from(op >> 4))
            .sum();
        let aligned = if ref_span > 0 { ref_span } else { seq_len };
        let bp = seq_len.max(aligned);
        if bp > 0 {
            primary_bytes += record_bytes;
            primary_bp += bp;
            mapped += 1;
        }
    }
    let blocks = (u64::from(reader.get_ref().virtual_position()) >> 16).saturating_sub(start >> 16);
    let ratio = if blocks > 0 && total_bytes > 0 { (blocks as f64 / total_bytes as f64).clamp(0.14, 0.55) } else { 0.29 };
    if mapped > 0 && primary_bp > 0 {
        (primary_bytes as f64 / primary_bp as f64 * ratio).clamp(0.12, 2.5)
    } else {
        DEFAULT_BYTES_PER_BP
    }
}

/// Approximate compressed bytes of alignments per window (`1 << min_shift` bases, the linear
/// index's) of reference sequence `id`, from a BAI or CSI alone. Ported from Spindle
/// (`BaiIndex::estimate_region_coverage`).
fn index_window_bytes(index: &bam::Index, id: usize, contig_len: u64, file_len: u64) -> Option<(u64, Vec<f64>)> {
    use csi::{BinningIndex, binning_index::ReferenceSequence as _};
    let (min_shift, depth) = (index.min_shift(), index.depth());
    let window = 1u64 << min_shift;
    let windows = contig_len.div_ceil(window) as usize;
    if windows == 0 {
        return None;
    }
    // Leaf bins are numbered from (8^depth - 1) / 7 (4681 in a BAI), one per window.
    let first_leaf = ((1usize << (3 * usize::from(depth))) - 1) / 7;
    let mut leaf_beg = vec![0u64; windows];
    let mut leaf_end = vec![0u64; windows];
    let mut max_end = 0u64;
    let mut scan = |bins: &mut dyn Iterator<Item = (usize, &[csi::binning_index::index::reference_sequence::bin::Chunk])>| {
        for (bin, chunks) in bins {
            let leaf = bin.checked_sub(first_leaf).filter(|&k| k < windows);
            for c in chunks {
                let (beg, end) = (u64::from(c.start()), u64::from(c.end()));
                if end <= beg {
                    continue;
                }
                max_end = max_end.max(end);
                if let Some(k) = leaf {
                    leaf_beg[k] = if leaf_beg[k] == 0 { beg } else { leaf_beg[k].min(beg) };
                    leaf_end[k] = leaf_end[k].max(end);
                }
            }
        }
    };
    // With each sequence's metadata pseudo-bin end: past the last record placed on it.
    let (linear, meta_end): (Vec<u64>, u64) = match index {
        bam::Index::Bai(ix) => {
            let rs = ix.reference_sequences().get(id)?;
            scan(&mut rs.bins().iter().map(|(&b, bin)| (b, bin.chunks())));
            let meta_end = rs.metadata().map_or(0, |m| u64::from(m.end_position()));
            ((0..windows).map(|k| rs.index().get(k).map_or(0, |&v| u64::from(v))).collect(), meta_end)
        }
        bam::Index::Csi(ix) => {
            let rs = ix.reference_sequences().get(id)?;
            scan(&mut rs.bins().iter().map(|(&b, bin)| (b, bin.chunks())));
            let meta_end = rs.metadata().map_or(0, |m| u64::from(m.end_position()));
            // A CSI keeps each bin's first record offset instead of a linear index.
            ((0..windows).map(|k| rs.index().get(&(first_leaf + k)).map_or(0, |&v| u64::from(v))).collect(), meta_end)
        }
    };
    let mut max_end = max_end.max(meta_end);
    if file_len > 0 && max_end == 0 {
        max_end = file_len << 16;
    }
    // Each window's first record offset, never decreasing.
    let mut mono = vec![0u64; windows];
    let mut cur = 0u64;
    for k in 0..windows {
        let raw = linear[k].max(leaf_beg[k]);
        if raw > 0 {
            cur = cur.max(raw);
            mono[k] = cur;
        }
    }
    // Compressed bytes between two virtual offsets: whole blocks apart, the block offsets
    // plus a share of the in-block offsets; in one block, a share of the in-block distance.
    let byte_diff = |v1: u64, v2: u64| -> f64 {
        if v2 <= v1 {
            return 0.0;
        }
        let (b1, b2) = (v1 >> 16, v2 >> 16);
        let (u1, u2) = ((v1 & 0xffff) as f64, (v2 & 0xffff) as f64);
        if b1 == b2 {
            (u2 - u1).max(0.0) * 0.28
        } else {
            let blocks = (b2 - b1) as f64;
            (blocks + (u2 - u1) * 0.22).max(blocks * 0.25)
        }
    };
    let mut bytes = vec![0.0f64; windows];
    let mut k = 0;
    while k < windows {
        let v_start = mono[k];
        if v_start == 0 {
            k += 1;
            continue;
        }
        // Windows starting at the same offset share the bytes up to the next window's start.
        let mut run_end = k + 1;
        while run_end < windows && mono[run_end] == v_start {
            run_end += 1;
        }
        let mut next = run_end;
        while next < windows && mono[next] == 0 {
            next += 1;
        }
        let max_leaf = leaf_end[k..run_end].iter().copied().max().unwrap_or(0);
        let v_end = if next < windows && mono[next] > v_start {
            if next > run_end && max_leaf > v_start { mono[next].min(max_leaf) } else { mono[next] }
        } else {
            max_leaf.max(max_end).max(v_start)
        };
        let per_window = byte_diff(v_start, v_end) / (run_end - k) as f64;
        bytes[k..run_end].fill(per_window);
        k = run_end;
    }
    Some((window, bytes))
}

/// Marks an early stop from inside a record callback (not a real error).
const STOP: &str = "ggv: stop";

fn stopped_ok(result: Result<()>) -> Result<()> {
    match result {
        Err(Error::Io { cause, .. }) if cause.to_string() == STOP => Ok(()),
        other => other,
    }
}

/// Compressed bytes per uncompressed byte, from the headers and trailers of up to 32 BGZF
/// blocks at the given offsets (each block records both sizes).
fn compression_ratio(path: &Path, offsets: &[bgzf::VirtualPosition]) -> Option<f64> {
    use std::io::{Read, Seek, SeekFrom};
    let mut starts: Vec<u64> = offsets.iter().map(|v| v.compressed()).filter(|&c| c > 0).collect();
    starts.dedup();
    if starts.is_empty() {
        return None;
    }
    let step = starts.len().div_ceil(32);
    let mut file = Source::open(path).ok()?;
    let (mut compressed, mut uncompressed) = (0u64, 0u64);
    for &c in starts.iter().step_by(step) {
        let mut header = [0u8; 18];
        file.seek(SeekFrom::Start(c)).ok()?;
        file.read_exact(&mut header).ok()?;
        // gzip magic, FEXTRA, and the BGZF "BC" subfield holding BSIZE (block size - 1).
        if header[0..4] != [0x1f, 0x8b, 8, 4] || header[12..14] != *b"BC" {
            continue;
        }
        let bsize = u64::from(u16::from_le_bytes([header[16], header[17]])) + 1;
        let mut isize = [0u8; 4];
        file.seek(SeekFrom::Start(c + bsize - 4)).ok()?;
        file.read_exact(&mut isize).ok()?;
        compressed += bsize;
        uncompressed += u64::from(u32::from_le_bytes(isize));
    }
    (uncompressed > 0).then(|| compressed as f64 / uncompressed as f64)
}

/// How to get the index an alignment file lacks.
const INDEX_HOW: &str = "create one with `ggv index` (or `samtools index`)";

fn index_how(path: &Path) -> String {
    if remote::is_remote(path) {
        "if the index is somewhere else (a presigned URL, say), give it with --index (MCP: `index`; in the app, the Open URL dialog)".into()
    } else {
        INDEX_HOW.into()
    }
}

/// A missing index candidate: skipped, as the next one may exist. A bucket that doesn't allow
/// listing answers 403 for a missing key, so a 403 counts as missing too.
pub(crate) fn is_missing(e: &io::Error) -> bool {
    e.kind() == io::ErrorKind::NotFound || (e.kind() == io::ErrorKind::PermissionDenied && e.to_string().contains("HTTP"))
}

fn read_crai(path: &Path) -> Result<cram::crai::Index> {
    let bytes = remote::read_whole(path).at(path)?;
    cram::crai::io::Reader::new(&bytes[..]).read_index().at(path)
}

/// A BAI or CSI index, told apart by their first bytes (`BAI\x01`, or gzip for CSI).
fn read_bam_index(path: &Path) -> Result<bam::Index> {
    let bytes = remote::read_whole(path).at(path)?;
    if bytes.starts_with(&[0x1f, 0x8b]) {
        csi::io::Reader::new(&bytes[..]).read_index().map(bam::Index::Csi).at(path)
    } else {
        bai::io::Reader::new(&bytes[..]).read_index().map(bam::Index::Bai).at(path)
    }
}

/// What a file that failed to open as a BAM looks like instead, from its name: said after
/// "not a BAM file".
fn other_kind(path: &Path) -> &'static str {
    let name = remote::file_name(path).to_ascii_lowercase();
    let ends = |exts: &[&str]| exts.iter().any(|e| name.ends_with(e));
    if ends(&[".vcf", ".vcf.gz", ".vcf.bgz", ".bcf"]) {
        " (it is named as a variant file)"
    } else if ends(&[".fa", ".fasta", ".fna", ".fa.gz", ".fasta.gz", ".fna.gz", ".2bit"]) {
        " (it is named as a reference sequence)"
    } else if ends(&[".gtf", ".gff", ".gff3", ".bed", ".gtf.gz", ".gff.gz", ".gff3.gz", ".bed.gz"]) {
        " (it is named as an annotation)"
    } else if ends(&[".bw", ".bigwig", ".bedgraph", ".bg", ".seg", ".bedgraph.gz", ".bg.gz"]) {
        " (it is named as a signal track)"
    } else if ends(&[".sam"]) {
        " (SAM text must be converted and sorted first: `samtools sort -o x.bam x.sam`)"
    } else {
        ""
    }
}

fn read_index(bam: &Path) -> Result<(bam::Index, PathBuf)> {
    let mut candidates = vec![remote::with_added_extension(bam, "bai"), remote::with_added_extension(bam, "csi")];
    // `x.bai` beside `x.bam`; a name without an extension has that one already.
    let sibling = remote::with_extension(bam, "bai");
    if sibling != candidates[0] {
        candidates.push(sibling);
    }

    for candidate in &candidates {
        match read_bam_index(candidate) {
            Ok(index) => return Ok((index, candidate.clone())),
            Err(Error::Io { cause, .. }) if is_missing(&cause) => continue,
            Err(e) => return Err(e),
        }
    }

    Err(Error::MissingIndex {
        path: bam.to_owned(),
        tried: candidates
            .iter()
            .map(|p| remote::file_name(p))
            .collect::<Vec<_>>()
            .join(", "),
        how: index_how(bam),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Copies of the bundled BAM: whole, without its end-of-file marker, and cut short (each
    /// with the original index).
    #[test]
    fn truncated_files_are_reported() {
        let src = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/hg002-revio/HG002.revio.slices.bam");
        let bytes = std::fs::read(&src).unwrap();
        let bai = std::fs::read(src.with_added_extension("bai")).unwrap();
        let dir = std::env::temp_dir().join(format!("ggv-truncated-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let copy = |name: &str, len: usize| {
            let p = dir.join(name);
            std::fs::write(&p, &bytes[..len]).unwrap();
            std::fs::write(p.with_added_extension("bai"), &bai).unwrap();
            BamFile::open(&p).unwrap()
        };
        let count = |b: &mut BamFile| -> Result<usize> {
            let region = b.resolve_str("chr20:58885000-58886000")?;
            let mut n = 0;
            b.for_each_record(&region, |_| {
                n += 1;
                Ok(())
            })?;
            Ok(n)
        };

        let mut whole = copy("whole.bam", bytes.len());
        assert!(whole.warning().is_none());
        assert_eq!(count(&mut whole).unwrap(), 34);

        // Only the marker missing: the reads are all there, with a warning.
        let mut no_eof = copy("no-eof.bam", bytes.len() - 28);
        assert!(no_eof.warning().is_some());
        assert_eq!(count(&mut no_eof).unwrap(), 34);

        // The index points past the end: an error, not zero reads.
        let mut cut = copy("cut.bam", bytes.len() - 2_000_000);
        assert!(cut.warning().is_some());
        assert!(count(&mut cut).unwrap_err().to_string().contains("past the end of the file"));

        // Cut inside the block holding the region's reads: an error too.
        let region = whole.resolve_str("chr20:58885000-58886000").unwrap();
        let mut first = None;
        let mut offsets = Vec::new();
        if let Inner::Bam { index, .. } = &whole.inner {
            use csi::BinningIndex;
            let id = whole.header.reference_sequences().get_index_of(region.contig.as_bytes()).unwrap();
            let pasta = PastaRegion::new(region.contig.as_str(), Position::try_from(region.start as usize + 1).unwrap()..=Position::try_from(region.end as usize).unwrap());
            offsets = index.query(id, pasta.interval()).unwrap().iter().map(|c| c.start().compressed()).collect();
            first = offsets.iter().min().copied();
        }
        let mut mid = copy("mid.bam", first.unwrap() as usize + 100);
        assert!(count(&mut mid).is_err(), "{offsets:?}");
        std::fs::remove_dir_all(&dir).ok();
    }
    /// Depth from the index alone is near the depth counted from the reads (Spindle's
    /// estimate is rough: within a factor of two), and about none where the slices hold none.
    #[test]
    fn index_coverage_is_near_the_real_depth() {
        use sam::alignment::Record as _;
        let src = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/hg002-revio/HG002.revio.slices.bam");
        let mut bam = BamFile::open(&src).unwrap();
        assert!((0.12..=2.5).contains(&bam.bytes_per_bp) && bam.bytes_per_bp != DEFAULT_BYTES_PER_BP, "{}", bam.bytes_per_bp);
        let (window, depth) = bam.index_coverage("chr20").unwrap();
        let region = bam.resolve_str("chr20:58830000-58930000").unwrap();
        let mut bases = 0u64;
        bam.for_each_record(&region, |r| {
            let (Some(Ok(start)), Some(Ok(end))) = (r.alignment_start(), r.alignment_end()) else { return Ok(()) };
            let (s, e) = ((usize::from(start) as u64 - 1).max(region.start), (usize::from(end) as u64).min(region.end));
            if !r.flags().is_unmapped() && !r.flags().is_secondary() && !r.flags().is_supplementary() && e > s {
                bases += e - s;
            }
            Ok(())
        })
        .unwrap();
        let real = bases as f64 / region.len() as f64;
        let w = (region.start / window) as usize..(region.end / window) as usize;
        let estimate = depth[w.clone()].iter().sum::<f64>() / w.len() as f64;
        assert!(real > 5.0 && (0.5..=2.0).contains(&(estimate / real)), "real {real:.1}x, estimated {estimate:.1}x");
        // Windows that share a first offset share its bytes, so a gap keeps a trace of depth.
        assert!(depth[(1_000_000 / window) as usize] < 1.0, "chr20:1,000,000 has no reads in the slices");
    }
}
