//! The files of a prepared assembly, and how they are built.
//!
//! ```text
//! <data dir>/<assembly>/
//!   assembly_alignments/<family accession>.bpaf    one family's hits
//!   assembly_alignments_idx.bpaf                   every family's hits
//!   benchmark_alignments/<family accession>.bpaf
//!   benchmark_alignments_idx.bpaf
//!   masks/<sequence>.bpaf                          one sequence's tandem repeats
//!   model_lengths/<assembly>-model_lengths.json
//!   sequences/<assembly>-sequences.json
//! ```
//!
//! Every `.bpaf` file is sorted by sequence name, then start, so each can
//! answer a region query from its own block index. A query for one family
//! reads that family's file; a query across families reads the `_idx` file,
//! which is the family files merged. The masks need no merged file: a region
//! lies on one sequence, and each sequence has its own file.

use crate::codec::{self, Encoded};
use crate::hit::{Kind, MaskHit, TeHit};
use anyhow::{anyhow, bail, Context, Result};
use bpaf_format::v1::{Alphabet, Compression, Options, Reader, SortOrder, Writer};
use bpaf_format::Record;
use std::cmp::Reverse;
use std::collections::{BTreeMap, BinaryHeap, HashMap, HashSet};
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter};
use std::path::{Path, PathBuf};

pub const EXTENSION: &str = "bpaf";
pub const MODEL_LENGTHS: &str = "model_lengths";
pub const SEQUENCES: &str = "sequences";
pub const JSON_TYPES: [&str; 2] = [MODEL_LENGTHS, SEQUENCES];

/// Metadata key: the family's name, in a family file.
pub const META_FAMILY_NAME: &str = "family_name";
/// Metadata key: the furthest any envelope reaches past its alignment.
pub const META_ENVELOPE_PAD: &str = "te_idx.envelope_pad";
/// Metadata key: present when the gap lists are placeholders.
pub const META_ALIGNMENT: &str = "te_idx.alignment";

/// Records per block. A region query decodes whole blocks, so small blocks
/// make small queries cheap; they cost a little in file size.
const BLOCK_RECORDS: u32 = 1024;
/// Files merged at once when building an index, which bounds open files.
const MERGE_FAN_IN: usize = 64;

/// One assembly's directory.
#[derive(Debug, Clone)]
pub struct Assembly {
    pub name: String,
    pub dir: PathBuf,
}

impl Assembly {
    pub fn new(data_dir: &Path, name: &str) -> Assembly {
        Assembly {
            name: name.to_string(),
            dir: data_dir.join(name),
        }
    }

    /// The assembly, or an error if its directory is missing.
    pub fn existing(data_dir: &Path, name: &str) -> Result<Assembly> {
        let a = Assembly::new(data_dir, name);
        if !a.dir.is_dir() {
            bail!("Assembly \"{}\" Does Not Exist", a.dir.display());
        }
        Ok(a)
    }

    pub fn kind_dir(&self, kind: Kind) -> PathBuf {
        self.dir.join(kind.dir())
    }

    /// The file of one family (or, for masks, one sequence).
    pub fn group_file(&self, kind: Kind, group: &str) -> PathBuf {
        self.kind_dir(kind).join(format!("{group}.{EXTENSION}"))
    }

    /// The merged file that answers region queries across families.
    pub fn index_file(&self, kind: Kind) -> PathBuf {
        self.dir.join(format!("{}_idx.{EXTENSION}", kind.dir()))
    }

    pub fn json_file(&self, json_type: &str) -> PathBuf {
        self.dir
            .join(json_type)
            .join(format!("{}-{json_type}.json", self.name))
    }

    /// The group files of a kind, by name.
    pub fn group_files(&self, kind: Kind) -> Result<Vec<PathBuf>> {
        let dir = self.kind_dir(kind);
        let mut files = Vec::new();
        if dir.is_dir() {
            for entry in fs::read_dir(&dir).with_context(|| format!("reading {}", dir.display()))? {
                let path = entry?.path();
                if path.extension().is_some_and(|e| e == EXTENSION) {
                    files.push(path);
                }
            }
        }
        files.sort();
        Ok(files)
    }
}

/// A value from a file's metadata.
pub fn meta<'a>(reader: &'a Reader, key: &str) -> Option<&'a str> {
    reader
        .meta()
        .iter()
        .find(|(k, _)| k == key)
        .map(|(_, v)| v.as_str())
}

pub fn envelope_pad(reader: &Reader) -> u64 {
    meta(reader, META_ENVELOPE_PAD)
        .and_then(|v| v.parse().ok())
        .unwrap_or(0)
}

pub fn open(path: &Path) -> Result<Reader> {
    Reader::open(path).with_context(|| format!("opening {}", path.display()))
}

fn options() -> Options {
    Options {
        compression: Compression::Zstd(3),
        block_records: BLOCK_RECORDS,
        require_sort: Some(SortOrder::Query),
        ..Options::default()
    }
}

/// Writes a file under a temporary name and renames it when complete, so a
/// reader never sees a partial file.
struct Output {
    writer: Writer<BufWriter<File>>,
    tmp: PathBuf,
    path: PathBuf,
}

impl Output {
    fn create(path: &Path) -> Result<Output> {
        let tmp = path.with_extension(format!("{EXTENSION}.tmp"));
        let file = File::create(&tmp).with_context(|| format!("creating {}", tmp.display()))?;
        Ok(Output {
            writer: Writer::new(BufWriter::new(file), options())?,
            tmp,
            path: path.to_path_buf(),
        })
    }

    fn finish(self) -> Result<()> {
        let file = self.writer.finish()?;
        file.into_inner()
            .map_err(|e| anyhow!("writing {}: {}", self.tmp.display(), e.error()))?
            .sync_all()?;
        fs::rename(&self.tmp, &self.path)
            .with_context(|| format!("renaming {}", self.tmp.display()))
    }
}

// --- loading an export ---------------------------------------------------

/// What loading an export produced.
#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct LoadStats {
    pub groups: u64,
    pub rows: u64,
    /// Family hits stored with a placeholder gap list.
    pub placeholders: u64,
    /// Model positions where two hits showed different letters.
    pub model_conflicts: u64,
}

/// The model's letters as the hits of one family show them.
#[derive(Default)]
struct Consensus {
    /// Letter at each model position (index 0 is position 1); 0 where no
    /// hit covers the position.
    letters: Vec<u8>,
    conflicts: u64,
}

impl Consensus {
    /// Take the model row out of a CAF string. In CAF a plain letter is the
    /// same in both rows, `X/Y` is model `X` against sequence `Y`, `+...+`
    /// holds sequence letters the model lacks and `-...-` model letters the
    /// sequence lacks. A string that does not fit the hit's spans is ignored.
    fn add(&mut self, caf: &str, model_start: u64, query_len: u64, model_len: u64) {
        let caf = caf.as_bytes();
        let mut model = Vec::with_capacity(model_len as usize);
        let mut query_letters = 0u64;
        let mut i = 0;
        while i < caf.len() {
            let c = caf[i];
            if c == b'+' || c == b'-' {
                let Some(n) = caf[i + 1..].iter().position(|&x| x == c) else {
                    return;
                };
                if c == b'+' {
                    query_letters += n as u64;
                } else {
                    model.extend_from_slice(&caf[i + 1..i + 1 + n]);
                }
                i += n + 2;
            } else {
                model.push(c);
                query_letters += 1;
                i += if caf.get(i + 1) == Some(&b'/') { 3 } else { 1 };
            }
        }
        let valid = |c: &u8| b"ACGTBDHKMNRSVWXY".contains(&c.to_ascii_uppercase());
        if i != caf.len()
            || query_letters != query_len
            || model.len() as u64 != model_len
            || !model.iter().all(valid)
        {
            return;
        }
        let at = model_start as usize - 1;
        if self.letters.len() < at + model.len() {
            self.letters.resize(at + model.len(), 0);
        }
        for (slot, letter) in self.letters[at..].iter_mut().zip(model) {
            if *slot == 0 {
                *slot = letter;
            } else if !slot.eq_ignore_ascii_case(&letter) {
                self.conflicts += 1;
            }
        }
    }

    /// The covered stretches, as (1-based start, letters).
    fn stretches(&self) -> Vec<(u64, &[u8])> {
        let mut out = Vec::new();
        let mut i = 0;
        while i < self.letters.len() {
            if self.letters[i] == 0 {
                i += 1;
                continue;
            }
            let end = self.letters[i..]
                .iter()
                .position(|&c| c == 0)
                .map_or(self.letters.len(), |n| i + n);
            out.push((i as u64 + 1, &self.letters[i..end]));
            i = end;
        }
        out
    }
}

/// The hits of one family, gathered before they are sorted and written.
struct Family {
    kind: Kind,
    acc: String,
    name: String,
    seqs: Vec<(String, u64)>,
    seq_ids: HashMap<String, u32>,
    hits: Vec<(u32, Encoded)>,
    consensus: Consensus,
}

impl Family {
    fn new(kind: Kind, hit: &TeHit) -> Family {
        Family {
            kind,
            acc: hit.acc.clone(),
            name: hit.family_name.clone(),
            seqs: Vec::new(),
            seq_ids: HashMap::new(),
            hits: Vec::new(),
            consensus: Consensus::default(),
        }
    }

    fn add(&mut self, hit: &TeHit, caf: &str) -> Result<()> {
        let seq_len: u64 = hit
            .seq_len
            .parse()
            .map_err(|_| anyhow!("sequence length \"{}\" is not a whole number", hit.seq_len))?;
        let id = match self.seq_ids.get(&hit.seq) {
            Some(&id) => id,
            None => {
                let id = self.seqs.len() as u32;
                self.seqs.push((hit.seq.clone(), seq_len));
                self.seq_ids.insert(hit.seq.clone(), id);
                id
            }
        };
        if self.seqs[id as usize].1 != seq_len {
            bail!(
                "{} is given two lengths ({} and {seq_len})",
                hit.seq,
                self.seqs[id as usize].1
            );
        }
        let mut enc = codec::encode_te(hit, self.kind)?;
        if hit.family_name != self.name {
            codec::set_family_name(&mut enc, &hit.family_name);
        }
        let back = codec::decode_te(
            &enc.to_record(&hit.seq, &hit.acc),
            Some(seq_len),
            &self.name,
        );
        if back != *hit {
            bail!("the row cannot be stored without change (strand and coordinates disagree?)");
        }
        if !caf.is_empty() && !enc.is_placeholder() {
            let model_start = hit.model_start.parse::<u64>()?.min(hit.model_end.parse()?);
            let (q_len, t_len) = enc.spans();
            self.consensus.add(caf, model_start, q_len, t_len);
        }
        self.hits.push((id, enc));
        Ok(())
    }

    fn write(mut self, path: &Path, stats: &mut LoadStats) -> Result<()> {
        // Sequences go in the table by name; records follow table order.
        let mut order: Vec<u32> = (0..self.seqs.len() as u32).collect();
        order.sort_by(|&a, &b| self.seqs[a as usize].0.cmp(&self.seqs[b as usize].0));
        let mut rank = vec![0u32; order.len()];
        for (r, &id) in order.iter().enumerate() {
            rank[id as usize] = r as u32;
        }
        self.hits
            .sort_by_key(|(id, e)| (rank[*id as usize], e.start, e.end));

        let mut out = Output::create(path)?;
        let w = &mut out.writer;
        for &id in &order {
            let (name, len) = &self.seqs[id as usize];
            w.describe_query(name, Alphabet::Nucleotide, Some(*len))?;
        }
        w.describe_target(&self.acc, Alphabet::Nucleotide, None)?;
        let mut pad = 0;
        for (id, enc) in &self.hits {
            pad = pad.max(enc.envelope_pad());
            stats.placeholders += enc.is_placeholder() as u64;
            w.write_record(&enc.to_record(&self.seqs[*id as usize].0, &self.acc))?;
        }
        for (start, letters) in self.consensus.stretches() {
            w.add_target_fragment(&self.acc, Alphabet::Nucleotide, start, letters)?;
        }
        w.set_meta(META_FAMILY_NAME, &self.name);
        w.set_meta(META_ENVELOPE_PAD, &pad.to_string());
        if self.kind == Kind::Assembly {
            w.set_meta("divergence", "kimura");
        }
        stats.model_conflicts += self.consensus.conflicts;
        out.finish()
    }
}

/// The tandem repeats of one sequence.
struct MaskGroup {
    seq: String,
    hits: Vec<(String, Encoded)>,
}

impl MaskGroup {
    fn add(&mut self, hit: &MaskHit) -> Result<()> {
        let enc = codec::encode_mask(hit)?;
        if codec::decode_mask(&enc.to_record(&hit.seq, &hit.repeat_str)) != *hit {
            bail!("the row cannot be stored without change");
        }
        self.hits.push((hit.repeat_str.clone(), enc));
        Ok(())
    }

    fn write(mut self, path: &Path) -> Result<()> {
        self.hits.sort_by_key(|(_, e)| (e.start, e.end));
        let mut out = Output::create(path)?;
        let w = &mut out.writer;
        w.describe_query(&self.seq, Alphabet::Nucleotide, None)?;
        let mut units = HashSet::new();
        for (unit, enc) in &self.hits {
            if units.insert(unit.as_str()) {
                w.describe_target(unit, Alphabet::Nucleotide, Some(codec::unit_period(unit)))?;
                w.set_target_circular(unit)?;
            }
            w.write_record(&enc.to_record(&self.seq, unit))?;
        }
        w.set_meta(META_ALIGNMENT, "placeholder");
        out.finish()
    }
}

enum Group {
    Family(Family),
    Mask(MaskGroup),
}

/// Split an export into one file per family (or, for masks, per sequence)
/// under `assembly`. The export must list each group's rows together.
pub fn load_export(tsv: &Path, kind: Kind, assembly: &Assembly) -> Result<LoadStats> {
    let input =
        File::open(tsv).with_context(|| format!("Input TSV \"{}\" Not Found", tsv.display()))?;
    fs::create_dir_all(assembly.kind_dir(kind))?;

    let mut stats = LoadStats::default();
    let mut seen: HashSet<String> = HashSet::new();
    let mut current: Option<Group> = None;
    let flush = |group: Option<Group>, stats: &mut LoadStats| -> Result<()> {
        match group {
            Some(Group::Family(f)) => {
                let path = assembly.group_file(kind, &f.acc);
                f.write(&path, stats)
            }
            Some(Group::Mask(m)) => {
                let path = assembly.group_file(kind, &m.seq);
                m.write(&path)
            }
            None => Ok(()),
        }
    };

    for (n, line) in BufReader::new(input).lines().enumerate() {
        let line = line?;
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        let at = || format!("{} line {}", tsv.display(), n + 1);
        let key = fields.get(if kind == Kind::Masks { 0 } else { 1 });
        let key = key.map_or("", |k| k.trim());
        let same = match &current {
            Some(Group::Family(f)) => f.acc == key,
            Some(Group::Mask(m)) => m.seq == key,
            None => false,
        };
        if !same {
            flush(current.take(), &mut stats)?;
            if !seen.insert(key.to_string()) {
                bail!(
                    "Input TSV is not sorted in {} order ({})",
                    if kind == Kind::Masks {
                        "sequence"
                    } else {
                        "accession"
                    },
                    at()
                );
            }
            println!("\t{key}");
            stats.groups += 1;
        }
        if kind == Kind::Masks {
            let hit = MaskHit::from_export(&fields).with_context(at)?;
            let group = current.get_or_insert_with(|| {
                Group::Mask(MaskGroup {
                    seq: hit.seq.clone(),
                    hits: Vec::new(),
                })
            });
            if let Group::Mask(m) = group {
                m.add(&hit).with_context(at)?;
            }
        } else {
            let (hit, caf) = TeHit::from_export(&fields, kind).with_context(at)?;
            let group = current.get_or_insert_with(|| Group::Family(Family::new(kind, &hit)));
            if let Group::Family(f) = group {
                f.add(&hit, caf).with_context(at)?;
            }
        }
        stats.rows += 1;
    }
    flush(current.take(), &mut stats)?;
    Ok(stats)
}

// --- building the merged index -----------------------------------------

/// Merge sorted files into one sorted file. Each input lists its sequences
/// by name, so merging on (sequence name, start) keeps the order.
fn merge_once(inputs: &[PathBuf], out: &Path, kind: Kind) -> Result<u64> {
    let readers = inputs.iter().map(|p| open(p)).collect::<Result<Vec<_>>>()?;
    let mut lengths: BTreeMap<String, Option<u64>> = BTreeMap::new();
    let mut pad = 0;
    for (reader, path) in readers.iter().zip(inputs) {
        pad = pad.max(envelope_pad(reader));
        for q in reader.queries() {
            let known = lengths.entry(q.name.clone()).or_insert(q.length);
            if q.length.is_some() && known.is_some() && *known != q.length {
                bail!("{} gives {} a different length", path.display(), q.name);
            }
            *known = known.or(q.length);
        }
    }

    let mut output = Output::create(out)?;
    let w = &mut output.writer;
    for (name, length) in &lengths {
        w.describe_query(name, Alphabet::Nucleotide, *length)?;
    }

    type Key = (String, u64, u64, String);
    let key = |r: &Record| -> Key {
        (
            r.query_id.clone(),
            r.query_start,
            r.query_end,
            r.target_id.clone(),
        )
    };
    let mut streams: Vec<_> = readers.iter().map(|r| r.records()).collect();
    let mut heads: Vec<Option<Record>> = Vec::with_capacity(streams.len());
    let mut heap = BinaryHeap::new();
    for (i, stream) in streams.iter_mut().enumerate() {
        let head = stream.next().transpose()?;
        if let Some(r) = &head {
            heap.push(Reverse((key(r), i)));
        }
        heads.push(head);
    }
    let mut written = 0;
    while let Some(Reverse((_, i))) = heap.pop() {
        let record = heads[i].take().expect("a queued stream has a record");
        w.write_record(&record)
            .with_context(|| format!("merging {}", inputs[i].display()))?;
        written += 1;
        heads[i] = streams[i].next().transpose()?;
        if let Some(r) = &heads[i] {
            heap.push(Reverse((key(r), i)));
        }
    }
    w.set_meta(META_ENVELOPE_PAD, &pad.to_string());
    if kind == Kind::Assembly {
        w.set_meta("divergence", "kimura");
    }
    drop(streams);
    output.finish()?;
    Ok(written)
}

/// Build the merged file for `kind` from its family files. Returns the
/// number of records, or `None` for masks, which need no merged file.
pub fn build_index(assembly: &Assembly, kind: Kind) -> Result<Option<u64>> {
    build_index_with_fan_in(assembly, kind, MERGE_FAN_IN)
}

/// [`build_index`] merging at most `fan_in` files at once. More files than
/// that are merged in passes through temporary files.
pub fn build_index_with_fan_in(
    assembly: &Assembly,
    kind: Kind,
    fan_in: usize,
) -> Result<Option<u64>> {
    if kind == Kind::Masks {
        return Ok(None);
    }
    let mut level = assembly.group_files(kind)?;
    let tmp = tempfile::Builder::new()
        .prefix(".te_idx-merge-")
        .tempdir_in(&assembly.dir)?;
    let mut pass = 0;
    let fan_in = fan_in.max(2);
    while level.len() > fan_in {
        let mut next = Vec::new();
        for (i, chunk) in level.chunks(fan_in).enumerate() {
            let path = tmp.path().join(format!("pass{pass}-{i}.{EXTENSION}"));
            merge_once(chunk, &path, kind)?;
            next.push(path);
        }
        for old in level.iter().filter(|p| p.starts_with(tmp.path())) {
            fs::remove_file(old)?;
        }
        level = next;
        pass += 1;
    }
    merge_once(&level, &assembly.index_file(kind), kind).map(Some)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn consensus_reads_the_model_row_of_caf() {
        let mut c = Consensus::default();
        // model  A C G T - - A C   (positions 3..8)
        // query  A T G - A A A C
        c.add("AC/TG-T-+AA+AC", 3, 7, 6);
        assert_eq!(c.stretches(), vec![(3, &b"ACGTAC"[..])]);
        // A second hit that disagrees at position 4 and extends to 10.
        c.add("AGGTACGG", 3, 8, 8);
        assert_eq!(c.conflicts, 1);
        assert_eq!(c.stretches(), vec![(3, &b"ACGTACGG"[..])]);
        // A string that does not fit its spans changes nothing.
        c.add("ACGT", 20, 5, 4);
        assert_eq!(c.stretches().len(), 1);
    }
}
