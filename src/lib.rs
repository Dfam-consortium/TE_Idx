//! TE_Idx: the annotation index behind the Dfam website.
//!
//! An assembly's family hits and tandem repeats are held in BPAF files
//! (`store` describes the layout, `codec` the records). The functions here
//! are the commands of the `te_idx` program.

pub mod codec;
pub mod hit;
pub mod numfmt;
pub mod store;

use anyhow::{anyhow, bail, Context, Result};
use bpaf_format::v1::Reader;
use bpaf_format::Record;
use hit::{Hit, Kind};
use noodles::bgzf;
use serde_json::Value;
use std::fs::{self, OpenOptions};
use std::io::{self, Write};
use std::num::NonZeroUsize;
use std::path::Path;
use store::Assembly;

pub const DATA_DIR: &str = "/usr/local/Dfam-warehouse/releases/annotations";
pub const EXPORT_DIR: &str = "/usr/local/Dfam-warehouse/releases/annotations_exports";

pub const ASSEMBLY_DIR: &str = "assembly_alignments";
pub const BENCHMARK_DIR: &str = "benchmark_alignments";
pub const MASKS_DIR: &str = "masks";
pub const MOD_LEN_DIR: &str = store::MODEL_LENGTHS;
pub const SEQUENCE_DIR: &str = store::SEQUENCES;
pub const INDEX_DATA_TYPES: [&str; 3] = [ASSEMBLY_DIR, BENCHMARK_DIR, MASKS_DIR];
pub const JSON_DATA_TYPES: [&str; 2] = store::JSON_TYPES;

const DOWNLOAD_HEADER: &str = "#sequence name\tmodel accession\tmodel name\tbit score\te-value\thmm start\thmm end\thmm length\tstrand\talignment start\talignment end\tenvelope start\tenvelope end\tsequence length";
const FILTER_HEADER: &str = "#seq_id\tseq_start\tseq_end\tfamily_accession\thit_bit_score\tstrand\tbias\tali_start\tali_end\tmodel_start\tmodel_end\thit_evalue_score\tnrph_hit\tdivergence\t*family_name\tseq_len\t*cigar\t*caf";
/// The stored column of the NRPH flag, as `bgzf-filter --position` counts.
const NRPH_COLUMN: usize = 13;
const COMPRESSION_THREADS: NonZeroUsize = NonZeroUsize::new(5).unwrap();

/// Rebuilds rows from the records of one file.
struct Decoder<'a> {
    kind: Kind,
    reader: &'a Reader,
    family_name: &'a str,
}

impl<'a> Decoder<'a> {
    fn new(kind: Kind, reader: &'a Reader) -> Decoder<'a> {
        Decoder {
            kind,
            reader,
            family_name: store::meta(reader, store::META_FAMILY_NAME).unwrap_or(""),
        }
    }

    fn hit(&self, r: &Record) -> Hit {
        if self.kind == Kind::Masks {
            return Hit::Mask(codec::decode_mask(r));
        }
        let seq_len = self.reader.query_info(&r.query_id).and_then(|q| q.length);
        Hit::Te(codec::decode_te(r, seq_len, self.family_name))
    }

    /// The span a region query tests: the envelope of a family hit, the
    /// interval of a tandem repeat.
    fn span(&self, r: &Record) -> (i64, i64) {
        if self.kind == Kind::Masks {
            codec::mask_interval(r)
        } else {
            codec::envelope(r)
        }
    }
}

/// The accession without its version (`DF000000001.4` is `DF000000001`).
fn unversioned(accession: &str) -> &str {
    accession.split('.').next().unwrap_or(accession)
}

/// `idx-query`: the rows of `chrom` that overlap `start..end`, as a JSON
/// array. A row overlaps when its span begins before `end` and ends after
/// `start`, the test this command has always applied.
#[allow(clippy::too_many_arguments)]
pub fn idx_query(
    assembly: &str,
    data_type: &str,
    chrom: &str,
    start: u64,
    end: u64,
    family: Option<&str>,
    nrph: bool,
    data_dir: &Path,
) -> Result<String> {
    let kind = Kind::from_dir(data_type)?;
    let assembly = Assembly::existing(data_dir, assembly)?;

    // One family's file answers a query for that family; a sequence's file
    // answers a query for tandem repeats; anything else needs the merged file.
    let family_file = family
        .filter(|_| kind != Kind::Masks)
        .map(|f| assembly.group_file(kind, f))
        .filter(|p| p.is_file());
    let path = match (kind, family_file) {
        (Kind::Masks, _) => {
            if !assembly.kind_dir(kind).is_dir() {
                bail!(
                    "Assembly \"{}\" Is Not Indexed For {data_type}",
                    assembly.dir.display()
                );
            }
            assembly.group_file(kind, chrom)
        }
        (_, Some(path)) => path,
        (_, None) => {
            let index = assembly.index_file(kind);
            if !index.is_file() {
                bail!(
                    "Assembly \"{}\" Is Not Indexed For {data_type}",
                    assembly.dir.display()
                );
            }
            index
        }
    };
    if !path.is_file() {
        return Ok("[]".to_string());
    }

    let reader = store::open(&path)?;
    if reader.record_count() == 0 {
        return Ok("[]".to_string());
    }
    let decoder = Decoder::new(kind, &reader);
    // Records are found by alignment span; the envelope may reach further.
    let pad = store::envelope_pad(&reader);
    let records = reader
        .overlapping(
            chrom,
            start.saturating_sub(pad).max(1),
            end.saturating_add(pad),
        )
        .with_context(|| format!("searching {}", path.display()))?;
    let (start, end) = (start as i64, end as i64);
    let rows: Vec<Value> = records
        .iter()
        .filter(|r| {
            let (lo, hi) = decoder.span(r);
            lo < end && hi > start
        })
        .filter(|r| family.is_none_or(|f| unversioned(&r.target_id) == f || r.target_id == f))
        .filter(|r| !nrph || codec::is_nrph(r))
        .map(|r| decoder.hit(r).to_json())
        .collect();
    Ok(serde_json::to_string(&rows)?)
}

/// `bgzf-filter`: print one family's rows (for masks, one sequence's),
/// optionally only those whose stored column `position` equals `term`.
/// Output is BGZF-compressed, to `outfile` (appended) or standard output.
#[allow(clippy::too_many_arguments)]
pub fn bgzf_filter(
    assembly: &str,
    data_type: &str,
    fam: &str,
    position: usize,
    term: Option<&str>,
    outfile: Option<&str>,
    dl_fmt: bool,
    data_dir: &Path,
) -> Result<()> {
    let kind = Kind::from_dir(data_type)?;
    let assembly_name = assembly;
    let assembly = Assembly::new(data_dir, assembly);
    if !assembly.kind_dir(kind).is_dir() {
        bail!(
            "Data \"{}\" Does Not Exist",
            assembly.kind_dir(kind).display()
        );
    }
    let path = assembly.group_file(kind, fam);
    if !path.is_file() {
        bail!(
            "Family {fam} Not Found In Assembly {}",
            assembly.kind_dir(kind).display()
        );
    }
    if position == 0 {
        bail!("--position counts from 1");
    }
    let model_len = if dl_fmt {
        json_query(assembly_name, MOD_LEN_DIR, fam, Some("length"), data_dir)?
    } else {
        "0".to_string()
    };

    let reader = store::open(&path)?;
    let decoder = Decoder::new(kind, &reader);
    let sink: Box<dyn Write + Send> = match outfile {
        Some(outfile) => Box::new(
            OpenOptions::new()
                .create(true)
                .append(true)
                .open(outfile)
                .with_context(|| format!("opening {outfile}"))?,
        ),
        None => Box::new(io::stdout()),
    };
    let mut out = bgzf::MultithreadedWriter::with_worker_count(COMPRESSION_THREADS, sink);
    writeln!(
        out,
        "{}",
        if dl_fmt {
            DOWNLOAD_HEADER
        } else {
            FILTER_HEADER
        }
    )?;

    let nrph_only = kind == Kind::Assembly && position == NRPH_COLUMN && term == Some("1");
    let mut line = String::new();
    for record in reader.records() {
        let record = record?;
        if nrph_only && !codec::is_nrph(&record) {
            continue;
        }
        let hit = decoder.hit(&record);
        if let (Some(term), false) = (term, nrph_only) {
            let columns = hit.stored_columns(kind);
            match columns.get(position - 1) {
                Some(value) if *value == term => {}
                Some(_) => continue,
                None => bail!(
                    "--position {position} is past the {} stored columns of {data_type} \
                     (the CAF column is no longer stored)",
                    columns.len()
                ),
            }
        }
        let columns = if dl_fmt {
            hit.download_columns(&model_len)
        } else {
            hit.filter_columns(kind)
        };
        line.clear();
        for (i, column) in columns.iter().enumerate() {
            if i > 0 {
                line.push('\t');
            }
            line.push_str(column);
        }
        line.push('\n');
        out.write_all(line.as_bytes())?;
    }
    out.finish().map_err(|e| anyhow!("writing output: {e}"))?;
    Ok(())
}

/// `read-family-assembly-annotations`: one family's hits on the assembly in
/// the Dfam.org download format, all of them or the non-redundant ones.
pub fn read_family_assembly_annotations(
    id: &str,
    assembly: &str,
    nrph: bool,
    outfile: Option<&str>,
    data_dir: &Path,
) -> Result<()> {
    Assembly::existing(data_dir, assembly)?;
    bgzf_filter(
        assembly,
        ASSEMBLY_DIR,
        id,
        NRPH_COLUMN,
        nrph.then_some("1"),
        outfile,
        true,
        data_dir,
    )
}

/// `all-annotations`: every family's hits on the assembly in the filter
/// format, one compressed stream (with its header) per family.
pub fn all_annotations(assembly: &str, outfile: Option<&str>, data_dir: &Path) -> Result<()> {
    let a = Assembly::existing(data_dir, assembly)?;
    for path in a.group_files(Kind::Assembly)? {
        let family = path
            .file_stem()
            .and_then(|s| s.to_str())
            .unwrap_or_default();
        bgzf_filter(
            assembly,
            ASSEMBLY_DIR,
            family,
            1,
            None,
            outfile,
            false,
            data_dir,
        )?;
    }
    Ok(())
}

/// `json-query`: look `key` up in one of the assembly's JSON files. With a
/// `target`, the value of that attribute; without, `1` if the key is there.
/// `-1` when there is nothing to return.
pub fn json_query(
    assembly: &str,
    data_type: &str,
    key: &str,
    target: Option<&str>,
    data_dir: &Path,
) -> Result<String> {
    let path = Assembly::new(data_dir, assembly).json_file(data_type);
    let text =
        fs::read_to_string(&path).with_context(|| format!("{} Not Found", path.display()))?;
    let json: Value =
        serde_json::from_str(&text).with_context(|| format!("{} is not JSON", path.display()))?;
    let entry = json.get("data").and_then(|data| data.get(key));
    let found = match (entry, target) {
        (Some(entry), Some(target)) => entry.get(target).map(|v| match v {
            Value::String(s) => s.clone(),
            other => other.to_string().replace('"', ""),
        }),
        (Some(_), None) => Some("1".to_string()),
        (None, _) => None,
    };
    Ok(found.unwrap_or_else(|| "-1".to_string()))
}

/// `prep-beds`: split an export into one file per family (per sequence for
/// masks). The name is from when these were BED files.
pub fn prep_beds(assembly: &str, in_tsv: &str, data_type: &str, data_dir: &Path) -> Result<()> {
    let kind = Kind::from_dir(data_type)?;
    let assembly = Assembly::new(data_dir, assembly);
    let stats = store::load_export(Path::new(in_tsv), kind, &assembly)?;
    println!(
        "   {} rows in {} files ({} without a usable CIGAR, {} conflicting model letters)",
        stats.rows, stats.groups, stats.placeholders, stats.model_conflicts
    );
    Ok(())
}

/// `build-idx`: merge the family files of a kind into the file that answers
/// region queries across families.
pub fn build_idx(assembly: &str, data_type: &str, data_dir: &Path) -> Result<()> {
    let kind = Kind::from_dir(data_type)?;
    let assembly = Assembly::existing(data_dir, assembly)?;
    if !assembly.kind_dir(kind).is_dir() {
        bail!(
            "Data \"{}\" Does Not Exist",
            assembly.kind_dir(kind).display()
        );
    }
    match store::build_index(&assembly, kind)? {
        Some(n) => println!(
            "   Indexed {n} records in {}",
            assembly.index_file(kind).display()
        ),
        None => println!("   {data_type} files are searched directly; no index is built"),
    }
    Ok(())
}

/// `prepare-assembly`: build whatever the assembly lacks from its exports.
/// A kind is built when its export exists and its directory is missing or
/// empty.
pub fn prepare_assembly(assembly: &str, data_dir: &Path, export_dir: &Path) -> Result<()> {
    for dir in [data_dir, export_dir] {
        if !dir.is_dir() {
            bail!("{} Not Found", dir.display());
        }
    }
    let exports = export_dir.join(assembly);
    if !exports.is_dir() {
        bail!("Assembly Export Not Found - {}", exports.display());
    }
    let target = Assembly::new(data_dir, assembly);
    if !target.dir.is_dir() {
        println!(
            "Target Assembly Directory Not Found, Creating {},",
            target.dir.display()
        );
        fs::create_dir_all(&target.dir)?;
    }
    let is_empty =
        |dir: &Path| -> Result<bool> { Ok(!dir.is_dir() || fs::read_dir(dir)?.next().is_none()) };

    for kind in Kind::ALL {
        let source = exports.join(format!("{assembly}{}", kind.export_suffix()));
        let needed = source.is_file() && is_empty(&target.kind_dir(kind))?;
        println!("\tQueued {}: {needed}", kind.dir());
        if !needed {
            continue;
        }
        println!("Preparing {}: ", kind.dir());
        let source = source.to_str().context("export path is not UTF-8")?;
        prep_beds(assembly, source, kind.dir(), data_dir)?;
        println!("   Indexing {}", kind.dir());
        build_idx(assembly, kind.dir(), data_dir)?;
        println!("   {} Prep Complete", kind.dir());
    }
    for json_type in JSON_DATA_TYPES {
        let source = exports.join(format!("{assembly}-{json_type}.json"));
        let dest = target.json_file(json_type);
        let dir = dest.parent().expect("a JSON file has a directory");
        let needed = source.is_file() && is_empty(dir)?;
        println!("\tQueued {json_type}: {needed}");
        if needed {
            fs::create_dir_all(dir)?;
            fs::copy(&source, &dest).with_context(|| format!("copying {}", source.display()))?;
            println!("   {json_type} Prep Complete");
        }
    }
    Ok(())
}

/// `meta-data`: print what the assembly holds.
pub fn assembly_data(
    assembly: &str,
    data_dir: &Path,
    summary: bool,
    annotations: bool,
    benchmarks: bool,
    masks: bool,
    chromosomes: bool,
) -> Result<()> {
    let a = Assembly::existing(data_dir, assembly)?;
    let names = |kind| -> Result<Vec<String>> {
        Ok(a.group_files(kind)?
            .iter()
            .filter_map(|p| p.file_name().map(|n| n.to_string_lossy().into_owned()))
            .collect())
    };
    let (annotation_files, benchmark_files, mask_files) = (
        names(Kind::Assembly)?,
        names(Kind::Benchmark)?,
        names(Kind::Masks)?,
    );
    let path = a.json_file(SEQUENCE_DIR);
    let text =
        fs::read_to_string(&path).with_context(|| format!("{} Not Found", path.display()))?;
    let json: Value =
        serde_json::from_str(&text).with_context(|| format!("{} is not JSON", path.display()))?;
    let sequences: Vec<&String> = json
        .get("data")
        .and_then(Value::as_object)
        .map(|data| data.keys().collect())
        .unwrap_or_default();

    println!("Assembly: {}", a.dir.display());
    if summary {
        println!("Annotation Files Count: {}", annotation_files.len());
        println!("Benchark Files Count: {}", benchmark_files.len());
        println!("Simple Repeat Files Count: {}", mask_files.len());
        println!("Chromosomes Count: {}", sequences.len());
        println!();
    }
    let list = |show: bool, title: &str, items: &[String]| {
        if show {
            println!("{title}");
            items.iter().for_each(|item| println!("{item}"));
            println!();
        }
    };
    list(annotations, "Annotation Files:", &annotation_files);
    list(benchmarks, "Benchmark Files:", &benchmark_files);
    list(masks, "Mask Files:", &mask_files);
    if chromosomes {
        println!("Sequence Names:");
        sequences.iter().for_each(|name| println!("{name}"));
        println!();
    }
    Ok(())
}
