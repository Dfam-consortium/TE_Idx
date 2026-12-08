//! End-to-end tests: build an assembly from the exports in `tests/test_exports`
//! and check every command against the exports themselves.

use bpaf_format::v1::Reader;
use bpaf_format::{SequenceSource, Strand};
use noodles::bgzf;
use serde_json::Value;
use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::sync::OnceLock;
use te_idx::store::{self, Assembly};
use te_idx::{
    all_annotations, bgzf_filter, idx_query, json_query, prepare_assembly,
    read_family_assembly_annotations, ASSEMBLY_DIR, BENCHMARK_DIR, MASKS_DIR, MOD_LEN_DIR,
    SEQUENCE_DIR,
};
use tempfile::TempDir;

const ASSEMBLY: &str = "test_ex";
const MIR: &str = "DF000000001";

fn export_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/test_exports")
}

/// The assembly, prepared once for all tests.
fn data_dir() -> &'static Path {
    static DIR: OnceLock<TempDir> = OnceLock::new();
    DIR.get_or_init(|| {
        let dir = TempDir::new().expect("temporary directory");
        prepare_assembly(ASSEMBLY, dir.path(), &export_dir()).expect("prepare-assembly");
        dir
    })
    .path()
}

/// The rows of an export, each as its trimmed columns.
fn export_rows(suffix: &str) -> Vec<Vec<String>> {
    let path = export_dir()
        .join(ASSEMBLY)
        .join(format!("{ASSEMBLY}{suffix}"));
    BufReader::new(File::open(path).expect("export"))
        .lines()
        .map(|l| l.expect("line"))
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .map(|l| l.split('\t').map(|f| f.trim().to_string()).collect())
        .collect()
}

fn full_region() -> &'static [Vec<String>] {
    static ROWS: OnceLock<Vec<Vec<String>>> = OnceLock::new();
    ROWS.get_or_init(|| export_rows("-byacc-full_region.tsv"))
}

/// The lines of a BGZF file, which may hold several streams end to end.
fn bgzf_lines(path: &Path) -> Vec<String> {
    bgzf::Reader::new(File::open(path).expect("output file"))
        .lines()
        .map(|l| l.expect("line"))
        .collect()
}

fn sorted(mut v: Vec<String>) -> Vec<String> {
    v.sort();
    v
}

fn pick(row: &[String], columns: &[usize]) -> String {
    let fields: Vec<&str> = columns.iter().map(|&c| row[c].as_str()).collect();
    fields.join("\t")
}

/// What `idx-query` should print for a full-region or benchmark export row.
fn te_json(row: &[String]) -> BTreeMap<String, String> {
    [
        ("sequence", 0),
        ("accession", 1),
        ("bit_score", 3),
        ("e_value", 4),
        ("model_start", 6),
        ("model_end", 7),
        ("strand", 8),
        ("ali_start", 9),
        ("ali_end", 10),
        ("seq_start", 11),
        ("seq_end", 12),
    ]
    .into_iter()
    .map(|(k, c)| (k.to_string(), row[c].clone()))
    .collect()
}

fn mask_json(row: &[String]) -> BTreeMap<String, String> {
    [
        "seq_acc",
        "seq_start",
        "seq_end",
        "repeat_str",
        "repeat_length",
    ]
    .into_iter()
    .zip(row)
    .map(|(k, v)| (k.to_string(), v.clone()))
    .collect()
}

/// Rows whose span (columns `lo`, `hi`, in either order) begins before `end`
/// and ends after `start`.
fn overlapping<'a>(
    rows: &'a [Vec<String>],
    chrom: &str,
    (lo, hi): (usize, usize),
    start: i64,
    end: i64,
) -> impl Iterator<Item = &'a Vec<String>> {
    let chrom = chrom.to_string();
    rows.iter().filter(move |r| {
        let (a, b): (i64, i64) = (r[lo].parse().unwrap(), r[hi].parse().unwrap());
        r[0] == chrom && a.min(b) < end && a.max(b) > start
    })
}

fn query(
    data_type: &str,
    chrom: &str,
    start: u64,
    end: u64,
    family: Option<&str>,
    nrph: bool,
) -> Vec<BTreeMap<String, String>> {
    let json = idx_query(
        ASSEMBLY,
        data_type,
        chrom,
        start,
        end,
        family,
        nrph,
        data_dir(),
    )
    .expect("idx-query");
    let rows: Vec<BTreeMap<String, Value>> = serde_json::from_str(&json).expect("JSON array");
    let mut rows: Vec<BTreeMap<String, String>> = rows
        .into_iter()
        .map(|row| {
            row.into_iter()
                .map(|(k, v)| (k, v.as_str().expect("values are strings").to_string()))
                .collect()
        })
        .collect();
    rows.sort();
    rows
}

const WINDOWS: [(&str, u64, u64); 9] = [
    ("chr10", 10_000, 100_000),
    ("chr10", 88_000_000, 89_000_000),
    // A minus-strand hit at 88669996-88670215 that crosses a multiple of 16384.
    ("chr10", 88_670_000, 88_670_100),
    ("chr10", 1, 133_797_422),
    ("chr11", 5_000_000, 5_200_000),
    ("chr1", 30_000, 31_000),
    ("chr1", 1, 300_000_000),
    ("chr14_GL000009v2_random", 0, 300_000),
    ("no_such_sequence", 1, 1_000_000),
];

#[test]
fn prepare_assembly_builds_every_file() {
    let a = Assembly::existing(data_dir(), ASSEMBLY).unwrap();
    assert!(a.group_file(te_idx::hit::Kind::Assembly, MIR).is_file());
    assert_eq!(a.group_files(te_idx::hit::Kind::Assembly).unwrap().len(), 1);
    assert_eq!(
        a.group_files(te_idx::hit::Kind::Benchmark).unwrap().len(),
        4
    );
    assert_eq!(a.group_files(te_idx::hit::Kind::Masks).unwrap().len(), 19);
    assert!(a.index_file(te_idx::hit::Kind::Assembly).is_file());
    assert!(a.index_file(te_idx::hit::Kind::Benchmark).is_file());
    assert!(a.json_file(MOD_LEN_DIR).is_file());
    assert!(a.json_file(SEQUENCE_DIR).is_file());
    // Nothing temporary is left behind.
    let stray: Vec<_> = fs::read_dir(&a.dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|n| n.starts_with('.') || n.ends_with(".tmp"))
        .collect();
    assert!(stray.is_empty(), "{stray:?}");
}

#[test]
fn prepare_assembly_leaves_a_prepared_assembly_alone() {
    let a = Assembly::existing(data_dir(), ASSEMBLY).unwrap();
    let file = a.index_file(te_idx::hit::Kind::Assembly);
    let before = fs::metadata(&file).unwrap().modified().unwrap();
    prepare_assembly(ASSEMBLY, data_dir(), &export_dir()).unwrap();
    assert_eq!(fs::metadata(&file).unwrap().modified().unwrap(), before);
}

#[test]
fn idx_query_returns_the_rows_whose_envelope_overlaps() {
    let rows = full_region();
    let mut total = 0;
    for (chrom, start, end) in WINDOWS {
        let hits = || overlapping(rows, chrom, (11, 12), start as i64, end as i64);
        let mut all: Vec<_> = hits().map(|r| te_json(r)).collect();
        all.sort();
        let mut nrph: Vec<_> = hits()
            .filter(|r| r[16] == "1")
            .map(|r| te_json(r))
            .collect();
        nrph.sort();
        total += all.len();
        assert_eq!(query(ASSEMBLY_DIR, chrom, start, end, None, false), all);
        assert_eq!(query(ASSEMBLY_DIR, chrom, start, end, None, true), nrph);
        // Asking for the family reads the family's own file.
        assert_eq!(
            query(ASSEMBLY_DIR, chrom, start, end, Some(MIR), false),
            all
        );
        assert_eq!(
            query(ASSEMBLY_DIR, chrom, start, end, Some(MIR), true),
            nrph
        );
        assert!(query(ASSEMBLY_DIR, chrom, start, end, Some("DF000000002"), false).is_empty());
    }
    assert!(total > 25_000);
    assert_eq!(
        query(ASSEMBLY_DIR, "chr10", 10_000, 100_000, None, false).len(),
        4
    );
    assert_eq!(
        query(ASSEMBLY_DIR, "chr10", 88_670_000, 88_670_100, None, false).len(),
        1
    );
}

#[test]
fn idx_query_prints_an_empty_array_for_no_hits() {
    let json = idx_query(
        ASSEMBLY,
        ASSEMBLY_DIR,
        "chr10",
        1,
        2,
        None,
        false,
        data_dir(),
    )
    .unwrap();
    assert_eq!(json, "[]");
}

#[test]
fn idx_query_searches_benchmark_hits_merged_from_several_families() {
    let rows = export_rows("-byacc-bench_region.tsv");
    let families: std::collections::BTreeSet<&str> = rows.iter().map(|r| r[1].as_str()).collect();
    assert_eq!(families.len(), 4);
    let chroms: std::collections::BTreeSet<&str> = rows.iter().map(|r| r[0].as_str()).collect();
    assert_eq!(chroms.len(), 5);
    let mut whole = 0;
    for chrom in &chroms {
        for (start, end) in [
            (1, 700_000_000),
            (300_000_000, 350_000_000),
            (344_716_300, 344_716_301),
        ] {
            let hits = || overlapping(&rows, chrom, (11, 12), start as i64, end as i64);
            let mut expected: Vec<_> = hits().map(|r| te_json(r)).collect();
            expected.sort();
            if start == 1 {
                whole += expected.len();
            }
            assert_eq!(
                query(BENCHMARK_DIR, chrom, start, end, None, false),
                expected
            );
            for family in &families {
                let mut expected: Vec<_> = hits()
                    .filter(|r| r[1] == *family)
                    .map(|r| te_json(r))
                    .collect();
                expected.sort();
                assert_eq!(
                    query(BENCHMARK_DIR, chrom, start, end, Some(family), false),
                    expected
                );
            }
        }
    }
    assert_eq!(whole, 712);
    // The single-base window lies inside one hit's envelope.
    assert_eq!(
        query(
            BENCHMARK_DIR,
            "artificial_sequence_1",
            344_716_300,
            344_716_301,
            None,
            false
        )
        .len(),
        1
    );
}

#[test]
fn idx_query_returns_tandem_repeats() {
    let rows = export_rows("-mask.tsv");
    let mut total = 0;
    for (chrom, start, end) in WINDOWS {
        let mut expected: Vec<_> = overlapping(&rows, chrom, (1, 2), start as i64, end as i64)
            .map(|r| mask_json(r))
            .collect();
        expected.sort();
        total += expected.len();
        assert_eq!(query(MASKS_DIR, chrom, start, end, None, false), expected);
    }
    assert!(total > 1_000);
    // A repeat whose stated period is not its unit's length.
    assert!(rows.iter().any(|r| r[3].len().to_string() != r[4]));
}

#[test]
fn merging_in_passes_gives_the_same_index() {
    let a = Assembly::existing(data_dir(), ASSEMBLY).unwrap();
    let kind = te_idx::hit::Kind::Benchmark;
    let records = |path: &Path| -> Vec<bpaf_format::Record> {
        let reader = Reader::open(path).unwrap();
        let records: Vec<_> = reader.records().map(|r| r.unwrap()).collect();
        records
    };
    let single = records(&a.index_file(kind));

    let copy = TempDir::new().unwrap();
    let b = Assembly::new(copy.path(), ASSEMBLY);
    fs::create_dir_all(b.kind_dir(kind)).unwrap();
    for file in a.group_files(kind).unwrap() {
        fs::copy(&file, b.kind_dir(kind).join(file.file_name().unwrap())).unwrap();
    }
    let n = store::build_index_with_fan_in(&b, kind, 2).unwrap();
    assert_eq!(n, Some(712));
    assert_eq!(records(&b.index_file(kind)), single);
    assert_eq!(
        fs::read_dir(&b.dir).unwrap().count(),
        2,
        "temporary files remain"
    );
}

#[test]
fn family_download_matches_the_export() {
    let out = TempDir::new().unwrap();
    let download = [0, 1, 2, 3, 4, 6, 7, usize::MAX, 8, 9, 10, 11, 12, 13];
    let line = |row: &Vec<String>| {
        let fields: Vec<&str> = download
            .iter()
            .map(|&c| {
                if c == usize::MAX {
                    "262"
                } else {
                    row[c].as_str()
                }
            })
            .collect();
        fields.join("\t")
    };
    for (nrph, count) in [(false, 195_255), (true, 195_023)] {
        let path = out.path().join(format!("nrph-{nrph}.tsv.gz"));
        read_family_assembly_annotations(MIR, ASSEMBLY, nrph, path.to_str(), data_dir()).unwrap();
        let mut lines = bgzf_lines(&path);
        assert_eq!(lines.remove(0), "#sequence name\tmodel accession\tmodel name\tbit score\te-value\thmm start\thmm end\thmm length\tstrand\talignment start\talignment end\tenvelope start\tenvelope end\tsequence length");
        assert_eq!(lines.len(), count);
        let expected: Vec<String> = full_region()
            .iter()
            .filter(|r| !nrph || r[16] == "1")
            .map(line)
            .collect();
        assert_eq!(sorted(lines), sorted(expected));
    }
}

#[test]
fn bgzf_filter_selects_on_a_stored_column() {
    let out = TempDir::new().unwrap();
    // Stored column order, as in the README.
    let stored = [0, 11, 12, 1, 3, 8, 5, 9, 10, 6, 7, 4, 16, 15, 2, 13, 14];
    let filter_line = |row: &Vec<String>| pick(row, &stored[..16]);
    let run = |name: &str, position: usize, term: Option<&str>| {
        let path = out.path().join(name);
        bgzf_filter(
            ASSEMBLY,
            ASSEMBLY_DIR,
            MIR,
            position,
            term,
            path.to_str(),
            false,
            data_dir(),
        )
        .map(|()| bgzf_lines(&path))
    };

    // Column 7 is the bias.
    let mut lines = run("bias", 7, Some("14.7")).unwrap();
    assert!(lines
        .remove(0)
        .starts_with("#seq_id\tseq_start\tseq_end\tfamily_accession"));
    let expected: Vec<String> = full_region()
        .iter()
        .filter(|r| r[5] == "14.7")
        .map(filter_line)
        .collect();
    assert_eq!(expected.len(), 302);
    assert_eq!(sorted(lines), sorted(expected));

    // Column 17 is the CIGAR, rebuilt from the stored gap list. Every row's
    // CIGAR must come back as the export wrote it, on either strand.
    for row in full_region().iter().step_by(9_973) {
        let lines = run("cigar", 17, Some(&row[14])).unwrap();
        fs::remove_file(out.path().join("cigar")).unwrap();
        assert!(lines.contains(&filter_line(row)), "{}", row[14]);
    }

    // Column 18 was the CAF string, which is no longer stored.
    let err = run("caf", 18, Some("x")).unwrap_err();
    assert!(err.to_string().contains("CAF"), "{err}");
}

#[test]
fn bgzf_filter_download_format_for_one_bias() {
    let out = TempDir::new().unwrap();
    let path = out.path().join("out");
    bgzf_filter(
        ASSEMBLY,
        ASSEMBLY_DIR,
        MIR,
        7,
        Some("14.7"),
        path.to_str(),
        true,
        data_dir(),
    )
    .unwrap();
    let lines = bgzf_lines(&path);
    assert_eq!(lines.len(), 303);
    assert!(lines.contains(&"chr10\tDF000000001\tMIR\t104.0\t1.3e-26\t55\t262\t262\t-\t77348007\t77347809\t77348025\t77347809\t133797422".to_string()));
}

#[test]
fn bgzf_filter_lists_one_sequence_of_tandem_repeats() {
    let out = TempDir::new().unwrap();
    let path = out.path().join("out");
    bgzf_filter(
        ASSEMBLY,
        MASKS_DIR,
        "chr1",
        4,
        Some("TC"),
        path.to_str(),
        false,
        data_dir(),
    )
    .unwrap();
    let mut lines = bgzf_lines(&path);
    lines.remove(0);
    let expected: Vec<String> = export_rows("-mask.tsv")
        .iter()
        .filter(|r| r[0] == "chr1" && r[3] == "TC")
        .map(|r| r.join("\t"))
        .collect();
    assert_eq!(expected.len(), 150);
    assert_eq!(sorted(lines), sorted(expected));
}

#[test]
fn bgzf_filter_reports_a_missing_family() {
    let err = bgzf_filter(
        ASSEMBLY,
        ASSEMBLY_DIR,
        "DF999999999",
        1,
        None,
        None,
        false,
        data_dir(),
    )
    .unwrap_err();
    assert!(err.to_string().contains("Not Found"), "{err}");
}

#[test]
fn all_annotations_reproduces_the_export() {
    let out = TempDir::new().unwrap();
    let path = out.path().join("all");
    all_annotations(ASSEMBLY, path.to_str(), data_dir()).unwrap();
    let mut lines = bgzf_lines(&path);
    assert!(lines.remove(0).starts_with("#seq_id"));
    let stored = [0, 11, 12, 1, 3, 8, 5, 9, 10, 6, 7, 4, 16, 15, 2, 13];
    let expected: Vec<String> = full_region().iter().map(|r| pick(r, &stored)).collect();
    assert_eq!(sorted(lines), sorted(expected));
}

#[test]
fn json_query_looks_up_sequences_and_models() {
    let q =
        |data_type, key, target| json_query(ASSEMBLY, data_type, key, target, data_dir()).unwrap();
    assert_eq!(q(SEQUENCE_DIR, "chr1", Some("length")), "248956422");
    assert_eq!(q(SEQUENCE_DIR, "chr1", None), "1");
    assert_eq!(q(SEQUENCE_DIR, "bad", None), "-1");
    assert_eq!(q(SEQUENCE_DIR, "bad", Some("length")), "-1");
    assert_eq!(q(SEQUENCE_DIR, "chr1", Some("no_such_attribute")), "-1");
    assert_eq!(q(MOD_LEN_DIR, MIR, Some("length")), "262");
}

#[test]
fn family_file_is_a_bpaf_file_with_the_model_letters() {
    let a = Assembly::existing(data_dir(), ASSEMBLY).unwrap();
    let reader = Reader::open(a.group_file(te_idx::hit::Kind::Assembly, MIR)).unwrap();
    assert_eq!(reader.record_count(), 195_255);
    assert_eq!(store::meta(&reader, store::META_FAMILY_NAME), Some("MIR"));
    assert_eq!(
        reader.query_info("chr10").unwrap().length,
        Some(133_797_422)
    );
    // The model row of the first export row begins ATAGCATAGTGG at position 6.
    let model = reader.target_sequences().unwrap();
    assert_eq!(model.get(MIR, 6, 17, Strand::Plus).unwrap(), "ATAGCATAGTGG");
    // The hits cover the whole 262-position model.
    assert_eq!(model.get(MIR, 1, 262, Strand::Plus).unwrap().len(), 262);
}
