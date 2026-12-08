//! The rows TE_Idx serves, as text, and the formats it prints them in.
//!
//! Every field is kept as the text the export held, so what is printed is
//! what was loaded. `codec` turns these into BPAF records and back.

use anyhow::{bail, Result};
use serde_json::{json, Value};

/// The three kinds of annotation an assembly holds. The names are the
/// `--data-type` values and the directory names.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    /// Family hits on the assembly (`assembly_alignments`).
    Assembly,
    /// Family hits on the benchmark sequence (`benchmark_alignments`).
    Benchmark,
    /// Tandem repeats (`masks`).
    Masks,
}

impl Kind {
    pub const ALL: [Kind; 3] = [Kind::Assembly, Kind::Benchmark, Kind::Masks];

    pub fn dir(self) -> &'static str {
        match self {
            Kind::Assembly => "assembly_alignments",
            Kind::Benchmark => "benchmark_alignments",
            Kind::Masks => "masks",
        }
    }

    /// The end of the export file's name, after the assembly name.
    pub fn export_suffix(self) -> &'static str {
        match self {
            Kind::Assembly => "-byacc-full_region.tsv",
            Kind::Benchmark => "-byacc-bench_region.tsv",
            Kind::Masks => "-mask.tsv",
        }
    }

    pub fn from_dir(name: &str) -> Result<Kind> {
        match Kind::ALL.into_iter().find(|k| k.dir() == name) {
            Some(k) => Ok(k),
            None => bail!("unknown data type \"{name}\""),
        }
    }
}

/// One family hit: a row of the full-region or benchmark export.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct TeHit {
    pub seq: String,
    pub acc: String,
    pub family_name: String,
    pub bits: String,
    pub evalue: String,
    pub bias: String,
    pub model_start: String,
    pub model_end: String,
    pub strand: String,
    /// Alignment start and end on the sequence, in strand order.
    pub ali_start: String,
    pub ali_end: String,
    /// Envelope start and end on the sequence, in strand order.
    pub seq_start: String,
    pub seq_end: String,
    pub seq_len: String,
    pub cigar: String,
    /// Kimura divergence. Empty for benchmark hits.
    pub div: String,
    /// `1` for a non-redundant hit. Empty for benchmark hits.
    pub nrph: String,
}

/// One tandem repeat: a row of the mask export.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct MaskHit {
    pub seq: String,
    pub seq_start: String,
    pub seq_end: String,
    pub repeat_str: String,
    pub repeat_length: String,
}

/// A row of any kind.
#[allow(clippy::large_enum_variant)] // rows are short-lived, one at a time
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Hit {
    Te(TeHit),
    Mask(MaskHit),
}

/// Column `i` of an export row, without surrounding white space.
fn col<'a>(fields: &[&'a str], i: usize) -> &'a str {
    fields.get(i).map_or("", |f| f.trim())
}

impl TeHit {
    /// Read a row of the export. The second value is the CAF column, which
    /// only full-region rows have.
    pub fn from_export<'a>(fields: &[&'a str], kind: Kind) -> Result<(TeHit, &'a str)> {
        if fields.len() < 14 {
            bail!("expected at least 14 columns, found {}", fields.len());
        }
        let c = |i| col(fields, i).to_string();
        let full = kind == Kind::Assembly;
        let hit = TeHit {
            seq: c(0),
            acc: c(1),
            family_name: c(2),
            bits: c(3),
            evalue: c(4),
            bias: c(5),
            model_start: c(6),
            model_end: c(7),
            strand: c(8),
            ali_start: c(9),
            ali_end: c(10),
            seq_start: c(11),
            seq_end: c(12),
            seq_len: c(13),
            cigar: c(14),
            div: if full { c(15) } else { String::new() },
            nrph: if full { c(16) } else { String::new() },
        };
        Ok((hit, if full { col(fields, 17) } else { "" }))
    }

    fn to_json(&self) -> Value {
        json!({
            "sequence": self.seq,
            "accession": self.acc,
            "bit_score": self.bits,
            "e_value": self.evalue,
            "seq_start": self.seq_start,
            "seq_end": self.seq_end,
            "strand": self.strand,
            "ali_start": self.ali_start,
            "ali_end": self.ali_end,
            "model_start": self.model_start,
            "model_end": self.model_end,
        })
    }

    /// The stored column order (README, "BED Files"), which `bgzf-filter
    /// --position` counts in. The CAF column that followed the CIGAR is no
    /// longer kept.
    fn stored_columns(&self, kind: Kind) -> Vec<&str> {
        let mut v = vec![
            self.seq.as_str(),
            &self.seq_start,
            &self.seq_end,
            &self.acc,
            &self.bits,
            &self.strand,
            &self.bias,
            &self.ali_start,
            &self.ali_end,
            &self.model_start,
            &self.model_end,
            &self.evalue,
        ];
        if kind == Kind::Assembly {
            v.extend([self.nrph.as_str(), &self.div]);
        }
        v.extend([self.family_name.as_str(), &self.seq_len, &self.cigar]);
        v
    }

    fn download_columns<'a>(&'a self, model_len: &'a str) -> Vec<&'a str> {
        vec![
            &self.seq,
            &self.acc,
            &self.family_name,
            &self.bits,
            &self.evalue,
            &self.model_start,
            &self.model_end,
            model_len,
            &self.strand,
            &self.ali_start,
            &self.ali_end,
            &self.seq_start,
            &self.seq_end,
            &self.seq_len,
        ]
    }
}

impl MaskHit {
    pub fn from_export(fields: &[&str]) -> Result<MaskHit> {
        if fields.len() < 5 {
            bail!("expected at least 5 columns, found {}", fields.len());
        }
        let c = |i| col(fields, i).to_string();
        Ok(MaskHit {
            seq: c(0),
            seq_start: c(1),
            seq_end: c(2),
            repeat_str: c(3),
            repeat_length: c(4),
        })
    }

    fn columns(&self) -> Vec<&str> {
        vec![
            &self.seq,
            &self.seq_start,
            &self.seq_end,
            &self.repeat_str,
            &self.repeat_length,
        ]
    }
}

impl Hit {
    /// The object `idx-query` prints for this row. Values are strings, as
    /// they always were.
    pub fn to_json(&self) -> Value {
        match self {
            Hit::Te(h) => h.to_json(),
            Hit::Mask(m) => json!({
                "seq_acc": m.seq,
                "seq_start": m.seq_start,
                "seq_end": m.seq_end,
                "repeat_str": m.repeat_str,
                "repeat_length": m.repeat_length,
            }),
        }
    }

    /// The columns `bgzf-filter --position` counts in.
    pub fn stored_columns(&self, kind: Kind) -> Vec<&str> {
        match self {
            Hit::Te(h) => h.stored_columns(kind),
            Hit::Mask(m) => m.columns(),
        }
    }

    /// The columns of the filter format: the stored columns without the
    /// CIGAR.
    pub fn filter_columns(&self, kind: Kind) -> Vec<&str> {
        let mut v = self.stored_columns(kind);
        if matches!(self, Hit::Te(_)) {
            v.pop();
        }
        v
    }

    /// The columns of the Dfam.org download format.
    pub fn download_columns<'a>(&'a self, model_len: &'a str) -> Vec<&'a str> {
        match self {
            Hit::Te(h) => h.download_columns(model_len),
            Hit::Mask(m) => m.columns(),
        }
    }
}
