//! How a row is held in a BPAF record.
//!
//! A family hit:
//!
//! | Row                         | Record                                        |
//! |-----------------------------|-----------------------------------------------|
//! | sequence, alignment span    | query, `query_start..=query_end`              |
//! | strand                      | `orient_c`                                    |
//! | family, model span          | target, `target_start..=target_end`           |
//! | bit score, E-value          | `bit_score`, `evalue`                         |
//! | Kimura divergence           | `divergence`, in hundredths of a percent      |
//! | CIGAR                       | gap list                                      |
//! | envelope                    | tags `env_l`, `env_r`: how far it reaches past the alignment at each end |
//! | bias, NRPH                  | tags `bias`, `nrph`                           |
//!
//! A tandem repeat follows the BPAF tandem convention (spec appendix A): the
//! target is the repeat unit, a circular sequence one period long. The export
//! has no alignment for a repeat, so its gap list is a placeholder that says
//! the repeat is exact copies of the unit.
//!
//! Numbers are printed back in the export's own form (`numfmt`). A value
//! whose text is not in that form is also kept as a text tag (`*_txt`), and
//! the text wins when the row is rebuilt, so a row always comes back exactly
//! as it was loaded. The loader (`store`) checks that for every row.

use crate::hit::{Kind, MaskHit, TeHit};
use crate::numfmt::{fixed1, hundredths, parse_hundredths, py_float};
use anyhow::{anyhow, bail, Result};
use bpaf_format::{Cigar, Pair, Record, TagValue};

const ENV_L: &str = "env_l";
const ENV_R: &str = "env_r";
const BIAS: &str = "bias";
const NRPH: &str = "nrph";
/// The model span was given end first.
const MODEL_REV: &str = "model_rev";
/// The gap list is a placeholder: the export had no usable CIGAR.
const NO_ALN: &str = "no_aln";
/// A family name that differs from the one in the file's metadata.
const FAMILY_NAME: &str = "family_name";
const BITS_TXT: &str = "bits_txt";
const EVALUE_TXT: &str = "evalue_txt";
const BIAS_TXT: &str = "bias_txt";
const DIV_TXT: &str = "div_txt";
const NRPH_TXT: &str = "nrph_txt";
const CIGAR_TXT: &str = "cigar_txt";
const PERIOD_TXT: &str = "period_txt";

/// A row ready to be written: a record without its sequence names, which the
/// caller holds once for many rows.
#[derive(Debug, Clone)]
pub struct Encoded {
    pub start: u64,
    pub end: u64,
    target_start: u64,
    target_end: u64,
    minus: bool,
    circular: bool,
    bit_score: Option<f32>,
    evalue: Option<f64>,
    divergence: Option<u16>,
    cigar: Cigar,
    tags: Vec<(&'static str, TagValue)>,
}

impl Encoded {
    pub fn to_record(&self, query: &str, target: &str) -> Record {
        let mut r = Record::new(
            query,
            target,
            self.start,
            self.end,
            self.target_start,
            self.target_end,
            self.minus,
            self.cigar.clone(),
        );
        r.target_circular = self.circular;
        r.bit_score = self.bit_score;
        r.evalue = self.evalue;
        r.div_pm = self.divergence;
        r.tags = self
            .tags
            .iter()
            .map(|(name, value)| (name.to_string(), value.clone()))
            .collect();
        r
    }

    /// Bases spanned on the sequence and positions spanned on the target.
    pub fn spans(&self) -> (u64, u64) {
        (
            self.end - self.start + 1,
            self.target_end - self.target_start + 1,
        )
    }

    /// Whether the gap list stands in for an alignment the export lacked.
    pub fn is_placeholder(&self) -> bool {
        self.tags.iter().any(|(name, _)| *name == NO_ALN)
    }

    /// How far the envelope reaches past the alignment, at most.
    pub fn envelope_pad(&self) -> u64 {
        self.tags
            .iter()
            .filter(|(name, _)| *name == ENV_L || *name == ENV_R)
            .filter_map(|(_, v)| match v {
                TagValue::Int(i) => Some((*i).max(0) as u64),
                _ => None,
            })
            .max()
            .unwrap_or(0)
    }
}

fn int(s: &str, what: &str) -> Result<u64> {
    s.parse()
        .map_err(|_| anyhow!("{what} \"{s}\" is not a whole number"))
}

fn tag<'a>(r: &'a Record, name: &str) -> Option<&'a TagValue> {
    r.tags.iter().find(|(n, _)| n == name).map(|(_, v)| v)
}

fn tag_int(r: &Record, name: &str) -> Option<i64> {
    match tag(r, name) {
        Some(TagValue::Int(i)) => Some(*i),
        _ => None,
    }
}

fn tag_text<'a>(r: &'a Record, name: &str) -> Option<&'a str> {
    match tag(r, name) {
        Some(TagValue::Text(s)) => Some(s),
        _ => None,
    }
}

// --- CIGAR ------------------------------------------------------------

/// CIGAR text as `(length, op)` runs. Only `M`, `I` and `D` are understood.
fn parse_cigar(text: &str) -> Option<Vec<(u64, u8)>> {
    let mut ops = Vec::new();
    let mut n: Option<u64> = None;
    for b in text.bytes() {
        if b.is_ascii_digit() {
            n = Some(
                n.unwrap_or(0)
                    .checked_mul(10)?
                    .checked_add((b - b'0') as u64)?,
            );
        } else if matches!(b, b'M' | b'I' | b'D') {
            ops.push((n.take()?, b));
        } else {
            return None;
        }
    }
    (n.is_none() && !ops.is_empty()).then_some(ops)
}

/// The gap list for a CIGAR. The export writes a CIGAR in model order with
/// `I` for bases the sequence has and the model lacks; a gap list runs along
/// the forward strand of the sequence, so a minus-strand CIGAR is reversed.
fn cigar_to_gaps(mut ops: Vec<(u64, u8)>, minus: bool) -> Cigar {
    if minus {
        ops.reverse();
    }
    let mut cigar = Cigar::default();
    for (n, op) in ops {
        match (op, cigar.pairs.last_mut()) {
            (b'M', None) => cigar.match0 += n,
            (b'M', Some(last)) => last.match_after += n,
            (b'I', _) => cigar.pairs.push(Pair::new(-(n as i64), 0)),
            (_, _) => cigar.pairs.push(Pair::new(n as i64, 0)),
        }
    }
    cigar
}

fn gaps_to_cigar(cigar: &Cigar, minus: bool) -> String {
    let mut ops: Vec<(u64, char)> = Vec::with_capacity(cigar.pairs.len() * 2 + 1);
    if cigar.match0 > 0 {
        ops.push((cigar.match0, 'M'));
    }
    for p in &cigar.pairs {
        if p.indel != 0 {
            ops.push((p.indel.unsigned_abs(), if p.indel < 0 { 'I' } else { 'D' }));
        }
        if p.match_after > 0 {
            ops.push((p.match_after, 'M'));
        }
    }
    if minus {
        ops.reverse();
    }
    ops.iter().map(|(n, op)| format!("{n}{op}")).collect()
}

/// A gap list of the right size for a row with no usable alignment: one
/// ungapped run, then a single gap for the difference in length.
fn placeholder_gaps(query_len: u64, target_len: u64) -> Cigar {
    let mut cigar = Cigar::new(query_len.min(target_len), Vec::new());
    if query_len != target_len {
        cigar
            .pairs
            .push(Pair::new(target_len as i64 - query_len as i64, 0));
    }
    cigar
}

// --- family hits -------------------------------------------------------

pub fn encode_te(h: &TeHit, kind: Kind) -> Result<Encoded> {
    let minus = h.strand == "-";
    let (a1, a2) = (int(&h.ali_start, "ali_start")?, int(&h.ali_end, "ali_end")?);
    let (e1, e2) = (int(&h.seq_start, "seq_start")?, int(&h.seq_end, "seq_end")?);
    let (m1, m2) = (
        int(&h.model_start, "model_start")?,
        int(&h.model_end, "model_end")?,
    );
    let (start, end) = (a1.min(a2), a1.max(a2));
    let (target_start, target_end) = (m1.min(m2), m1.max(m2));
    let mut tags = vec![
        (ENV_L, TagValue::Int(start as i64 - e1.min(e2) as i64)),
        (ENV_R, TagValue::Int(e1.max(e2) as i64 - end as i64)),
    ];
    if m1 > m2 {
        tags.push((MODEL_REV, TagValue::Int(1)));
    }

    let bit_score = h.bits.parse::<f32>().ok();
    if bit_score.map(fixed1).as_deref() != Some(&h.bits) {
        tags.push((BITS_TXT, TagValue::Text(h.bits.clone())));
    }
    let evalue = h.evalue.parse::<f64>().ok();
    if evalue.map(py_float).as_deref() != Some(&h.evalue) {
        tags.push((EVALUE_TXT, TagValue::Text(h.evalue.clone())));
    }
    match h.bias.parse::<f32>() {
        Ok(v) if fixed1(v) == h.bias => tags.push((BIAS, TagValue::Float(v))),
        _ => tags.push((BIAS_TXT, TagValue::Text(h.bias.clone()))),
    }

    let mut divergence = None;
    if kind == Kind::Assembly {
        divergence = parse_hundredths(&h.div);
        if divergence.is_none() {
            tags.push((DIV_TXT, TagValue::Text(h.div.clone())));
        }
        match h.nrph.as_str() {
            "0" => tags.push((NRPH, TagValue::Int(0))),
            "1" => tags.push((NRPH, TagValue::Int(1))),
            _ => tags.push((NRPH_TXT, TagValue::Text(h.nrph.clone()))),
        }
    }

    let spans = (end - start + 1, target_end - target_start + 1);
    let cigar = parse_cigar(&h.cigar)
        .map(|ops| cigar_to_gaps(ops, minus))
        .filter(|c| c.ungapped_span_lengths() == spans);
    let cigar = match cigar {
        Some(c) => {
            if gaps_to_cigar(&c, minus) != h.cigar {
                tags.push((CIGAR_TXT, TagValue::Text(h.cigar.clone())));
            }
            c
        }
        None => {
            tags.push((NO_ALN, TagValue::Int(1)));
            if !h.cigar.is_empty() {
                tags.push((CIGAR_TXT, TagValue::Text(h.cigar.clone())));
            }
            placeholder_gaps(spans.0, spans.1)
        }
    };

    Ok(Encoded {
        start,
        end,
        target_start,
        target_end,
        minus,
        circular: false,
        bit_score,
        evalue,
        divergence,
        cigar,
        tags,
    })
}

/// The envelope of a family-hit record, low end first.
pub fn envelope(r: &Record) -> (i64, i64) {
    (
        r.query_start as i64 - tag_int(r, ENV_L).unwrap_or(0),
        r.query_end as i64 + tag_int(r, ENV_R).unwrap_or(0),
    )
}

/// Whether a family-hit record is a non-redundant hit.
pub fn is_nrph(r: &Record) -> bool {
    tag_int(r, NRPH) == Some(1) || tag_text(r, NRPH_TXT) == Some("1")
}

/// Rebuild a family hit. `seq_len` is the sequence's length from the file's
/// query table and `family_name` the name in the file's metadata; neither is
/// held per record.
pub fn decode_te(r: &Record, seq_len: Option<u64>, family_name: &str) -> TeHit {
    let ordered = |lo: i64, hi: i64, flip: bool| {
        if flip {
            (hi.to_string(), lo.to_string())
        } else {
            (lo.to_string(), hi.to_string())
        }
    };
    let minus = r.orient_c;
    let (ali_start, ali_end) = ordered(r.query_start as i64, r.query_end as i64, minus);
    let (env_lo, env_hi) = envelope(r);
    let (seq_start, seq_end) = ordered(env_lo, env_hi, minus);
    let (model_start, model_end) = ordered(
        r.target_start as i64,
        r.target_end as i64,
        tag_int(r, MODEL_REV) == Some(1),
    );
    let text = |name: &str, fallback: Option<String>| {
        tag_text(r, name)
            .map(str::to_string)
            .or(fallback)
            .unwrap_or_default()
    };
    let bias = match tag(r, BIAS) {
        Some(TagValue::Float(v)) => Some(fixed1(*v)),
        _ => None,
    };
    let cigar = match (&r.cigar, tag_int(r, NO_ALN)) {
        (Some(c), None) => Some(gaps_to_cigar(c, minus)),
        _ => None,
    };
    TeHit {
        seq: r.query_id.clone(),
        acc: r.target_id.clone(),
        family_name: text(FAMILY_NAME, Some(family_name.to_string())),
        bits: text(BITS_TXT, r.bit_score.map(fixed1)),
        evalue: text(EVALUE_TXT, r.evalue.map(py_float)),
        bias: text(BIAS_TXT, bias),
        model_start,
        model_end,
        strand: if minus { "-" } else { "+" }.to_string(),
        ali_start,
        ali_end,
        seq_start,
        seq_end,
        seq_len: seq_len.map(|n| n.to_string()).unwrap_or_default(),
        cigar: text(CIGAR_TXT, cigar),
        div: text(DIV_TXT, r.div_pm.map(hundredths)),
        nrph: text(NRPH_TXT, tag_int(r, NRPH).map(|v| v.to_string())),
    }
}

/// Mark a hit whose family name is not the one in its file's metadata.
pub fn set_family_name(e: &mut Encoded, name: &str) {
    e.tags.push((FAMILY_NAME, TagValue::Text(name.to_string())));
}

// --- tandem repeats ----------------------------------------------------

/// The period recorded for a repeat unit: the unit's own length.
pub fn unit_period(unit: &str) -> u64 {
    unit.len() as u64
}

/// A tandem repeat. The export gives a half-open interval counted from 0;
/// the record holds the same bases as `seq_start + 1 ..= seq_end`.
pub fn encode_mask(m: &MaskHit) -> Result<Encoded> {
    let (s, e) = (int(&m.seq_start, "seq_start")?, int(&m.seq_end, "seq_end")?);
    if e <= s {
        bail!("repeat at {}:{s}-{e} is empty", m.seq);
    }
    if m.repeat_str.is_empty() {
        bail!("repeat at {}:{s}-{e} has no unit", m.seq);
    }
    let len = e - s;
    let mut tags = Vec::new();
    if m.repeat_length != unit_period(&m.repeat_str).to_string() {
        tags.push((PERIOD_TXT, TagValue::Text(m.repeat_length.clone())));
    }
    Ok(Encoded {
        start: s + 1,
        end: e,
        target_start: 1,
        target_end: len,
        minus: false,
        circular: true,
        bit_score: None,
        evalue: None,
        divergence: None,
        cigar: Cigar::new(len, Vec::new()),
        tags,
    })
}

/// The interval of a tandem-repeat record as the export gave it.
pub fn mask_interval(r: &Record) -> (i64, i64) {
    (r.query_start as i64 - 1, r.query_end as i64)
}

pub fn decode_mask(r: &Record) -> MaskHit {
    let (s, e) = mask_interval(r);
    MaskHit {
        seq: r.query_id.clone(),
        seq_start: s.to_string(),
        seq_end: e.to_string(),
        repeat_str: r.target_id.clone(),
        repeat_length: tag_text(r, PERIOD_TXT)
            .map(str::to_string)
            .unwrap_or_else(|| unit_period(&r.target_id).to_string()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn te() -> TeHit {
        TeHit {
            seq: "chr10".into(),
            acc: "DF000000001".into(),
            family_name: "MIR".into(),
            bits: "100.0".into(),
            evalue: "2.1e-25".into(),
            bias: "10.0".into(),
            model_start: "6".into(),
            model_end: "255".into(),
            strand: "-".into(),
            ali_start: "112667059".into(),
            ali_end: "112666809".into(),
            seq_start: "112667062".into(),
            seq_end: "112666804".into(),
            seq_len: "133797422".into(),
            cigar: "12M10I72M15D28M5D7M6I13M1D72M6I25M".into(),
            div: "32.51".into(),
            nrph: "1".into(),
        }
    }

    fn round_trip(h: &TeHit, kind: Kind) -> (Encoded, TeHit) {
        let e = encode_te(h, kind).unwrap();
        let r = e.to_record(&h.seq, &h.acc);
        let back = decode_te(&r, h.seq_len.parse().ok(), &h.family_name);
        (e, back)
    }

    #[test]
    fn family_hit_round_trips_as_numbers() {
        let h = te();
        let (e, back) = round_trip(&h, Kind::Assembly);
        assert_eq!(back, h);
        assert_eq!((e.start, e.end), (112666809, 112667059));
        assert_eq!(e.envelope_pad(), 5);
        assert!(!e.is_placeholder());
        // Nothing needed keeping as text.
        assert!(e.tags.iter().all(|(n, _)| !n.ends_with("_txt")));
        assert_eq!(e.divergence, Some(3251));
    }

    #[test]
    fn minus_strand_cigar_is_reversed_in_the_gap_list() {
        let mut h = te();
        h.cigar = "3M2I246M2D".into();
        h.model_end = "256".into();
        let (e, back) = round_trip(&h, Kind::Assembly);
        assert_eq!(e.cigar.match0, 0);
        assert_eq!(e.cigar.pairs[0], Pair::new(2, 246));
        assert_eq!(e.cigar.pairs[1], Pair::new(-2, 3));
        assert_eq!(back, h);
    }

    #[test]
    fn unusual_text_is_kept_as_text() {
        let mut h = te();
        h.evalue = "5.5e+02".into();
        h.bits = "100".into();
        h.bias = "n/a".into();
        h.div = "32.5".into();
        h.nrph = "yes".into();
        h.strand = "+".into();
        h.ali_start = "112666809".into();
        h.ali_end = "112667059".into();
        h.seq_start = "112666804".into();
        h.seq_end = "112667062".into();
        let (e, back) = round_trip(&h, Kind::Assembly);
        assert_eq!(back, h);
        assert_eq!(e.evalue, Some(550.0));
    }

    #[test]
    fn unusable_cigar_gets_a_placeholder() {
        let mut h = te();
        h.cigar = "artificial_sequence_1".into();
        h.div.clear();
        h.nrph.clear();
        let (e, back) = round_trip(&h, Kind::Benchmark);
        assert!(e.is_placeholder());
        assert_eq!(e.cigar.ungapped_span_lengths(), (251, 250));
        assert_eq!(back, h);

        h.cigar = "10M".into(); // the wrong length for the spans
        let (e, back) = round_trip(&h, Kind::Benchmark);
        assert!(e.is_placeholder());
        assert_eq!(back, h);
    }

    #[test]
    fn tandem_repeat_round_trips() {
        let m = MaskHit {
            seq: "chr1".into(),
            seq_start: "30863".into(),
            seq_end: "30959".into(),
            repeat_str: "TC".into(),
            repeat_length: "2".into(),
        };
        let e = encode_mask(&m).unwrap();
        assert_eq!((e.start, e.end, e.target_end), (30864, 30959, 96));
        assert!(e.tags.is_empty());
        assert_eq!(decode_mask(&e.to_record("chr1", "TC")), m);

        let odd = MaskHit {
            repeat_length: "3".into(),
            ..m
        };
        let e = encode_mask(&odd).unwrap();
        assert_eq!(decode_mask(&e.to_record("chr1", "TC")), odd);
    }
}
