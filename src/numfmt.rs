//! Number formats of the export files.
//!
//! Values are stored as numbers in BPAF and printed back in the form the
//! export used. A value whose text is not in that form is kept as text
//! instead (see `codec`), so these only have to cover the usual case.

/// A float the way Python's `repr` prints it: the shortest digits that read
/// back to the same value, in exponent form below 1e-4 and from 1e16
/// (`2.1e-25`, `0.00012`, `130.0`).
pub fn py_float(v: f64) -> String {
    if v.is_nan() {
        return "nan".into();
    }
    if v.is_infinite() {
        return if v < 0.0 { "-inf" } else { "inf" }.into();
    }
    if v == 0.0 {
        return if v.is_sign_negative() { "-0.0" } else { "0.0" }.into();
    }
    let sci = format!("{:e}", v.abs());
    let (mantissa, exp) = sci.split_once('e').expect("{:e} always has an exponent");
    let exp: i32 = exp.parse().expect("{:e} exponent is an integer");
    let sign = if v < 0.0 { "-" } else { "" };
    if !(-4..16).contains(&exp) {
        let (esign, eabs) = if exp < 0 { ('-', -exp) } else { ('+', exp) };
        return format!("{sign}{mantissa}e{esign}{eabs:02}");
    }
    let digits: String = mantissa.chars().filter(|c| *c != '.').collect();
    if exp < 0 {
        return format!("{sign}0.{}{digits}", "0".repeat((-exp - 1) as usize));
    }
    let int_len = exp as usize + 1;
    if digits.len() <= int_len {
        format!("{sign}{digits}{}.0", "0".repeat(int_len - digits.len()))
    } else {
        format!("{sign}{}.{}", &digits[..int_len], &digits[int_len..])
    }
}

/// One decimal place (`100.0`), as bit scores and bias are written.
pub fn fixed1(v: f32) -> String {
    format!("{v:.1}")
}

/// Hundredths as a decimal with two places (`3251` is `32.51`).
pub fn hundredths(v: u16) -> String {
    format!("{}.{:02}", v / 100, v % 100)
}

/// The inverse of [`hundredths`], for text in exactly that form.
pub fn parse_hundredths(s: &str) -> Option<u16> {
    let (whole, frac) = s.split_once('.')?;
    if frac.len() != 2 || !frac.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    let v = whole.parse::<u32>().ok()? * 100 + frac.parse::<u32>().ok()?;
    let v = u16::try_from(v).ok()?;
    (hundredths(v) == s).then_some(v)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn py_float_matches_python_repr() {
        for s in [
            "2.1e-25",
            "2e-25",
            "1.3e-05",
            "0.00012",
            "0.0012",
            "0.5",
            "1.2",
            "13.0",
            "130.0",
            "1300.0",
            "5.5",
            "1e+16",
            "1.5e+17",
            "9.9e-99",
            "0.0001",
            "1e-05",
            "123456.789",
        ] {
            assert_eq!(py_float(s.parse().unwrap()), s);
        }
        assert_eq!(py_float(0.0), "0.0");
        assert_eq!(py_float(-2.5), "-2.5");
    }

    #[test]
    fn hundredths_round_trip() {
        assert_eq!(parse_hundredths("32.51"), Some(3251));
        assert_eq!(parse_hundredths("0.07"), Some(7));
        assert_eq!(hundredths(9630), "96.30");
        assert_eq!(parse_hundredths("32.5"), None);
        assert_eq!(parse_hundredths("700.00"), None);
        assert_eq!(parse_hundredths("032.51"), None);
    }
}
