//! Allocation-free numeric parsing for CIF/PDB tokens.
//!
//! Coordinates dominate the cost of reading a coordinate file, and they are
//! always written as plain fixed-point decimals. The fast paths below avoid the
//! UTF-8 validation and the general-purpose float state machine that
//! `str::parse` performs.

/// Exact powers of ten. `10^k` is representable exactly in `f64` up to `k = 22`.
const POW10: [f64; 23] = [
    1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15, 1e16,
    1e17, 1e18, 1e19, 1e20, 1e21, 1e22,
];

/// Parses `[+-]ddd[.ddd]`. Returns `None` for anything else (exponents, `NaN`,
/// hex, more than 17 significant digits), so the caller can fall back.
#[inline]
fn parse_decimal(token: &[u8]) -> Option<f64> {
    if token.is_empty() {
        return None;
    }
    let mut i = 0usize;
    let negative = match token[0] {
        b'-' => {
            i = 1;
            true
        }
        b'+' => {
            i = 1;
            false
        }
        _ => false,
    };

    let mut mantissa: u64 = 0;
    let mut digits: u32 = 0;
    let mut fraction: u32 = 0;
    let mut seen_dot = false;

    while i < token.len() {
        let ch = token[i];
        if ch.is_ascii_digit() {
            mantissa = mantissa * 10 + (ch - b'0') as u64;
            digits += 1;
            if seen_dot {
                fraction += 1;
            }
            if digits > 17 {
                return None;
            }
        } else if ch == b'.' && !seen_dot {
            seen_dot = true;
        } else {
            return None;
        }
        i += 1;
    }

    if digits == 0 || fraction as usize >= POW10.len() {
        return None;
    }

    // `mantissa` is exact (< 2^57 for 17 digits, and < 2^53 for the 3-5 digit
    // coordinates this path targets); dividing by an exact power of ten is a
    // single correctly-rounded operation.
    let value = mantissa as f64 / POW10[fraction as usize];
    Some(if negative { -value } else { value })
}

/// Parses a coordinate/occupancy/B-factor token.
#[inline]
pub(crate) fn parse_f32(token: &[u8]) -> Option<f32> {
    if let Some(value) = parse_decimal(token) {
        return Some(value as f32);
    }
    // Exponents and other exotic spellings are rare; pay for validation there.
    std::str::from_utf8(token)
        .ok()?
        .trim()
        .parse::<f32>()
        .ok()
        .filter(|value| value.is_finite())
}

/// Parses a sequence-id style token.
#[inline]
pub(crate) fn parse_i32(token: &[u8]) -> Option<i32> {
    let text = std::str::from_utf8(token).ok()?;
    if let Ok(value) = text.parse() {
        return Some(value);
    }

    // Some writers use decimal notation for integral fields. Check it exactly.
    let (negative, digits) = if let Some(rest) = text.strip_prefix('-') {
        (true, rest)
    } else {
        (false, text.trim_prefix('+'))
    };
    let (mantissa, exponent) = match digits.split_once(['e', 'E']) {
        Some((mantissa, exponent)) => (mantissa, exponent.parse::<i32>().ok()?),
        None => (digits, 0),
    };
    let (whole, fraction) = mantissa.split_once('.').unwrap_or((mantissa, ""));
    let digits = whole.bytes().chain(fraction.bytes());
    if mantissa.is_empty() || mantissa == "." || !digits.clone().all(|b| b.is_ascii_digit()) {
        return None;
    }
    if digits.clone().all(|b| b == b'0') {
        return Some(0);
    }
    let scale = i64::from(exponent) - i64::try_from(fraction.len()).ok()?;
    let total = whole.len().checked_add(fraction.len())?;
    let kept = if scale < 0 {
        total.checked_sub(usize::try_from(-scale).ok()?)?
    } else {
        total
    };
    let mut value = 0i64;
    for (index, byte) in digits.enumerate() {
        if index >= kept {
            if byte != b'0' {
                return None;
            }
        } else {
            value = value * 10 + i64::from(byte - b'0');
            if value > 2_147_483_648 {
                return None;
            }
        }
    }
    if scale > 0 {
        value = value.checked_mul(10_i64.checked_pow(u32::try_from(scale).ok()?)?)?;
    }
    i32::try_from(if negative { -value } else { value }).ok()
}

/// Decodes a PDB hybrid-36 field (used for residue numbers past 9999 and atom
/// serials past 99999 by CCTBX, phenix, and OpenMM output).
pub(crate) fn parse_hybrid36(token: &[u8], width: u32) -> Option<i32> {
    let trimmed = trim_ascii(token);
    if trimmed.is_empty() {
        return None;
    }
    let first = trimmed[0];
    if first.is_ascii_digit() || first == b'-' || first == b'+' {
        return parse_i32(trimmed);
    }
    let upper = first.is_ascii_uppercase();
    if !upper && !first.is_ascii_lowercase() {
        return None;
    }
    let mut value: i64 = 0;
    for &ch in trimmed {
        let digit = if ch.is_ascii_digit() {
            (ch - b'0') as i64
        } else if upper && ch.is_ascii_uppercase() {
            (ch - b'A') as i64 + 10
        } else if !upper && ch.is_ascii_lowercase() {
            (ch - b'a') as i64 + 10
        } else {
            return None;
        };
        value = value * 36 + digit;
    }
    let pow36 = 36i64.pow(width - 1);
    let pow10 = 10i64.pow(width);
    let decoded = if upper {
        value - 10 * pow36 + pow10
    } else {
        value + 16 * pow36 + pow10
    };
    i32::try_from(decoded).ok()
}

#[inline]
pub(crate) fn trim_ascii(bytes: &[u8]) -> &[u8] {
    let mut start = 0usize;
    let mut end = bytes.len();
    while start < end && bytes[start].is_ascii_whitespace() {
        start += 1;
    }
    while end > start && bytes[end - 1].is_ascii_whitespace() {
        end -= 1;
    }
    &bytes[start..end]
}

/// mmCIF null markers.
#[inline]
pub(crate) fn is_null(token: &[u8]) -> bool {
    token == b"." || token == b"?"
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn decimals_match_std() {
        for text in [
            "0",
            "-0",
            "1",
            "-1",
            "1.0",
            "12.345",
            "-12.345",
            "0.001",
            "-0.001",
            "123456.789",
            "99999.999",
            "-99999.999",
            "1.23456789",
            "0.0000001",
        ] {
            let ours = parse_f32(text.as_bytes()).expect(text);
            let std: f32 = text.parse().unwrap();
            assert_eq!(ours.to_bits(), std.to_bits(), "{text}");
        }
    }

    #[test]
    fn exponent_falls_back() {
        assert_eq!(parse_f32(b"1e3"), Some(1000.0));
        assert_eq!(parse_f32(b"-2.5E-2"), Some(-0.025));
        assert_eq!(parse_f32(b"abc"), None);
        assert_eq!(parse_f32(b""), None);
    }

    #[test]
    fn integers() {
        assert_eq!(parse_i32(b"42"), Some(42));
        assert_eq!(parse_i32(b"-42"), Some(-42));
        assert_eq!(parse_i32(b"01"), Some(1));
        assert_eq!(parse_i32(b"1.000"), Some(1));
        assert_eq!(parse_i32(b"x"), None);
    }

    #[test]
    fn hybrid36_round_trip() {
        // Reference values from the hybrid-36 specification.
        assert_eq!(parse_hybrid36(b"9999", 4), Some(9999));
        assert_eq!(parse_hybrid36(b"A000", 4), Some(10000));
        assert_eq!(parse_hybrid36(b"A001", 4), Some(10001));
        assert_eq!(parse_hybrid36(b"ZZZZ", 4), Some(1223055));
        assert_eq!(parse_hybrid36(b"a000", 4), Some(1223056));
        assert_eq!(parse_hybrid36(b"  12", 4), Some(12));
        assert_eq!(parse_hybrid36(b"-999", 4), Some(-999));
    }
}
