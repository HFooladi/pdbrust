//! Utility functions and helper methods.

use std::num::ParseFloatError;
use std::num::ParseIntError;

/// `str::trim`, faster for text that is all ASCII (nearly every field of a
/// structure file). The result is the same for any text.
#[inline]
pub(crate) fn trim(s: &str) -> &str {
    if !s.is_ascii() {
        return s.trim();
    }
    trim_ascii_text(s)
}

/// `str::trim` for text the caller knows to be all ASCII.
#[inline]
pub(crate) fn trim_ascii_text(s: &str) -> &str {
    debug_assert!(s.is_ascii());
    // The ASCII characters that `str::trim` removes.
    let is_space = |b: u8| matches!(b, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r');
    let bytes = s.as_bytes();
    let mut start = 0;
    let mut end = bytes.len();
    while start < end && is_space(bytes[start]) {
        start += 1;
    }
    while end > start && is_space(bytes[end - 1]) {
        end -= 1;
    }
    &s[start..end]
}

/// Powers of ten that a `f64` holds exactly, up to the largest number of
/// digits `plain_decimal` accepts.
const POWERS_OF_TEN: [f64; 16] = [
    1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15,
];

/// The value of a number written as digits with at most one decimal point
/// and an optional leading minus sign (`12.345`, `-0.5`, `7`), with at most
/// 15 digits; `None` for anything else.
///
/// With so few digits the digits as an integer and the power of ten are both
/// exact in a `f64`, and one division of exact numbers is rounded correctly,
/// so the result is the same `f64` the standard library's parser returns.
#[inline]
fn plain_decimal(text: &[u8]) -> Option<f64> {
    let (negative, digits) = match text.first() {
        Some(b'-') => (true, &text[1..]),
        _ => (false, text),
    };
    let mut mantissa: u64 = 0;
    let mut count = 0;
    let mut after_point = 0;
    let mut point = false;
    for &byte in digits {
        match byte {
            b'0'..=b'9' => {
                count += 1;
                if count > 15 {
                    return None;
                }
                mantissa = mantissa * 10 + u64::from(byte - b'0');
                after_point += usize::from(point);
            }
            b'.' if !point => point = true,
            _ => return None,
        }
    }
    if count == 0 {
        return None;
    }
    let value = mantissa as f64 / POWERS_OF_TEN[after_point];
    Some(if negative { -value } else { value })
}

/// Converts a string slice to a float, handling whitespace.
#[cfg(test)]
pub fn parse_float(s: &str) -> Result<f64, ParseFloatError> {
    parse_trimmed_float(trim(s))
}

/// Converts text without surrounding whitespace to a float.
#[inline]
pub(crate) fn parse_trimmed_float(text: &str) -> Result<f64, ParseFloatError> {
    match plain_decimal(text.as_bytes()) {
        Some(value) => Ok(value),
        None => text.parse(),
    }
}

/// Converts a string slice to an integer, handling whitespace.
pub fn parse_int<T: std::str::FromStr<Err = ParseIntError>>(s: &str) -> Result<T, ParseIntError> {
    trim(s).parse()
}

/// The value of an integer written as one to nine digits with an optional
/// leading minus sign; `None` for anything else.
#[inline]
fn plain_integer(text: &[u8]) -> Option<i32> {
    let (negative, digits) = match text.first() {
        Some(b'-') => (true, &text[1..]),
        _ => (false, text),
    };
    if digits.is_empty() || digits.len() > 9 {
        return None;
    }
    let mut value: i32 = 0;
    for &byte in digits {
        if !byte.is_ascii_digit() {
            return None;
        }
        value = value * 10 + i32::from(byte - b'0');
    }
    Some(if negative { -value } else { value })
}

/// Decodes a hybrid-36 number from a fixed-width PDB field (e.g. atom serial
/// numbers above 99,999 or residue numbers above 9,999).
///
/// Decimal values (including blank-padded and negative ones) are parsed as
/// usual. Values beyond the decimal range use base 36: `A0000` = 100,000 for a
/// 5-character field, continuing with lowercase `a0000` after `ZZZZZ`.
pub(crate) fn decode_hybrid36(field: &str, width: u32) -> Result<i32, crate::PdbError> {
    let invalid = || crate::PdbError::ParseError(format!("Invalid hybrid-36 number: {field:?}"));

    // The usual case first: a decimal number with blanks before it.
    let bytes = field.as_bytes();
    let blanks = bytes.iter().take_while(|b| **b == b' ').count();
    if let Some(value) = plain_integer(&bytes[blanks..]) {
        return Ok(value);
    }

    let first = field.chars().next().ok_or_else(invalid)?;
    if first == ' ' || first == '-' || first == '+' || first.is_ascii_digit() {
        let text = trim(field);
        return match plain_integer(text.as_bytes()) {
            Some(value) => Ok(value),
            None => text.parse::<i32>().map_err(|_| invalid()),
        };
    }
    if field.len() != width as usize {
        return Err(invalid());
    }

    let uppercase = first.is_ascii_uppercase();
    let mut value: i64 = 0;
    for c in field.chars() {
        let digit = match c {
            '0'..='9' => c as i64 - '0' as i64,
            'A'..='Z' if uppercase => c as i64 - 'A' as i64 + 10,
            'a'..='z' if !uppercase => c as i64 - 'a' as i64 + 10,
            _ => return Err(invalid()),
        };
        value = value * 36 + digit;
    }

    let power36 = 36_i64.pow(width - 1);
    let decimal_limit = 10_i64.pow(width);
    let decoded = if uppercase {
        value - 10 * power36 + decimal_limit
    } else {
        value + 16 * power36 + decimal_limit
    };
    i32::try_from(decoded).map_err(|_| invalid())
}

/// Encodes a number into a fixed-width PDB field, using hybrid-36 when it does
/// not fit in decimal. Returns `None` if the value is out of range for `width`.
pub(crate) fn encode_hybrid36(value: i32, width: u32) -> Option<String> {
    let field_width = width as usize;
    let value = i64::from(value);
    let decimal_limit = 10_i64.pow(width);
    if value > -10_i64.pow(width - 1) && value < decimal_limit {
        return Some(format!("{value:>field_width$}"));
    }
    if value < 0 {
        return None;
    }

    // Uppercase block first (A000.. to ZZZZ..), then the lowercase block.
    let block = 26 * 36_i64.pow(width - 1);
    let mut offset = value - decimal_limit;
    let digits: &[u8] = if offset < block {
        b"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    } else {
        offset -= block;
        if offset >= block {
            return None;
        }
        b"0123456789abcdefghijklmnopqrstuvwxyz"
    };

    let mut n = offset + 10 * 36_i64.pow(width - 1);
    let mut encoded = vec![b'0'; field_width];
    for slot in encoded.iter_mut().rev() {
        *slot = digits[(n % 36) as usize];
        n /= 36;
    }
    Some(encoded.iter().map(|&b| b as char).collect())
}

#[cfg(test)]
mod tests {
    use super::{
        decode_hybrid36, encode_hybrid36, parse_float, plain_decimal, plain_integer, trim,
    };
    use proptest::prelude::*;

    #[test]
    fn trim_removes_what_str_trim_removes() {
        // Every ASCII character at both ends, and some that are not ASCII.
        for c in (0u8..128)
            .map(char::from)
            .chain(['\u{a0}', '\u{85}', '\u{2003}', 'é'])
        {
            for text in [
                format!("{c}"),
                format!("{c}{c}"),
                format!("{c}AB C{c}"),
                format!(" {c}AB{c} "),
                format!("A{c}B"),
            ] {
                assert_eq!(trim(&text), text.trim(), "{text:?}");
            }
        }
        assert_eq!(trim(""), "");
        assert_eq!(trim("   "), "");
    }

    #[test]
    fn plain_numbers_and_the_rest() {
        for (text, expected) in [
            ("1.234", Some(1.234)),
            ("-0.5", Some(-0.5)),
            ("7", Some(7.0)),
            ("7.", Some(7.0)),
            (".25", Some(0.25)),
            ("-.25", Some(-0.25)),
            ("000.100", Some(0.1)),
            ("123456789012345", Some(123456789012345.0)),
            ("1234567890123456", None),
            ("", None),
            ("-", None),
            (".", None),
            ("+1.5", None),
            ("1e5", None),
            ("1.2.3", None),
            ("nan", None),
            ("1 2", None),
        ] {
            assert_eq!(plain_decimal(text.as_bytes()), expected, "{text:?}");
        }
        // The sign of zero is kept, as by the standard parser.
        assert!(parse_float("-0.000").unwrap().is_sign_negative());
        assert!(parse_float("0.000").unwrap().is_sign_positive());
        // What the short way does not take still goes to the standard parser.
        assert_eq!(parse_float(" 1e3 ").unwrap(), 1000.0);
        assert_eq!(parse_float("+2.5").unwrap(), 2.5);
        assert!(parse_float("inf").unwrap().is_infinite());
        assert!(parse_float("abc").is_err());
        assert!(parse_float("").is_err());

        for (text, expected) in [
            ("0", Some(0)),
            ("-12", Some(-12)),
            ("999999999", Some(999_999_999)),
            ("1234567890", None),
            ("", None),
            ("-", None),
            ("+5", None),
            ("1 2", None),
            ("12a", None),
        ] {
            assert_eq!(plain_integer(text.as_bytes()), expected, "{text:?}");
        }
    }

    proptest! {
        /// Whatever the text, `parse_float` gives what the standard parser
        /// gives for the trimmed text, to the bit.
        #[test]
        fn parse_float_equals_the_standard_parser(text in "[ ]{0,3}[-+]?[0-9]{0,17}[.]?[0-9]{0,17}(e-?[0-9]{1,3})?[ ]{0,3}") {
            let ours = parse_float(&text).map(f64::to_bits).ok();
            let standard = text.trim().parse::<f64>().map(f64::to_bits).ok();
            prop_assert_eq!(ours, standard);
        }

        /// The fields a PDB file has: fixed width, three decimals.
        #[test]
        fn parse_float_equals_the_standard_parser_on_coordinates(value in -9999.999f64..99999.999, decimals in 0usize..7) {
            let text = format!("{value:>8.decimals$}");
            prop_assert_eq!(parse_float(&text).unwrap().to_bits(), text.trim().parse::<f64>().unwrap().to_bits());
        }

        /// Whatever is in the field, the result is that of the code before
        /// the short way was added.
        #[test]
        fn fields_decode_as_without_the_short_way(text in "[ \\t0-9A-Za-z+-]{0,6}", width in 4u32..6) {
            let reference = |field: &str| -> Option<i32> {
                let first = field.chars().next()?;
                if first == ' ' || first == '-' || first == '+' || first.is_ascii_digit() {
                    return field.trim().parse::<i32>().ok();
                }
                if field.len() != width as usize {
                    return None;
                }
                let uppercase = first.is_ascii_uppercase();
                let mut value: i64 = 0;
                for c in field.chars() {
                    let digit = match c {
                        '0'..='9' => c as i64 - '0' as i64,
                        'A'..='Z' if uppercase => c as i64 - 'A' as i64 + 10,
                        'a'..='z' if !uppercase => c as i64 - 'a' as i64 + 10,
                        _ => return None,
                    };
                    value = value * 36 + digit;
                }
                let power36 = 36_i64.pow(width - 1);
                let decimal_limit = 10_i64.pow(width);
                let decoded = if uppercase {
                    value - 10 * power36 + decimal_limit
                } else {
                    value + 16 * power36 + decimal_limit
                };
                i32::try_from(decoded).ok()
            };
            prop_assert_eq!(decode_hybrid36(&text, width).ok(), reference(&text));
        }

        #[test]
        fn decimal_fields_equal_the_standard_parser(text in "[ ]{0,3}[-+]?[0-9]{0,11}[ ]{0,2}") {
            let width = text.len() as u32;
            let ours = decode_hybrid36(&text, width).ok();
            let first = text.chars().next();
            if matches!(first, Some(' ' | '-' | '+' | '0'..='9')) {
                prop_assert_eq!(ours, text.trim().parse::<i32>().ok());
            }
        }
    }

    #[test]
    fn numbers_in_the_decimal_range_are_encoded_in_decimal() {
        for (value, width, expected) in [
            (1, 5, "    1"),
            (99_999, 5, "99999"),
            (-9_999, 5, "-9999"),
            (1, 4, "   1"),
            (9_999, 4, "9999"),
            (-999, 4, "-999"),
        ] {
            assert_eq!(encode_hybrid36(value, width).as_deref(), Some(expected));
        }
    }

    #[test]
    fn larger_numbers_are_encoded_in_hybrid36() {
        for (value, width, expected) in [
            (100_000, 5, "A0000"),
            (100_035, 5, "A000Z"),
            (100_036, 5, "A0010"),
            (43_770_015, 5, "ZZZZZ"),
            (43_770_016, 5, "a0000"),
            (87_440_031, 5, "zzzzz"),
            (10_000, 4, "A000"),
            (1_223_055, 4, "ZZZZ"),
            (1_223_056, 4, "a000"),
            (2_436_111, 4, "zzzz"),
        ] {
            assert_eq!(encode_hybrid36(value, width).as_deref(), Some(expected));
        }
    }

    #[test]
    fn numbers_outside_the_hybrid36_range_are_not_encoded() {
        for (value, width) in [(87_440_032, 5), (-10_000, 5), (2_436_112, 4), (-1_000, 4)] {
            assert_eq!(encode_hybrid36(value, width), None, "{value}");
        }
    }

    proptest! {
        #[test]
        fn encoded_numbers_decode_to_the_original(value in -999..2_436_112i32, wide in any::<bool>()) {
            let width = if wide { 5 } else { 4 };
            let field = encode_hybrid36(value, width).unwrap();
            prop_assert_eq!(field.len(), width as usize);
            prop_assert_eq!(decode_hybrid36(&field, width).unwrap(), value);
        }
    }

    #[test]
    fn decimal_numbers_decode_unchanged() {
        for (field, width, expected) in [
            ("    1", 5, 1),
            ("99999", 5, 99_999),
            ("-9999", 5, -9_999),
            ("+1234", 5, 1_234),
            ("   1", 4, 1),
            ("9999", 4, 9_999),
            ("-999", 4, -999),
        ] {
            assert_eq!(
                decode_hybrid36(field, width).unwrap(),
                expected,
                "{field:?}"
            );
        }
    }

    #[test]
    fn hybrid36_numbers_continue_after_the_decimal_range() {
        for (field, width, expected) in [
            ("A0000", 5, 100_000),
            ("A0001", 5, 100_001),
            ("A000Z", 5, 100_035),
            ("A0010", 5, 100_036),
            ("ZZZZZ", 5, 43_770_015),
            ("a0000", 5, 43_770_016),
            ("A000", 4, 10_000),
            ("ZZZZ", 4, 1_223_055),
            ("a000", 4, 1_223_056),
        ] {
            assert_eq!(
                decode_hybrid36(field, width).unwrap(),
                expected,
                "{field:?}"
            );
        }
    }

    #[test]
    fn invalid_fields_are_rejected() {
        for (field, width) in [("A00*", 4), ("Aa000", 5), ("", 5), ("A000", 5), ("**", 4)] {
            assert!(decode_hybrid36(field, width).is_err(), "{field:?}");
        }
    }
}
