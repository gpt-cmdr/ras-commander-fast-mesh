//! Minimal reader for the 2D mesh records of a HEC-RAS plain-text geometry
//! file (`.g##`).
//!
//! Only what the legacy mesher needs is interpreted: `Storage Area=` blocks
//! (perimeter, seed points, point-generation data, `2D ...` settings) and
//! `BreakLine Name=` blocks. Every `Key=Value` line of a block is also kept
//! verbatim so callers can inspect settings this module does not type.
//!
//! Coordinate data follows the fixed-width layout HEC-RAS writes: 16-character
//! fields, several per line, with no guaranteed separator between adjacent
//! values (for example `409074.7789704671802876.35923891`). Values are read
//! field by field until the count announced on the header line is reached. A
//! record that holds fewer values, or more, is an error.
//! Interpretation of the values (defaults, units) lives in [`crate::settings`].

use crate::export::parse_locked;
use crate::geom::Point;
use std::collections::BTreeMap;
use std::fmt;
use std::sync::LazyLock;

/// Width of one fixed-width coordinate field.
pub const FIELD_WIDTH: usize = 16;

/// Lines that start a new top-level record and therefore end a block.
const HEADERS: &[&str] = &[
    "Storage Area=",
    "River Reach=",
    "BreakLine Name=",
    "Connection=",
    "BC Line Name=",
    "LCMann Time=",
    "LCMann Region Time=",
    "Chan Stop Cuts=",
    "Junct Name=",
    "Lateral Weir",
    "Type RM Length",
];

#[derive(Debug, Clone, PartialEq)]
pub enum GtextError {
    /// A count on a header line is not a non-negative integer.
    BadCount {
        line: usize,
        key: String,
        value: String,
    },
    /// A fixed-width field is not a number.
    BadNumber { line: usize, field: String },
    /// The record does not hold the number of values its header line announces:
    /// `found` is smaller than `expected` when the data end early, **and larger
    /// when more values follow than announced**, in the record itself or in a
    /// second record of its block with other points (one without points does not
    /// count). The name covers only the first case; it is kept because this enum
    /// is public and exhaustive, so a new variant would break callers that match
    /// on it.
    Truncated {
        line: usize,
        key: String,
        expected: usize,
        found: usize,
    },
    /// A block given to [`parse_blocks`] does not start with its header.
    MissingHeader { expected: &'static str },
}

impl fmt::Display for GtextError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::BadCount { line, key, value } => {
                write!(f, "line {line}: {key}= count {value:?} is not an integer")
            }
            Self::BadNumber { line, field } => {
                write!(
                    f,
                    "line {line}: fixed-width field {field:?} is not a number"
                )
            }
            Self::Truncated {
                line,
                key,
                expected,
                found,
            } => {
                write!(f, "line {line}: {key}= announced {expected} values, ")?;
                if found > expected {
                    write!(f, "but {found} follow")
                } else {
                    write!(f, "found {found}")
                }
            }
            Self::MissingHeader { expected } => write!(f, "block does not start with {expected}"),
        }
    }
}

impl std::error::Error for GtextError {}

/// `Storage Area Point Generation Data=` fields, in file order. Blank fields
/// are `None`. Observed layout (Weise.g08 `0,0,0.1,0.05` against the HDF
/// `Shift dx/dy` = 0, `Spacing dx/dy` = 0.1/0.05): shift dx, shift dy,
/// spacing dx, spacing dy.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct PointGenerationData {
    pub shift_dx: Option<f64>,
    pub shift_dy: Option<f64>,
    pub spacing_dx: Option<f64>,
    pub spacing_dy: Option<f64>,
    pub raw: String,
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct TextArea {
    pub name: String,
    /// 1-based line of the `Storage Area=` header.
    pub line: usize,
    /// `Storage Area Is2D=` (-1 is true).
    pub is_2d: Option<bool>,
    pub point_generation: Option<PointGenerationData>,
    /// `Storage Area Surface Line=` coordinates as stored.
    pub perimeter: Vec<Point>,
    /// `Storage Area 2D Points=` coordinates as stored.
    pub seeds: Vec<Point>,
    /// Every `Key=Value` line of the block, keyed by `Key` (last one wins).
    /// `2D Locked=` lines that contradict each other are kept together (`0 and
    /// -1`), which is no valid lock, so that none of them is taken for it.
    pub keys: BTreeMap<String, String>,
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct TextBreakline {
    pub name: String,
    pub line: usize,
    pub points: Vec<Point>,
    pub keys: BTreeMap<String, String>,
}

/// A `Connection=` block (SA/2D area connection): its name, centerline
/// (`Connection Line=`) and every `Key=Value` line of the block.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct TextConnection {
    pub name: String,
    pub line: usize,
    pub points: Vec<Point>,
    pub keys: BTreeMap<String, String>,
    /// `Connection Line=` could not be read (bad count or values, or a second
    /// record with other points), so `points` do not hold.
    pub unreadable: bool,
}

/// A lateral structure (`Type RM Length L Ch R = 6`): its tail-water storage
/// or 2D area (fourth field of `Lateral Weir End=`; blank when the tail water
/// is a river reach) and its `Lateral Weir Centerline=` points, if stored.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct TextLateral {
    pub line: usize,
    pub tail_area: Option<String>,
    pub centerline: Vec<Point>,
    /// `Lateral Weir Centerline=` could not be read.
    pub unreadable: bool,
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct GeometryText {
    pub program_version: Option<String>,
    pub areas: Vec<TextArea>,
    pub breaklines: Vec<TextBreakline>,
    /// SA/2D connections, in file order.
    pub connections: Vec<TextConnection>,
    /// Lateral structures, in file order.
    pub laterals: Vec<TextLateral>,
}

impl GeometryText {
    pub fn area(&self, name: &str) -> Option<&TextArea> {
        self.areas.iter().find(|a| a.name == name)
    }
}

fn is_header(line: &str) -> bool {
    HEADERS.iter().any(|h| line.starts_with(h))
}

fn split_key(line: &str) -> Option<(&str, &str)> {
    line.split_once('=')
}

/// The number of values of a record whose header announces `value` points.
fn parse_count(line_no: usize, key: &str, value: &str) -> Result<usize, GtextError> {
    (value.trim().parse::<usize>().ok())
        .and_then(|points| points.checked_mul(2))
        .ok_or_else(|| GtextError::BadCount {
            line: line_no,
            key: key.to_string(),
            value: value.to_string(),
        })
}

/// Parse an optional number: blank is `None`.
pub fn parse_optional_f64(value: &str) -> Result<Option<f64>, String> {
    let v = value.trim();
    if v.is_empty() {
        return Ok(None);
    }
    v.parse::<f64>()
        .map(Some)
        .map_err(|_| format!("{v:?} is not a number"))
}

/// A `.g##` number as HEC-RAS 7.0.1 (`Ras.exe`) reads it.
///
/// - The trailing zeros of the fraction are dropped. The remaining digits form
///   an integer `n`, with `k` digits after the point.
/// - For `k > 0` the value is `n` times `10^-k`, where `10^-k` is rounded to
///   the x87 unit's 64-bit significand. The product is rounded to 64 bits and
///   then to a double.
/// - For `k <= 0` (with an exponent) `n` is multiplied by the exact power, on
///   the same unit.
///
/// That differs from the correctly rounded double for about 2 values in
/// 100,000, for example `409870.786106132` (Muncie g04 seed 5354) and
/// `735358.184612735` (Cummins2D low detail), and it is the value HEC-RAS
/// meshes from and stores as `Cell Points`. Checked against every text seed
/// and `Cell Points` value of the HEC-RAS 7.0.1 corpus (Cummins2D low detail
/// and 1 m, San Gabriel LBSG_501 and 504, BaldEagle g01, Weise). Dividing by
/// the exact power, or keeping trailing zeros, is wrong on some of them.
/// Forms outside the exact range (more than 19 digits, or a decimal scale
/// beyond 10^27) use the standard parse. A number too large for a double is
/// `None`.
pub fn parse_hec_f64(text: &str) -> Option<f64> {
    use crate::legacy::x87::Ext;
    // Cached x87 powers `10^k` (repeated `times(10)`) and `1 / 10^k` for
    // `0..=27`, reproducing the exact 64-bit significand rounding of `Ras.exe`.
    static POW10: LazyLock<([Ext; 28], [Ext; 28])> = LazyLock::new(|| {
        let mut pos = [Ext::from_u64(1); 28];
        let mut neg = [Ext::from_u64(1); 28];
        let ten = Ext::from_u64(10);
        let one = Ext::from_u64(1);
        for k in 1..28 {
            pos[k] = pos[k - 1].times(ten);
            neg[k] = one.over(pos[k]);
        }
        (pos, neg)
    });

    let t = text.trim();
    let (neg, body) = match t.as_bytes().first() {
        Some(b'-') => (true, &t[1..]),
        Some(b'+') => (false, &t[1..]),
        _ => (false, t),
    };
    let (mant, exp10) = match body.find(['e', 'E']) {
        Some(i) => (&body[..i], body[i + 1..].parse::<i32>().ok()?),
        None => (body, 0),
    };
    let (ip, fp) = mant.split_once('.').unwrap_or((mant, ""));
    let ip = ip.as_bytes();
    let fp = fp.as_bytes();
    if (ip.is_empty() && fp.is_empty()) || !ip.iter().chain(fp.iter()).all(u8::is_ascii_digit) {
        return None;
    }
    let mut fp_len = fp.len();
    while fp_len > 0 && fp[fp_len - 1] == b'0' {
        fp_len -= 1;
    }
    let fp = &fp[..fp_len];
    let scale = i32::try_from(fp.len())
        .ok()
        .and_then(|k| exp10.checked_sub(k));
    let standard = || t.parse::<f64>().ok().filter(|v| v.is_finite());
    let mut started = false;
    let mut sig_len = 0usize;
    let mut m: u64 = 0;
    for &b in ip.iter().chain(fp.iter()) {
        if !started {
            if b == b'0' {
                continue;
            }
            started = true;
        }
        sig_len += 1;
        if sig_len > 19 {
            return standard();
        }
        // Any 19-digit decimal fits in u64 (max 9.99e18 < u64::MAX ~ 1.84e19).
        m = m * 10 + (b - b'0') as u64;
    }
    let Some(scale) = scale.filter(|s| s.unsigned_abs() <= 27) else {
        return standard();
    };
    let (pos, neg_pows) = &*POW10;
    let v = if scale >= 0 {
        Ext::from_u64(m).times(pos[scale as usize])
    } else {
        // `10^-k` rounded to the 64-bit significand, then the product.
        Ext::from_u64(m).times(neg_pows[(-scale) as usize])
    };
    let v = v.to_f64();
    Some(if neg { -v } else { v })
}

/// Count non-blank `FIELD_WIDTH`-character fields on one data line.
fn count_fixed_fields(line: &str) -> usize {
    if line.is_ascii() {
        line.as_bytes()
            .chunks(FIELD_WIDTH)
            .filter(|c| c.iter().any(|&b| !(b as char).is_whitespace()))
            .count()
    } else {
        let chars: Vec<char> = line.chars().collect();
        chars
            .chunks(FIELD_WIDTH)
            .filter(|c| c.iter().any(|ch| !ch.is_whitespace()))
            .count()
    }
}

/// Whether `text` is written as a decimal number, of any size: one that
/// [`parse_hec_f64`] cannot hold is one too.
fn is_number(text: &str) -> bool {
    let unsigned = |s: &str| s.strip_prefix(['-', '+']).unwrap_or(s).to_string();
    let digits = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
    let number = unsigned(text.trim());
    let (mantissa, exponent) = number.split_once(['e', 'E']).unwrap_or((&number, "0"));
    digits(&mantissa.replacen('.', "", 1)) && digits(&unsigned(exponent))
}

/// Whether `line` can be data of a fixed-width record: it has no `=`, and at
/// least one of its `FIELD_WIDTH`-character fields is a number (the first
/// fields may be blank).
fn holds_values(line: &str) -> bool {
    let chars: Vec<char> = line.chars().collect();
    !line.contains('=')
        && chars
            .chunks(FIELD_WIDTH)
            .any(|c| is_number(&c.iter().collect::<String>()))
}

/// Parse up to `limit` non-blank `FIELD_WIDTH`-character fields from one data
/// line into `out`, returning `BadNumber` on the first malformed field.
fn parse_fixed_line(
    line: &str,
    line_no: usize,
    limit: usize,
    out: &mut Vec<f64>,
) -> Result<(), GtextError> {
    let mut taken = 0usize;
    if line.is_ascii() {
        for chunk in line.as_bytes().chunks(FIELD_WIDTH) {
            if taken == limit {
                break;
            }
            // SAFETY-free: `line.is_ascii()` guarantees every byte slice is valid UTF-8.
            let field = std::str::from_utf8(chunk).expect("ASCII slice is valid UTF-8");
            let t = field.trim();
            if t.is_empty() {
                continue;
            }
            let v = parse_hec_f64(t).ok_or_else(|| GtextError::BadNumber {
                line: line_no,
                field: field.to_string(),
            })?;
            out.push(v);
            taken += 1;
        }
    } else {
        let chars: Vec<char> = line.chars().collect();
        for chunk in chars.chunks(FIELD_WIDTH) {
            if taken == limit {
                break;
            }
            let field: String = chunk.iter().collect();
            let t = field.trim();
            if t.is_empty() {
                continue;
            }
            let v = parse_hec_f64(t).ok_or_else(|| GtextError::BadNumber {
                line: line_no,
                field: field.clone(),
            })?;
            out.push(v);
            taken += 1;
        }
    }
    Ok(())
}

/// Read `n` fixed-width values from `lines[start..]`. Returns the values and
/// the index of the first line after the data.
///
/// Exactness under parallelism: a sequential pre-scan first locates the exact
/// line span `[start, end)` and each line's field budget (capping the final
/// line so trailing fields beyond `n` are never parsed). Parsing then runs in
/// parallel over contiguous line ranges; ranges merge in ascending line order
/// so values keep exact file order and the earliest `BadNumber` wins before
/// any later `BadNumber` or `Truncated` error.
fn read_fixed(
    lines: &[&str],
    start: usize,
    n: usize,
    header_line: usize,
    key: &str,
) -> Result<(Vec<f64>, usize), GtextError> {
    let mut total = 0usize;
    let mut i = start;
    let mut line_limits: Vec<usize> = Vec::new();
    while total < n {
        let Some(line) = lines.get(i) else {
            break;
        };
        // A key line or a blank line means the data ended early.
        if line.contains('=') || line.trim().is_empty() {
            break;
        }
        let take = count_fixed_fields(line).min(n - total);
        line_limits.push(take);
        total += take;
        i += 1;
    }
    let num_lines = line_limits.len();
    let parts: Vec<Result<Vec<f64>, GtextError>> =
        crate::par::map_ranges(num_lines, 1024, |range| {
            let cap: usize = line_limits[range.clone()].iter().sum();
            let mut buf = Vec::with_capacity(cap);
            for offset in range {
                let idx = start + offset;
                parse_fixed_line(lines[idx], idx + 1, line_limits[offset], &mut buf)?;
            }
            Ok(buf)
        });
    let out = if parts.len() == 1 {
        parts.into_iter().next().unwrap()?
    } else {
        let mut out = Vec::with_capacity(total);
        for part in parts {
            out.extend(part?);
        }
        out
    };
    let wrong_count = |found: usize| GtextError::Truncated {
        line: header_line,
        key: key.to_string(),
        expected: n,
        found,
    };
    // The record ended early. Values after a blank line are not part of it, so
    // they cannot make up for the missing ones.
    if out.len() < n {
        return Err(wrong_count(out.len()));
    }
    // Values beyond the announced ones would be lost without a word: on the
    // last line read, or on the lines after it (blank lines do not hide them).
    let rest = lines[start..i].last().map_or(0, |l| count_fixed_fields(l))
        - line_limits.last().copied().unwrap_or(0);
    let after = lines[i..]
        .iter()
        .filter(|l| !l.trim().is_empty())
        .take_while(|l| holds_values(l));
    let surplus = rest + after.map(|l| count_fixed_fields(l)).sum::<usize>();
    if surplus > 0 {
        return Err(wrong_count(n + surplus));
    }
    Ok((out, i))
}

fn pairs(v: Vec<f64>) -> Vec<Point> {
    v.as_chunks::<2>().0.to_vec()
}

/// Store the points of a block's line record. A block has one line: if a
/// second record has other points than the first (at `line`), one is lost. A
/// record without points loses nothing.
fn set_line(
    points: &mut Vec<Point>,
    v: Vec<f64>,
    line: usize,
    key: &str,
) -> Result<(), GtextError> {
    let new = pairs(v);
    if points.is_empty() {
        *points = new;
    } else if !new.is_empty() && *points != new {
        return Err(GtextError::Truncated {
            line,
            key: key.to_string(),
            expected: 2 * points.len(),
            found: 2 * (points.len() + new.len()),
        });
    }
    Ok(())
}

fn parse_point_generation(value: &str) -> Result<PointGenerationData, String> {
    let f: Vec<&str> = value.split(',').collect();
    let get = |i: usize| f.get(i).map_or(Ok(None), |s| parse_optional_f64(s));
    Ok(PointGenerationData {
        shift_dx: get(0)?,
        shift_dy: get(1)?,
        spacing_dx: get(2)?,
        spacing_dy: get(3)?,
        raw: value.to_string(),
    })
}

/// Parse one block starting at `lines[i]` (a `Storage Area=` or
/// `BreakLine Name=` header). `offset` converts indexes to 1-based file lines.
fn parse_area(lines: &[&str], i: usize, offset: usize) -> Result<(TextArea, usize), GtextError> {
    let (_, value) = split_key(lines[i]).unwrap_or(("", ""));
    let mut area = TextArea {
        name: value.split(',').next().unwrap_or("").trim().to_string(),
        line: i + 1 + offset,
        ..Default::default()
    };
    let mut j = i + 1;
    while j < lines.len() && !lines[j].trim().is_empty() && !is_header(lines[j]) {
        let line = lines[j];
        let Some((key, value)) = split_key(line) else {
            j += 1; // data of a record this reader does not interpret
            continue;
        };
        let mut kept = value.to_string();
        if key == "2D Locked"
            && let Some(before) = area.keys.get(key)
            && parse_locked(before) != parse_locked(value)
        {
            kept = format!("{} and {}", before.trim(), value.trim());
        }
        area.keys.insert(key.to_string(), kept);
        let line_no = j + 1 + offset;
        match key {
            "Storage Area Surface Line" | "Storage Area 2D Points" => {
                let n = parse_count(line_no, key, value)?;
                let (v, next) = read_fixed(lines, j + 1, n, line_no, key)?;
                if key == "Storage Area Surface Line" {
                    area.perimeter = pairs(v);
                } else {
                    area.seeds = pairs(v);
                }
                j = next;
                continue;
            }
            "Storage Area Is2D" => {
                area.is_2d = value.trim().parse::<i64>().ok().map(|v| v != 0);
            }
            "Storage Area Point Generation Data" => {
                area.point_generation =
                    Some(
                        parse_point_generation(value).map_err(|field| GtextError::BadNumber {
                            line: line_no,
                            field,
                        })?,
                    );
            }
            _ => {}
        }
        j += 1;
    }
    Ok((area, j))
}

fn parse_breakline(
    lines: &[&str],
    i: usize,
    offset: usize,
) -> Result<(TextBreakline, usize), GtextError> {
    let (_, value) = split_key(lines[i]).unwrap_or(("", ""));
    let mut bl = TextBreakline {
        name: value.trim().to_string(),
        line: i + 1 + offset,
        ..Default::default()
    };
    let mut first = 0;
    let mut j = i + 1;
    while j < lines.len() && !lines[j].trim().is_empty() && !is_header(lines[j]) {
        let Some((key, value)) = split_key(lines[j]) else {
            j += 1;
            continue;
        };
        bl.keys.insert(key.to_string(), value.to_string());
        if key == "BreakLine Polyline" {
            let line_no = j + 1 + offset;
            let n = parse_count(line_no, key, value)?;
            let (v, next) = read_fixed(lines, j + 1, n, line_no, key)?;
            if bl.points.is_empty() {
                first = line_no;
            }
            set_line(&mut bl.points, v, first, key)?;
            j = next;
            continue;
        }
        j += 1;
    }
    Ok((bl, j))
}

/// Parse one `Connection=` block. The block runs to the next top-level
/// header; only its keys and `Connection Line=` are interpreted (its weir,
/// culvert and gate tables are data lines without `=`).
fn parse_connection(lines: &[&str], i: usize) -> (TextConnection, usize) {
    let (_, value) = split_key(lines[i]).unwrap_or(("", ""));
    let mut c = TextConnection {
        name: value.split(',').next().unwrap_or("").trim().to_string(),
        line: i + 1,
        ..Default::default()
    };
    let mut j = i + 1;
    while j < lines.len() && !is_header(lines[j]) {
        let Some((key, value)) = split_key(lines[j]) else {
            j += 1;
            continue;
        };
        c.keys
            .entry(key.to_string())
            .or_insert_with(|| value.to_string());
        if key == "Connection Line" {
            let read = parse_count(j + 1, key, value)
                .and_then(|n| read_fixed(lines, j + 1, n, j + 1, key))
                .and_then(|(v, next)| set_line(&mut c.points, v, j + 1, key).map(|()| next));
            j = read.unwrap_or_else(|_| {
                c.unreadable = true;
                j + 1
            });
            continue;
        }
        j += 1;
    }
    (c, j)
}

/// Parse one lateral structure starting at its `Type RM Length L Ch R = 6`
/// line. Its `Lateral Weir ...` keys follow until the next `Type RM Length`
/// or other top-level record.
fn parse_lateral(lines: &[&str], i: usize) -> (TextLateral, usize) {
    let mut lat = TextLateral {
        line: i + 1,
        ..Default::default()
    };
    let mut j = i + 1;
    while j < lines.len() {
        let line = lines[j];
        if line.starts_with("Type RM Length")
            || (is_header(line) && !line.starts_with("Lateral Weir"))
        {
            break;
        }
        if let Some(v) = line.strip_prefix("Lateral Weir End=") {
            lat.tail_area = v
                .split(',')
                .nth(3)
                .map(str::trim)
                .filter(|n| !n.is_empty())
                .map(str::to_string);
        } else if let Some(v) = line.strip_prefix("Lateral Weir Centerline=") {
            const KEY: &str = "Lateral Weir Centerline";
            match parse_count(j + 1, KEY, v).and_then(|n| read_fixed(lines, j + 1, n, j + 1, KEY)) {
                Ok((v, next)) => {
                    lat.centerline = pairs(v);
                    j = next;
                    continue;
                }
                Err(_) => lat.unreadable = true,
            }
        }
        j += 1;
    }
    (lat, j)
}

/// `Type RM Length L Ch R = 6 ,...`: a lateral structure.
fn is_lateral_header(line: &str) -> bool {
    line.strip_prefix("Type RM Length L Ch R =")
        .and_then(|v| v.split(',').next())
        .is_some_and(|t| t.trim() == "6")
}

/// Parse a whole plain-text geometry file.
pub fn parse(text: &str) -> Result<GeometryText, GtextError> {
    let lines: Vec<&str> = text.lines().collect();
    let mut out = GeometryText::default();
    let mut i = 0;
    while i < lines.len() {
        let line = lines[i];
        if let Some(v) = line.strip_prefix("Program Version=") {
            out.program_version = Some(v.trim().to_string());
            i += 1;
        } else if line.starts_with("Storage Area=") {
            let (a, next) = parse_area(&lines, i, 0)?;
            out.areas.push(a);
            i = next;
        } else if line.starts_with("BreakLine Name=") {
            let (b, next) = parse_breakline(&lines, i, 0)?;
            out.breaklines.push(b);
            i = next;
        } else if line.starts_with("Connection=") {
            let (c, next) = parse_connection(&lines, i);
            out.connections.push(c);
            i = next;
        } else if is_lateral_header(line) {
            let (l, next) = parse_lateral(&lines, i);
            out.laterals.push(l);
            i = next.max(i + 1);
        } else {
            i += 1;
        }
    }
    Ok(out)
}

/// Parse blocks carried verbatim by a schema-v3 fixture: one area block and
/// any number of breakline blocks. Line numbers are relative to each block.
pub fn parse_blocks(
    area_block: &[String],
    breakline_blocks: &[Vec<String>],
) -> Result<(TextArea, Vec<TextBreakline>), GtextError> {
    let lines: Vec<&str> = area_block.iter().map(String::as_str).collect();
    if !lines
        .first()
        .is_some_and(|l| l.starts_with("Storage Area="))
    {
        return Err(GtextError::MissingHeader {
            expected: "Storage Area=",
        });
    }
    let (area, _) = parse_area(&lines, 0, 0)?;
    let mut bls = Vec::with_capacity(breakline_blocks.len());
    for block in breakline_blocks {
        let lines: Vec<&str> = block.iter().map(String::as_str).collect();
        if !lines
            .first()
            .is_some_and(|l| l.starts_with("BreakLine Name="))
        {
            return Err(GtextError::MissingHeader {
                expected: "BreakLine Name=",
            });
        }
        bls.push(parse_breakline(&lines, 0, 0)?.0);
    }
    Ok((area, bls))
}

#[cfg(test)]
mod tests {
    use super::*;

    // Excerpt in the layout of Muncie.g04 (values abut in the breakline data).
    const SAMPLE: &str = "Geom Title=t
Program Version=5.10
Storage Area=2D Interior Area,406843.948071,1802933.7189807
Storage Area Surface Line= 3
     409537.1821     1802597.314
      409645.143     1802591.258
     409737.8005      1802600.67
Storage Area Type= 0
Storage Area Vol Elev= 2
       1       2       3       4
Storage Area Is2D=-1
Storage Area Point Generation Data=,,50,50
Storage Area 2D Points= 3
         406000.        1805000.         406050.        1805000.
409187.3828495491802433.15772268
2D Face Area Laminar Depth=0.2
2D Face Min Length Ratio=0.07

BreakLine Name=Road 1
BreakLine CellSize Min=0
BreakLine CellSize Max=
BreakLine Near Repeats=2
BreakLine Protection Radius=-1
BreakLine Polyline= 3
409074.7789704671802876.35923891409026.1418876591802817.65931139
408942.2848483341802769.02222858
Storage Area=Other,,
Storage Area Is2D=0
Storage Area Point Generation Data=0,0,,
";

    #[test]
    fn parses_areas_and_breaklines() {
        let g = parse(SAMPLE).unwrap();
        assert_eq!(g.program_version.as_deref(), Some("5.10"));
        assert_eq!(g.areas.len(), 2);
        let a = &g.areas[0];
        assert_eq!(a.name, "2D Interior Area");
        assert_eq!(a.line, 3);
        assert_eq!(a.is_2d, Some(true));
        assert_eq!(
            a.perimeter,
            vec![
                [409537.1821, 1802597.314],
                [409645.143, 1802591.258],
                [409737.8005, 1802600.67]
            ]
        );
        assert_eq!(a.seeds.len(), 3);
        assert_eq!(a.seeds[2], [409187.382849549, 1802433.15772268]);
        let pg = a.point_generation.as_ref().unwrap();
        assert_eq!((pg.shift_dx, pg.shift_dy), (None, None));
        assert_eq!((pg.spacing_dx, pg.spacing_dy), (Some(50.0), Some(50.0)));
        assert_eq!(a.keys["2D Face Min Length Ratio"], "0.07");
        let b = &g.breaklines[0];
        assert_eq!(b.name, "Road 1");
        assert_eq!(b.points[1], [409026.141887659, 1802817.65931139]);
        assert_eq!(b.points[2], [408942.284848334, 1802769.02222858]);
        assert_eq!(b.keys["BreakLine Near Repeats"], "2");
        assert_eq!(b.keys["BreakLine CellSize Max"], "");
        let o = &g.areas[1];
        assert_eq!(o.is_2d, Some(false));
        let pg = o.point_generation.as_ref().unwrap();
        assert_eq!((pg.shift_dx, pg.spacing_dx), (Some(0.0), None));
    }

    /// `Ras.exe` reads Muncie g04 seed 5354's x as one double below the
    /// correctly rounded value (x87 double rounding); HEC-RAS 7.0.1 writes
    /// exactly that value. Ordinary fields agree with the standard parse.
    /// HEC-RAS 7.0.1 `Cell Points` for text seeds whose correctly rounded
    /// double differs: Cummins2D low detail (`735358.184612735`) and 1 m
    /// (`3169169.64086960`, `10102963.3081580`, whose trailing zeros HEC drops
    /// before scaling). Dividing by the exact power gets the last two wrong.
    #[test]
    fn hec_parse_matches_ras_exe_cell_points() {
        assert_eq!(parse_hec_f64("735358.184612735"), Some(735358.1846127349));
        assert_eq!(parse_hec_f64("3169169.64086960"), Some(3169169.6408695998));
        assert_eq!(parse_hec_f64("10102963.3081580"), Some(10102963.308158));
        assert_eq!(parse_hec_f64("3196096.78535654"), Some(3196096.7853565402));
        assert_eq!(parse_hec_f64("9915467.72212731"), Some(9915467.722127311));
    }

    #[test]
    fn hec_parse_double_rounds_like_ras_exe() {
        assert_eq!(
            parse_hec_f64("409870.786106132"),
            Some(f64::from_bits(
                "409870.786106132".parse::<f64>().unwrap().to_bits() - 1
            ))
        );
        for t in [
            "1802194.94068981",
            "0.05000000074506",
            "-12.5",
            "7",
            "1e3",
            "0",
            "-0.0",
            "+2.25",
        ] {
            assert_eq!(parse_hec_f64(t), Some(t.parse::<f64>().unwrap()), "{t}");
        }
        assert!(parse_hec_f64("-0.0").unwrap().is_sign_negative());
        assert_eq!(parse_hec_f64("abc"), None);
        assert_eq!(parse_hec_f64("."), None);
    }

    #[test]
    fn typed_errors() {
        let t = "Storage Area=a,,\nStorage Area 2D Points= 2 \n             1.0             2.0\n2D x=1\n";
        assert!(matches!(
            parse(t),
            Err(GtextError::Truncated {
                expected: 4,
                found: 2,
                ..
            })
        ));
        let t = "Storage Area=a,,\nStorage Area 2D Points= x\n";
        assert!(matches!(parse(t), Err(GtextError::BadCount { .. })));
        let t = "Storage Area=a,,\nStorage Area 2D Points= 1\n            abcd            1.0\n";
        assert!(matches!(
            parse(t),
            Err(GtextError::BadNumber { line: 3, .. })
        ));
        assert!(matches!(
            parse_blocks(&["x".to_string()], &[]),
            Err(GtextError::MissingHeader { .. })
        ));
    }

    /// A line record with more coordinates than it announces would be cut short
    /// without a word: on its last row, or in rows after it.
    #[test]
    fn values_beyond_the_announced_count_are_an_error() {
        let row = "             1.0             2.0             3.0             4.0\n";
        for (count, rows, found) in [(1, 1, 4), (2, 3, 12), (0, 1, 4)] {
            let bl = format!(
                "BreakLine Name=b\nBreakLine Polyline= {count} \n{}",
                row.repeat(rows)
            );
            assert_eq!(
                parse(&bl),
                Err(GtextError::Truncated {
                    line: 2,
                    key: "BreakLine Polyline".into(),
                    expected: 2 * count,
                    found,
                })
            );
            let c = parse(
                &bl.replace("BreakLine Name=b", "Connection=c,,")
                    .replace("BreakLine Polyline", "Connection Line"),
            );
            assert!(c.unwrap().connections[0].unreadable);
        }
        let e = parse(&format!("BreakLine Name=b\nBreakLine Polyline= 1\n{row}")).unwrap_err();
        let said = "line 2: BreakLine Polyline= announced 2 values, but 4 follow";
        assert_eq!(e.to_string(), said);
        // The first column may be blank, and a blank line does not hide values.
        let blank = format!("{:16}{:>16}\n", "", 5.0);
        for (more, found) in [(blank.clone(), 5), (format!("\n{row}"), 8)] {
            let bl = format!("BreakLine Name=b\nBreakLine Polyline= 2\n{row}{more}");
            let Err(GtextError::Truncated {
                expected, found: n, ..
            }) = parse(&bl)
            else {
                panic!("{more:?} was not refused");
            };
            assert_eq!((expected, n), (4, found), "{more:?}");
        }
        // Text or a key after the data is not data.
        for more in ["other text\n", "\nLCMann Time=1.0\n", "\nother 1 2\n", "\n"] {
            let bl = format!("BreakLine Name=b\nBreakLine Polyline= 2\n{row}{more}");
            assert_eq!(
                parse(&bl).unwrap().breaklines[0].points.len(),
                2,
                "{more:?}"
            );
        }
    }

    /// Every record of points: its key, and what a reader makes of a file that
    /// has `record` under this key. The first two and the breakline fail the
    /// file; a connection or lateral is marked unreadable, without an error.
    fn read_each(record: impl Fn(&str) -> String) -> Vec<(&'static str, Result<usize, String>)> {
        let marked = |unreadable: bool, points: &[Point]| {
            (!unreadable)
                .then_some(points.len())
                .ok_or_else(|| "unreadable".to_string())
        };
        let read = |header: &str, key: &str| parse(&format!("{header}\n{}", record(key)));
        let failed = |e: GtextError| e.to_string();
        let (perimeter, seeds) = ("Storage Area Surface Line", "Storage Area 2D Points");
        let (polyline, line) = ("BreakLine Polyline", "Connection Line");
        let lateral = "Lateral Weir Centerline";
        let area = |key: &str| read("Storage Area=a,,", key).map_err(failed);
        vec![
            (
                perimeter,
                area(perimeter).map(|g| g.areas[0].perimeter.len()),
            ),
            (seeds, area(seeds).map(|g| g.areas[0].seeds.len())),
            (
                polyline,
                (read("BreakLine Name=b", polyline).map_err(failed))
                    .map(|g| g.breaklines[0].points.len()),
            ),
            (line, {
                let g = read("Connection=c,,", line).unwrap();
                marked(g.connections[0].unreadable, &g.connections[0].points)
            }),
            (lateral, {
                let g = read("Type RM Length L Ch R = 6 ,1,,,", lateral).unwrap();
                marked(g.laterals[0].unreadable, &g.laterals[0].centerline)
            }),
        ]
    }

    /// A record that ends before the announced count is refused, whatever
    /// follows the end: values after a blank line are not part of it.
    #[test]
    fn a_short_record_is_refused_whatever_follows_it() {
        let row = |x: f64, y: f64| format!("{x:>16}{y:>16}\n");
        let (two, third) = (row(100., 200.) + &row(900., 200.), row(900., 800.));
        let corrupt = format!("{:>16}{:>16}\n", "not a number", 800.);
        let ends = [
            String::new(),
            format!("\n{third}"),
            format!("   \n{third}"),
            format!("\t\n{third}"),
            format!("\n\n{third}"),
            format!("\n{corrupt}"),
            format!("Other=1\n{third}"),
            format!("\n{third}{third}"),
        ];
        // (announced, rows before the end, values read)
        for (announced, before, found) in
            [(3, &two, 4), (3, &String::new(), 0), (1, &String::new(), 0)]
        {
            for end in &ends {
                for (key, got) in read_each(|key| format!("{key}= {announced} \n{before}{end}")) {
                    let why = match key {
                        "Connection Line" | "Lateral Weir Centerline" => "unreadable".to_string(),
                        _ => format!(
                            "line 2: {key}= announced {} values, found {found}",
                            2 * announced
                        ),
                    };
                    assert_eq!(got, Err(why), "{key}: {before:?} {end:?}");
                }
            }
        }
        // The whole record is read, and a blank line after it changes nothing.
        for end in ["", "\n", " \t \n\n", "\nOther=1\n"] {
            for (key, got) in read_each(|key| format!("{key}= 3 \n{two}{third}{end}")) {
                assert_eq!(got, Ok(3), "{key}: {end:?}");
            }
        }
    }

    /// Counts and numbers out of range are errors like other bad ones, wherever
    /// they stand.
    #[test]
    fn numbers_out_of_range_are_errors() {
        let row = format!("{:>16}{:>16}\n", 1., 2.);
        for count in [
            "9223372036854775808",
            "18446744073709551615",
            "1e3",
            "-1",
            "1".repeat(40).as_str(),
        ] {
            // The first record, or a second one after a good one.
            for before in ["", "good"] {
                for (key, got) in read_each(|key| match before {
                    "" => format!("{key}={count}\n{row}"),
                    _ => format!("{key}= 1\n{row}{key}={count}\n{row}"),
                }) {
                    let line = if before.is_empty() { 2 } else { 4 };
                    let why = match key {
                        "Connection Line" | "Lateral Weir Centerline" => "unreadable".to_string(),
                        _ => format!("line {line}: {key}= count {count:?} is not an integer"),
                    };
                    assert_eq!(got, Err(why), "{key}: {count}");
                }
            }
        }
        // As many points as a count can announce: the record is short.
        for (_, got) in read_each(|key| format!("{key}=9223372036854775807\n{row}")) {
            assert!(got.is_err());
        }
        let huge = [
            "1e999",
            "-1e999",
            "1.5e2147483647",
            "1e2147483648",
            "9e99999999999999",
        ];
        let tiny = ["1e-999", "1e-2147483648", "1.2e-2147483648"];
        for number in huge {
            assert_eq!(parse_hec_f64(number), None, "{number}");
            assert_eq!(parse_hec_f64(&format!("{}{number}", "1".repeat(20))), None);
        }
        for number in tiny {
            assert_eq!(parse_hec_f64(number), Some(0.0), "{number}");
        }
        for number in huge
            .iter()
            .chain(&tiny)
            .chain(&["1.2e-99999999999", "-.5", "3.", "+7E+1"])
        {
            // In the record, where it is read or refused, and beyond it, where it
            // is one value too many. The first column may be blank.
            for (key, got) in read_each(|key| format!("{key}= 1\n{:>16}{number:>16}\n", 1.)) {
                assert_eq!(
                    got.is_ok(),
                    parse_hec_f64(number).is_some(),
                    "{key}: {number}"
                );
            }
            for first in ["", "5"] {
                let more = format!("{first:>16}{number:>16}\n");
                for (key, got) in read_each(|key| format!("{key}= 1\n{row}\n{more}")) {
                    assert!(got.is_err(), "{key}: {more:?} was not refused");
                }
            }
        }
    }

    /// What has the form of a number is a value of a record, also if it is out of
    /// range.
    #[test]
    fn a_number_is_known_by_its_form() {
        let numbers = [
            "1e999",
            "9e99999999999999",
            "1.2e-99999999999",
            "-.5",
            "3.",
            "+7E+1",
        ];
        for number in numbers {
            assert!(is_number(number), "{number}");
        }
        for text in [
            "", ".", "-", "e5", "1e", "1e+", "1.2.3", "--1", "1 2", "NaN", "inf", "0x1",
        ] {
            assert!(!is_number(text), "{text:?}");
            assert_eq!(parse_hec_f64(text), None, "{text:?}");
        }
    }

    /// A block has one line: a second record with other points is refused, for
    /// one of the two would be lost.
    #[test]
    fn a_second_line_record_in_a_block_is_an_error() {
        let rec = |x: f64, n: usize| {
            let rows: String = (0..n).map(|i| format!("{x:>16}{i:>16}\n")).collect();
            format!("BreakLine Polyline= {n}\n{rows}")
        };
        let block =
            |a: &str, b: &str| format!("BreakLine Name=b\n{a}BreakLine Near Repeats=1\n{b}");
        let connection = |t: &str| {
            let t = t.replace("BreakLine Name=b", "Connection=b,,");
            let g = parse(&t.replace("BreakLine Polyline", "Connection Line")).unwrap();
            g.connections[0].clone()
        };
        for (second, found) in [(rec(2.0, 2), 8), (rec(1.0, 3), 10)] {
            let t = block(&rec(1.0, 2), &second);
            assert_eq!(
                parse(&t),
                Err(GtextError::Truncated {
                    line: 2,
                    key: "BreakLine Polyline".into(),
                    expected: 4,
                    found,
                })
            );
            assert!(connection(&t).unreadable);
        }
        // The same record again, or an empty one, loses nothing. The error is at
        // the first of the two records that have points.
        let (line, empty) = (rec(1.0, 2), rec(0.0, 0));
        let error = parse(&block(&(empty.clone() + &line), &rec(2.0, 2))).unwrap_err();
        assert!(
            matches!(error, GtextError::Truncated { line: 3, .. }),
            "{error}"
        );
        for (a, b) in [(&line, &line), (&line, &empty), (&empty, &line)] {
            let t = block(a, b);
            assert_eq!(parse(&t).unwrap().breaklines[0].points.len(), 2);
            let c = connection(&t);
            assert_eq!((c.points.len(), c.unreadable), (2, false));
        }
    }

    /// Lock lines that say the same are one lock; those that do not are none,
    /// whatever their order and whatever follows them.
    #[test]
    fn contradictory_lock_lines_are_not_a_lock() {
        for (values, kept, lock) in [
            (&["-1", "-1"][..], "-1", Some(true)),
            (&["-1", "1", "true"], "true", Some(true)),
            (&["0", "false"], "false", Some(false)),
            (&["0", "-1"], "0 and -1", None),
            (&["-1", "0"], "-1 and 0", None),
            (&["0", "-1", "-1"], "0 and -1 and -1", None),
            (&["maybe", "0"], "maybe and 0", None),
            (&["0", ""], "0 and ", None),
        ] {
            let lines: String = values.iter().map(|v| format!("2D Locked={v}\n")).collect();
            let g = parse(&format!(
                "Storage Area=A,,\nStorage Area Is2D=-1\n{lines}2D Composite LC=0\n"
            ))
            .unwrap();
            let keys = &g.areas[0].keys;
            assert_eq!(keys["2D Locked"], kept, "{values:?}");
            assert_eq!(parse_locked(&keys["2D Locked"]), lock, "{values:?}");
            assert_eq!(keys["2D Composite LC"], "0");
        }
    }

    #[test]
    fn parses_fixture_blocks() {
        let area: Vec<String> = SAMPLE.lines().skip(2).take(15).map(String::from).collect();
        let bl: Vec<String> = SAMPLE.lines().skip(18).take(8).map(String::from).collect();
        let (a, b) = parse_blocks(&area, &[bl]).unwrap();
        assert_eq!(a.seeds.len(), 3);
        assert_eq!(b[0].points.len(), 3);
    }

    #[test]
    fn parse_threaded_matches_single_threaded_and_preserves_errors() {
        use std::fmt::Write;
        // Large enough to split across multiple `map_ranges` chunks (> 1024 lines).
        let n_pts = 5000usize;
        let mut doc = String::from("Storage Area=Big,,\nStorage Area Is2D=-1\n");
        writeln!(&mut doc, "Storage Area 2D Points= {n_pts} ").unwrap();
        for i in 0..n_pts {
            let x = 735358.184612735 + (i as f64) * 0.25;
            let y = 3169169.64086960 - (i as f64) * 0.125;
            write!(&mut doc, "{x:>16}{y:>16}").unwrap();
            if i % 2 == 1 || i + 1 == n_pts {
                doc.push('\n');
            }
        }
        doc.push_str("2D Locked=-1\n");
        let t1 = crate::par::with_threads(1, || parse(&doc)).unwrap();
        let t8 = crate::par::with_threads(8, || parse(&doc)).unwrap();
        assert_eq!(t1, t8);
        assert_eq!(t1.areas[0].seeds.len(), n_pts);

        // Two bad numbers on different lines (far apart so different worker chunks
        // see them): the earliest line must win regardless of thread count.
        let mut bad2 = doc.clone();
        bad2 = bad2.replacen("735358.184612735", "     bad_first  ", 1);
        let pos_late = bad2.len() - 80;
        let bad2 = format!(
            "{}     bad_second {}",
            &bad2[..pos_late],
            &bad2[pos_late + 16..]
        );
        let e1 = crate::par::with_threads(1, || parse(&bad2)).unwrap_err();
        let e8 = crate::par::with_threads(8, || parse(&bad2)).unwrap_err();
        assert_eq!(e1, e8);
        assert!(matches!(e1, GtextError::BadNumber { line: 4, .. }));

        // BadNumber before Truncated: BadNumber must win, matching sequential scan.
        let mut trunc_bad = String::from("Storage Area=B,,\nStorage Area 2D Points= 3000\n");
        for i in 0..1500 {
            if i == 1200 {
                trunc_bad.push_str("        not_num              2.0\n");
            } else {
                trunc_bad.push_str("             1.0             2.0\n");
            }
        }
        let e1 = crate::par::with_threads(1, || parse(&trunc_bad)).unwrap_err();
        let e8 = crate::par::with_threads(8, || parse(&trunc_bad)).unwrap_err();
        assert_eq!(e1, e8);
        assert!(matches!(e1, GtextError::BadNumber { line: 1203, .. }));
    }
}
