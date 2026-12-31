//! Consistent edits of HEC-RAS plain-text geometry (`.g##`) for an externally
//! generated mesh: the area's `Storage Area 2D Points=` block becomes the mesh's
//! cell centers, `2D Locked=` is set as the run resolved it, and (face_centric
//! only) the
//! `Storage Area Surface Line=` block becomes the mesh perimeter. Every other
//! line, including every mesh-generation setting, is copied unchanged.
//!
//! Geometry text is ASCII/Latin-1. Bytes are mapped 1:1 to `char`s and back, so
//! non-ASCII bytes survive unchanged. Line endings (`\r\n` or `\n`) are kept.

use super::PipelineError;
use crate::geom::Point;
use crate::gtext::{self, FIELD_WIDTH};
use std::fmt::Write as _;

/// Bytes to a 1:1 Latin-1 string.
pub fn decode(bytes: &[u8]) -> String {
    if bytes.is_ascii() {
        // Every ASCII byte (0..=127) encodes to the identical single UTF-8 byte.
        return String::from_utf8(bytes.to_vec()).expect("ASCII is valid UTF-8");
    }
    bytes.iter().map(|&b| b as char).collect()
}

/// A Latin-1 string back to bytes (every char is < 256 by construction).
pub fn encode(text: &str) -> Vec<u8> {
    if text.is_ascii() {
        return text.as_bytes().to_vec();
    }
    text.chars().map(|c| c as u32 as u8).collect()
}

/// Stack buffer capturing formatted float bytes up to `FIELD_WIDTH` without
/// heap allocation.
struct FieldBuf {
    buf: [u8; FIELD_WIDTH],
    len: usize,
    overflow: bool,
}

impl FieldBuf {
    fn new() -> Self {
        Self {
            buf: [0; FIELD_WIDTH],
            len: 0,
            overflow: false,
        }
    }

    fn reset(&mut self) {
        self.len = 0;
        self.overflow = false;
    }

    fn as_str(&self) -> &str {
        debug_assert!(!self.overflow);
        std::str::from_utf8(&self.buf[..self.len]).expect("float formatting is ASCII")
    }
}

impl std::fmt::Write for FieldBuf {
    fn write_str(&mut self, s: &str) -> std::fmt::Result {
        let b = s.as_bytes();
        if self.overflow || self.len + b.len() > FIELD_WIDTH {
            self.overflow = true;
        } else {
            self.buf[self.len..self.len + b.len()].copy_from_slice(b);
            self.len += b.len();
        }
        Ok(())
    }
}

/// Format `v` into an unpadded stack buffer matching `format_field`'s exact
/// width selection rules.
fn format_field_buf(v: f64) -> Result<FieldBuf, PipelineError> {
    if !v.is_finite() {
        return Err(PipelineError::Input(format!(
            "non-finite coordinate {v} cannot be written to geometry text"
        )));
    }
    let mut fb = FieldBuf::new();
    let _ = write!(&mut fb, "{v}");
    if !fb.overflow {
        return Ok(fb);
    }
    // The widest `{v:.d$}` that fits. With `d` decimals the text has at
    // least the sign, the integer digits of |v| (rounding never removes
    // one), the point and `d` digits, so every `d` above `widest` is too
    // long and the scan can start there: the result is the same.
    let a = v.abs();
    let mut digits = 1usize;
    let mut p = 10.0_f64;
    while digits < 23 && a >= p {
        digits += 1;
        p *= 10.0;
    }
    let sign = usize::from(v < 0.0);
    let widest = if digits >= 23 {
        FIELD_WIDTH
    } else {
        (FIELD_WIDTH - 1)
            .saturating_sub(sign + digits)
            .min(FIELD_WIDTH)
    };
    for d in (0..=widest).rev() {
        fb.reset();
        let _ = write!(&mut fb, "{v:.d$}");
        if !fb.overflow {
            return Ok(fb);
        }
    }
    Err(PipelineError::Input(format!(
        "coordinate {v} does not fit a {FIELD_WIDTH}-character field"
    )))
}

/// Append one right-aligned 16-character field directly onto `out`.
fn push_field(out: &mut String, v: f64) -> Result<(), PipelineError> {
    let fb = format_field_buf(v)?;
    const SPACES: &str = "                ";
    let pad = FIELD_WIDTH - fb.len;
    if pad > 0 {
        out.push_str(&SPACES[..pad]);
    }
    out.push_str(fb.as_str());
    Ok(())
}

/// Format a coordinate into one right-aligned 16-character field, as HEC-RAS
/// writes them. The shortest round-trip representation is used when it fits,
/// so values read from a `.g##` are written back exactly; otherwise the value
/// is rounded to the most decimals that fit.
pub fn format_field(v: f64) -> Result<String, PipelineError> {
    let mut out = String::with_capacity(FIELD_WIDTH);
    push_field(&mut out, v)?;
    Ok(out)
}

/// The value HEC-RAS will read back from the field [`format_field`] writes
/// ([`crate::gtext::parse_hec_f64`]).
pub fn round_to_field(v: f64) -> Result<f64, PipelineError> {
    let fb = format_field_buf(v)?;
    let s = fb.as_str();
    crate::gtext::parse_hec_f64(s)
        .ok_or_else(|| PipelineError::Internal(format!("re-parse of {s:?}")))
}

/// Round every point to its text representation. Each point rounds
/// independently; ranges merge in exact index order and return the first error.
pub fn round_points(points: &[Point]) -> Result<Vec<Point>, PipelineError> {
    let parts: Vec<Result<Vec<Point>, PipelineError>> =
        crate::par::map_ranges(points.len(), 4096, |range| {
            let mut out = Vec::with_capacity(range.len());
            for p in &points[range] {
                out.push([round_to_field(p[0])?, round_to_field(p[1])?]);
            }
            Ok(out)
        });
    if parts.len() == 1 {
        return parts.into_iter().next().unwrap();
    }
    let mut out = Vec::with_capacity(points.len());
    for part in parts {
        out.extend(part?);
    }
    Ok(out)
}

/// Edits for one area.
#[derive(Debug, Clone)]
pub struct AreaTextEdit {
    pub area: String,
    /// New `Storage Area 2D Points=` values (cell centers).
    pub seeds: Vec<Point>,
    /// New `Storage Area Surface Line=` values, in the order to store
    /// (HEC-RAS stores perimeters clockwise), or `None` to keep the perimeter.
    pub perimeter: Option<Vec<Point>>,
    /// Set `2D Locked=-1` (`true`), or remove a key that locks the area
    /// (`false`; an authored `2D Locked=0` stays).
    pub locked: bool,
    /// New `2D Face Min Length Ratio=` (repair ratio escalation), or `None`
    /// to keep the key as it is.
    pub min_face_length_ratio: Option<f64>,
    /// New `Storage Area 2D PointsPerimeterTime=` so HEC-RAS's
    /// `ExistsAndIsCurrent` check matches the HDF `Data Date`, or `None` to
    /// keep the key as it is.
    pub points_perimeter_time: Option<String>,
    /// A new area (a further part of a split mesh): its block is a copy of
    /// this area's block, renamed, inserted after the block of `insert_after`.
    pub clone_of: Option<String>,
    pub insert_after: Option<String>,
    /// A new 2D area that is not in the geometry text yet (`--create-area`):
    /// its block is created ([`new_area_block`]) before the edit applies.
    pub create: Option<NewArea>,
}

/// Settings of a 2D area created in the geometry text.
#[derive(Debug, Clone, PartialEq)]
pub struct NewArea {
    /// `Storage Area Point Generation Data=` spacing (nominal cell size; the
    /// area is locked, so HEC-RAS does not regenerate points from it).
    pub spacing: f64,
    /// `Storage Area Mannings=`.
    pub mannings: f64,
}

/// HEC-RAS's default 2D tolerances and the keys it writes for a new 2D area
/// (as in HEC-RAS 7.0.1 geometry text, for example Muncie `g04`).
const NEW_AREA_KEYS: &[(&str, &str)] = &[
    ("Storage Area Type", " 0 "),
    ("Storage Area Area", ""),
    ("Storage Area Min Elev", ""),
    ("Storage Area Is2D", "-1"),
];
const NEW_AREA_TOLERANCES: &[(&str, &str)] = &[
    ("2D Cell Volume Filter Tolerance", "0.01"),
    ("2D Cell Minimum Area Fraction", "0.01"),
    ("2D Face Profile Filter Tolerance", "0.01"),
    ("2D Face Area Elevation Profile Filter Tolerance", "0.01"),
    ("2D Face Area Elevation Conveyance Ratio", "0.02"),
    ("2D Face Area Laminar Depth", "0.2"),
];

/// The block of a new 2D area `name` (empty perimeter and points; the edit
/// fills them), inserted before the first global section of `text`.
pub fn new_area_block(
    text: &str,
    name: &str,
    a: &NewArea,
    center: Point,
) -> Result<String, PipelineError> {
    let nl = if text.contains("\r\n") { "\r\n" } else { "\n" };
    let lines: Vec<&str> = text.split_inclusive('\n').collect();
    if block_range(&lines, name).is_some() {
        return Err(PipelineError::Text(format!(
            "storage area {name:?} already exists in the geometry text"
        )));
    }
    if name.contains(',') || name.trim() != name || name.is_empty() || name.len() > 16 {
        return Err(PipelineError::Input(format!(
            "new 2D area name {name:?}: HEC-RAS needs 1 to 16 characters, no comma and no leading or trailing space"
        )));
    }
    let f = |v: f64| -> Result<String, PipelineError> { Ok(format_field(v)?.trim().to_string()) };
    let spacing = if a.spacing.is_finite() && a.spacing > 0.0 {
        f(a.spacing)?
    } else {
        String::new()
    };
    let mut block = vec![
        format!(
            "Storage Area={name},{},{}{nl}",
            f(center[0])?,
            f(center[1])?
        ),
        format!("Storage Area Surface Line= 0 {nl}"),
    ];
    block.extend(NEW_AREA_KEYS.iter().map(|(k, v)| format!("{k}={v}{nl}")));
    block.push(format!(
        "Storage Area Point Generation Data=,,{spacing},{spacing}{nl}"
    ));
    block.push(format!("Storage Area 2D Points= 0 {nl}"));
    block.push(format!("Storage Area Mannings={}{nl}", a.mannings));
    block.extend(
        NEW_AREA_TOLERANCES
            .iter()
            .map(|(k, v)| format!("{k}={v}{nl}")),
    );
    block.push(nl.to_string());
    // Before the first global section (breaklines, land cover, settings),
    // after the header and every existing area.
    let at = lines
        .iter()
        .position(|l| {
            let k = line_key(l);
            k.starts_with("BreakLine Name=")
                || k.starts_with("BC Line Name=")
                || k.starts_with("LCMann Time=")
                || k.starts_with("Chan Stop Cuts=")
                || k.starts_with("Use User Specified Reach Order=")
        })
        .unwrap_or(lines.len());
    let mut out: String = lines[..at].concat();
    if !out.is_empty() && !out.ends_with('\n') {
        out.push_str(nl);
    }
    out.push_str(&block.concat());
    out.push_str(&lines[at..].concat());
    Ok(out)
}

fn line_key(l: &str) -> &str {
    l.trim_end_matches(['\r', '\n'])
}

fn area_name_of(line: &str) -> Option<&str> {
    line_key(line)
        .strip_prefix("Storage Area=")
        .and_then(|r| r.split(',').next())
        .map(str::trim)
}

/// Number of non-blank 16-character fields on a data line.
fn fields_on(line: &str) -> usize {
    let l = line_key(line);
    if l.is_ascii() {
        l.as_bytes()
            .chunks(FIELD_WIDTH)
            .filter(|c| c.iter().any(|&b| !(b as char).is_whitespace()))
            .count()
    } else {
        let chars: Vec<char> = l.chars().collect();
        chars
            .chunks(FIELD_WIDTH)
            .filter(|c| c.iter().any(|ch| !ch.is_whitespace()))
            .count()
    }
}

/// Format fixed-width coordinate lines into one contiguous string. Line ranges
/// format independently in parallel and concatenate in exact point order,
/// returning the earliest formatting error on failure.
fn format_points_block(
    points: &[Point],
    per_line: usize,
    nl: &str,
) -> Result<String, PipelineError> {
    let n_lines = points.len().div_ceil(per_line);
    if n_lines == 0 {
        return Ok(String::new());
    }
    let parts: Vec<Result<String, PipelineError>> =
        crate::par::map_ranges(n_lines, 2048, |line_range| {
            let p_start = line_range.start * per_line;
            let p_end = (line_range.end * per_line).min(points.len());
            let slice = &points[p_start..p_end];
            let cap = slice.len() * 2 * FIELD_WIDTH + line_range.len() * nl.len();
            let mut s = String::with_capacity(cap);
            for chunk in slice.chunks(per_line) {
                for p in chunk {
                    push_field(&mut s, p[0])?;
                    push_field(&mut s, p[1])?;
                }
                s.push_str(nl);
            }
            Ok(s)
        });
    if parts.len() == 1 {
        return parts.into_iter().next().unwrap();
    }
    let mut ok_parts = Vec::with_capacity(parts.len());
    let mut total = 0usize;
    for part in parts {
        let s = part?;
        total += s.len();
        ok_parts.push(s);
    }
    let mut out = String::with_capacity(total);
    for s in ok_parts {
        out.push_str(&s);
    }
    Ok(out)
}

/// One element of an edited area block: either a borrowed line from the source
/// text, a small owned key line, or a pre-formatted coordinate block kept as a
/// single contiguous string to avoid hundreds of thousands of per-line strings.
enum Piece<'a> {
    Line(&'a str),
    Owned(String),
    DataBlock { header: String, body: String },
}

impl<'a> Piece<'a> {
    /// The header / key line of this piece (data blocks never contain `=`).
    fn key_line(&self) -> &str {
        match self {
            Piece::Line(s) => s,
            Piece::Owned(s) => s,
            Piece::DataBlock { header, .. } => header,
        }
    }

    fn byte_len(&self) -> usize {
        match self {
            Piece::Line(s) => s.len(),
            Piece::Owned(s) => s.len(),
            Piece::DataBlock { header, body } => header.len() + body.len(),
        }
    }

    fn push_into(&self, out: &mut String) {
        match self {
            Piece::Line(s) => out.push_str(s),
            Piece::Owned(s) => out.push_str(s),
            Piece::DataBlock { header, body } => {
                out.push_str(header);
                out.push_str(body);
            }
        }
    }
}

/// Replace the `key= N` block (header plus fixed-width data) inside `body`, or
/// insert it after the first present anchor key. Returns whether a block existed.
fn replace_points_block<'a>(
    body: &mut Vec<Piece<'a>>,
    key: &str,
    points: &[Point],
    per_line: usize,
    anchors: &[&str],
    nl: &str,
) -> Result<bool, PipelineError> {
    let header = format!("{key}= {} {nl}", points.len());
    let data = format_points_block(points, per_line, nl)?;
    let prefix = format!("{key}=");
    if let Some(at) = body
        .iter()
        .position(|p| line_key(p.key_line()).starts_with(&prefix))
    {
        let old = line_key(body[at].key_line())[prefix.len()..].trim();
        let n_old: usize = old
            .parse()
            .map_err(|_| PipelineError::Text(format!("{key}= count {old:?} is not an integer")))?;
        let end = match &body[at] {
            Piece::DataBlock { .. } => at + 1,
            _ => {
                let mut seen = 0usize;
                let mut i = at + 1;
                while seen < n_old.saturating_mul(2) && i < body.len() {
                    if matches!(body[i], Piece::DataBlock { .. }) {
                        break;
                    }
                    let l = line_key(body[i].key_line());
                    if l.contains('=') || l.trim().is_empty() {
                        break;
                    }
                    seen += fields_on(l);
                    i += 1;
                }
                i
            }
        };
        body.splice(
            at..end,
            std::iter::once(Piece::DataBlock { header, body: data }),
        );
        return Ok(true);
    }
    let at = anchors
        .iter()
        .find_map(|a| {
            body.iter()
                .position(|p| line_key(p.key_line()).starts_with(a))
        })
        .map_or(body.len(), |i| i + 1);
    body.insert(at, Piece::DataBlock { header, body: data });
    Ok(false)
}

/// Set `key=value` in an area block: replace the key's line, or insert it
/// before the block's trailing blank lines.
fn set_key<'a>(body: &mut Vec<Piece<'a>>, key: &str, value: &str, nl: &str) {
    let line = format!("{key}={value}{nl}");
    let prefix = format!("{key}=");
    if let Some(i) = body
        .iter()
        .position(|p| line_key(p.key_line()).starts_with(&prefix))
    {
        body[i] = Piece::Owned(line);
        return;
    }
    let mut at = body.len();
    while at > 1 && body[at - 1].key_line().trim().is_empty() {
        at -= 1;
    }
    body.insert(at, Piece::Owned(line));
}

/// Set or remove `2D Locked=-1` directly inside `body`, matching
/// `crate::export::set_locked_in_geometry_text` byte for byte without
/// re-splitting the entire geometry text.
fn set_locked_in_body<'a>(
    body: &mut Vec<Piece<'a>>,
    area: &str,
    locked: bool,
    nl: &str,
) -> Result<(), PipelineError> {
    if !body
        .iter()
        .any(|p| line_key(p.key_line()).trim() == "Storage Area Is2D=-1")
    {
        return Err(PipelineError::Text(
            crate::export::ExportError::Input(format!(
                "storage area {area:?} is not a 2D flow area"
            ))
            .to_string(),
        ));
    }
    body.retain(|p| !crate::export::replaces_lock_line(line_key(p.key_line()), locked));
    if locked {
        const ANCHORS: &[&str] = &[
            "2D Composite LC=",
            "2D Multiple Face Mann n=",
            "2D Face Area Laminar Depth=",
            "2D Face Min Length Ratio=",
            "2D Face Area Elevation Conveyance Ratio=",
            "2D Face Area Elevation Profile Filter Tolerance=",
            "2D Face Profile Filter Tolerance=",
            "2D Cell Minimum Area Fraction=",
            "2D Cell Volume Filter Tolerance=",
            "Storage Area Mannings=",
        ];
        let at = ANCHORS
            .iter()
            .find_map(|a| {
                body.iter()
                    .rposition(|p| line_key(p.key_line()).starts_with(a))
            })
            .map(|i| i + 1)
            .unwrap_or_else(|| {
                body.iter()
                    .rposition(|p| !line_key(p.key_line()).trim().is_empty())
                    .map_or(body.len(), |i| i + 1)
            });
        body.insert(at, Piece::Owned(format!("2D Locked=-1{nl}")));
    }
    Ok(())
}

/// Polylines that tie a 2D area to the rest of the model, read from the
/// geometry text: lateral weir centerlines (`Lateral Weir Centerline=`),
/// area connection lines (`Connection Line=`) and boundary-condition lines
/// (`BC Line Arc=`). A split face_centric mesh keeps its hole cuts away from
/// them.
pub fn connection_lines(text: &str) -> Vec<Vec<Point>> {
    const KEYS: [&str; 3] = [
        "Lateral Weir Centerline=",
        "Connection Line=",
        "BC Line Arc=",
    ];
    let lines: Vec<&str> = text.split_inclusive('\n').collect();
    let mut out = Vec::new();
    let mut i = 0;
    while i < lines.len() {
        let l = line_key(lines[i]);
        let Some(rest) = KEYS.iter().find_map(|k| l.strip_prefix(k)) else {
            i += 1;
            continue;
        };
        // As many as there are: the count can be anything.
        let n = rest.trim().parse().unwrap_or(0usize).saturating_mul(2);
        let mut vals: Vec<f64> = Vec::new();
        let mut j = i + 1;
        while vals.len() < n && j < lines.len() {
            let d = line_key(lines[j]);
            if d.contains('=') {
                break;
            }
            let chars: Vec<char> = d.chars().collect();
            for c in chars.chunks(FIELD_WIDTH) {
                let f: String = c.iter().collect();
                if let Ok(v) = f.trim().parse::<f64>() {
                    vals.push(v);
                }
            }
            j += 1;
        }
        let pts: Vec<Point> = vals.as_chunks::<2>().0.to_vec();
        if pts.len() >= 2 {
            out.push(pts);
        }
        i = j.max(i + 1);
    }
    out
}

/// Line range of the `Storage Area=` block of `area`.
fn block_range(lines: &[&str], area: &str) -> Option<(usize, usize)> {
    let start = lines.iter().position(|l| area_name_of(l) == Some(area))?;
    let end = (start + 1..lines.len())
        .find(|&i| {
            let l = line_key(lines[i]);
            l.starts_with("Storage Area=")
                || l.starts_with("Connection=")
                || l.starts_with("River Reach=")
                || l.starts_with("BreakLine Name=")
                || l.starts_with("BC Line Name=")
                || l.starts_with("LCMann Time=")
                || l.starts_with("LCMann Region Time=")
                || l.starts_with("Chan Stop Cuts=")
                || l.starts_with("Use User Specified Reach Order=")
        })
        .unwrap_or(lines.len());
    Some((start, end))
}

/// Insert a copy of area `src`'s block, renamed `name`, after the block of
/// `after`.
fn clone_block(text: &str, src: &str, after: &str, name: &str) -> Result<String, PipelineError> {
    let lines: Vec<&str> = text.split_inclusive('\n').collect();
    if block_range(&lines, name).is_some() {
        return Err(PipelineError::Text(format!(
            "storage area {name:?} already exists in the geometry text"
        )));
    }
    let missing = |a: &str| PipelineError::Text(format!("storage area {a:?} not in geometry text"));
    let (s0, s1) = block_range(&lines, src).ok_or_else(|| missing(src))?;
    let (_, at) = block_range(&lines, after).ok_or_else(|| missing(after))?;
    let mut block: Vec<String> = lines[s0..s1].iter().map(|l| l.to_string()).collect();
    let head = block[0].clone();
    let body = &head["Storage Area=".len()..];
    let rest = match body.find(',') {
        Some(k) => body[k..].to_string(),
        None => body[line_key(body).len()..].to_string(),
    };
    block[0] = format!("Storage Area={name}{rest}");
    let mut out: String = lines[..at].concat();
    out.push_str(&block.concat());
    out.push_str(&lines[at..].concat());
    Ok(out)
}

/// Apply `edits` to geometry `text`. Areas not named in `edits` are untouched.
pub fn apply(text: &str, edits: &[AreaTextEdit]) -> Result<String, PipelineError> {
    let nl = if text.contains("\r\n") { "\r\n" } else { "\n" };
    let mut text = text.to_string();
    for e in edits {
        if let Some(n) = &e.create {
            let center = e.perimeter.as_deref().map_or([0.0, 0.0], |p| {
                let k = p.len().max(1) as f64;
                let s = p.iter().fold([0.0, 0.0], |s, q| [s[0] + q[0], s[1] + q[1]]);
                [s[0] / k, s[1] / k]
            });
            text = new_area_block(&text, &e.area, n, center)?;
        }
        if let Some(src) = &e.clone_of {
            text = clone_block(
                &text,
                src,
                e.insert_after.as_deref().unwrap_or(src),
                &e.area,
            )?;
        }
        let lines: Vec<&str> = text.split_inclusive('\n').collect();
        let start = lines
            .iter()
            .position(|l| area_name_of(l) == Some(e.area.as_str()))
            .ok_or_else(|| {
                PipelineError::Text(format!("storage area {:?} not in geometry text", e.area))
            })?;
        let end = (start + 1..lines.len())
            .find(|&i| {
                let l = line_key(lines[i]);
                l.starts_with("Storage Area=")
                    || l.starts_with("Connection=")
                    || l.starts_with("River Reach=")
                    || l.starts_with("BreakLine Name=")
                    || l.starts_with("BC Line Name=")
                    || l.starts_with("LCMann Time=")
                    || l.starts_with("LCMann Region Time=")
                    || l.starts_with("Chan Stop Cuts=")
                    || l.starts_with("Use User Specified Reach Order=")
            })
            .unwrap_or(lines.len());
        let mut body: Vec<Piece<'_>> = lines[start..end].iter().copied().map(Piece::Line).collect();
        if let Some(per) = &e.perimeter {
            replace_points_block(
                &mut body,
                "Storage Area Surface Line",
                per,
                1,
                &["Storage Area="],
                nl,
            )?;
        }
        replace_points_block(
            &mut body,
            "Storage Area 2D Points",
            &e.seeds,
            2,
            &[
                "Storage Area Point Generation Data=",
                "Storage Area Is2D=",
                "Storage Area Min Elev=",
            ],
            nl,
        )?;
        if let Some(r) = e.min_face_length_ratio {
            set_key(&mut body, "2D Face Min Length Ratio", &format!("{r}"), nl);
        }
        if let Some(ts) = &e.points_perimeter_time {
            set_key(&mut body, "Storage Area 2D PointsPerimeterTime", ts, nl);
        }
        // `set_locked_in_geometry_text` uses the same area-block end except it
        // does not stop at `BC Line Name=` / `LCMann Region Time=`. In the
        // universal case where the next line is not one of those two, apply
        // `2D Locked=` directly to `body` to avoid re-splitting the entire file.
        let same_block_end = end == lines.len() || {
            let next = line_key(lines[end]);
            !next.starts_with("BC Line Name=") && !next.starts_with("LCMann Region Time=")
        };
        if same_block_end {
            set_locked_in_body(&mut body, &e.area, e.locked, nl)?;
        }
        let head_len: usize = lines[..start].iter().map(|s| s.len()).sum();
        let body_len: usize = body.iter().map(Piece::byte_len).sum();
        let tail_len: usize = lines[end..].iter().map(|s| s.len()).sum();
        let mut out = String::with_capacity(head_len + body_len + tail_len);
        for s in &lines[..start] {
            out.push_str(s);
        }
        for p in &body {
            p.push_into(&mut out);
        }
        for s in &lines[end..] {
            out.push_str(s);
        }
        text = if same_block_end {
            out
        } else {
            crate::export::set_locked_in_geometry_text(&out, &e.area, e.locked)
                .map_err(|err| PipelineError::Text(err.to_string()))?
        };
    }
    Ok(text)
}

/// Whether the area's `2D Locked=` key is what an edit writes for `locked`.
fn lock_written(y: &gtext::TextArea, locked: bool) -> bool {
    match y.keys.get("2D Locked").map(|v| v.trim()) {
        None => !locked,
        Some("-1") => locked,
        Some(v) => !locked && crate::export::parse_locked(v) == Some(false),
    }
}

/// Re-parse `new` and check it against `old` and `edits`: edited areas carry
/// exactly the new seeds (and perimeter) and the lock key; everything else
/// parsed from the file (other areas, breaklines, every other key) is unchanged.
pub fn verify(old: &str, new: &str, edits: &[AreaTextEdit]) -> Result<(), PipelineError> {
    let a = gtext::parse(old).map_err(|e| PipelineError::Text(e.to_string()))?;
    verify_parsed(&a, new, edits)
}

fn points_eq_bits(a: &[Point], b: &[Point]) -> bool {
    a.len() == b.len()
        && a.iter()
            .zip(b)
            .all(|(p, q)| p[0].to_bits() == q[0].to_bits() && p[1].to_bits() == q[1].to_bits())
}

/// [`verify`] with `old` already parsed (the parse the pipeline meshed from).
pub fn verify_parsed(
    a: &gtext::GeometryText,
    new: &str,
    edits: &[AreaTextEdit],
) -> Result<(), PipelineError> {
    let b = gtext::parse(new).map_err(|e| PipelineError::Verify(format!("re-parse: {e}")))?;
    let fail = |m: String| Err(PipelineError::Verify(format!("geometry text: {m}")));
    let unlined = |v: &[gtext::TextBreakline]| {
        v.iter()
            .map(|b| gtext::TextBreakline {
                line: 0,
                ..b.clone()
            })
            .collect::<Vec<_>>()
    };
    if a.program_version != b.program_version || unlined(&a.breaklines) != unlined(&b.breaklines) {
        return fail("program version or breaklines changed".into());
    }
    let added = edits
        .iter()
        .filter(|e| e.clone_of.is_some() || e.create.is_some())
        .count();
    if a.areas.len() + added != b.areas.len() {
        return fail(format!(
            "{} areas (+{added} added) became {}",
            a.areas.len(),
            b.areas.len()
        ));
    }
    for x in &a.areas {
        if !b.areas.iter().any(|y| y.name == x.name) {
            return fail(format!("area {:?} disappeared", x.name));
        }
    }
    let skip = [
        "2D Locked",
        "Storage Area 2D Points",
        "Storage Area Surface Line",
        "2D Face Min Length Ratio",
        "Storage Area 2D PointsPerimeterTime",
    ];
    for y in &b.areas {
        let edit = edits.iter().find(|e| e.area == y.name);
        let source = edit
            .and_then(|e| e.clone_of.as_deref())
            .unwrap_or(y.name.as_str());
        // A created area: only what the edit wrote is checked.
        if let Some(e) = edit.filter(|e| e.create.is_some()) {
            if y.is_2d != Some(true)
                || !points_eq_bits(&y.seeds, &e.seeds)
                || e.perimeter
                    .as_deref()
                    .is_some_and(|p| !points_eq_bits(&y.perimeter, p))
                || !lock_written(y, e.locked)
            {
                return fail(format!("new area {:?} does not round-trip", y.name));
            }
            continue;
        }
        let Some(x) = a.areas.iter().find(|x| x.name == source) else {
            return fail(format!("area {:?} is new", y.name));
        };
        let Some(e) = edit else {
            let mut y2 = y.clone();
            y2.line = x.line;
            if *x != y2 {
                return fail(format!("area {:?} changed", x.name));
            }
            continue;
        };
        if (e.clone_of.is_none() && y.name != x.name)
            || y.is_2d != x.is_2d
            || y.point_generation != x.point_generation
        {
            return fail(format!("area {:?} header or settings changed", x.name));
        }
        let keys = |t: &gtext::TextArea| {
            t.keys
                .iter()
                .filter(|(k, _)| !skip.contains(&k.as_str()))
                .map(|(k, v)| (k.clone(), v.clone()))
                .collect::<Vec<_>>()
        };
        if keys(x) != keys(y) {
            return fail(format!("area {:?}: a setting key changed", x.name));
        }
        if !points_eq_bits(&y.seeds, &e.seeds) {
            return fail(format!("area {:?}: seeds do not round-trip", x.name));
        }
        let want_per = e.perimeter.as_deref().unwrap_or(&x.perimeter);
        if !points_eq_bits(&y.perimeter, want_per) {
            return fail(format!("area {:?}: perimeter does not round-trip", x.name));
        }
        let ratio = |t: &gtext::TextArea| t.keys.get("2D Face Min Length Ratio").cloned();
        match e.min_face_length_ratio {
            Some(r) if ratio(y).as_deref().map(str::trim) != Some(format!("{r}").as_str()) => {
                return fail(format!(
                    "area {:?}: 2D Face Min Length Ratio not {r}",
                    x.name
                ));
            }
            None if ratio(x) != ratio(y) => {
                return fail(format!(
                    "area {:?}: 2D Face Min Length Ratio changed",
                    x.name
                ));
            }
            _ => {}
        }
        let ppt = |t: &gtext::TextArea| t.keys.get("Storage Area 2D PointsPerimeterTime").cloned();
        match &e.points_perimeter_time {
            Some(ts) if ppt(y).as_deref().map(str::trim) != Some(ts.trim()) => {
                return fail(format!(
                    "area {:?}: Storage Area 2D PointsPerimeterTime not {ts:?}",
                    x.name
                ));
            }
            None if ppt(x) != ppt(y) => {
                return fail(format!(
                    "area {:?}: Storage Area 2D PointsPerimeterTime changed",
                    x.name
                ));
            }
            _ => {}
        }
        if !lock_written(y, e.locked) {
            let lock = y.keys.get("2D Locked");
            return fail(format!("area {:?}: 2D Locked is {lock:?}", x.name));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The field text before the scan started at the widest possible width.
    fn format_field_reference(v: f64) -> String {
        let shortest = format!("{v}");
        let s = if shortest.len() <= FIELD_WIDTH {
            shortest
        } else {
            (0..=FIELD_WIDTH)
                .rev()
                .map(|d| format!("{v:.d$}"))
                .find(|s| s.len() <= FIELD_WIDTH)
                .unwrap()
        };
        format!("{s:>FIELD_WIDTH$}")
    }

    #[test]
    fn format_field_matches_the_full_scan() {
        let mut x: u64 = 0x9e37_79b9_7f4a_7c15;
        let mut next = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let mut vals = vec![
            0.0,
            -0.0,
            9.999_999_999_999_9,
            -9.999_999_999_999_9,
            999_999.999_999_999_9,
            1e15 - 0.4,
            9_999_999_999_999_999.0,
            1e21,
            1e22,
            1e23,
            -1e23,
            0.1 + 0.2,
            2_034_567.123_456_789,
            -2_034_567.123_456_789,
            5e-324,
            1e-7,
        ];
        for _ in 0..200_000 {
            let r = next();
            let mag = 10f64.powi((r % 24) as i32 - 4);
            let f = (next() >> 11) as f64 / (1u64 << 53) as f64;
            let s = if r & (1 << 40) != 0 { -1.0 } else { 1.0 };
            vals.push(s * f * mag);
            vals.push(f64::from_bits(next() >> 2) * s);
        }
        for v in vals.into_iter().filter(|v| v.is_finite()) {
            let reference = std::panic::catch_unwind(|| format_field_reference(v)).ok();
            match (format_field(v), reference) {
                (Ok(a), Some(b)) => assert_eq!(a, b, "{v:e}"),
                (Err(_), None) => {}
                (a, b) => panic!("{v:e}: {a:?} vs {b:?}"),
            }
        }
    }

    #[test]
    fn a_new_area_is_created_and_verified() {
        let old = "Geom Title=New Geometry\r\nProgram Version=7.00\r\nViewing Rectangle= 0 , 1 , 1 , 0 \r\n\r\nLCMann Time=Dec/30/1899 00:00:00\r\nLCMann Table=0\r\nChan Stop Cuts=-1 \r\n";
        let e = AreaTextEdit {
            area: "Mesh".into(),
            seeds: vec![[1.0, 1.0], [2.0, 1.5]],
            perimeter: Some(vec![
                [0.0, 0.0],
                [0.0, 3.0],
                [4.0, 3.0],
                [4.0, 0.0],
                [0.0, 0.0],
            ]),
            locked: true,
            min_face_length_ratio: None,
            points_perimeter_time: None,
            clone_of: None,
            insert_after: None,
            create: Some(NewArea {
                spacing: 1.0,
                mannings: 0.06,
            }),
        };
        let new = apply(old, std::slice::from_ref(&e)).unwrap();
        verify(old, &new, std::slice::from_ref(&e)).unwrap();
        let g = gtext::parse(&new).unwrap();
        assert_eq!(g.areas.len(), 1);
        let a = &g.areas[0];
        assert_eq!((a.name.as_str(), a.is_2d), ("Mesh", Some(true)));
        assert_eq!(a.seeds.len(), 2);
        assert_eq!(a.keys.get("2D Locked").map(|v| v.trim()), Some("-1"));
        assert!(new.find("Storage Area=Mesh").unwrap() < new.find("LCMann Time=").unwrap());
        // Creating an existing area is a typed error.
        assert!(apply(&new, std::slice::from_ref(&e)).is_err());
    }

    const G: &str = "Geom Title=t\r\nProgram Version=6.30\r\nStorage Area=A1  ,1,2\r\nStorage Area Surface Line= 4 \r\n              0.              0.\r\n             10.              0.\r\n             10.             10.\r\n              0.              0.\r\nStorage Area Type= 0 \r\nStorage Area Is2D=-1\r\nStorage Area Point Generation Data=,,5,5\r\nStorage Area 2D Points= 3 \r\n              1.              1.              2.              2.\r\n              3.              3.\r\nStorage Area 2D PointsPerimeterTime=26Dec2019 14:42:44\r\nStorage Area Mannings=0.06\r\n2D Cell Volume Filter Tolerance=0.01\r\n2D Composite LC=0\r\n\r\nStorage Area=B\r\nStorage Area Surface Line= 3 \r\n              0.              0.\r\n              1.              0.\r\n              1.              1.\r\nStorage Area Is2D=-1\r\nStorage Area 2D Points= 1 \r\n             0.5             0.5\r\n\r\nBreakLine Name=L\r\nBreakLine Polyline= 2 \r\n              0.              0.              1.              1.\r\n";

    #[test]
    fn min_face_length_ratio_is_set_and_verified() {
        let e = AreaTextEdit {
            clone_of: None,
            insert_after: None,
            create: None,
            area: "A1".into(),
            seeds: vec![[1.0, 1.0], [2.0, 2.0], [3.0, 3.0]],
            perimeter: None,
            locked: true,
            min_face_length_ratio: Some(0.1),
            points_perimeter_time: None,
        };
        let out = apply(G, std::slice::from_ref(&e)).unwrap();
        assert!(out.contains("2D Face Min Length Ratio=0.1\r\n"), "{out}");
        verify(G, &out, std::slice::from_ref(&e)).unwrap();
        // Replacing an existing key keeps one line.
        let again = apply(
            &out,
            &[AreaTextEdit {
                min_face_length_ratio: Some(0.15),
                points_perimeter_time: None,
                ..e.clone()
            }],
        )
        .unwrap();
        assert_eq!(again.matches("2D Face Min Length Ratio=").count(), 1);
        assert!(again.contains("2D Face Min Length Ratio=0.15\r\n"));
        // Without a new ratio, a changed key fails verification.
        let keep = AreaTextEdit {
            min_face_length_ratio: None,
            points_perimeter_time: None,
            ..e
        };
        assert!(verify(G, &out, &[keep]).is_err());
    }

    #[test]
    fn fields_round_trip_and_fit() {
        for v in [
            409537.1821,
            1802597.314,
            -0.5,
            0.0,
            409137.79168644303,
            1802434.514793541,
            -123456789.123456,
        ] {
            let s = format_field(v).unwrap();
            assert_eq!(s.len(), 16, "{s:?}");
            let r = round_to_field(v).unwrap();
            assert!((r - v).abs() <= 1e-9 * v.abs().max(1.0), "{v} -> {r}");
            assert_eq!(round_to_field(r).unwrap().to_bits(), r.to_bits());
        }
        assert_eq!(format_field(409537.1821).unwrap().trim(), "409537.1821");
        assert!(format_field(1e30).is_err());
        assert!(format_field(f64::NAN).is_err());
    }

    #[test]
    fn replaces_seeds_sets_lock_keeps_rest() {
        let seeds = vec![[4.25, 4.5], [5.0, 6.0]];
        let e = AreaTextEdit {
            clone_of: None,
            insert_after: None,
            create: None,
            area: "A1".into(),
            seeds: seeds.clone(),
            perimeter: None,
            locked: true,
            min_face_length_ratio: None,
            points_perimeter_time: None,
        };
        let out = apply(G, std::slice::from_ref(&e)).unwrap();
        verify(G, &out, std::slice::from_ref(&e)).unwrap();
        assert!(out.contains("Storage Area 2D Points= 2 \r\n"));
        assert!(out.contains("2D Composite LC=0\r\n2D Locked=-1\r\n"));
        assert!(!out.contains("              3.              3."));
        // Area B and the breakline are untouched, byte for byte.
        let tail = &G[G.find("Storage Area=B").unwrap()..];
        assert!(out.ends_with(tail));
        let g = gtext::parse(&out).unwrap();
        assert_eq!(g.area("A1").unwrap().seeds, seeds);
        assert_eq!(g.area("B").unwrap().seeds, vec![[0.5, 0.5]]);
        // Unlock removes the key again.
        let unlock = [AreaTextEdit { locked: false, ..e }];
        let back = apply(&out, &unlock).unwrap();
        assert!(!back.contains("2D Locked"));
        verify(&out, &back, &unlock).unwrap();
        assert!(verify(&out, &out, &unlock).is_err(), "still locked");
        // An authored `2D Locked=0` stays; `1` also locks, so it does not.
        for (value, stays) in [("0", true), ("1", false)] {
            let old = out.replace("2D Locked=-1", &format!("2D Locked={value}"));
            let new = apply(&old, &unlock).unwrap();
            assert_eq!(new.contains("2D Locked"), stays, "{value}");
            verify(&old, &new, &unlock).unwrap();
        }
    }

    /// A split mesh: the first part edits A1, the second is a renamed copy
    /// of A1's block inserted after it, with its own perimeter and seeds.
    #[test]
    fn added_part_clones_the_area_block() {
        let per = vec![[0.0, 0.0], [0.0, 5.0], [5.0, 5.0], [5.0, 0.0], [0.0, 0.0]];
        let first = AreaTextEdit {
            clone_of: None,
            insert_after: None,
            create: None,
            area: "A1".into(),
            seeds: vec![[1.0, 1.0]],
            perimeter: Some(per.clone()),
            locked: true,
            min_face_length_ratio: None,
            points_perimeter_time: None,
        };
        let second = AreaTextEdit {
            clone_of: Some("A1".into()),
            insert_after: Some("A1".into()),
            create: None,
            area: "A1 P2".into(),
            seeds: vec![[7.0, 7.0], [8.0, 8.0]],
            perimeter: Some(per.iter().map(|p| [p[0] + 6.0, p[1]]).collect()),
            locked: true,
            min_face_length_ratio: None,
            points_perimeter_time: None,
        };
        let edits = [first, second];
        let out = apply(G, &edits).unwrap();
        verify(G, &out, &edits).unwrap();
        let g = gtext::parse(&out).unwrap();
        let names: Vec<&str> = g.areas.iter().map(|a| a.name.as_str()).collect();
        assert_eq!(names, ["A1", "A1 P2", "B"]);
        assert!(out.contains("Storage Area=A1 P2,1,2\r\n"));
        let p2 = g.area("A1 P2").unwrap();
        assert_eq!(p2.seeds, vec![[7.0, 7.0], [8.0, 8.0]]);
        assert_eq!(
            p2.keys.get("Storage Area Mannings").map(String::as_str),
            Some("0.06")
        );
        // A second copy of the same name, or tampering, is refused.
        assert!(apply(&out, &edits[1..]).is_err());
        assert!(verify(G, &out.replace("Mannings=0.06\r\n2D Cell Volume Filter Tolerance=0.01\r\n2D Composite LC=0\r\n2D Locked=-1\r\n\r\nStorage Area=B", "Mannings=0.07\r\n2D Cell Volume Filter Tolerance=0.01\r\n2D Composite LC=0\r\n2D Locked=-1\r\n\r\nStorage Area=B"), &edits).is_err());
        // Connection lines are read for the split.
        let t = "Lateral Weir Centerline= 2 \r\n              1.              2.              3.              4.\r\nX=1\r\n";
        assert_eq!(connection_lines(t), vec![vec![[1.0, 2.0], [3.0, 4.0]]]);
        // The count can be anything: what is there is read.
        for n in [u64::MAX, u64::MAX / 2, 1 << 62, 1 << 40] {
            let t = t.replacen("= 2 ", &format!("= {n} "), 1);
            let found = connection_lines(&t);
            assert_eq!(found, vec![vec![[1.0, 2.0], [3.0, 4.0]]], "{n}");
        }
    }

    #[test]
    fn replaces_perimeter_and_inserts_missing_points() {
        let text = G.replace(
            "Storage Area 2D Points= 1 \r\n             0.5             0.5\r\n",
            "",
        );
        let per = vec![[0.0, 0.0], [0.0, 2.0], [2.0, 2.0], [2.0, 0.0], [0.0, 0.0]];
        let e = AreaTextEdit {
            clone_of: None,
            insert_after: None,
            create: None,
            area: "B".into(),
            seeds: vec![[1.0, 1.0]],
            perimeter: Some(per.clone()),
            locked: true,
            min_face_length_ratio: None,
            points_perimeter_time: None,
        };
        let out = apply(&text, std::slice::from_ref(&e)).unwrap();
        verify(&text, &out, std::slice::from_ref(&e)).unwrap();
        let g = gtext::parse(&out).unwrap();
        assert_eq!(g.area("B").unwrap().perimeter, per);
        assert_eq!(g.area("B").unwrap().seeds, vec![[1.0, 1.0]]);
        assert_eq!(
            g.area("A1").unwrap(),
            gtext::parse(&text).unwrap().area("A1").unwrap()
        );
    }

    #[test]
    fn verify_catches_tampering_and_missing_area() {
        let e = AreaTextEdit {
            clone_of: None,
            insert_after: None,
            create: None,
            area: "A1".into(),
            seeds: vec![[4.0, 4.0]],
            perimeter: None,
            locked: true,
            min_face_length_ratio: None,
            points_perimeter_time: None,
        };
        let out = apply(G, std::slice::from_ref(&e)).unwrap();
        let bad = out.replace(
            "2D Cell Volume Filter Tolerance=0.01",
            "2D Cell Volume Filter Tolerance=0.02",
        );
        assert!(verify(G, &bad, std::slice::from_ref(&e)).is_err());
        let missing = AreaTextEdit {
            clone_of: None,
            insert_after: None,
            create: None,
            area: "Nope".into(),
            ..e
        };
        assert!(matches!(apply(G, &[missing]), Err(PipelineError::Text(_))));
    }

    #[test]
    fn any_old_point_count_can_be_replaced() {
        let e = AreaTextEdit {
            clone_of: None,
            insert_after: None,
            create: None,
            area: "A1".into(),
            seeds: vec![[1.0, 1.0], [2.0, 2.0]],
            perimeter: None,
            locked: true,
            min_face_length_ratio: None,
            points_perimeter_time: None,
        };
        let expected = apply(G, std::slice::from_ref(&e)).unwrap();
        // Twice the first count is more than the largest integer.
        for count in ["9223372036854775808", "18446744073709551615"] {
            let huge = format!("Storage Area 2D Points= {count} ");
            let old = G.replace("Storage Area 2D Points= 3 ", &huge);
            assert_ne!(old, G);
            assert_eq!(apply(&old, std::slice::from_ref(&e)).unwrap(), expected);
        }
    }

    #[test]
    fn latin1_bytes_survive() {
        let bytes: Vec<u8> = (0u8..=255).collect();
        assert_eq!(encode(&decode(&bytes)), bytes);
        let ascii = b"Storage Area=A1\r\n";
        assert_eq!(encode(&decode(ascii)), ascii);
    }

    #[test]
    fn apply_and_round_points_threaded_match_single_threaded() {
        let seeds: Vec<Point> = (0..10_000)
            .map(|i| {
                [
                    735358.184612735 + (i as f64) * 0.123456789123,
                    3169169.64086960 - (i as f64) * 0.098765432109,
                ]
            })
            .collect();
        let r1 = crate::par::with_threads(1, || round_points(&seeds)).unwrap();
        let r8 = crate::par::with_threads(8, || round_points(&seeds)).unwrap();
        assert!(points_eq_bits(&r1, &r8));

        let edit = AreaTextEdit {
            clone_of: None,
            insert_after: None,
            create: None,
            area: "A1".into(),
            seeds: r1,
            perimeter: None,
            locked: true,
            min_face_length_ratio: None,
            points_perimeter_time: None,
        };
        let out1 = crate::par::with_threads(1, || apply(G, std::slice::from_ref(&edit))).unwrap();
        let out8 = crate::par::with_threads(8, || apply(G, std::slice::from_ref(&edit))).unwrap();
        assert_eq!(out1, out8);
        crate::par::with_threads(8, || verify(G, &out8, std::slice::from_ref(&edit))).unwrap();
    }

    #[test]
    fn points_perimeter_time_is_set_and_verified() {
        let e = AreaTextEdit {
            clone_of: None,
            insert_after: None,
            create: None,
            area: "A1".into(),
            seeds: vec![[1.0, 1.0]],
            perimeter: None,
            locked: false,
            min_face_length_ratio: None,
            points_perimeter_time: Some("07Dec2026 15:00:00".into()),
        };
        let out = apply(G, std::slice::from_ref(&e)).unwrap();
        assert!(out.contains("Storage Area 2D PointsPerimeterTime=07Dec2026 15:00:00"));
        verify(G, &out, &[e]).unwrap();

        // Area B has no PointsPerimeterTime in G; setting it inserts the key cleanly.
        let eb = AreaTextEdit {
            clone_of: None,
            insert_after: None,
            create: None,
            area: "B".into(),
            seeds: vec![[0.5, 0.5]],
            perimeter: None,
            locked: false,
            min_face_length_ratio: None,
            points_perimeter_time: Some("07Dec2026 15:00:01".into()),
        };
        let out_b = apply(G, std::slice::from_ref(&eb)).unwrap();
        verify(G, &out_b, &[eb]).unwrap();
    }
}
