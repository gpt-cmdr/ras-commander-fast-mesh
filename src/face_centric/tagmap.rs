//! The `rascmdr-7x` tag mapping (`docs/mesh-tags.md`): from parsed tags to
//! channel corridors, constant arcs, strip rows, end and junction-cross arcs
//! (the plan, [`plan`]), and, after "Fix Conceptual Mesh", the
//! classification of each planar face inside a corridor as a quad region or
//! a triangle junction patch ([`classify_face`]).
//!
//! This mapping is fast-mesh's own (RAS2025 has none); it is recorded in the
//! manifest under `areas[].derivation.tags`.

use super::input::{MAX_ARCS, MAX_NODES};
use super::predicates::{orient, point_segment_distance, winding_inside};
use super::tags::{self, Feature, Kind, Sidecar, Tag, TagError};
use crate::geom::{self, Point};
use crate::settings::{BreaklineSettings, RefinementRegion, Source};
use serde_json::{Value, json};
use std::collections::BTreeMap;

/// Tags input of one derivation.
#[derive(Debug, Clone, Default)]
pub struct TagOptions {
    pub sidecar: Option<Sidecar>,
}

/// How an across size is given.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Across {
    Count(u32),
    Spacing(f64),
}

impl Across {
    pub fn json(self) -> (Value, Value) {
        match self {
            Self::Count(n) => (json!(n), Value::Null),
            Self::Spacing(d) => (Value::Null, json!(d)),
        }
    }
}

/// What an arc of the raw (pre-fix) topology is.
#[derive(Debug, Clone, PartialEq)]
pub enum Role {
    /// Untagged line, refinement ring: not part of a corridor.
    Other,
    /// An authored high-ground or divide arc with its own spacing.
    Constraint,
    /// The 2D area perimeter.
    Perimeter,
    /// A bank of these (corridor, side 0 or 1).
    Bank(Vec<(usize, usize)>),
    /// An end arc of a corridor.
    End(usize),
    /// A junction cross arc across a corridor.
    JunctionCross(usize),
}

/// A quad corridor (a channel, or one strip row).
#[derive(Debug, Clone)]
pub struct Corridor {
    pub label: String,
    /// The two banks, oriented the same way.
    pub banks: [Vec<Point>; 2],
    pub dl: f64,
    pub across: Across,
    /// Strip rows of one high-ground line share a group (no junctions inside a group).
    pub group: Option<usize>,
    /// Corridor ring (bank 0, then bank 1 reversed), after snapping.
    pub ring: Vec<Point>,
    pub mean_width: f64,
}

impl Corridor {
    /// Secondary (across) size: `dt`, or the mean width over `nt`.
    pub fn across_size(&self) -> f64 {
        match self.across {
            Across::Spacing(d) => d,
            Across::Count(n) => self.mean_width / n as f64,
        }
    }
}

/// A line the plan adds to the topology.
#[derive(Debug, Clone)]
pub struct PlanLine {
    pub points: Vec<Point>,
    pub spacing: Option<f64>,
    pub count: Option<u32>,
    pub follow_exactly: bool,
    pub role: Role,
    pub label: String,
}

/// What happens to a breakline.
#[derive(Debug, Clone, PartialEq)]
pub enum LineUse {
    /// Untagged: the v1 mapping.
    Default,
    Skip,
    /// Added by the plan (banks, constant arcs): not a v1 part.
    Planned,
}

/// What a refinement region or the area becomes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum RegionUse {
    Default,
    Skip,
    Tri { dx: f64, g: f64 },
    Cart { dx: f64, dy: f64, rot: f64 },
}

/// The tag plan of one area.
#[derive(Debug, Clone)]
pub struct Plan {
    pub line_use: Vec<LineUse>,
    pub region_use: Vec<RegionUse>,
    pub area_use: RegionUse,
    pub corridors: Vec<Corridor>,
    pub lines: Vec<PlanLine>,
    /// (seed, corridors, size) of each junction-end patch (rule 2).
    pub junction_seeds: Vec<(Point, Vec<usize>, f64)>,
    pub record: TagRecord,
}

/// The manifest record (`derivation.tags`).
#[derive(Debug, Clone, Default)]
pub struct TagRecord {
    pub sidecar: Value,
    pub parsed: Vec<Value>,
    pub ignored: Vec<Value>,
    pub channels: Vec<Value>,
    pub inferred: Vec<Value>,
    pub patches: Vec<Value>,
    pub rejected: Vec<Value>,
    pub quads: BTreeMap<usize, usize>,
    pub cross_resized: usize,
    pub cross_conflicts: usize,
}

impl TagRecord {
    pub fn json(&self, corridors: &[Corridor]) -> Value {
        let mut channels = self.channels.clone();
        for ch in channels.iter_mut() {
            let ids: Vec<usize> = ch["corridors"]
                .as_array()
                .map(|a| {
                    a.iter()
                        .filter_map(|v| v.as_u64())
                        .map(|v| v as usize)
                        .collect()
                })
                .unwrap_or_default();
            ch["quad_regions"] = json!(
                ids.iter()
                    .map(|c| self.quads.get(c).copied().unwrap_or(0))
                    .sum::<usize>()
            );
        }
        let _ = corridors;
        json!({
            "schema": tags::TAGS_SCHEMA,
            "sidecar": self.sidecar,
            "parsed": self.parsed,
            "ignored_brackets": self.ignored,
            "channels": channels,
            "inferred_arcs": self.inferred,
            "junction_patches": self.patches,
            "rejected": self.rejected,
            "cross_arcs_resized": self.cross_resized,
            "cross_arc_conflicts": self.cross_conflicts,
        })
    }
}

fn dist(a: Point, b: Point) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)).sqrt()
}

pub fn polyline_length(l: &[Point]) -> f64 {
    l.windows(2).map(|w| dist(w[0], w[1])).sum()
}

/// Distance from `p` to a polyline.
pub fn dist_to_polyline(p: Point, l: &[Point]) -> f64 {
    l.windows(2)
        .map(|w| point_segment_distance(p, w[0], w[1]))
        .fold(f64::INFINITY, f64::min)
}

/// The nearest point of a polyline to `p`.
pub fn nearest_on_polyline(p: Point, l: &[Point]) -> Point {
    nearest_segment(p, l).1
}

fn nearest_segment(p: Point, l: &[Point]) -> (usize, Point) {
    let mut best = (f64::INFINITY, 0, l[0]);
    for (i, w) in l.windows(2).enumerate() {
        let (a, b) = (w[0], w[1]);
        let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
        let l2 = dx * dx + dy * dy;
        let t = if l2 > 0.0 {
            (((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / l2).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let q = if t == 1.0 {
            b
        } else {
            [a[0] + t * dx, a[1] + t * dy]
        };
        let d = dist(p, q);
        if d < best.0 {
            best = (d, i, q);
        }
    }
    (best.1, best.2)
}

fn anchor_bank(bank: &mut Vec<Point>, p: Point) {
    let (i, _) = nearest_segment(p, bank);
    if p != bank[i] && p != bank[i + 1] {
        bank.insert(i + 1, p);
    }
}

/// A channel longer than this many `dl` is cut into quad regions of about
/// that length (segment cuts).
pub const SEGMENT_DL: f64 = 40.0;

/// The point at arc length `s` along a polyline.
pub fn point_at(l: &[Point], s: f64) -> Point {
    let mut acc = 0.0;
    for w in l.windows(2) {
        let d = dist(w[0], w[1]);
        if acc + d >= s && d > 0.0 {
            let t = (s - acc) / d;
            return [
                w[0][0] + t * (w[1][0] - w[0][0]),
                w[0][1] + t * (w[1][1] - w[0][1]),
            ];
        }
        acc += d;
    }
    l[l.len() - 1]
}

/// The point at half the arc length of a polyline.
pub fn mid_point(l: &[Point]) -> Point {
    let half = 0.5 * polyline_length(l);
    let mut s = 0.0;
    for w in l.windows(2) {
        let d = dist(w[0], w[1]);
        if s + d >= half && d > 0.0 {
            let t = (half - s) / d;
            return [
                w[0][0] + t * (w[1][0] - w[0][0]),
                w[0][1] + t * (w[1][1] - w[0][1]),
            ];
        }
        s += d;
    }
    l[l.len() / 2]
}

fn cross(o: Point, a: Point, b: Point) -> f64 {
    (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
}

/// Proper or touching intersection of two closed segments.
fn segments_meet(p: Point, q: Point, r: Point, s: Point) -> bool {
    let d1 = cross(r, s, p);
    let d2 = cross(r, s, q);
    let d3 = cross(p, q, r);
    let d4 = cross(p, q, s);
    if ((d1 > 0.0 && d2 < 0.0) || (d1 < 0.0 && d2 > 0.0))
        && ((d3 > 0.0 && d4 < 0.0) || (d3 < 0.0 && d4 > 0.0))
    {
        return true;
    }
    let on = |a: Point, b: Point, c: Point, d: f64| {
        d == 0.0
            && c[0] >= a[0].min(b[0])
            && c[0] <= a[0].max(b[0])
            && c[1] >= a[1].min(b[1])
            && c[1] <= a[1].max(b[1])
    };
    on(r, s, p, d1) || on(r, s, q, d2) || on(p, q, r, d3) || on(p, q, s, d4)
}

/// True when two polylines meet anywhere.
pub fn polylines_meet(a: &[Point], b: &[Point]) -> bool {
    a.windows(2)
        .any(|u| b.windows(2).any(|v| segments_meet(u[0], u[1], v[0], v[1])))
}

/// True when a polyline intersects itself (non-adjacent segments).
pub fn self_intersects(l: &[Point]) -> bool {
    let n = l.len();
    for i in 0..n.saturating_sub(1) {
        for j in i + 2..n - 1 {
            if segments_meet(l[i], l[i + 1], l[j], l[j + 1]) {
                return true;
            }
        }
    }
    false
}

/// Keyhole rings visit their connectors in both directions. Cancel those
/// edges before testing strips against the physical perimeter and holes.
fn physical_boundary(rings: &[Vec<Point>]) -> Vec<(Point, Point)> {
    let key = |p: Point| p.map(|x| if x == 0.0 { 0 } else { x.to_bits() });
    let mut boundary = Vec::new();
    for ring in rings {
        let mut edges = BTreeMap::new();
        for (&a, &b) in ring.iter().zip(ring.iter().cycle().skip(1)) {
            let (ka, kb) = (key(a), key(b));
            if ka != kb {
                let (pair, points, direction) = if ka < kb {
                    ((ka, kb), (a, b), 1i32)
                } else {
                    ((kb, ka), (b, a), -1)
                };
                edges.entry(pair).or_insert((points, 0)).1 += direction;
            }
        }
        boundary.extend(
            edges
                .into_values()
                .filter_map(|(edge, n)| (n != 0).then_some(edge)),
        );
    }
    boundary
}

/// A connected strip edge stays inside if it starts inside and never touches
/// the physical boundary.
fn strip_inside(line: &[Point], boundary: &[(Point, Point)]) -> bool {
    let p = line[0];
    let crossings = boundary
        .iter()
        .filter(|&&(a, b)| {
            (a[1] <= p[1] && b[1] > p[1] && orient(a, b, p) > 0.0)
                || (b[1] <= p[1] && a[1] > p[1] && orient(a, b, p) < 0.0)
        })
        .count();
    crossings % 2 == 1
        && !line.windows(2).any(|w| {
            boundary
                .iter()
                .any(|&(a, b)| segments_meet(w[0], w[1], a, b))
        })
}

fn simple_ring(ring: &[Point]) -> bool {
    let n = ring.len();
    (0..n).all(|i| {
        let end = (i + 1) % n;
        ring[i] != ring[end]
            && (i + 2..n).all(|j| {
                let next = (j + 1) % n;
                next == i || !segments_meet(ring[i], ring[end], ring[j], ring[next])
            })
    })
}

/// Accept an end only when both banks approach the receiving bank across
/// the channel, and replacing the end leaves a simple, positive-width ring.
fn snapped_banks(
    c: &Corridor,
    end: usize,
    snapped: [Point; 2],
    other: [Point; 2],
) -> Option<[Vec<Point>; 2]> {
    if dist(snapped[0], snapped[1]) < 0.01 * c.dl
        || segments_meet(snapped[0], other[0], snapped[1], other[1])
    {
        return None;
    }
    let mut banks = c.banks.clone();
    for (side, bank) in banks.iter_mut().enumerate() {
        let (tip, adjacent) = if end == 0 {
            (0, 1)
        } else {
            (bank.len() - 1, bank.len() - 2)
        };
        let p = snapped[side];
        let q = other[side];
        let along = [q[0] - p[0], q[1] - p[1]];
        for start in [bank[tip], p] {
            let inward = [bank[adjacent][0] - start[0], bank[adjacent][1] - start[1]];
            let dot = inward[0] * along[0] + inward[1] * along[1];
            if dot >= -0.5 * dist(start, bank[adjacent]) * dist(p, q) {
                return None;
            }
        }
        bank[tip] = p;
    }
    let ring = ring_of(&banks);
    let length = 0.5 * (polyline_length(&banks[0]) + polyline_length(&banks[1]));
    (geom::signed_area(&ring) > 0.01 * c.dl * length && simple_ring(&ring)).then_some(banks)
}

/// Offset a polyline by `d` to its left (negative: right), mitred vertices
/// with the mitre clamped to `4 |d|`.
pub fn offset_polyline(l: &[Point], d: f64) -> Vec<Point> {
    let n = l.len();
    let normal = |a: Point, b: Point| {
        let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
        let len = (dx * dx + dy * dy).sqrt().max(1e-300);
        [-dy / len, dx / len]
    };
    (0..n)
        .map(|i| {
            let p = l[i];
            let m = if i == 0 {
                normal(l[0], l[1])
            } else if i == n - 1 {
                normal(l[n - 2], l[n - 1])
            } else {
                let (a, b) = (normal(l[i - 1], l[i]), normal(l[i], l[i + 1]));
                let s = [a[0] + b[0], a[1] + b[1]];
                let len = (s[0] * s[0] + s[1] * s[1]).sqrt();
                if len < 1e-9 {
                    a
                } else {
                    let u = [s[0] / len, s[1] / len];
                    let c = (u[0] * a[0] + u[1] * a[1]).max(0.25);
                    [u[0] / c, u[1] / c]
                }
            };
            [p[0] + d * m[0], p[1] + d * m[1]]
        })
        .collect()
}

fn part_line(b: &BreaklineSettings, k: usize) -> Vec<Point> {
    let (start, count) = b.parts[k];
    let mut v: Vec<Point> = Vec::new();
    for &p in b.points.get(start..start + count).unwrap_or_default() {
        if v.last() != Some(&p) {
            v.push(p);
        }
    }
    v
}

fn ring_of(banks: &[Vec<Point>; 2]) -> Vec<Point> {
    let mut r = banks[0].clone();
    r.extend(banks[1].iter().rev().copied());
    r
}

fn set_ring(c: &mut Corridor) {
    c.ring = ring_of(&c.banks);
    let mean_len = 0.5 * (polyline_length(&c.banks[0]) + polyline_length(&c.banks[1]));
    c.mean_width = if mean_len > 0.0 {
        geom::signed_area(&c.ring).abs() / mean_len
    } else {
        0.0
    };
}

fn authored_near(b: &BreaklineSettings) -> Option<f64> {
    let near = &b.near_spacing;
    (near.source != Source::Default && near.value.is_finite() && near.value > 0.0)
        .then_some(near.value)
}

/// Build the tag plan of one area. `h` is the area cell size and `rings`
/// the area perimeter rings.
pub fn plan(
    area_name: &str,
    breaklines: &[BreaklineSettings],
    regions: &[RefinementRegion],
    area_spacing: Point,
    rings: &[Vec<Point>],
    opts: &TagOptions,
) -> Result<Plan, TagError> {
    let h = area_spacing[0].min(area_spacing[1]);
    let sc = opts.sidecar.as_ref();
    let mut rec = TagRecord {
        sidecar: sc.map_or(Value::Null, |s| s.record.clone()),
        ..TagRecord::default()
    };
    let note =
        |feature: Feature, name: &str, e: &tags::Effective, effect: &str, rec: &mut TagRecord| {
            for t in &e.ignored {
                rec.ignored
                    .push(json!({"feature": feature.as_str(), "name": name, "text": t}));
            }
            if let Some(t) = &e.tag {
                let mut v = t.json();
                v["feature"] = json!(feature.as_str());
                v["name"] = json!(name);
                v["source"] = json!(e.source);
                v["effect"] = json!(effect);
                rec.parsed.push(v);
            }
        };
    // Breaklines.
    let mut line_use = vec![LineUse::Default; breaklines.len()];
    let mut lines: Vec<PlanLine> = Vec::new();
    let mut channels: BTreeMap<String, Vec<(usize, Tag)>> = BTreeMap::new();
    let mut strips: Vec<(usize, Tag, usize)> = Vec::new();
    for (i, b) in breaklines.iter().enumerate() {
        let e = tags::effective(Feature::Breakline, &b.name, sc)?;
        let Some(t) = e.tag.clone() else {
            note(Feature::Breakline, &b.name, &e, "", &mut rec);
            continue;
        };
        let near = authored_near(b);
        let effect = match t.kind {
            Kind::Skip => {
                line_use[i] = LineUse::Skip;
                "skipped".to_string()
            }
            Kind::Ch => {
                line_use[i] = LineUse::Planned;
                let id = t.id.clone().unwrap_or_default();
                let s = format!("channel {id} bank");
                channels.entry(id).or_default().push((i, t.clone()));
                s
            }
            Kind::Hg | Kind::Div => {
                line_use[i] = LineUse::Planned;
                let ds = t.get("ds").or(near).unwrap_or(h);
                let first_arc = lines.len();
                for k in 0..b.parts.len() {
                    let pts = part_line(b, k);
                    if pts.len() < 2 {
                        continue;
                    }
                    lines.push(PlanLine {
                        points: pts,
                        spacing: Some(ds),
                        count: None,
                        follow_exactly: true,
                        role: Role::Constraint,
                        label: b.name.clone(),
                    });
                }
                if t.get("rep").is_some() {
                    strips.push((i, t.clone(), first_arc));
                }
                format!("constant FollowExactly arc at {ds}")
            }
            Kind::Tri | Kind::Cart => unreachable!("rejected by the parser"),
        };
        note(Feature::Breakline, &b.name, &e, &effect, &mut rec);
    }
    // Channels.
    let mut corridors: Vec<Corridor> = Vec::new();
    for (id, banks) in &channels {
        let names: Vec<&str> = banks
            .iter()
            .map(|(i, _)| breaklines[*i].name.as_str())
            .collect();
        let err = |code, d: String| TagError::new(code, "channel", id, d);
        if banks.len() != 2 {
            return Err(err(
                "channel-unpaired",
                format!(
                    "{} breaklines carry the id (need 2): {names:?}",
                    banks.len()
                ),
            ));
        }
        let mut lines2: Vec<Vec<Point>> = Vec::new();
        for (i, _) in banks {
            let b = &breaklines[*i];
            if b.parts.len() != 1 || part_line(b, 0).len() < 2 {
                return Err(err(
                    "channel-unpaired",
                    format!("bank {:?} must be one part with 2 or more points", b.name),
                ));
            }
            lines2.push(part_line(b, 0));
        }
        // Merge keys.
        let mut vals: BTreeMap<String, f64> = BTreeMap::new();
        for (_, t) in banks {
            for (k, &v) in &t.values {
                if let Some(&old) = vals.get(k)
                    && old != v
                {
                    return Err(err(
                        "tag-conflict",
                        format!("the banks give {k}={old} and {k}={v}"),
                    ));
                }
                vals.insert(k.clone(), v);
            }
        }
        if vals.contains_key("nt") && vals.contains_key("dt") {
            return Err(err(
                "tag-conflict",
                "nt and dt are exclusive (given across the two banks)".into(),
            ));
        }
        let near = banks
            .iter()
            .filter_map(|(i, _)| authored_near(&breaklines[*i]))
            .fold(f64::INFINITY, f64::min);
        let dl = vals
            .get("dl")
            .copied()
            .unwrap_or(if near.is_finite() { near } else { h });
        let across = match (vals.get("nt"), vals.get("dt")) {
            (Some(&n), _) => Across::Count(n as u32),
            (_, Some(&d)) => Across::Spacing(d),
            _ => Across::Spacing(dl),
        };
        let (mut a, mut b) = (lines2[0].clone(), lines2[1].clone());
        let same = dist(a[0], b[0]) + dist(a[a.len() - 1], b[b.len() - 1]);
        let rev = dist(a[0], b[b.len() - 1]) + dist(a[a.len() - 1], b[0]);
        let reversed = rev < same;
        if reversed {
            b.reverse();
        }
        if dist(a[0], b[0]).min(dist(a[a.len() - 1], b[b.len() - 1])) < 0.01 * dl {
            return Err(err("channel-degenerate", "the banks meet at an end".into()));
        }
        if polylines_meet(&a, &b) {
            return Err(err("channel-banks-cross", format!("{names:?} intersect")));
        }
        // Counter-clockwise ring: bank 0 forward, bank 1 back.
        if geom::signed_area(&ring_of(&[a.clone(), b.clone()])) < 0.0 {
            std::mem::swap(&mut a, &mut b);
        }
        let mut c = Corridor {
            label: format!("channel {id}"),
            banks: [a, b],
            dl,
            across,
            group: None,
            ring: Vec::new(),
            mean_width: 0.0,
        };
        set_ring(&mut c);
        let (nt, dt) = across.json();
        rec.channels.push(json!({
            "id": id, "banks": names, "reversed_bank": if reversed { json!(2) } else { Value::Null },
            "dl": dl, "nt": nt, "dt": dt, "mean_width": c.mean_width,
            "corridors": [corridors.len()], "junction_ends": 0,
        }));
        corridors.push(c);
    }
    // High-ground strips: rows between consecutive offsets.
    // (line, corridor sides it bounds, label, authored centerline if any)
    type StripLine = (Vec<Point>, Vec<(usize, usize)>, String, Option<usize>);
    let mut strip_lines: Vec<StripLine> = Vec::new();
    let boundary = if strips.is_empty() {
        Vec::new()
    } else {
        physical_boundary(rings)
    };
    for (g, (i, t, centerline)) in strips.iter().enumerate() {
        let b = &breaklines[*i];
        let ds = t.get("ds").or(authored_near(b)).unwrap_or(h);
        let rep = t.get("rep").unwrap_or(0.0) as i32;
        let w = t.get("w").unwrap_or(0.0);
        let serr = |d: String| TagError::new("strip-offset-invalid", "breakline", &b.name, d);
        if b.parts.len() != 1 {
            return Err(serr("strips need a one-part line".into()));
        }
        let base = part_line(b, 0);
        if base.len() < 2 {
            return Err(serr(
                "the centerline has fewer than two distinct points".into(),
            ));
        }
        let offs: Vec<(i32, Vec<Point>)> = (-rep..=rep)
            .map(|k| {
                (
                    k,
                    if k == 0 {
                        base.clone()
                    } else {
                        offset_polyline(&base, k as f64 * w)
                    },
                )
            })
            .collect();
        for (k, o) in &offs {
            if self_intersects(o) {
                return Err(serr(format!("offset {k} intersects itself")));
            }
            if !strip_inside(o, &boundary) {
                return Err(serr(format!("offset {k} leaves the 2D area")));
            }
        }
        for x in 0..offs.len() {
            for y in x + 1..offs.len() {
                if polylines_meet(&offs[x].1, &offs[y].1) {
                    return Err(serr(format!(
                        "offsets {} and {} meet",
                        offs[x].0, offs[y].0
                    )));
                }
            }
        }
        let first = corridors.len();
        let nrows = offs.len() - 1;
        for r in 0..nrows {
            // Row between offs[r] (k = r - rep) and offs[r + 1]; the left (higher k) side is CCW-outer.
            let mut c = Corridor {
                label: format!("strip {}:{}", b.name, offs[r].0),
                banks: [offs[r].1.clone(), offs[r + 1].1.clone()],
                dl: ds,
                across: Across::Count(1),
                group: Some(g),
                ring: Vec::new(),
                mean_width: 0.0,
            };
            let ring = ring_of(&c.banks);
            let caps = [
                [ring[0], ring[ring.len() - 1]],
                [
                    c.banks[0][c.banks[0].len() - 1],
                    c.banks[1][c.banks[1].len() - 1],
                ],
            ];
            if !simple_ring(&ring)
                || caps.iter().any(|cap| !strip_inside(cap, &boundary))
                || boundary.iter().any(|&(a, b)| {
                    [a, b]
                        .iter()
                        .any(|&p| winding_inside(p, &ring) == Some(true))
                })
            {
                return Err(serr(format!(
                    "row {} is degenerate or leaves the 2D area",
                    offs[r].0
                )));
            }
            let ccw = geom::signed_area(&ring) >= 0.0;
            if !ccw {
                c.banks.swap(0, 1);
            }
            set_ring(&mut c);
            corridors.push(c);
        }
        for (x, (k, o)) in offs.iter().enumerate() {
            let mut sides = Vec::new();
            for r in [x.wrapping_sub(1), x] {
                if r < nrows {
                    let c = &corridors[first + r];
                    let s = if c.banks[0] == *o { 0 } else { 1 };
                    sides.push((first + r, s));
                }
            }
            strip_lines.push((
                o.clone(),
                sides,
                format!("{} offset {k}", b.name),
                (*k == 0).then_some(*centerline),
            ));
            if *k != 0 {
                rec.inferred.push(json!({"kind": "strip_offset", "line": b.name, "offset": k, "distance": *k as f64 * w}));
            }
        }
        rec.channels.push(json!({
            "id": format!("strips:{}", b.name), "banks": [b.name], "dl": ds, "nt": 1, "dt": Value::Null,
            "rows": nrows, "w": w, "corridors": (first..first + nrows).collect::<Vec<_>>(), "junction_ends": 0,
        }));
    }
    // Junction ends: a corridor end whose two bank ends touch another corridor.
    let mut omit = vec![[false; 2]; corridors.len()];
    let mut seeds = Vec::new();
    // A receiver can subsequently snap its own ends. Keep each incoming
    // attachment as a bank vertex, and keep attached tips in place.
    let mut anchors = vec![[Vec::<Point>::new(), Vec::new()]; corridors.len()];
    let mut crosses: Vec<(usize, Vec<Point>, String)> = Vec::new();
    for c in 0..corridors.len() {
        if corridors[c].group.is_some() {
            continue; // Strip rows keep their shared offset lines and caps.
        }
        for end in [0usize, 1] {
            let ends: [Point; 2] = std::array::from_fn(|s| {
                let b = &corridors[c].banks[s];
                if end == 0 { b[0] } else { b[b.len() - 1] }
            });
            let tol = 0.5 * corridors[c].dl;
            let hit = corridors.iter().enumerate().find_map(|(d, target)| {
                if d == c
                    || !ends.iter().all(|&p| {
                        dist_to_polyline(p, &target.banks[0])
                            .min(dist_to_polyline(p, &target.banks[1]))
                            <= tol
                            || winding_inside(p, &target.ring) == Some(true)
                    })
                {
                    return None;
                }
                let near_bank = |p: Point| {
                    usize::from(
                        dist_to_polyline(p, &target.banks[1])
                            < dist_to_polyline(p, &target.banks[0]),
                    )
                };
                let sb = near_bank(ends[0]);
                if sb != near_bank(ends[1]) {
                    return None; // An overlap is classified later.
                }
                let snapped = ends.map(|p| nearest_on_polyline(p, &target.banks[sb]));
                let other = snapped.map(|p| nearest_on_polyline(p, &target.banks[1 - sb]));
                if (0..2).any(|s| ends[s] != snapped[s] && anchors[c][s].contains(&ends[s])) {
                    return None;
                }
                let banks = snapped_banks(&corridors[c], end, snapped, other)?;
                Some((d, sb, snapped, other, banks))
            });
            let Some((d, sb, snapped, other, banks)) = hit else {
                continue;
            };
            corridors[c].banks = banks;
            set_ring(&mut corridors[c]);
            if corridors[d].group.is_none() {
                for (side, points) in [(sb, snapped), (1 - sb, other)] {
                    for point in points {
                        anchor_bank(&mut corridors[d].banks[side], point);
                        anchors[d][side].push(point);
                    }
                }
                set_ring(&mut corridors[d]);
            }
            for s in 0..2 {
                crosses.push((d, vec![snapped[s], other[s]], corridors[c].label.clone()));
                rec.inferred.push(json!({
                    "kind": "junction_cross", "corridor": corridors[d].label, "from": corridors[c].label,
                    "length": dist(snapped[s], other[s]),
                }));
            }
            omit[c][end] = true;
            let seed = [
                0.25 * (snapped[0][0] + snapped[1][0] + other[0][0] + other[1][0]),
                0.25 * (snapped[0][1] + snapped[1][1] + other[0][1] + other[1][1]),
            ];
            seeds.push((seed, vec![d, c], corridors[c].dl.min(corridors[d].dl)));
            for ch in rec.channels.iter_mut() {
                if ch["corridors"]
                    .as_array()
                    .is_some_and(|a| a.iter().any(|v| v.as_u64() == Some(c as u64)))
                {
                    ch["junction_ends"] = json!(ch["junction_ends"].as_u64().unwrap_or(0) + 1);
                }
            }
        }
    }
    // Lines: channel banks, strip lines, end arcs, junction crosses.
    for (ci, c) in corridors.iter().enumerate() {
        if c.group.is_some() {
            continue;
        }
        for s in 0..2 {
            lines.push(PlanLine {
                points: c.banks[s].clone(),
                spacing: Some(c.dl),
                count: None,
                follow_exactly: true,
                role: Role::Bank(vec![(ci, s)]),
                label: format!("{} bank {}", c.label, s + 1),
            });
        }
    }
    // Reuse the authored high-ground arc for its own zero offset.
    for (pts, sides, label, centerline) in strip_lines {
        if let Some(i) = centerline {
            lines[i].role = Role::Bank(sides);
            continue;
        }
        let ds = corridors[sides[0].0].dl;
        lines.push(PlanLine {
            points: pts,
            spacing: Some(ds),
            count: None,
            follow_exactly: true,
            role: Role::Bank(sides),
            label,
        });
    }
    let across_line = |c: &Corridor, pts: Vec<Point>, role: Role, label: String| {
        let (spacing, count) = match c.across {
            Across::Count(n) => (None, Some(n)),
            Across::Spacing(d) => (Some(d), None),
        };
        PlanLine {
            points: pts,
            spacing,
            count,
            follow_exactly: true,
            role,
            label,
        }
    };
    for (ci, c) in corridors.iter().enumerate() {
        for (end, &omitted) in omit[ci].iter().enumerate() {
            if omitted {
                continue;
            }
            let pick = |b: &Vec<Point>| if end == 0 { b[0] } else { b[b.len() - 1] };
            let pts = vec![pick(&c.banks[0]), pick(&c.banks[1])];
            rec.inferred.push(json!({
                "kind": "end_arc", "corridor": c.label, "end": if end == 0 { "start" } else { "end" },
                "length": dist(pts[0], pts[1]),
            }));
            lines.push(across_line(
                c,
                pts,
                Role::End(ci),
                format!("{} end {}", c.label, end),
            ));
        }
    }
    let cross_points: Vec<(usize, Point)> = crosses
        .iter()
        .flat_map(|(d, p, _)| p.iter().map(move |q| (*d, *q)))
        .collect();
    for (d, pts, from) in crosses {
        let c = &corridors[d];
        lines.push(across_line(
            c,
            pts,
            Role::JunctionCross(d),
            format!("junction cross {} / {from}", c.label),
        ));
    }
    // Segment cuts: long channels are split into quad regions of about
    // SEGMENT_DL faces along, by straight cross arcs from bank 1 to the
    // nearest point of bank 2 (only where the cut stays inside the corridor).
    // Each requested cut can add an arc and two nodes before topology fixing.
    let mut cut_budget = MAX_ARCS.min(MAX_NODES / 2).saturating_sub(lines.len());
    let mut cut_counts = Vec::new();
    for (ci, c) in corridors
        .iter()
        .enumerate()
        .filter(|(_, c)| c.group.is_none())
    {
        let len = polyline_length(&c.banks[0]);
        let n = (len / (SEGMENT_DL * c.dl)).floor() as usize;
        cut_budget = cut_budget.checked_sub(n).ok_or_else(|| {
            TagError::new(
                "segment-cut-budget",
                "channel",
                &c.label,
                format!("{n} candidates exceed the remaining area budget of {cut_budget}"),
            )
        })?;
        cut_counts.push((ci, len, n));
    }
    for (ci, len, n) in cut_counts {
        let c = &corridors[ci];
        for k in 1..=n {
            let s = len * k as f64 / (n + 1) as f64;
            let p = point_at(&c.banks[0], s);
            let q = nearest_on_polyline(p, &c.banks[1]);
            if dist(p, q) < 1e-6
                || cross_points.iter().any(|(d, x)| {
                    *d == ci && (dist(*x, p) < 2.0 * c.dl || dist(*x, q) < 2.0 * c.dl)
                })
            {
                continue;
            }
            let shrink = |t: f64| [p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])];
            let inner = [shrink(1e-3), shrink(1.0 - 1e-3)];
            let mid = shrink(0.5);
            if polylines_meet(&inner, &c.banks[0])
                || polylines_meet(&inner, &c.banks[1])
                || winding_inside(mid, &c.ring) != Some(true)
            {
                continue;
            }
            rec.inferred.push(json!({
                "kind": "segment_cut", "corridor": c.label, "at": s, "length": dist(p, q),
            }));
            lines.push(across_line(
                c,
                vec![p, q],
                Role::End(ci),
                format!("{} cut {k}", c.label),
            ));
        }
    }
    // Refinement regions and the area.
    let mut region_use = vec![RegionUse::Default; regions.len()];
    for (i, r) in regions.iter().enumerate() {
        let e = tags::effective(Feature::RefinementRegion, &r.name, sc)?;
        let u = region_tag(e.tag.as_ref(), r.spacing_dx.min(r.spacing_dy), r.spacing_dx);
        region_use[i] = u;
        note(
            Feature::RefinementRegion,
            &r.name,
            &e,
            &format!("{u:?}"),
            &mut rec,
        );
    }
    let e = tags::effective(Feature::Area, area_name, sc)?;
    let area_use = region_tag(e.tag.as_ref(), h, area_spacing[0]);
    note(
        Feature::Area,
        area_name,
        &e,
        &format!("{area_use:?}"),
        &mut rec,
    );
    Ok(Plan {
        line_use,
        region_use,
        area_use,
        corridors,
        lines,
        junction_seeds: seeds,
        record: rec,
    })
}

fn region_tag(t: Option<&Tag>, size: f64, dx: f64) -> RegionUse {
    match t {
        None => RegionUse::Default,
        Some(t) => match t.kind {
            Kind::Skip => RegionUse::Skip,
            Kind::Tri => RegionUse::Tri {
                dx: t.get("dx").unwrap_or(size),
                g: t.get("g").unwrap_or(0.3),
            },
            Kind::Cart => {
                let x = t.get("dx").unwrap_or(dx);
                RegionUse::Cart {
                    dx: x,
                    dy: t.get("dy").unwrap_or(x),
                    rot: t.get("rot").unwrap_or(0.0),
                }
            }
            _ => RegionUse::Default,
        },
    }
}

/// How a planar face inside one or more corridors is meshed.
#[derive(Debug, Clone, PartialEq)]
pub enum FaceClass {
    Quad {
        corridor: usize,
        /// Corner node indexes (counter-clockwise; side 0 is a bank).
        corners: [usize; 4],
        /// Arc indexes of each cross run.
        cross_runs: Vec<Vec<usize>>,
        /// Arc indexes of the two bank runs.
        bank_runs: Vec<Vec<usize>>,
    },
    Patch {
        corridors: Vec<usize>,
        rule: u8,
        reason: String,
    },
}

/// Classify a planar face (outer cycle of half-edges, `tail(h)` its tail
/// node, `role(arc)` the arc's role) inside `members` (corridor indexes,
/// non-empty).
pub fn classify_face(
    cycle: &[usize],
    has_holes: bool,
    tail: impl Fn(usize) -> usize,
    role: impl Fn(usize) -> Role,
    members: &[usize],
    in_seed: bool,
) -> FaceClass {
    let patch = |rule: u8, reason: &str| FaceClass::Patch {
        corridors: members.to_vec(),
        rule,
        reason: reason.into(),
    };
    if members.len() > 1 {
        return patch(1, "inside two or more corridors");
    }
    if in_seed {
        return patch(2, "between the junction cross arcs of a junction end");
    }
    let c = members[0];
    if has_holes {
        return patch(3, "the face has inner boundaries");
    }
    let arcs: Vec<usize> = cycle.iter().map(|&h| h / 2).collect();
    let mut seen = std::collections::HashSet::new();
    if arcs.iter().any(|a| !seen.insert(*a)) {
        return patch(3, "a line ends inside the corridor");
    }
    // Category per half-edge: Some(side) for an own bank, None for a cross line.
    let cat: Vec<Option<usize>> = arcs
        .iter()
        .map(|&a| match role(a) {
            Role::Bank(v) => v.iter().find(|(k, _)| *k == c).map(|(_, s)| *s),
            _ => None,
        })
        .collect();
    let n = cat.len();
    // Runs, cyclic: start at a category change.
    let Some(start) = (0..n).find(|&k| cat[k] != cat[(k + n - 1) % n]) else {
        return patch(3, "the boundary is not bank, cross, bank, cross");
    };
    let mut runs: Vec<(Option<usize>, usize, Vec<usize>)> = Vec::new(); // (cat, first index, arcs)
    for j in 0..n {
        let k = (start + j) % n;
        match runs.last_mut() {
            Some(r) if r.0 == cat[k] => r.2.push(arcs[k]),
            _ => runs.push((cat[k], k, vec![arcs[k]])),
        }
    }
    // A bank that leaves the area and comes back: perimeter pieces between two
    // runs of the same bank belong to that bank side.
    loop {
        let m = runs.len();
        if m < 3 {
            break;
        }
        let hit = (0..m).find(|&i| {
            let (p, q) = (&runs[(i + m - 1) % m], &runs[(i + 1) % m]);
            runs[i].0.is_none()
                && p.0.is_some()
                && p.0 == q.0
                && (i + m - 1) % m != (i + 1) % m
                && runs[i].2.iter().all(|&a| role(a) == Role::Perimeter)
        });
        let Some(i) = hit else { break };
        let (pi, qi) = ((i + m - 1) % m, (i + 1) % m);
        let mut merged = runs[pi].clone();
        merged.2.extend(runs[i].2.iter().copied());
        merged.2.extend(runs[qi].2.iter().copied());
        let mut next: Vec<_> = Vec::with_capacity(m - 2);
        for (k, r) in runs.iter().enumerate() {
            if k == pi {
                next.push(merged.clone());
            } else if k != i && k != qi {
                next.push(r.clone());
            }
        }
        // Keep cycle order when the merge wrapped around the end.
        if qi < pi {
            let pos = next.iter().position(|r| r.1 == merged.1).unwrap_or(0);
            next.rotate_left(pos);
        }
        runs = next;
    }
    let pattern: Vec<Option<usize>> = runs.iter().map(|r| r.0).collect();
    let banks: Vec<usize> = pattern.iter().flatten().copied().collect();
    let ok = runs.len() == 4
        && (0..4).all(|k| pattern[k].is_some() != pattern[(k + 1) % 4].is_some())
        && banks.len() == 2
        && banks[0] != banks[1];
    if !ok {
        let seq: Vec<String> = pattern
            .iter()
            .map(|p| p.map_or("cross".to_string(), |s| format!("bank {}", s + 1)))
            .collect();
        return patch(
            3,
            &format!(
                "the boundary is not bank, cross, bank, cross (found {})",
                seq.join(", ")
            ),
        );
    }
    // Rotate so run 0 is a bank run.
    let r0 = if runs[0].0.is_some() { 0 } else { 1 };
    let corners: [usize; 4] = std::array::from_fn(|k| tail(cycle[runs[(r0 + k) % 4].1]));
    let cross_runs = runs
        .iter()
        .filter(|r| r.0.is_none())
        .map(|r| r.2.clone())
        .collect();
    let bank_runs = runs
        .iter()
        .filter(|r| r.0.is_some())
        .map(|r| r.2.clone())
        .collect();
    FaceClass::Quad {
        corridor: c,
        corners,
        cross_runs,
        bank_runs,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn offsets_and_intersections() {
        let l = vec![[0.0, 0.0], [10.0, 0.0], [20.0, 5.0]];
        let o = offset_polyline(&l, 1.0);
        assert!((o[0][1] - 1.0).abs() < 1e-12);
        assert!(!self_intersects(&o));
        assert!(!polylines_meet(&l, &o));
        assert!(polylines_meet(&[[0.0, -1.0], [0.0, 1.0]], &l));
        let zig = vec![[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [5.0, -5.0]];
        assert!(self_intersects(&zig));
        assert_eq!(nearest_on_polyline([5.0, 3.0], &l), [5.0, 0.0]);
        assert!((mid_point(&[[0.0, 0.0], [4.0, 0.0]])[0] - 2.0).abs() < 1e-12);
    }

    #[test]
    fn classifies_a_quad_face_and_patches() {
        // A square face: arcs 0 (bank 0), 1 (cross), 2 (bank 1), 3 (cross);
        // half-edges 0, 2, 4, 6 with tails 0, 1, 2, 3.
        let cycle = [0, 2, 4, 6];
        let role = |a: usize| match a {
            0 => Role::Bank(vec![(0, 0)]),
            2 => Role::Bank(vec![(0, 1)]),
            _ => Role::Other,
        };
        let c = classify_face(&cycle, false, |h| h / 2, role, &[0], false);
        assert_eq!(
            c,
            FaceClass::Quad {
                corridor: 0,
                corners: [0, 1, 2, 3],
                cross_runs: vec![vec![1], vec![3]],
                bank_runs: vec![vec![0], vec![2]],
            }
        );
        // Rotated cycle still starts at a bank corner.
        let cycle = [2, 4, 6, 0];
        let c = classify_face(&cycle, false, |h| h / 2, role, &[0], false);
        let FaceClass::Quad { corners, .. } = c else {
            panic!()
        };
        assert_eq!(corners[0] % 2, 0);
        assert!(matches!(
            classify_face(&cycle, false, |h| h / 2, role, &[0, 1], false),
            FaceClass::Patch { rule: 1, .. }
        ));
        assert!(matches!(
            classify_face(&cycle, false, |h| h / 2, role, &[0], true),
            FaceClass::Patch { rule: 2, .. }
        ));
        // Bank on one side only: not a quad.
        let role1 = |a: usize| {
            if a == 0 {
                Role::Bank(vec![(0, 0)])
            } else {
                Role::Other
            }
        };
        assert!(matches!(
            classify_face(&[0, 2, 4, 6], false, |h| h / 2, role1, &[0], false),
            FaceClass::Patch { rule: 3, .. }
        ));
    }

    fn tagged_line(name: &str, points: [Point; 2]) -> BreaklineSettings {
        use crate::settings::Setting;
        BreaklineSettings {
            name: name.into(),
            points: points.to_vec(),
            parts: vec![(0, 2)],
            near_spacing: Setting {
                value: 20.0,
                source: Source::Default,
            },
            far_spacing: Setting {
                value: 20.0,
                source: Source::Default,
            },
            near_repeats: Setting {
                value: 0,
                source: Source::Default,
            },
            protection_radius: Setting {
                value: false,
                source: Source::Default,
            },
        }
    }

    #[test]
    fn strip_contains_keyhole_connector_but_respects_hole_edges() {
        let rings = vec![vec![
            [0., 0.],
            [1000., 0.],
            [1000., 1000.],
            [0., 1000.],
            [0., 500.],
            [400., 500.],
            [400., 600.],
            [600., 600.],
            [600., 400.],
            [400., 400.],
            [400., 500.],
            [0., 500.],
        ]];
        for (x, valid) in [(200., true), (399., false), (500., false)] {
            let line = tagged_line("Levee [hg rep=1 w=15]", [[x, 350.], [x, 650.]]);
            let plan = plan(
                "A",
                &[line],
                &[],
                [20., 20.],
                &rings,
                &TagOptions::default(),
            );
            if valid {
                assert_eq!(plan.unwrap().corridors.len(), 2);
            } else {
                assert!(matches!(plan, Err(e) if e.code == "strip-offset-invalid"));
            }
        }
    }

    #[test]
    fn oversized_segment_cut_request_is_rejected_before_generation() {
        let lines = [
            tagged_line("South [ch:A dl=0.00004]", [[0., 0.], [1000., 0.]]),
            tagged_line("North [ch:A]", [[0., 0.0000005], [1000., 0.0000005]]),
        ];
        // The tiny bank gap makes the old planner skip every candidate, so
        // exercising the rejection does not require materializing the cuts.
        let plan = plan("A", &lines, &[], [20., 20.], &[], &TagOptions::default());
        assert!(matches!(plan, Err(e) if e.code == "segment-cut-budget"));
    }

    #[test]
    fn junction_crosses_stay_attached_when_the_receiving_channel_snaps() {
        let lines = [
            tagged_line("A west [ch:A dl=10 nt=2]", [[75., 85.], [75., 57.]]),
            tagged_line("A east [ch:A]", [[85., 85.], [85., 57.]]),
            tagged_line("B south [ch:B dl=20 nt=3]", [[53., 45.], [150., 45.]]),
            tagged_line("B north [ch:B]", [[55., 55.], [150., 55.]]),
            tagged_line("C east [ch:C dl=20 nt=3]", [[32., 0.], [67., 100.]]),
            tagged_line("C west [ch:C]", [[17., 0.], [52., 100.]]),
        ];
        let p = plan("A", &lines, &[], [20., 20.], &[], &TagOptions::default()).unwrap();
        assert_eq!(p.junction_seeds.len(), 2);
        assert!(p.corridors[1].banks[0][0][0] < 53.);
        let crosses: Vec<_> = p
            .lines
            .iter()
            .filter(|l| l.role == Role::JunctionCross(1))
            .collect();
        assert_eq!(crosses.len(), 2);
        for cross in crosses {
            let [a, b] = &p.corridors[1].banks;
            assert!(
                [(a, b), (b, a)].iter().any(|(near, far)| {
                    dist_to_polyline(cross.points[0], near) < 1e-8
                        && dist_to_polyline(cross.points[1], far) < 1e-8
                }),
                "cross {:?} detached from receiving banks {:?}",
                cross.points,
                p.corridors[1].banks
            );
            assert!(
                p.corridors[0]
                    .banks
                    .iter()
                    .any(|bank| bank.last() == cross.points.first())
            );
        }
    }
}
