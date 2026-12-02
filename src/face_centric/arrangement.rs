//! Planar arrangement of conceptual arcs: intersection detection, half-edge
//! face traversal, nesting of disconnected components, and region lookup.
//!
//! Arcs must form a planar graph: two arcs may meet only at a shared end node.
//! Crossings, overlaps, T-junctions and nodes on arc interiors are typed errors
//! (they are not split automatically). Every bounded face of the graph is a
//! candidate region; disconnected components nested inside a face become inner
//! boundaries of that face. An arc whose two sides lie in the same face is an
//! internal arc (a face constraint inside one region).

use super::FcError;
use super::predicates::{SegRelation, orient, seg_relation, winding_inside};
use crate::geom::{self, Point};

/// Half-edge `2 * arc` runs along the arc, `2 * arc + 1` against it.
pub type HalfEdge = usize;

#[derive(Debug, Clone)]
pub struct PlanarFace {
    /// Outer boundary, counter-clockwise.
    pub outer: Vec<Point>,
    pub outer_cycle: Vec<HalfEdge>,
    /// Inner boundaries (outer cycles of nested components), clockwise.
    pub holes: Vec<Vec<Point>>,
    pub hole_cycles: Vec<Vec<HalfEdge>>,
    /// Area enclosed by `outer` (holes not subtracted).
    pub outer_area: f64,
    /// Connected component of the arc graph that owns `outer`.
    pub component: usize,
}

#[derive(Debug, Clone)]
pub struct Arrangement {
    pub faces: Vec<PlanarFace>,
    /// Face on the left of each half-edge; `None` is the unbounded exterior.
    pub he_face: Vec<Option<usize>>,
    /// Nodes not referenced by any arc.
    pub isolated_nodes: usize,
    pub first_isolated_node: Option<usize>,
}

/// One arc as a polyline in mesher coordinates, with its endpoints' node indexes.
#[derive(Debug, Clone)]
pub struct ArcGeom {
    pub id: u32,
    pub from: usize,
    pub to: usize,
    pub points: Vec<Point>,
}

impl ArcGeom {
    pub fn is_closed(&self) -> bool {
        self.from == self.to
    }
}

/// Head node of a half-edge.
pub fn he_head(arcs: &[ArcGeom], h: HalfEdge) -> usize {
    let a = &arcs[h / 2];
    if h.is_multiple_of(2) { a.to } else { a.from }
}

/// Tail node of a half-edge.
pub fn he_tail(arcs: &[ArcGeom], h: HalfEdge) -> usize {
    let a = &arcs[h / 2];
    if h.is_multiple_of(2) { a.from } else { a.to }
}

/// Polyline of a half-edge, in its direction.
pub fn he_points(arcs: &[ArcGeom], h: HalfEdge) -> Vec<Point> {
    let mut p = arcs[h / 2].points.clone();
    if h % 2 == 1 {
        p.reverse();
    }
    p
}

struct Seg {
    arc: usize,
    k: usize,
    p: Point,
    q: Point,
    xmin: f64,
    xmax: f64,
}

/// Check that a set of arc polylines is planar: segments meet only at shared
/// polyline vertices of one arc (adjacent segments) or at shared end nodes.
/// `kind` selects the error reported (input arcs or discretized arcs).
pub fn check_planar(arcs: &[ArcGeom], discretized: bool) -> Result<(), FcError> {
    let mut first = None;
    scan_planar(arcs, discretized, &mut |e, _, _| {
        first = Some(e);
        false
    })?;
    first.map_or(Ok(()), Err)
}

/// Every pair of arcs (indexes into `arcs`, smaller first; equal for an arc
/// meeting itself) whose polylines meet other than at a shared end node or
/// between adjacent segments, the contacts `check_planar` rejects. Sorted
/// and without duplicates.
pub fn planar_violations(
    arcs: &[ArcGeom],
    discretized: bool,
) -> Result<Vec<(usize, usize)>, FcError> {
    let mut pairs = Vec::new();
    scan_planar(arcs, discretized, &mut |_, a, b| {
        pairs.push((a.min(b), a.max(b)));
        true
    })?;
    pairs.sort_unstable();
    pairs.dedup();
    Ok(pairs)
}

/// Report each rejected contact to `found` (error, arc index, arc index)
/// until it returns false.
fn scan_planar(
    arcs: &[ArcGeom],
    discretized: bool,
    found: &mut dyn FnMut(FcError, usize, usize) -> bool,
) -> Result<(), FcError> {
    let mut segs: Vec<Seg> = Vec::new();
    for (ai, a) in arcs.iter().enumerate() {
        for k in 0..a.points.len().saturating_sub(1) {
            let (p, q) = (a.points[k], a.points[k + 1]);
            if p == q {
                return Err(FcError::DegenerateArc {
                    arc: a.id,
                    detail: format!("zero-length segment {k}"),
                });
            }
            segs.push(Seg {
                arc: ai,
                k,
                p,
                q,
                xmin: p[0].min(q[0]),
                xmax: p[0].max(q[0]),
            });
        }
    }
    segs.sort_by(|a, b| {
        a.xmin
            .total_cmp(&b.xmin)
            .then(a.arc.cmp(&b.arc))
            .then(a.k.cmp(&b.k))
    });
    let fail = |a: &Seg, b: &Seg| {
        let (ia, ib) = (arcs[a.arc].id, arcs[b.arc].id);
        if discretized {
            FcError::DiscretizationCrossing {
                arc_a: ia.min(ib),
                arc_b: ia.max(ib),
            }
        } else if a.arc == b.arc {
            FcError::ArcSelfIntersection { arc: ia }
        } else {
            FcError::ArcIntersection {
                arc_a: ia.min(ib),
                arc_b: ia.max(ib),
            }
        }
    };
    for i in 0..segs.len() {
        let s = &segs[i];
        let (ymin, ymax) = (s.p[1].min(s.q[1]), s.p[1].max(s.q[1]));
        for t in &segs[i + 1..] {
            if t.xmin > s.xmax {
                break;
            }
            if t.p[1].min(t.q[1]) > ymax || t.p[1].max(t.q[1]) < ymin {
                continue;
            }
            let bad = match seg_relation(s.p, s.q, t.p, t.q) {
                SegRelation::Disjoint => false,
                SegRelation::Cross | SegRelation::Overlap => true,
                SegRelation::Touch => !touch_allowed(arcs, s, t),
            };
            if bad && !found(fail(s, t), s.arc, t.arc) {
                return Ok(());
            }
        }
    }
    Ok(())
}

fn touch_allowed(arcs: &[ArcGeom], s: &Seg, t: &Seg) -> bool {
    // The only allowed contact is a shared endpoint (exact coordinates).
    let shared: Vec<Point> = [s.p, s.q]
        .into_iter()
        .filter(|p| *p == t.p || *p == t.q)
        .collect();
    if shared.len() != 1 {
        return false;
    }
    let x = shared[0];
    let is_end = |seg: &Seg| {
        let a = &arcs[seg.arc];
        let last = a.points.len() - 2;
        (seg.k == 0 && seg.p == x) || (seg.k == last && seg.q == x)
    };
    if s.arc == t.arc {
        let a = &arcs[s.arc];
        let (k0, k1) = (s.k.min(t.k), s.k.max(t.k));
        let last = a.points.len() - 2;
        return k1 == k0 + 1 || (a.is_closed() && k0 == 0 && k1 == last && x == a.points[0]);
    }
    is_end(s) && is_end(t)
}

/// Upper half-plane test relative to `v` (the positive x axis belongs to it).
fn upper(v: Point, p: Point) -> bool {
    p[1] > v[1] || (p[1] == v[1] && p[0] > v[0])
}

/// Counter-clockwise angular order of directions v->p and v->q, exact.
fn ccw_cmp(v: Point, p: Point, q: Point) -> std::cmp::Ordering {
    use std::cmp::Ordering::*;
    match (upper(v, p), upper(v, q)) {
        (true, false) => Less,
        (false, true) => Greater,
        _ => {
            let o = orient(v, p, q);
            if o > 0.0 {
                Less
            } else if o < 0.0 {
                Greater
            } else {
                Equal
            }
        }
    }
}

fn find(parent: &mut [usize], mut x: usize) -> usize {
    while parent[x] != x {
        parent[x] = parent[parent[x]];
        x = parent[x];
    }
    x
}

/// Build the arrangement. `nodes` and arc points must already be checked planar.
pub fn build(nodes: &[Point], arcs: &[ArcGeom]) -> Result<Arrangement, FcError> {
    let n_he = arcs.len().checked_mul(2).ok_or(FcError::Budget {
        what: "half-edges",
        limit: usize::MAX,
    })?;
    // Outgoing half-edges per node, sorted counter-clockwise by first segment direction.
    let mut out: Vec<Vec<HalfEdge>> = vec![Vec::new(); nodes.len()];
    for h in 0..n_he {
        out[he_tail(arcs, h)].push(h);
    }
    let first_dir = |h: HalfEdge| {
        let a = &arcs[h / 2];
        if h.is_multiple_of(2) {
            a.points[1]
        } else {
            a.points[a.points.len() - 2]
        }
    };
    let mut pos_in_out = vec![0usize; n_he];
    for (v, list) in out.iter_mut().enumerate() {
        let vp = nodes[v];
        list.sort_by(|&a, &b| ccw_cmp(vp, first_dir(a), first_dir(b)).then(a.cmp(&b)));
        for w in list.windows(2) {
            if ccw_cmp(vp, first_dir(w[0]), first_dir(w[1])) == std::cmp::Ordering::Equal {
                // Collinear same-direction departures overlap; check_planar rejects this.
                return Err(FcError::ArcIntersection {
                    arc_a: arcs[w[0] / 2].id.min(arcs[w[1] / 2].id),
                    arc_b: arcs[w[0] / 2].id.max(arcs[w[1] / 2].id),
                });
            }
        }
        for (i, &h) in list.iter().enumerate() {
            pos_in_out[h] = i;
        }
    }
    let next = |h: HalfEdge| -> HalfEdge {
        let w = he_head(arcs, h);
        let list = &out[w];
        let i = pos_in_out[h ^ 1];
        list[(i + list.len() - 1) % list.len()]
    };

    // Cycles.
    let mut he_cycle = vec![usize::MAX; n_he];
    let mut cycles: Vec<Vec<HalfEdge>> = Vec::new();
    for start in 0..n_he {
        if he_cycle[start] != usize::MAX {
            continue;
        }
        let ci = cycles.len();
        let mut cyc = Vec::new();
        let mut h = start;
        loop {
            if he_cycle[h] != usize::MAX {
                return Err(FcError::Internal(format!("half-edge {h} visited twice")));
            }
            he_cycle[h] = ci;
            cyc.push(h);
            h = next(h);
            if h == start {
                break;
            }
            if cyc.len() > n_he {
                return Err(FcError::Internal("face walk did not close".into()));
            }
        }
        cycles.push(cyc);
    }
    let ring_of = |cyc: &[HalfEdge]| -> Vec<Point> {
        let mut ring = Vec::new();
        for &h in cyc {
            let p = he_points(arcs, h);
            ring.extend_from_slice(&p[..p.len() - 1]);
        }
        ring
    };
    let rings: Vec<Vec<Point>> = cycles.iter().map(|c| ring_of(c)).collect();
    let areas: Vec<f64> = rings.iter().map(|r| geom::signed_area(r)).collect();

    // Components (union-find over nodes).
    let mut parent: Vec<usize> = (0..nodes.len()).collect();
    for a in arcs {
        let (x, y) = (find(&mut parent, a.from), find(&mut parent, a.to));
        if x != y {
            parent[x.max(y)] = x.min(y);
        }
    }
    let used: Vec<bool> = {
        let mut u = vec![false; nodes.len()];
        for a in arcs {
            u[a.from] = true;
            u[a.to] = true;
        }
        u
    };
    let isolated_nodes = used.iter().filter(|u| !**u).count();
    let first_isolated_node = used.iter().position(|u| !*u);
    let cycle_comp: Vec<usize> = cycles
        .iter()
        .map(|c| find(&mut parent, he_tail(arcs, c[0])))
        .collect();
    // Outer cycle per component: the minimum signed area.
    let mut comp_outer: std::collections::BTreeMap<usize, usize> = Default::default();
    for (ci, &comp) in cycle_comp.iter().enumerate() {
        let e = comp_outer.entry(comp).or_insert(ci);
        if areas[ci] < areas[*e] {
            *e = ci;
        }
    }
    let mut cycle_face = vec![None; cycles.len()];
    let mut faces: Vec<PlanarFace> = Vec::new();
    for (ci, cyc) in cycles.iter().enumerate() {
        if comp_outer[&cycle_comp[ci]] == ci {
            continue;
        }
        if areas[ci] <= 0.0 {
            return Err(FcError::DegenerateRegion {
                detail: format!(
                    "bounded face through arc {} has non-positive area {}",
                    arcs[cyc[0] / 2].id,
                    areas[ci]
                ),
            });
        }
        cycle_face[ci] = Some(faces.len());
        faces.push(PlanarFace {
            outer: rings[ci].clone(),
            outer_cycle: cyc.clone(),
            holes: Vec::new(),
            hole_cycles: Vec::new(),
            outer_area: areas[ci],
            component: cycle_comp[ci],
        });
    }
    // Nesting: each component's outer cycle lies in the smallest face of another
    // component containing one of its nodes, or in the exterior.
    for (&comp, &oc) in &comp_outer {
        let sample = nodes[he_tail(arcs, cycles[oc][0])];
        let mut best: Option<usize> = None;
        for (fi, f) in faces.iter().enumerate() {
            if f.component == comp {
                continue;
            }
            if winding_inside(sample, &f.outer) == Some(true)
                && best.is_none_or(|b| f.outer_area < faces[b].outer_area)
            {
                best = Some(fi);
            }
        }
        cycle_face[oc] = best;
        if let Some(fi) = best {
            faces[fi].holes.push(rings[oc].clone());
            faces[fi].hole_cycles.push(cycles[oc].clone());
        }
    }
    let he_face = (0..n_he).map(|h| cycle_face[he_cycle[h]]).collect();
    Ok(Arrangement {
        faces,
        he_face,
        isolated_nodes,
        first_isolated_node,
    })
}

impl Arrangement {
    /// The bounded face strictly containing `p`, or an error when `p` is on an
    /// arc or outside every face.
    pub fn locate(&self, arcs: &[ArcGeom], p: Point, region: usize) -> Result<usize, FcError> {
        for a in arcs {
            for w in a.points.windows(2) {
                if super::predicates::on_segment(w[0], w[1], p) {
                    return Err(FcError::SeedOnArc { region, arc: a.id });
                }
            }
        }
        let mut best: Option<usize> = None;
        for (fi, f) in self.faces.iter().enumerate() {
            if winding_inside(p, &f.outer) == Some(true)
                && best.is_none_or(|b| f.outer_area < self.faces[b].outer_area)
            {
                best = Some(fi);
            }
        }
        best.ok_or(FcError::SeedOutsideRegions { region })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn arc(id: u32, from: usize, to: usize, pts: &[Point]) -> ArcGeom {
        ArcGeom {
            id,
            from,
            to,
            points: pts.to_vec(),
        }
    }

    #[test]
    fn square_split_by_internal_arc() {
        // Square with a vertical divider: two faces.
        let nodes = vec![
            [0.0, 0.0],
            [2.0, 0.0],
            [2.0, 2.0],
            [0.0, 2.0],
            [1.0, 0.0],
            [1.0, 2.0],
        ];
        let arcs = vec![
            arc(1, 0, 4, &[[0.0, 0.0], [1.0, 0.0]]),
            arc(2, 4, 1, &[[1.0, 0.0], [2.0, 0.0]]),
            arc(3, 1, 2, &[[2.0, 0.0], [2.0, 2.0]]),
            arc(4, 2, 5, &[[2.0, 2.0], [1.0, 2.0]]),
            arc(5, 5, 3, &[[1.0, 2.0], [0.0, 2.0]]),
            arc(6, 3, 0, &[[0.0, 2.0], [0.0, 0.0]]),
            arc(7, 4, 5, &[[1.0, 0.0], [1.0, 2.0]]),
        ];
        check_planar(&arcs, false).unwrap();
        let ar = build(&nodes, &arcs).unwrap();
        assert_eq!(ar.faces.len(), 2);
        for f in &ar.faces {
            assert!((f.outer_area - 2.0).abs() < 1e-12);
        }
        // Divider separates the two faces; the outer square arcs border the exterior.
        assert_ne!(ar.he_face[12], ar.he_face[13]);
        assert_eq!(ar.he_face[1], None);
        let left = ar.locate(&arcs, [0.5, 1.0], 0).unwrap();
        let right = ar.locate(&arcs, [1.5, 1.0], 1).unwrap();
        assert_ne!(left, right);
        assert!(matches!(
            ar.locate(&arcs, [1.0, 1.0], 2),
            Err(FcError::SeedOnArc { arc: 7, .. })
        ));
        assert!(matches!(
            ar.locate(&arcs, [5.0, 1.0], 3),
            Err(FcError::SeedOutsideRegions { .. })
        ));
    }

    #[test]
    fn nested_component_and_dangling_arc() {
        // Outer square (closed arc), inner closed arc (island), dangling arc in the ring.
        let nodes = vec![[0.0, 0.0], [4.0, 4.0], [0.5, 2.0], [1.0, 2.0]];
        let arcs = vec![
            arc(
                1,
                0,
                0,
                &[
                    [0.0, 0.0],
                    [10.0, 0.0],
                    [10.0, 10.0],
                    [0.0, 10.0],
                    [0.0, 0.0],
                ],
            ),
            arc(
                2,
                1,
                1,
                &[[4.0, 4.0], [6.0, 4.0], [6.0, 6.0], [4.0, 6.0], [4.0, 4.0]],
            ),
            arc(3, 2, 3, &[[0.5, 2.0], [1.0, 2.0]]),
        ];
        check_planar(&arcs, false).unwrap();
        let ar = build(&nodes, &arcs).unwrap();
        assert_eq!(ar.faces.len(), 2);
        let ring = ar.locate(&arcs, [2.0, 8.0], 0).unwrap();
        let island = ar.locate(&arcs, [5.0, 5.0], 1).unwrap();
        assert_eq!(ar.faces[ring].holes.len(), 2); // island + dangling tree
        assert_eq!(ar.faces[island].holes.len(), 0);
        assert_eq!(ar.he_face[4], Some(ring));
        assert_eq!(ar.he_face[5], Some(ring));
    }

    #[test]
    fn detects_crossings_and_t_junctions() {
        let cross = vec![
            arc(1, 0, 1, &[[0.0, 0.0], [2.0, 2.0]]),
            arc(2, 2, 3, &[[0.0, 2.0], [2.0, 0.0]]),
        ];
        assert!(matches!(
            check_planar(&cross, false),
            Err(FcError::ArcIntersection { arc_a: 1, arc_b: 2 })
        ));
        let tee = vec![
            arc(1, 0, 1, &[[0.0, 0.0], [2.0, 0.0]]),
            arc(2, 2, 3, &[[1.0, 0.0], [1.0, 2.0]]),
        ];
        assert!(check_planar(&tee, false).is_err());
        let selfx = vec![arc(
            1,
            0,
            1,
            &[[0.0, 0.0], [2.0, 2.0], [2.0, 0.0], [0.0, 2.0]],
        )];
        assert!(matches!(
            check_planar(&selfx, false),
            Err(FcError::ArcSelfIntersection { arc: 1 })
        ));
        let back = vec![arc(1, 0, 1, &[[0.0, 0.0], [2.0, 0.0], [1.0, 0.0]])];
        assert!(check_planar(&back, false).is_err());
        let shared_end = vec![
            arc(1, 0, 1, &[[0.0, 0.0], [2.0, 0.0]]),
            arc(2, 1, 2, &[[2.0, 0.0], [2.0, 2.0]]),
        ];
        check_planar(&shared_end, false).unwrap();
    }
}
