//! Outer perimeter of a generated mesh, for writing it as a HEC-RAS 7.x 2D
//! flow area (per-area `Perimeter`, counter-clockwise, face intermediate
//! points included).

use super::FcError;
use crate::geom::{self, Point};
use crate::topology::MeshTopology;
use std::collections::BTreeMap;

/// The counter-clockwise outer perimeter of `m`: the loop of perimeter faces
/// (faces with a ghost cell), each traversed with its real cell on the left,
/// including face intermediate points. A HEC-RAS 2D flow area has one
/// perimeter, so a mesh with several boundary loops (holes or disjoint
/// parts) is rejected.
pub fn outer_perimeter(m: &MeshTopology) -> Result<Vec<Point>, FcError> {
    let n_real = m.n_real_cells() as u32;
    // Directed perimeter edges a -> b (real cell on the left), with interior points.
    let mut next: BTreeMap<u32, (u32, &[Point])> = BTreeMap::new();
    for f in m.faces.iter().filter(|f| f.cell1 >= n_real) {
        if next.insert(f.a, (f.b, &f.interior)).is_some() {
            return Err(FcError::DegenerateRegion {
                detail: format!("facepoint {} starts two perimeter faces", f.a),
            });
        }
    }
    let Some(&start) = next.keys().next() else {
        return Err(FcError::DegenerateRegion {
            detail: "mesh has no perimeter faces".into(),
        });
    };
    let mut ring: Vec<Point> = Vec::new();
    let mut v = start;
    let mut used = 0usize;
    loop {
        let &(b, interior) = next.get(&v).ok_or_else(|| FcError::DegenerateRegion {
            detail: format!("perimeter is not closed at facepoint {v}"),
        })?;
        ring.push(m.facepoints[v as usize]);
        ring.extend_from_slice(interior);
        used += 1;
        v = b;
        if v == start || used > next.len() {
            break;
        }
    }
    if v != start || used != next.len() {
        return Err(FcError::DegenerateRegion {
            detail: format!(
                "the mesh boundary has {} perimeter faces but the outer loop uses {used}; \
                 holes or disjoint parts cannot be written as one 2D flow area",
                next.len()
            ),
        });
    }
    if geom::signed_area(&ring) <= 0.0 {
        return Err(FcError::DegenerateRegion {
            detail: "outer perimeter is not counter-clockwise".into(),
        });
    }
    Ok(ring)
}

/// One simply connected piece of a mesh, written as its own 2D flow area.
#[derive(Debug, Clone)]
pub struct Part {
    pub topology: MeshTopology,
    /// Counter-clockwise perimeter (face intermediate points included).
    pub perimeter: Vec<Point>,
    /// Real cell indexes of the source mesh, in the part's cell order.
    pub cells: Vec<usize>,
}

/// How a mesh was split into parts.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct SplitReport {
    /// Connected components of the mesh.
    pub components: usize,
    /// Holes cut open, and the cells moved into strip parts to do so.
    pub holes_cut: usize,
    pub strip_cells: usize,
    /// Strips that had to take outer boundary next to a protected line.
    pub protected_conflicts: usize,
}

/// Split a mesh into parts that HEC-RAS can hold as 2D flow areas, each with
/// one simple perimeter: connected components (cells joined by faces), and,
/// for a component with holes, a strip of cells from each hole to the outer
/// boundary moved into its own part, so that both the rest and the strip
/// are simply connected.
///
/// The strip runs from the hole along the axis direction (+x, -x, +y, -y)
/// that needs the fewest cells: cells whose centers lie beyond the hole's
/// centroid and within the hole's extent across that direction (widened by
/// up to one typical cell size if needed). A cut that leaves a pinch point
/// (two perimeter faces leaving one facepoint) or keeps the hole closed is
/// rejected and the next direction is tried. Faces along a cut become
/// perimeter faces of both parts: HEC-RAS passes no flow across them unless
/// the two areas are connected.
///
/// A mesh with one simple perimeter is returned unchanged as one part.
pub fn split_parts(m: &MeshTopology) -> Result<(Vec<Part>, SplitReport), FcError> {
    split_parts_avoiding(m, &[])
}

/// [`split_parts`], keeping the hole strips away from `protected` polylines
/// (lateral structures, boundary-condition lines, area connections): a strip
/// whose share of the outer boundary comes within one typical cell size of
/// a protected line is used only when no other direction works, and is then
/// reported in [`SplitReport::protected_conflicts`].
pub fn split_parts_avoiding(
    m: &MeshTopology,
    protected: &[Vec<Point>],
) -> Result<(Vec<Part>, SplitReport), FcError> {
    let n = m.n_real_cells();
    let mut report = SplitReport::default();
    if let Some(loops) = crate::validate::perimeter_loops(m)
        && loops.len() == 1
    {
        report.components = 1;
        let perimeter = outer_perimeter(m)?;
        return Ok((
            vec![Part {
                topology: m.clone(),
                perimeter,
                cells: (0..n).collect(),
            }],
            report,
        ));
    }
    let interior = interiors(m);
    // Cell adjacency through interior faces.
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n];
    for f in &m.faces {
        if (f.cell1 as usize) < n {
            adj[f.cell0 as usize].push(f.cell1 as usize);
            adj[f.cell1 as usize].push(f.cell0 as usize);
        }
    }
    let components = |cells: &[usize]| -> Vec<Vec<usize>> {
        let mut inset = vec![false; n];
        for &c in cells {
            inset[c] = true;
        }
        let mut seen = vec![false; n];
        let mut out = Vec::new();
        for &c in cells {
            if seen[c] {
                continue;
            }
            let mut comp = Vec::new();
            let mut stack = vec![c];
            seen[c] = true;
            while let Some(x) = stack.pop() {
                comp.push(x);
                for &y in &adj[x] {
                    if inset[y] && !seen[y] {
                        seen[y] = true;
                        stack.push(y);
                    }
                }
            }
            comp.sort_unstable();
            out.push(comp);
        }
        out
    };
    // Outer-boundary faces of each cell in the full mesh.
    let mut boundary_faces: Vec<Vec<(Point, Point)>> = vec![Vec::new(); n];
    for f in &m.faces {
        if (f.cell1 as usize) >= n {
            boundary_faces[f.cell0 as usize]
                .push((m.facepoints[f.a as usize], m.facepoints[f.b as usize]));
        }
    }
    let all: Vec<usize> = (0..n).collect();
    let mut queue = components(&all);
    report.components = queue.len();
    let mean_area = (0..n)
        .map(|c| {
            let ring: Vec<Point> = m.cells[c]
                .iter()
                .map(|&v| m.facepoints[v as usize])
                .collect();
            geom::signed_area(&ring).abs()
        })
        .sum::<f64>()
        / n.max(1) as f64;
    let h = mean_area.sqrt();
    let near_protected = |cells: &[usize]| -> bool {
        cells.iter().any(|&c| {
            boundary_faces[c].iter().any(|&(a, b)| {
                protected.iter().any(|line| {
                    line.windows(2)
                        .any(|w| seg_seg_distance(a, b, w[0], w[1]) <= h)
                })
            })
        })
    };
    let mut done: Vec<Part> = Vec::new();
    let mut guard = 0usize;
    while let Some(cells) = queue.pop() {
        guard += 1;
        if guard > 4 * n + 16 {
            return Err(FcError::DegenerateRegion {
                detail: "splitting the mesh into simply connected parts did not converge".into(),
            });
        }
        let sub = subset(m, &cells, &interior)?;
        let loops =
            crate::validate::perimeter_loops(&sub).ok_or_else(|| FcError::DegenerateRegion {
                detail: "a mesh part has a pinch point (two perimeter faces leave one facepoint); \
                     it cannot be written as a 2D flow area"
                    .into(),
            })?;
        let holes: Vec<&Vec<Point>> = loops
            .iter()
            .filter(|l| geom::signed_area(l) < 0.0)
            .collect();
        if holes.is_empty() {
            let perimeter = outer_perimeter(&sub)?;
            done.push(Part {
                topology: sub,
                perimeter,
                cells,
            });
            continue;
        }
        let hole = holes[0];
        let (mut lo, mut hi) = ([f64::MAX; 2], [f64::MIN; 2]);
        for p in hole {
            for k in 0..2 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
        let c = [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1])];
        let mut options: Vec<(usize, Vec<usize>, Vec<usize>)> = Vec::new();
        for widen in [0.0, 0.5 * h, h] {
            for (axis, sign) in [(0usize, 1.0), (0, -1.0), (1, 1.0), (1, -1.0)] {
                let across = 1 - axis;
                let (strip, rest): (Vec<usize>, Vec<usize>) = cells.iter().partition(|&&ci| {
                    let p = m.centers[ci];
                    (p[axis] - c[axis]) * sign > 0.0
                        && p[across] >= lo[across] - widen
                        && p[across] <= hi[across] + widen
                });
                if strip.is_empty() || rest.is_empty() {
                    continue;
                }
                options.push((strip.len(), strip, rest));
            }
        }
        options.sort_by_key(|o| o.0);
        let total_holes = holes.len();
        let mut accepted = None;
        // Strips clear of protected lines first, then the others.
        let (clear, blocked): (Vec<_>, Vec<_>) =
            options.into_iter().partition(|o| !near_protected(&o.1));
        let n_clear = clear.len();
        let cands: Vec<(usize, Vec<usize>, Vec<usize>)> =
            clear.into_iter().chain(blocked).collect();
        // One candidate: its pieces, and whether every piece has a closed
        // perimeter, with the count of hole loops left (the same checks, in
        // the same order, as one pass of the sequential loop).
        let check = |k: usize| -> Result<(bool, usize, Vec<Vec<usize>>), FcError> {
            let (_, strip, rest) = &cands[k];
            let pieces: Vec<Vec<usize>> = components(rest)
                .into_iter()
                .chain(components(strip))
                .collect();
            let mut ok = true;
            let mut remaining = 0usize;
            for p in &pieces {
                let s = subset(m, p, &interior)?;
                match crate::validate::perimeter_loops(&s) {
                    Some(l) => remaining += l.iter().filter(|x| geom::signed_area(x) < 0.0).count(),
                    None => {
                        ok = false;
                        break;
                    }
                }
            }
            Ok((ok, remaining, pieces))
        };
        // Candidates are checked a few at a time in parallel (each builds
        // topologies of up to the whole part, so the batch stays small) and
        // their results are taken in order: the first error, or the first
        // accepted candidate, ends the scan as in the sequential loop.
        let batch = crate::par::threads().clamp(1, 3);
        let mut i = 0;
        'scan: while i < cands.len() {
            let end = (i + batch).min(cands.len());
            let results = crate::par::map(end - i, 1, |j| check(i + j));
            for (j, r) in results.into_iter().enumerate() {
                let (ok, remaining, pieces) = r?;
                if ok && remaining < total_holes {
                    if i + j >= n_clear {
                        report.protected_conflicts += 1;
                    }
                    accepted = Some((cands[i + j].1.len(), pieces));
                    break 'scan;
                }
            }
            i = end;
        }
        let Some((moved, pieces)) = accepted else {
            return Err(FcError::DegenerateRegion {
                detail: "a hole could not be cut open into simply connected 2D flow areas".into(),
            });
        };
        report.holes_cut += 1;
        report.strip_cells += moved;
        queue.extend(pieces);
    }
    // Largest part first, then by first cell.
    done.sort_by(|a, b| {
        b.cells
            .len()
            .cmp(&a.cells.len())
            .then(a.cells[0].cmp(&b.cells[0]))
    });
    Ok((done, report))
}

fn seg_seg_distance(a: Point, b: Point, c: Point, d: Point) -> f64 {
    use crate::face_centric::predicates::point_segment_distance as psd;
    let o = |p: Point, q: Point, r: Point| {
        (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
    };
    let (d1, d2, d3, d4) = (o(a, b, c), o(a, b, d), o(c, d, a), o(c, d, b));
    if d1 * d2 < 0.0 && d3 * d4 < 0.0 {
        return 0.0;
    }
    psd(a, c, d)
        .min(psd(b, c, d))
        .min(psd(c, a, b))
        .min(psd(d, a, b))
}

/// HEC-RAS 2D flow area names are limited to this many characters.
pub const MAX_AREA_NAME: usize = 16;

/// Name of part `k` (0-based) of an area split into parts: the area's own
/// name for the first part, then `"<name> P2"`, `"<name> P3"`, ..., with the
/// name shortened so the result has at most [`MAX_AREA_NAME`] characters.
pub fn part_name(base: &str, k: usize) -> String {
    if k == 0 {
        return base.to_string();
    }
    let suffix = format!(" P{}", k + 1);
    let keep = MAX_AREA_NAME.saturating_sub(suffix.chars().count());
    let stem: String = base.chars().take(keep).collect();
    format!("{}{suffix}", stem.trim_end())
}

/// The sub-mesh of `cells` (indexes into `m.cells`), with facepoints in their
/// original order and face intermediate points kept.
/// Face intermediate points by directed facepoint pair, built once per split.
type Interiors<'a> = crate::fxhash::FxHashMap<(u32, u32), &'a Vec<Point>>;

fn interiors(m: &MeshTopology) -> Interiors<'_> {
    let mut interior: Interiors = crate::fxhash::FxHashMap::default();
    for f in &m.faces {
        if !f.interior.is_empty() {
            interior.insert((f.a, f.b), &f.interior);
        }
    }
    interior
}

fn subset(
    m: &MeshTopology,
    cells: &[usize],
    interior: &Interiors,
) -> Result<MeshTopology, FcError> {
    // The used facepoints in ascending order (what sorting and
    // deduplicating the ring vertices gives), from a bitmap.
    let mut mark = vec![false; m.facepoints.len()];
    for &c in cells {
        for &v in &m.cells[c] {
            mark[v as usize] = true;
        }
    }
    let used: Vec<u32> = (0..m.facepoints.len() as u32)
        .filter(|&v| mark[v as usize])
        .collect();
    let mut map = vec![u32::MAX; m.facepoints.len()];
    for (k, &v) in used.iter().enumerate() {
        map[v as usize] = k as u32;
    }
    let rings: Vec<Vec<u32>> = cells
        .iter()
        .map(|&c| m.cells[c].iter().map(|&v| map[v as usize]).collect())
        .collect();
    let mut t = MeshTopology::from_cells(
        used.iter().map(|&v| m.facepoints[v as usize]).collect(),
        rings,
        cells.iter().map(|&c| m.centers[c]).collect(),
    )
    .map_err(FcError::from)?;
    for f in &mut t.faces {
        let (a, b) = (used[f.a as usize], used[f.b as usize]);
        if let Some(v) = interior.get(&(a, b)) {
            f.interior = (*v).clone();
        } else if let Some(v) = interior.get(&(b, a)) {
            f.interior = v.iter().rev().copied().collect();
        }
    }
    Ok(t)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::topology::tests::grid2x2;

    /// A 3 x 3 grid of unit squares; `skip` removes cells.
    fn grid(skip: &[usize]) -> MeshTopology {
        let fp: Vec<Point> = (0..16).map(|k| [(k % 4) as f64, (k / 4) as f64]).collect();
        let mut cells = Vec::new();
        let mut centers = Vec::new();
        for j in 0..3u32 {
            for i in 0..3u32 {
                if skip.contains(&((j * 3 + i) as usize)) {
                    continue;
                }
                let v = j * 4 + i;
                cells.push(vec![v, v + 1, v + 5, v + 4]);
                centers.push([i as f64 + 0.5, j as f64 + 0.5]);
            }
        }
        MeshTopology::from_cells(fp, cells, centers).unwrap()
    }

    #[test]
    fn part_names_fit_hec_ras() {
        assert_eq!(part_name("2D Interior Area", 0), "2D Interior Area");
        assert_eq!(part_name("2D Interior Area", 1), "2D Interior A P2");
        assert_eq!(part_name("Area", 2), "Area P3");
        assert!(part_name("2D Interior Area", 11).chars().count() <= MAX_AREA_NAME);
    }

    #[test]
    fn single_part_is_unchanged() {
        let m = grid(&[]);
        let (parts, r) = split_parts(&m).unwrap();
        assert_eq!(parts.len(), 1);
        assert_eq!(parts[0].topology, m);
        assert_eq!(r.components, 1);
    }

    /// The center cell removed: a ring with one hole is cut into a strip of
    /// one cell and the rest (7 cells), both simply connected.
    #[test]
    fn hole_is_cut_open() {
        let m = grid(&[4]);
        let (parts, r) = split_parts(&m).unwrap();
        assert_eq!(r.holes_cut, 1);
        assert_eq!(parts.len(), 2);
        assert_eq!(parts[0].cells.len() + parts[1].cells.len(), 8);
        assert_eq!(parts[1].cells.len(), 1);
        for p in &parts {
            assert_eq!(
                crate::validate::perimeter_loops(&p.topology).unwrap().len(),
                1
            );
            assert!(geom::signed_area(&p.perimeter) > 0.0);
        }
    }

    /// The middle column removed: two components.
    #[test]
    fn disjoint_parts_are_separate() {
        let m = grid(&[1, 4, 7]);
        let (parts, r) = split_parts(&m).unwrap();
        assert_eq!(r.components, 2);
        assert_eq!(r.holes_cut, 0);
        assert_eq!(parts.len(), 2);
        assert!(parts.iter().all(|p| p.cells.len() == 3));
    }

    #[test]
    fn grid_perimeter_is_ccw_loop() {
        let m = grid2x2();
        let p = outer_perimeter(&m).unwrap();
        assert_eq!(p.len(), 8);
        assert!((geom::signed_area(&p) - 4.0).abs() < 1e-12);
        let mut broken = m.clone();
        let k = broken
            .faces
            .iter()
            .position(|f| f.cell1 >= 4)
            .expect("perimeter face");
        broken.faces.remove(k);
        assert!(outer_perimeter(&broken).is_err());
    }
}
