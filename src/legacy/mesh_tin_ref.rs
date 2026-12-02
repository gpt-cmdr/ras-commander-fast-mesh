//! Reference (unfiltered, unaccelerated) implementation of HEC-RAS 7.0.1's
//! mesh TIN, compiled only for tests as a differential oracle for [`super`].
//!
//! It is checked against meshes HEC-RAS 7.0.1 wrote.

use super::{
    Fans, MeshTinError, SUPER, TinArithmetic, TinOrder, TinTris, axis_excluded, close_to, cross,
    cross_x87, frame, in_circle_double, in_circle_x87, min3_index, octagon,
};
use crate::geom::Point;
use crate::legacy::tin_geometry::Arith;
use crate::legacy::x87::Ext;

#[derive(Clone, Copy)]
struct Tri {
    p: [u32; 3],
    at: [i32; 3],
    deleted: bool,
}

#[derive(Default)]
struct InsertScratch {
    stack: Vec<i32>,
    edges: Vec<(u32, u32, i32, i32)>,
    right: Vec<(u32, i32)>,
    left: Vec<(u32, i32)>,
}

struct Tin {
    arith: TinArithmetic,
    pts: Vec<Point>,
    tris: Vec<Tri>,
    free: Vec<i32>,
    walk: usize,
    tol: f64,
    scratch: InsertScratch,
}

impl Tin {
    fn add(&mut self, p: [u32; 3], at: [i32; 3]) -> i32 {
        let t = Tri {
            p,
            at,
            deleted: false,
        };
        if let Some(i) = self.free.pop() {
            self.tris[i as usize] = t;
            i
        } else {
            self.tris.push(t);
            (self.tris.len() - 1) as i32
        }
    }

    fn locate(&mut self, q: Point) -> i32 {
        if self.walk > self.tris.len().saturating_sub(1) {
            self.walk = 0;
        }
        let mut prev: i32 = -1;
        let mut count = 0usize;
        loop {
            let t = self.tris[self.walk];
            let [a, b, c] = t.p.map(|i| self.pts[i as usize]);
            let cr = match self.arith {
                TinArithmetic::Double => cross,
                TinArithmetic::X87Extended => cross_x87,
            };
            let cp = [cr(a, b, q), cr(b, c, q), cr(c, a, q)];
            let k = min3_index(cp[0], cp[1], cp[2]);
            if cp[k] >= 0.0 {
                return self.walk as i32;
            }
            let next = t.at[k];
            if prev == next {
                return self.walk as i32;
            }
            prev = self.walk as i32;
            count += 1;
            if next == -1 || count == self.tris.len() {
                return -1;
            }
            self.walk = next as usize;
        }
    }

    fn in_cavity(&self, at: i32, q: Point) -> Result<bool, MeshTinError> {
        if at == -1 {
            return Ok(false);
        }
        let t = &self.tris[at as usize];
        if t.deleted {
            return Ok(false);
        }
        let [a, b, c] = t.p.map(|i| self.pts[i as usize]);
        if self.arith == TinArithmetic::X87Extended {
            let hit = in_circle_x87(a, b, c, q)?;
            if !hit {
                return Ok(false);
            }
            return Ok(!axis_excluded(a, b, c, q));
        }
        in_circle_double(a, b, c, q)
    }

    fn insert(&mut self, q: Point, seed: usize) -> Result<(), MeshTinError> {
        let t0 = self.locate(q);
        if t0 < 0 {
            return Err(MeshTinError::Locate { seed });
        }
        let t = self.tris[t0 as usize];
        if t.p
            .iter()
            .any(|&i| close_to(self.arith.into(), q, self.pts[i as usize], self.tol))
        {
            return Err(MeshTinError::Duplicate { seed });
        }
        let p = self.pts.len() as u32;
        self.pts.push(q);
        let InsertScratch {
            mut stack,
            mut edges,
            mut right,
            mut left,
        } = std::mem::take(&mut self.scratch);
        stack.clear();
        edges.clear();
        right.clear();
        left.clear();
        stack.push(t0);
        while let Some(t) = stack.pop() {
            self.free.push(t);
            self.tris[t as usize].deleted = true;
            let at = self.tris[t as usize].at;
            for a in at {
                if self.in_cavity(a, q)? {
                    stack.push(a);
                }
            }
        }
        for &t in self.free.iter().rev() {
            let tr = self.tris[t as usize];
            for k in 0..3 {
                let a = tr.at[k];
                if a == -1 || !self.tris[a as usize].deleted {
                    edges.push((tr.p[k], tr.p[(k + 1) % 3], a, -1));
                }
            }
        }
        let set = |v: &mut Vec<(u32, i32)>, k: u32, t: i32| match v.iter_mut().find(|e| e.0 == k) {
            Some(e) => e.1 = t,
            None => v.push((k, t)),
        };
        for e in &mut edges {
            let n = self.add([e.0, e.1, p], [e.2, -1, -1]);
            e.3 = n;
            set(&mut right, e.0, n);
            set(&mut left, e.1, n);
            if e.2 >= 0 {
                let o = &mut self.tris[e.2 as usize];
                if let Some(k) = o.p.iter().position(|&v| v == e.1) {
                    o.at[k] = n;
                }
            }
        }
        let get = |v: &[(u32, i32)], k: u32| v.iter().find(|e| e.0 == k).map_or(-1, |e| e.1);
        for e in &edges {
            let r = get(&right, e.1);
            let l = get(&left, e.0);
            let t = &mut self.tris[e.3 as usize];
            t.at[1] = r;
            t.at[2] = l;
        }
        self.scratch = InsertScratch {
            stack,
            edges,
            right,
            left,
        };
        Ok(())
    }

    fn ccw(&self, t: usize, v: u32) -> i32 {
        let tr = &self.tris[t];
        match tr.p.iter().position(|&x| x == v) {
            Some(0) => tr.at[2],
            Some(1) => tr.at[0],
            Some(_) => tr.at[1],
            None => -1,
        }
    }
}

pub(super) fn hec_order_with(
    seeds: &[Point],
    perimeter: &[Point],
    tol: f64,
    arith: TinArithmetic,
) -> Result<TinOrder, MeshTinError> {
    hec_order_inner(seeds, perimeter, tol, arith, None)
}

pub(super) fn hec_duplicates(
    seeds: &[Point],
    perimeter: &[Point],
    tol: f64,
    arith: TinArithmetic,
) -> Result<Vec<usize>, MeshTinError> {
    let mut dups = Vec::new();
    match hec_order_inner(seeds, perimeter, tol, arith, Some(&mut dups)) {
        Ok(_) | Err(MeshTinError::Duplicate { .. }) => Ok(dups),
        Err(e) => Err(e),
    }
}

fn hec_order_inner(
    seeds: &[Point],
    perimeter: &[Point],
    tol: f64,
    arith: TinArithmetic,
    mut dups: Option<&mut Vec<usize>>,
) -> Result<TinOrder, MeshTinError> {
    let bbox = |pts: &[Point]| {
        pts.iter().fold(
            [f64::INFINITY, f64::INFINITY, -f64::INFINITY, -f64::INFINITY],
            |b, p| {
                [
                    b[0].min(p[0]),
                    b[1].min(p[1]),
                    b[2].max(p[0]),
                    b[3].max(p[1]),
                ]
            },
        )
    };
    let e = match arith {
        TinArithmetic::Double => frame::<f64>(bbox(seeds), bbox(perimeter), seeds.len(), tol),
        TinArithmetic::X87Extended => frame::<Ext>(bbox(seeds), bbox(perimeter), seeds.len(), tol),
    };
    let off = [-e[0], -e[1]];
    let (_t, sup) = match arith {
        TinArithmetic::Double => octagon::<f64>(e, off),
        TinArithmetic::X87Extended => octagon::<Ext>(e, off),
    };
    let mut tin = Tin {
        arith,
        pts: sup.to_vec(),
        tris: Vec::with_capacity(2 * seeds.len() + 8),
        free: Vec::new(),
        walk: 0,
        tol,
        scratch: InsertScratch::default(),
    };
    let fan: [([u32; 3], [i32; 3]); 6] = if e[2] - e[0] > e[3] - e[1] {
        [
            ([0, 7, 6], [-1, -1, 4]),
            ([6, 5, 4], [-1, -1, 4]),
            ([4, 3, 2], [-1, -1, 5]),
            ([2, 1, 0], [-1, -1, 5]),
            ([0, 6, 4], [0, 1, 5]),
            ([0, 4, 2], [4, 2, 3]),
        ]
    } else {
        [
            ([0, 7, 6], [-1, -1, 4]),
            ([6, 5, 4], [-1, -1, 5]),
            ([4, 3, 2], [-1, -1, 5]),
            ([2, 1, 0], [-1, -1, 4]),
            ([0, 6, 2], [0, 5, 3]),
            ([6, 4, 2], [1, 2, 4]),
        ]
    };
    for (p, at) in fan {
        tin.add(p, at);
    }
    for (i, s) in seeds.iter().enumerate() {
        let p = match arith {
            TinArithmetic::Double => [s[0] + off[0], s[1] + off[1]],
            TinArithmetic::X87Extended => [
                Ext::v(s[0]).add(Ext::v(off[0])).st(),
                Ext::v(s[1]).add(Ext::v(off[1])).st(),
            ],
        };
        match tin.insert(p, i) {
            Err(MeshTinError::Duplicate { seed }) if dups.is_some() => {
                if let Some(d) = dups.as_deref_mut() {
                    d.push(seed);
                }
            }
            r => r?,
        }
    }
    if let Some(first) = dups.as_deref().and_then(|d| d.first().copied()) {
        return Err(MeshTinError::Duplicate { seed: first });
    }

    let n_cells = seeds.len();
    let mut start = vec![u32::MAX; n_cells];
    let mut init_rank = vec![u32::MAX; n_cells];
    let mut fans: Vec<Vec<u32>> = vec![Vec::new(); n_cells];
    let mut next_rank = 0u32;
    for t in 0..tin.tris.len() {
        for v in tin.tris[t].p {
            let Some(c) = (v as usize).checked_sub(SUPER) else {
                continue;
            };
            if init_rank[c] != u32::MAX {
                continue;
            }
            init_rank[c] = next_rank;
            start[c] = t as u32;
            next_rank += 1;
            let mut out = Vec::with_capacity(8);
            let mut cur = t as i32;
            loop {
                let tr = &tin.tris[cur as usize];
                let k =
                    tr.p.iter()
                        .position(|&x| x == v)
                        .expect("vertex of triangle");
                let q = tr.p[(k + 1) % 3] as usize;
                if q >= SUPER {
                    out.push((q - SUPER) as u32);
                }
                cur = tin.ccw(cur as usize, v);
                if cur == t as i32 || cur == -1 || out.len() > tin.tris.len() {
                    break;
                }
            }
            fans[c] = out;
        }
    }
    if init_rank.contains(&u32::MAX) {
        return Err(MeshTinError::Degenerate);
    }
    Ok(TinOrder {
        init_rank,
        fans: Fans::from_vecs(&fans),
        offset: off,
        tin: TinTris {
            pts: tin.pts,
            tris: tin.tris.iter().map(|t| (t.p, t.at)).collect(),
            start,
        },
    })
}
