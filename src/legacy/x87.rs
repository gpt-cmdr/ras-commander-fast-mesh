//! x87 extended-precision arithmetic (64-bit significand, round to nearest
//! even), as used by 32-bit .NET Framework code running with the x87
//! precision-control field set to 64 bits.
//!
//! HEC-RAS 7.0.1 `Ras.exe` is a 32-bit process. It builds meshes of up to 5500
//! cells in process, and there the floating-point unit runs at extended
//! precision. Larger meshes are built in a separate 64-bit process, as RAS
//! Mapper builds every mesh, with plain double precision. Only near-exact
//! decisions see the difference; the triangulation's in-circle test is one.
//! The `hec702-exact` ghost-cell center (`table_layout::arc_midpoint_x87`) is
//! the other user. This module provides just the operations those need. Denormals,
//! infinities and NaN are not modelled (inputs are finite coordinates).

use std::cmp::Ordering;

/// A finite extended-precision value: `(-1)^neg * mant * 2^(exp - 63)`, with
/// the top bit of `mant` set, or zero (`mant == 0`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ext {
    neg: bool,
    exp: i32,
    mant: u64,
}

const ZERO: Ext = Ext {
    neg: false,
    exp: 0,
    mant: 0,
};

/// Round `v * 2^(e - 127)` to a 64-bit significand, ties to even; `sticky`
/// marks nonzero bits below `v`.
fn round128(neg: bool, e: i32, v: u128, sticky: bool) -> Ext {
    if v == 0 {
        return Ext { neg, ..ZERO };
    }
    let lz = v.leading_zeros() as i32;
    let v = v << lz;
    let mut exp = e - lz;
    let mut m = (v >> 64) as u64;
    let lo = v as u64;
    let half = 1u64 << 63;
    if lo > half || (lo == half && (sticky || m & 1 == 1)) {
        let (r, carry) = m.overflowing_add(1);
        m = r;
        if carry {
            m = 1 << 63;
            exp += 1;
        }
    }
    Ext { neg, exp, mant: m }
}

impl Ext {
    /// The exact extended value of a double.
    pub fn from_f64(x: f64) -> Ext {
        let bits = x.to_bits();
        let neg = bits >> 63 == 1;
        let be = ((bits >> 52) & 0x7ff) as i32;
        let frac = bits & ((1u64 << 52) - 1);
        if be == 0 {
            if frac == 0 {
                return Ext { neg, ..ZERO };
            }
            let lz = frac.leading_zeros() as i32;
            return Ext {
                neg,
                exp: -1011 - lz,
                mant: frac << lz,
            };
        }
        Ext {
            neg,
            exp: be - 1023,
            mant: (frac | (1u64 << 52)) << 11,
        }
    }

    /// The exact extended value of an integer.
    pub fn from_u64(m: u64) -> Ext {
        if m == 0 {
            return ZERO;
        }
        let lz = m.leading_zeros() as i32;
        Ext {
            neg: false,
            exp: 63 - lz,
            mant: m << lz,
        }
    }

    /// Round to the nearest double (ties to even), as a store to memory does.
    pub fn to_f64(self) -> f64 {
        if self.mant == 0 {
            return if self.neg { -0.0 } else { 0.0 };
        }
        let mut m = self.mant >> 11;
        let rest = self.mant & 0x7ff;
        let mut e = self.exp;
        if rest > 0x400 || (rest == 0x400 && m & 1 == 1) {
            m += 1;
            if m == 1 << 53 {
                m >>= 1;
                e += 1;
            }
        }
        let v = f64::from_bits(((e + 1023) as u64) << 52 | (m & ((1u64 << 52) - 1)));
        if self.neg { -v } else { v }
    }

    fn is_zero(self) -> bool {
        self.mant == 0
    }

    pub fn negated(self) -> Ext {
        Ext {
            neg: !self.neg,
            ..self
        }
    }

    pub fn abs(self) -> Ext {
        Ext { neg: false, ..self }
    }

    pub fn plus(self, o: Ext) -> Ext {
        if self.is_zero() {
            return if o.is_zero() {
                Ext {
                    neg: self.neg && o.neg,
                    ..ZERO
                }
            } else {
                o
            };
        }
        if o.is_zero() {
            return self;
        }
        let (a, b) = if (self.exp, self.mant) >= (o.exp, o.mant) {
            (self, o)
        } else {
            (o, self)
        };
        // value(a) = av * 2^(a.exp - 126).
        let av = (a.mant as u128) << 63;
        let bfull = (b.mant as u128) << 63;
        let shift = (a.exp - b.exp) as u32;
        let (bv, sticky) = if shift >= 127 {
            (0u128, true)
        } else {
            let bv = bfull >> shift;
            (bv, (bv << shift) != bfull)
        };
        let e = a.exp + 1;
        if a.neg == b.neg {
            round128(a.neg, e, av + bv, sticky)
        } else {
            let d = if sticky { av - bv - 1 } else { av - bv };
            if d == 0 && !sticky {
                return ZERO;
            }
            round128(a.neg, e, d, sticky)
        }
    }

    pub fn minus(self, o: Ext) -> Ext {
        self.plus(o.negated())
    }

    pub fn times(self, o: Ext) -> Ext {
        let neg = self.neg != o.neg;
        if self.is_zero() || o.is_zero() {
            return Ext { neg, ..ZERO };
        }
        let p = (self.mant as u128) * (o.mant as u128);
        round128(neg, self.exp + o.exp + 1, p, false)
    }

    pub fn over(self, o: Ext) -> Ext {
        let neg = self.neg != o.neg;
        if self.is_zero() {
            return Ext { neg, ..ZERO };
        }
        let d = o.mant as u128;
        let num = (self.mant as u128) << 64;
        let (mut q, mut r) = (num / d, num % d);
        // Two more quotient bits for rounding.
        for _ in 0..2 {
            r <<= 1;
            let bit = r >= d;
            if bit {
                r -= d;
            }
            q = (q << 1) | bit as u128;
        }
        round128(neg, self.exp - o.exp + 61, q, r != 0)
    }

    pub fn sqrt(self) -> Ext {
        if self.is_zero() {
            return self;
        }
        // value = mant * 2^(exp - 63) = v * 2^k with v in [2^126, 2^128), k even.
        let s = if (self.exp - 63 - 63).rem_euclid(2) == 0 {
            63
        } else {
            64
        };
        let v = (self.mant as u128) << s;
        let k = self.exp - 63 - s;
        let mut x = (v as f64).sqrt() as u128;
        // The double estimate is within about 2^11 of floor(sqrt(v)); two
        // integer Newton steps bring it within 1, so the exact adjustment
        // below takes a step or two instead of up to thousands. `x` ends as
        // floor(sqrt(v)) either way.
        for _ in 0..2 {
            if x == 0 {
                break;
            }
            x = (x + v / x) / 2;
        }
        while x.checked_mul(x).is_none_or(|p| p > v) {
            x -= 1;
        }
        while (x + 1).checked_mul(x + 1).is_some_and(|p| p <= v) {
            x += 1;
        }
        // Round to nearest: up when v exceeds the midpoint (x + 1/2)^2.
        let up = v > x * x + x;
        let mut m = x as u64;
        let mut exp = k / 2 + 63;
        if up {
            let (r, carry) = m.overflowing_add(1);
            m = r;
            if carry {
                m = 1 << 63;
                exp += 1;
            }
        }
        Ext {
            neg: false,
            exp,
            mant: m,
        }
    }

    pub fn compare(self, o: Ext) -> Ordering {
        let sign = |x: Ext| -> i8 {
            if x.is_zero() {
                0
            } else if x.neg {
                -1
            } else {
                1
            }
        };
        let (sa, sb) = (sign(self), sign(o));
        if sa != sb || sa == 0 {
            return sa.cmp(&sb);
        }
        let mag = (self.exp, self.mant).cmp(&(o.exp, o.mant));
        if sa < 0 { mag.reverse() } else { mag }
    }

    pub fn gt(self, o: Ext) -> bool {
        self.compare(o) == Ordering::Greater
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `sqrt` before the Newton steps: the double estimate adjusted one by one.
    fn sqrt_reference(a: Ext) -> Ext {
        if a.is_zero() {
            return a;
        }
        let s = if (a.exp - 63 - 63).rem_euclid(2) == 0 {
            63
        } else {
            64
        };
        let v = (a.mant as u128) << s;
        let k = a.exp - 63 - s;
        let mut x = (v as f64).sqrt() as u128;
        while x.checked_mul(x).is_none_or(|p| p > v) {
            x -= 1;
        }
        while (x + 1).checked_mul(x + 1).is_some_and(|p| p <= v) {
            x += 1;
        }
        let up = v > x * x + x;
        let mut m = x as u64;
        let mut exp = k / 2 + 63;
        if up {
            let (r, carry) = m.overflowing_add(1);
            m = r;
            if carry {
                m = 1 << 63;
                exp += 1;
            }
        }
        Ext {
            neg: false,
            exp,
            mant: m,
        }
    }

    #[test]
    fn sqrt_matches_the_stepwise_reference() {
        let mut x: u64 = 0x2545_f491_4f6c_dd1d;
        let mut next = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let mut cases: Vec<Ext> = vec![
            Ext::from_f64(1.0),
            Ext::from_f64(2.0),
            Ext::from_f64(4.0),
            Ext::from_u64(u64::MAX),
            Ext::from_u64(1 << 63),
            Ext::from_u64((1 << 63) + 1),
            Ext::from_f64(0.0),
            Ext::from_f64(-0.0),
            Ext::from_f64(f64::from_bits(1)),
            Ext::from_f64(f64::MIN_POSITIVE),
            Ext::from_f64(f64::MAX),
            // The double estimate is exactly 2^64 here.
            Ext {
                neg: false,
                exp: 0,
                mant: u64::MAX,
            },
            Ext {
                neg: false,
                exp: 1,
                mant: u64::MAX,
            },
        ];
        for _ in 0..20_000 {
            let m = next() | (1 << 63);
            let exp = (next() % 400) as i32 - 200;
            cases.push(Ext {
                neg: false,
                exp,
                mant: m,
            });
            // Squares and their neighbours, where rounding is decided.
            let r = Ext::from_u64(next() | (1 << 63));
            let sq = r.times(r);
            cases.push(sq);
            cases.push(Ext {
                mant: sq.mant.wrapping_add(1) | (1 << 63),
                ..sq
            });
            cases.push(Ext {
                mant: (sq.mant - 1) | (1 << 63),
                ..sq
            });
        }
        for a in cases {
            assert_eq!(a.sqrt(), sqrt_reference(a), "{a:?}");
        }
    }

    #[test]
    fn round_trips_and_basic_ops() {
        for &x in &[1.0, -2.5, 3.0e6, 1.0 / 3.0, 123456.789, 1e-3] {
            assert_eq!(Ext::from_f64(x).to_f64(), x);
        }
        let a = Ext::from_f64(1.0);
        let b = Ext::from_f64(3.0);
        // 1/3 in extended precision rounds to the double 1/3.
        assert_eq!(a.over(b).to_f64(), 1.0 / 3.0);
        assert_eq!(Ext::from_f64(2.0).sqrt().to_f64(), 2f64.sqrt());
        assert_eq!(
            Ext::from_f64(0.1).plus(Ext::from_f64(0.2)).to_f64(),
            0.30000000000000004
        );
        assert_eq!(Ext::from_f64(5.0).minus(Ext::from_f64(5.0)).to_f64(), 0.0);
        assert_eq!(Ext::from_f64(1.5).times(Ext::from_f64(-2.0)).to_f64(), -3.0);
        // Extended precision keeps bits a double loses: (1 + 2^-60) - 1 = 2^-60.
        let tiny = Ext::from_f64(1.0).plus(Ext::from_f64(2f64.powi(-60)));
        assert_eq!(tiny.minus(Ext::from_f64(1.0)).to_f64(), 2f64.powi(-60));
        assert!(tiny.gt(Ext::from_f64(1.0)));
    }
}
