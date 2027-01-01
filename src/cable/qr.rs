// SPDX-License-Identifier: Apache-2.0
//! Requires IEEE binary64, ties-to-even, gradual underflow and unfused operations.

use std::cmp::Ordering::{self, Equal, Greater, Less};

type V = [f64; 3];
type Checked<T> = Result<T, CableFailure>;
const UNIT_FLOOR: f64 = 1e-12;
const ETA_SHIFT: i32 = 26;

#[derive(Clone, Copy)]
pub(crate) struct Span {
    pub(crate) rest: f64,
    pub(crate) direction: V,
    pub(crate) lambda: f64,
    pub(crate) diagonal: f64,
    pub(crate) next: f64,
    pub(crate) rhs: f64,
}

pub(crate) trait State {
    fn positions(&self) -> &[V];
    fn velocities(&self) -> &[V];
    fn previous(&self) -> &[V];
    fn weights(&self) -> &[f64];
    fn length(&self) -> f64;
    fn spans(&self) -> usize;
    fn span(&self, index: usize) -> Span;
    fn set_position(&mut self, index: usize, x: V);
    fn set_span(&mut self, index: usize, span: Span);
    fn set_velocity(&mut self, index: usize, v: V);
}

#[derive(Clone, Copy)]
pub(crate) struct Step {
    pub(crate) anchor: V,
    pub(crate) end: V,
    pub(crate) dt: f64,
    pub(crate) ea: f64,
    pub(crate) end_stiffness: f64,
    pub(crate) mass_per_m: f64,
    pub(crate) max_tension: f64,
    pub(crate) length: f64,
    pub(crate) paid: f64,
    pub(crate) bending: V,
}

pub(crate) struct Prepared<'a, S> {
    pub(crate) original: &'a S,
    pub(crate) work: S,
    pub(crate) step: Step,
}

#[derive(Debug, Clone, Copy)]
pub(crate) enum CableFailure {
    Nonfinite,
    Uncertified,
    BoundRange,
}

use self::CableFailure::{BoundRange, Nonfinite, Uncertified};

#[must_use]
pub(crate) enum Outcome<'a, S> {
    Outside(Prepared<'a, S>),
    Pending(Pending<'a, S>),
}

#[must_use]
pub(crate) struct Pending<'a, S> {
    prepared: Prepared<'a, S>,
    balance: Balance,
}

#[derive(Clone, Copy)]
enum Arithmetic {
    Plus,
    Minus,
    Times,
    Over,
}

#[derive(Clone, Copy)]
enum Require {
    Finite,
    Positive,
    Proof,
}

use self::Arithmetic::{Minus, Over, Plus, Times};
use self::Require::{Finite, Positive, Proof};

fn calc(left: f64, action: Arithmetic, right: f64, rule: Require) -> Checked<f64> {
    let result = match action {
        Plus => left + right,
        Minus => left - right,
        Times => left * right,
        Over if right > 0.0 => left / right,
        Over => return Err(Uncertified),
    };
    match rule {
        Proof => bound(result),
        Positive => positive(result),
        Finite => finite(result),
    }
}

fn finite(x: f64) -> Checked<f64> {
    if x.is_finite() {
        Ok(x)
    } else {
        Err(Nonfinite)
    }
}

fn positive(x: f64) -> Checked<f64> {
    if finite(x)? > 0.0 {
        Ok(x)
    } else {
        Err(Uncertified)
    }
}

fn same(got: f64, want: f64) -> Checked<()> {
    if finite(got)? == finite(want)? {
        Ok(())
    } else {
        Err(Uncertified)
    }
}

fn size(got: usize, want: usize) -> Checked<()> {
    if got == want {
        Ok(())
    } else {
        Err(Uncertified)
    }
}

fn bound(value: f64) -> Checked<f64> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(BoundRange)
    }
}

fn storage<T>(len: usize) -> Checked<Vec<T>> {
    let mut out = Vec::new();
    out.try_reserve_exact(len).map_err(|_| Uncertified)?;
    Ok(out)
}

// Inputs are finite. Products are made only from two original binary64 values.
#[derive(Clone, Copy)]
struct Dyadic {
    neg: bool,
    mant: u128,
    exp: i32,
}

impl Dyadic {
    fn new(x: f64) -> Self {
        let bits = x.to_bits();
        let biased = ((bits >> 52) & 0x7ff) as i32;
        let fraction = bits & ((1u64 << 52) - 1);
        let (m, e) = if biased == 0 {
            (fraction, -1074)
        } else {
            (fraction | (1u64 << 52), biased - 1075)
        };
        if m == 0 {
            return Self {
                neg: false,
                mant: 0,
                exp: 0,
            };
        }
        let shift = m.trailing_zeros();
        Self {
            neg: bits >> 63 != 0,
            mant: (m >> shift) as u128,
            exp: e + shift as i32,
        }
    }

    fn product(a: f64, b: f64) -> Self {
        let x = Self::new(a);
        let y = Self::new(b);
        let mant = x.mant * y.mant;
        Self {
            neg: mant != 0 && x.neg != y.neg,
            mant,
            exp: x.exp + y.exp,
        }
    }

    fn compare(self, other: Self) -> Ordering {
        if self.neg != other.neg {
            return if self.neg { Less } else { Greater };
        }
        let order = if self.mant == 0 || other.mant == 0 {
            self.mant.cmp(&other.mant)
        } else {
            let a = self.mant.leading_zeros();
            let b = other.mant.leading_zeros();
            (self.exp - a as i32)
                .cmp(&(other.exp - b as i32))
                .then_with(|| (self.mant << a).cmp(&(other.mant << b)))
        };
        if self.neg {
            order.reverse()
        } else {
            order
        }
    }
}

fn two_sum(a: f64, b: f64, rule: Require) -> Checked<(f64, f64)> {
    let (large, small) = if a.abs() >= b.abs() { (a, b) } else { (b, a) };
    let sum = calc(large, Plus, small, rule)?;
    let z = calc(sum, Minus, large, rule)?;
    let residual = calc(small, Minus, z, rule)?;
    Ok((sum, residual))
}

#[derive(Clone, Copy)]
enum Round {
    Down,
    Up,
}

impl Round {
    fn endpoint(self, r: f64, exact_vs_r: Ordering) -> Checked<f64> {
        let up = match (self, exact_vs_r) {
            (Self::Up, Greater) => true,
            (Self::Down, Less) => false,
            _ => return Ok(r),
        };
        let next = if r == 0.0 {
            f64::from_bits(if up { 1 } else { (1u64 << 63) | 1 })
        } else if up == (r > 0.0) {
            f64::from_bits(r.to_bits() + 1)
        } else {
            f64::from_bits(r.to_bits() - 1)
        };
        bound(next)
    }

    fn add(self, a: f64, b: f64) -> Checked<f64> {
        let (r, t) = two_sum(a, b, Proof)?;
        let side = if t < 0.0 {
            Less
        } else if t > 0.0 {
            Greater
        } else {
            Equal
        };
        self.endpoint(r, side)
    }

    fn mul(self, a: f64, b: f64) -> Checked<f64> {
        let r = bound(a * b)?;
        self.endpoint(r, Dyadic::product(a, b).compare(Dyadic::new(r)))
    }

    fn div(self, a: f64, b: f64) -> Checked<f64> {
        if b <= 0.0 {
            return Err(BoundRange);
        }
        let r = bound(a / b)?;
        self.endpoint(r, Dyadic::new(a).compare(Dyadic::product(r, b)))
    }

    fn sqrt(self, a: f64) -> Checked<f64> {
        if a < 0.0 {
            return Err(Uncertified);
        }
        let r = bound(a.sqrt())?;
        self.endpoint(r, Dyadic::new(a).compare(Dyadic::product(r, r)))
    }

    fn norm(self, a: f64, b: f64) -> Checked<f64> {
        let big = a.max(b);
        let small = a.min(b);
        if small == 0.0 {
            return Ok(big);
        }
        let t = self.div(small, big)?;
        let z = self.mul(t, t)?;
        let y = self.add(1.0, z)?;
        self.mul(big, self.sqrt(y)?)
    }
}

use self::Round::{Down, Up};

#[derive(Clone, Copy)]
struct I {
    lo: f64,
    hi: f64,
}

impl I {
    fn point(x: f64) -> Self {
        Self { lo: x, hi: x }
    }

    fn pair(self) -> [f64; 2] {
        [self.lo, self.hi]
    }

    fn ordered(lo: f64, hi: f64) -> Checked<Self> {
        if lo <= hi {
            Ok(Self { lo, hi })
        } else {
            Err(Uncertified)
        }
    }

    fn positive(self) -> Checked<Self> {
        if self.lo > 0.0 {
            return Ok(self);
        }
        Err(Uncertified)
    }

    fn abs(self) -> Self {
        let lo = if self.lo <= 0.0 && self.hi >= 0.0 {
            0.0
        } else {
            self.lo.abs().min(self.hi.abs())
        };
        Self {
            lo,
            hi: self.lo.abs().max(self.hi.abs()),
        }
    }

    fn max(self, b: Self) -> Self {
        Self {
            lo: self.lo.max(b.lo),
            hi: self.hi.max(b.hi),
        }
    }

    fn add(self, b: Self) -> Checked<Self> {
        Self::ordered(Down.add(self.lo, b.lo)?, Up.add(self.hi, b.hi)?)
    }

    fn sub(self, b: Self) -> Checked<Self> {
        Self::ordered(Down.add(self.lo, -b.hi)?, Up.add(self.hi, -b.lo)?)
    }

    fn corners(self, b: Self, op: fn(Round, f64, f64) -> Checked<f64>) -> Checked<Self> {
        let mut lo = f64::MAX;
        let mut hi = -f64::MAX;
        for x in self.pair() {
            for y in b.pair() {
                lo = lo.min(op(Down, x, y)?);
                hi = hi.max(op(Up, x, y)?);
            }
        }
        Self::ordered(lo, hi)
    }

    fn mul(self, b: Self) -> Checked<Self> {
        self.corners(b, Round::mul)
    }

    fn div(self, b: Self) -> Checked<Self> {
        self.corners(b.positive()?, Round::div)
    }

    fn square(self) -> Checked<Self> {
        let a = self.abs();
        Self::ordered(Down.mul(a.lo, a.lo)?, Up.mul(a.hi, a.hi)?)
    }

    fn norm(self, component: Self) -> Checked<Self> {
        let b = component.abs();
        Self::ordered(Down.norm(self.lo, b.lo)?, Up.norm(self.hi, b.hi)?)
    }
}

#[derive(Clone, Copy)]
pub(crate) struct Scope {
    pub(crate) old_length: f64,
    pub(crate) winch_length: f64,
    pub(crate) paid: f64,
    pub(crate) posts: usize,
    pub(crate) mesh: bool,
    pub(crate) hull: bool,
    pub(crate) water_level: Option<f64>,
    pub(crate) floor_z: f64,
    pub(crate) resolve_self_contact: bool,
    pub(crate) ei: f64,
    pub(crate) added_mass: f64,
    pub(crate) end_damping: f64,
}

pub(crate) struct FixedGrid {
    length: f64,
}

#[must_use]
pub(crate) enum Gate {
    BeforeRemesh,
    Fixed(FixedGrid),
}

pub(crate) fn before_remesh(s: Scope) -> Checked<Gate> {
    positive(s.old_length)?;
    positive(s.winch_length)?;
    same(s.paid, s.winch_length - s.old_length)?;
    if let Some(level) = s.water_level {
        finite(level)?;
    }
    if s.floor_z != f64::NEG_INFINITY {
        finite(s.floor_z)?;
    }
    for value in [s.ei, s.added_mass, s.end_damping] {
        if finite(value)? < 0.0 {
            return Err(Uncertified);
        }
    }
    if s.old_length != s.winch_length
        || s.paid != 0.0
        || s.posts != 0
        || s.mesh
        || s.hull
        || s.water_level.is_some()
        || s.floor_z != f64::NEG_INFINITY
        || s.resolve_self_contact
        || s.ei != 0.0
        || s.added_mass != 0.0
        || s.end_damping != 0.0
    {
        return Ok(Gate::BeforeRemesh);
    }
    Ok(Gate::Fixed(FixedGrid {
        length: s.winch_length,
    }))
}

#[derive(Clone, Copy)]
struct Measure {
    value: f64,
    range: I,
}

impl Measure {
    fn exact(x: f64) -> Self {
        Self {
            value: x,
            range: I::point(x),
        }
    }

    fn sub(self, other: Self) -> Checked<Self> {
        let value = calc(self.value, Minus, other.value, Finite)?;
        let range = self.range.sub(other.range)?;
        Ok(Self { value, range })
    }

    fn mul(self, other: Self) -> Checked<Self> {
        let value = calc(self.value, Times, other.value, Finite)?;
        let range = self.range.mul(other.range)?;
        Ok(Self { value, range })
    }

    fn div(self, other: Self) -> Checked<Self> {
        positive(other.value)?;
        let value = calc(self.value, Over, other.value, Finite)?;
        let range = self.range.div(other.range)?;
        Ok(Self { value, range })
    }

    fn abs(self) -> Self {
        Self {
            value: self.value.abs(),
            range: self.range.abs(),
        }
    }

    fn max(self, other: Self) -> Self {
        Self {
            value: self.value.max(other.value),
            range: self.range.max(other.range),
        }
    }

    fn accumulate(self, component: Self) -> Checked<Self> {
        let value = norm2(self.value, component.value)?;
        let range = self.range.norm(component.range)?;
        Ok(Self { value, range })
    }
}

fn norm2(a: f64, b: f64) -> Checked<f64> {
    let big = a.abs().max(b.abs());
    let small = a.abs().min(b.abs());
    if small == 0.0 {
        return Ok(big);
    }
    let t = small / big;
    let z = t * t;
    let y = 1.0 + z;
    calc(big, Times, y.sqrt(), Finite)
}

fn distance(d: V) -> Checked<f64> {
    let x2 = calc(d[0], Times, d[0], Finite)?;
    let y2 = calc(d[1], Times, d[1], Finite)?;
    let xy = calc(x2, Plus, y2, Finite)?;
    let z2 = calc(d[2], Times, d[2], Finite)?;
    let xyz = calc(xy, Plus, z2, Finite)?;
    finite(xyz.sqrt())
}

fn unit(d: V, length: f64) -> Checked<V> {
    let inv = calc(1.0, Over, length.max(UNIT_FLOOR), Positive)?;
    let mut v = [0.0; 3];
    for k in 0..3 {
        v[k] = calc(d[k], Times, inv, Finite)?;
    }
    Ok(v)
}

fn difference(right: V, left: V) -> Checked<V> {
    let mut d = [0.0; 3];
    for k in 0..3 {
        d[k] = calc(right[k], Minus, left[k], Finite)?;
    }
    Ok(d)
}

fn same_vector(a: V, b: V) -> Checked<()> {
    for k in 0..3 {
        same(a[k], b[k])?;
    }
    Ok(())
}

fn dimensions<S: State>(state: &S, n: usize, prepared: bool) -> Checked<()> {
    let nodes = n.checked_add(1).ok_or(Uncertified)?;
    size(state.spans(), n)?;
    size(state.positions().len(), nodes)?;
    size(state.velocities().len(), nodes)?;
    if prepared {
        size(state.previous().len(), nodes)?;
        size(state.weights().len(), nodes)?;
    }
    Ok(())
}

fn mass(density: f64, left: f64, right: f64) -> Checked<f64> {
    let sum = calc(left, Plus, right, Positive)?;
    let ds = calc(0.5, Times, sum, Positive)?;
    calc(density, Times, ds, Positive)
}

fn validate<S: State>(grid: &FixedGrid, step: &Prepared<'_, S>) -> Checked<usize> {
    let cfg = step.step;
    let before = step.original;
    let work = &step.work;
    let n = before.spans();

    if n == 0 {
        return Err(Uncertified);
    }
    dimensions(before, n, false)?;

    dimensions(work, n, true)?;
    same(before.length(), grid.length)?;
    same(work.length(), grid.length)?;
    same(cfg.length, grid.length)?;
    same(cfg.paid, 0.0)?;
    same_vector(cfg.bending, [0.0; 3])?;
    for value in [
        cfg.dt,
        cfg.ea,
        cfg.end_stiffness,
        cfg.mass_per_m,
        cfg.max_tension,
    ] {
        positive(value)?;
    }
    let inv = calc(1.0, Over, cfg.dt, Positive)?;
    for i in 1..=n {
        let old = before.span(i - 1);
        positive(old.rest)?;

        let edge = work.span(i - 1);
        same(edge.rest, old.rest)?;
        same(edge.lambda, 0.0)?;
    }
    for j in 0..=n {
        for k in 0..3 {
            finite(before.velocities()[j][k])?;
            finite(before.positions()[j][k])?;
            same(work.previous()[j][k], before.positions()[j][k])?;
            finite(work.positions()[j][k])?;
            finite(work.velocities()[j][k])?;
        }
        let weight = if j == 0 || j == n {
            0.0
        } else {
            let m = mass(cfg.mass_per_m, work.span(j - 1).rest, work.span(j).rest)?;
            calc(1.0, Over, m, Positive)?
        };
        same(work.weights()[j], weight)?;
    }

    same_vector(before.positions()[0], cfg.anchor)?;
    same_vector(work.positions()[0], cfg.anchor)?;
    same_vector(before.velocities()[0], [0.0; 3])?;
    same_vector(work.velocities()[0], [0.0; 3])?;

    same_vector(work.positions()[n], cfg.end)?;
    for k in 0..3 {
        let d = calc(cfg.end[k], Minus, work.previous()[n][k], Finite)?;
        let expected = calc(d, Times, inv, Finite)?;
        same(work.velocities()[n][k], expected)?;
    }
    Ok(n)
}

#[derive(Clone, Copy)]
struct Axial {
    b: f64,
    compliance: Measure,
}

struct Plan {
    first: V,
    axis: V,
    dt2: Measure,
    edges: Vec<Axial>,
    beta: Vec<Measure>,
}

fn k_bound(edges: &[Axial], beta: &[Measure], forward: bool) -> Checked<f64> {
    let m = beta.len();
    let mut f = 0.0;
    let mut h = 0.0;
    for offset in 0..m {
        let j = if forward { offset + 1 } else { m - offset };
        let i = if forward { j + 1 } else { j };
        let scale = Up.add(1.0, h)?;
        let df = Up.mul(beta[j - 1].range.hi, scale)?;
        f = Up.add(f, df)?;
        let dh = Up.mul(edges[i - 1].compliance.range.hi, f)?;
        h = Up.add(h, dh)?;
    }
    Ok(h)
}

fn select<S: State>(step: &Prepared<'_, S>, n: usize) -> Checked<Option<Plan>> {
    let work = &step.work;
    let cfg = step.step;

    let tau2 = calc(cfg.dt, Times, cfg.dt, Positive)?;
    let dt2 = Measure {
        value: tau2,
        range: I::point(cfg.dt).square()?,
    };
    if dt2.range.lo <= 0.0 {
        return Err(BoundRange);
    }
    let mut edges: Vec<Axial> = storage(n)?;
    let mut beta: Vec<Measure> = storage(n - 1)?;
    let mut first = [0.0; 3];
    let mut axis = [0.0; 3];
    let mut pivot = 0;
    let mut delta = 0.0;
    let mut deficit = 0.0;
    for i in 1..=n {
        let mut d = [0.0; 3];
        for k in 0..3 {
            let (x, t) = two_sum(work.positions()[i][k], -work.positions()[i - 1][k], Finite)?;
            d[k] = x;
            if t != 0.0 {
                return Ok(None);
            }
        }
        if i == 1 {
            first = d;
            for k in 1..3 {
                if first[k].abs() > first[pivot].abs() {
                    pivot = k;
                }
            }
        }
        if d[pivot] == 0.0 || (d[pivot] < 0.0) != (first[pivot] < 0.0) {
            return Ok(None);
        }
        for k in 0..3 {
            if k == pivot {
                continue;
            }
            let left = Dyadic::product(first[pivot], d[k]);
            let right = Dyadic::product(d[pivot], first[k]);
            if left.compare(right) != Equal {
                return Ok(None);
            }
        }
        let length = distance(d)?;
        let mut lengths = I::point(0.0);
        for k in 0..3 {
            lengths = lengths.norm(I::point(d[k]))?;
        }
        let rest = work.span(i - 1).rest;
        if length <= UNIT_FLOOR || lengths.lo <= UNIT_FLOOR || rest <= UNIT_FLOOR {
            return Ok(None);
        }
        if i == 1 {
            axis = unit(d, length)?;
        }

        let b = calc(length, Minus, rest, Finite)?;
        let b_lo = Down.add(lengths.lo, -rest)?;
        delta = Down.add(delta, b_lo)?;
        deficit = Up.add(deficit, (-b_lo).max(0.0))?;
        let mut c = calc(rest, Over, cfg.ea, Positive)?;
        let mut ci = I::point(rest).div(I::point(cfg.ea))?;
        if i == n {
            let tail = calc(1.0, Over, cfg.end_stiffness, Positive)?;
            c = calc(c, Plus, tail, Positive)?;
            ci = ci.add(I::point(1.0).div(I::point(cfg.end_stiffness))?)?;
        }
        if ci.lo <= 0.0 {
            return Err(BoundRange);
        }
        edges.push(Axial {
            b,
            compliance: Measure {
                value: c,
                range: ci,
            },
        });
    }
    for j in 1..n {
        let left = work.span(j - 1).rest;
        let right = work.span(j).rest;
        let m = mass(cfg.mass_per_m, left, right)?;
        let value = calc(m, Over, tau2, Positive)?;
        let sum = I::point(left).add(I::point(right))?;
        let ds = I::point(0.5).mul(sum)?;
        let range = I::point(cfg.mass_per_m).mul(ds)?.div(dt2.range)?;
        if range.lo <= 0.0 {
            return Err(BoundRange);
        }
        beta.push(Measure { value, range });
    }
    let out = k_bound(&edges, &beta, true)?;
    let back = k_bound(&edges, &beta, false)?;
    let k = out.max(back);
    let rhs = Up.mul(k, deficit)?;
    if delta <= rhs {
        return Ok(None);
    }
    Ok(Some(Plan {
        first,
        axis,
        dt2,
        edges,
        beta,
    }))
}

fn weight(c: f64) -> Checked<f64> {
    let root = positive(c.sqrt())?;
    calc(1.0, Over, root, Positive)
}

fn ratio(numerator: f64, denominator: f64) -> Checked<f64> {
    let v = calc(numerator, Over, denominator, Positive)?;
    if v > 1.0 {
        return Err(Uncertified);
    }
    Ok(v)
}

fn solve(plan: &Plan) -> Checked<Vec<f64>> {
    let n = plan.edges.len();
    let m = plan.beta.len();

    size(m, n - 1)?;
    let mut u = storage(n + 1)?;
    u.resize(n + 1, 0.0);
    if m == 0 {
        return Ok(u);
    }

    let mut rho = storage(m)?;
    let mut xi = storage(m)?;
    let mut sigma = storage(m - 1)?;

    let mut f = weight(plan.edges[0].compliance.value)?;
    let mut g = calc(-f, Times, plan.edges[0].b, Finite)?;
    for j in 1..=m {
        let k = j - 1;

        let d = positive(plan.beta[k].value.sqrt())?;
        let a = positive(norm2(f, d)?)?;
        let c1 = ratio(f, a)?;
        ratio(d, a)?;
        let y = calc(c1, Times, g, Finite)?;

        let edge = plan.edges[j];
        let w = weight(edge.compliance.value)?;
        let pivot = positive(norm2(a, w)?)?;
        let c = ratio(a, pivot)?;
        let s = ratio(w, pivot)?;
        let upper = calc(s, Times, w, Positive)?;
        let cy = calc(c, Times, y, Finite)?;
        let sb = calc(upper, Times, edge.b, Finite)?;
        let rhs = calc(cy, Plus, sb, Finite)?;
        rho.push(pivot);
        xi.push(rhs);
        if j < m {
            sigma.push(upper);
            let next_f = calc(c, Times, w, Positive)?;
            let sy = calc(s, Times, y, Finite)?;
            let fb = calc(next_f, Times, edge.b, Finite)?;
            let next_g = calc(sy, Minus, fb, Finite)?;
            f = next_f;
            g = next_g;
        }
    }

    u[m] = calc(xi[m - 1], Over, rho[m - 1], Finite)?;
    for j in (1..m).rev() {
        let k = j - 1;

        let z = calc(sigma[k], Times, u[j + 1], Finite)?;
        let rhs = calc(xi[k], Plus, z, Finite)?;
        u[j] = calc(rhs, Over, rho[k], Finite)?;
    }
    Ok(u)
}

fn position(p: V, axis: V, u: f64) -> Checked<V> {
    let mut result = p;
    for k in 0..3 {
        let delta = calc(axis[k], Times, u, Finite)?;
        result[k] = calc(p[k], Plus, delta, Finite)?;
    }
    Ok(result)
}

fn extension(b: f64, right: f64, left: f64) -> Checked<f64> {
    let (v, t) = two_sum(right, -left, Finite)?;
    let (z, r) = two_sum(b, v, Finite)?;
    let low = calc(t, Plus, r, Finite)?;
    calc(z, Plus, low, Positive)
}

fn store<S: State>(work: &mut S, plan: &Plan, p: &[V], u: &[f64]) -> Checked<()> {
    let n = plan.edges.len();
    for j in 1..n {
        work.set_position(j, position(p[j], plan.axis, u[j])?);
    }
    for i in 1..=n {
        let material = plan.edges[i - 1];
        let e = extension(material.b, u[i], u[i - 1])?;
        let trial = calc(e, Over, material.compliance.value, Positive)?;
        let lambda = calc(plan.dt2.value, Times, trial, Positive)?;
        let d = difference(work.positions()[i], work.positions()[i - 1])?;
        let direction = unit(d, distance(d)?)?;
        let rest = work.span(i - 1).rest;
        work.set_span(
            i - 1,
            Span {
                rest,
                direction,
                lambda,
                diagonal: 0.0,
                next: 0.0,
                rhs: 0.0,
            },
        );
        let read = work.span(i - 1);
        same(read.lambda, lambda)?;
        calc(read.lambda, Over, plan.dt2.value, Positive)?;
    }
    Ok(())
}

fn check_state<S: State>(step: &Prepared<'_, S>, plan: &Plan, p: &[V], u: &[f64]) -> Checked<()> {
    let work = &step.work;
    let old = step.original;
    let cfg = step.step;
    let n = plan.edges.len();

    dimensions(work, n, true)?;
    same(work.length(), old.length())?;
    for i in 1..=n {
        let edge = work.span(i - 1);

        same(edge.rest, old.span(i - 1).rest)?;
        same(edge.diagonal, 0.0)?;
        same(edge.next, 0.0)?;
        same(edge.rhs, 0.0)?;
    }
    for j in 0..=n {
        let (expected, weight) = if j == 0 {
            same_vector(work.velocities()[j], [0.0; 3])?;
            same_vector(p[j], cfg.anchor)?;
            (cfg.anchor, 0.0)
        } else if j == n {
            same_vector(p[j], cfg.end)?;
            (cfg.end, 0.0)
        } else {
            let m = mass(cfg.mass_per_m, old.span(j - 1).rest, old.span(j).rest)?;
            let inverse = calc(1.0, Over, m, Positive)?;
            (position(p[j], plan.axis, u[j])?, inverse)
        };
        same_vector(work.positions()[j], expected)?;
        same_vector(work.previous()[j], old.positions()[j])?;
        same(work.weights()[j], weight)?;
    }
    Ok(())
}

fn exceeds(error: f64, scale: f64) -> bool {
    let mut limit = Dyadic::new(scale);
    limit.exp -= ETA_SHIFT;
    Dyadic::new(error).compare(limit) == Greater
}

fn relative(error: Measure, scale: Measure) -> Checked<()> {
    if exceeds(error.range.lo, scale.range.hi)
        || exceeds(error.value, scale.value)
        || exceeds(error.range.hi, scale.range.lo)
    {
        return Err(Uncertified);
    }
    Ok(())
}

#[derive(Clone, Copy)]
struct Physical {
    tension: Measure,
    geometric: Measure,
    tangent: [Measure; 3],
    strain: f64,
}

fn physical<S: State>(work: &S, plan: &Plan, cfg: Step, i: usize) -> Checked<Physical> {
    let edge = work.span(i - 1);
    let c = plan.edges[i - 1].compliance;
    let left = work.positions()[i - 1];
    let right = work.positions()[i];
    let d = difference(right, left)?;
    let s = distance(d)?;
    if s <= UNIT_FLOOR {
        return Err(Uncertified);
    }
    let mut ds = [I::point(0.0); 3];
    let mut lengths = I::point(0.0);
    for k in 0..3 {
        ds[k] = I::point(right[k]).sub(I::point(left[k]))?;
        lengths = lengths.norm(ds[k])?;
    }
    if lengths.lo <= UNIT_FLOOR {
        return Err(Uncertified);
    }
    let mut dot = I::point(plan.first[0]).mul(ds[0])?;
    for k in 1..3 {
        let term = I::point(plan.first[k]).mul(ds[k])?;
        dot = dot.add(term)?;
    }
    dot.positive()?;
    same_vector(edge.direction, unit(d, s)?)?;
    let mut tangent = [Measure::exact(0.0); 3];
    for k in 0..3 {
        tangent[k] = Measure {
            value: calc(d[k], Over, s, Finite)?,
            range: ds[k].div(lengths)?,
        };
    }

    positive(edge.lambda)?;
    let t = calc(edge.lambda, Over, plan.dt2.value, Positive)?;
    let tr = I::point(edge.lambda).div(plan.dt2.range)?;
    let tension = Measure {
        value: t,
        range: I::ordered(tr.lo.min(t), tr.hi.max(t))?.positive()?,
    };
    let extension = calc(s, Minus, edge.rest, Finite)?;
    let g = calc(extension.max(0.0), Over, c.value, Positive)?;
    let er = lengths.sub(I::point(edge.rest))?.max(I::point(0.0));
    let geometric = Measure {
        value: g,
        range: er.div(c.range)?.positive()?,
    };
    let unloaded = if i == plan.edges.len() {
        // A rounded zero addend is valid. Only the full unloaded length is a divisor.
        let extra = calc(cfg.ea, Over, cfg.end_stiffness, Finite)?;
        calc(edge.rest, Plus, extra, Positive)?
    } else {
        edge.rest
    };
    let strain = calc(extension, Over, unloaded, Finite)?;
    Ok(Physical {
        tension,
        geometric,
        tangent,
        strain,
    })
}

fn equilibrium(
    inertia: &[Measure; 3],
    inertia_norm: Measure,
    left: Physical,
    right: Physical,
    total: Option<&mut Measure>,
) -> Checked<()> {
    let (l, r) = if total.is_some() {
        (left.geometric, right.geometric)
    } else {
        (left.tension, right.tension)
    };
    let mut norm = Measure::exact(0.0);
    let mut residual = [Measure::exact(0.0); 3];
    for k in 0..3 {
        let right_force = r.mul(right.tangent[k])?;
        let left_force = l.mul(left.tangent[k])?;
        let net = right_force.sub(left_force)?;
        residual[k] = inertia[k].sub(net)?;
        norm = norm.accumulate(residual[k])?;
    }
    relative(norm, inertia_norm.max(l.abs()).max(r.abs()))?;
    if let Some(all) = total {
        for k in 0..3 {
            *all = (*all).accumulate(residual[k])?;
        }
    }
    Ok(())
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Side {
    Below,
    AtOrAbove,
}

struct Balance {
    first: f64,
    tail: f64,
    direction: V,
    peak: f64,
    geometric: Measure,
    strain: f64,
    side: Side,
}

fn limit_side(
    plan: &Plan,
    limit: f64,
    peak: Measure,
    geometric: Measure,
    max_r: Measure,
    total: Measure,
) -> Checked<Side> {
    let mut e = max_r.value;
    let mut upper_e = max_r.range.hi;
    if !plan.beta.is_empty() {
        let mut beta = f64::MAX;
        let mut beta_lo = f64::MAX;
        for b in &plan.beta {
            beta = beta.min(b.value);
            beta_lo = beta_lo.min(b.range.lo);
        }
        let mut c = f64::MAX;
        let mut c_lo = f64::MAX;
        for edge in &plan.edges {
            c = c.min(edge.compliance.value);
            c_lo = c_lo.min(edge.compliance.range.lo);
        }
        let denom = calc(beta, Times, c, Proof)?;
        if denom <= 0.0 {
            return Err(Uncertified);
        }
        let numer = calc(2.0_f64.sqrt(), Times, total.value, Proof)?;
        let term = calc(numer, Over, denom, Proof)?;
        e = calc(e, Plus, term, Proof)?;

        let lower = Down.mul(beta_lo, c_lo)?;
        if lower <= 0.0 {
            return Err(Uncertified);
        }
        let upper = Up.mul(Up.sqrt(2.0)?, total.range.hi)?;
        upper_e = Up.add(upper_e, Up.div(upper, lower)?)?;
    }
    let p = peak.value;
    let g = geometric.value;
    let lower = calc(p, Minus, e, Proof)?;
    let upper = calc(p, Plus, e, Proof)?;
    calc(p, Minus, limit, Proof)?;
    let lo = Down.add(peak.range.lo, -upper_e)?;
    let hi = Up.add(peak.range.hi, upper_e)?;
    if lo >= limit
        && lower >= limit
        && p >= limit
        && g >= limit
        && (p != limit || (upper_e == 0.0 && e == 0.0))
    {
        Ok(Side::AtOrAbove)
    } else if hi < limit && upper < limit && p < limit && g < limit {
        Ok(Side::Below)
    } else {
        Err(Uncertified)
    }
}

fn check_rows<S: State>(step: &Prepared<'_, S>, plan: &Plan, p: &[V]) -> Checked<Balance> {
    let work = &step.work;
    let n = plan.edges.len();
    let mut peak = Measure::exact(0.0);
    let mut geometric = Measure::exact(0.0);
    let mut max_r = Measure::exact(0.0);
    let mut total = Measure::exact(0.0);
    let mut strain = 0.0_f64;
    let mut first = 0.0;
    let mut tail = 0.0;
    let mut previous: Option<Physical> = None;
    for i in 1..=n {
        let current = physical(work, plan, step.step, i)?;

        let t = current.tension;
        let g = current.geometric;
        let error = t.sub(g)?.abs();
        relative(error, t.abs().max(g.abs()))?;
        max_r = max_r.max(error);
        if i == 1 {
            first = t.value;
        }
        if i == n {
            tail = t.value;
        }
        peak = peak.max(t);
        geometric = geometric.max(g);
        strain = strain.max(current.strain);

        if let Some(left) = previous {
            let j = i - 1;

            let mut inertia = [Measure::exact(0.0); 3];
            let mut norm = Measure::exact(0.0);
            for k in 0..3 {
                let x = Measure::exact(work.positions()[j][k]);
                let dx = x.sub(Measure::exact(p[j][k]))?;
                inertia[k] = plan.beta[j - 1].mul(dx)?;
                norm = norm.accumulate(inertia[k])?;
            }
            equilibrium(&inertia, norm, left, current, None)?;
            equilibrium(&inertia, norm, left, current, Some(&mut total))?;
        }
        previous = Some(current);
    }
    let side = limit_side(plan, step.step.max_tension, peak, geometric, max_r, total)?;
    Ok(Balance {
        first,
        tail,
        direction: work.span(n - 1).direction,
        peak: peak.value,
        geometric,
        strain,
        side,
    })
}

// Only the proof-building phase may convert a range failure into exclusion.
// No branch after solve starts can hand a prepared state back for iteration.
pub(crate) fn propose<'a, S: State>(
    grid: FixedGrid,
    mut step: Prepared<'a, S>,
) -> Checked<Outcome<'a, S>> {
    let n = validate(&grid, &step)?;
    let plan = match select(&step, n) {
        Ok(Some(plan)) => plan,
        Ok(None) | Err(BoundRange) => return Ok(Outcome::Outside(step)),
        Err(e) => return Err(e),
    };
    let mut p = storage(n + 1)?;
    p.extend_from_slice(step.work.positions());
    let u = solve(&plan)?;
    store(&mut step.work, &plan, &p, &u)?;
    check_state(&step, &plan, &p, &u)?;
    let balance = check_rows(&step, &plan, &p)?;
    Ok(Outcome::Pending(Pending {
        prepared: step,
        balance,
    }))
}

// A positive dyadic times 2^26 or 2^26-1 has at most 132 significant bits.
fn motion_key(x: Dyadic, multiplier: u64) -> (i32, [u64; 3]) {
    if x.mant == 0 {
        return (i32::MIN, [0; 3]);
    }
    let low = (x.mant as u64 as u128) * multiplier as u128;
    let high = (x.mant >> 64) * multiplier as u128 + (low >> 64);
    let raw = [(high >> 64) as u64, high as u64, low as u64];
    let first = if raw[0] != 0 {
        0
    } else if raw[1] != 0 {
        1
    } else {
        2
    };
    let shift = raw[first].leading_zeros();
    let mut normalized = [0; 3];
    for k in first..3 {
        normalized[k - first] = raw[k] << shift;
        if shift != 0 && k < 2 {
            normalized[k - first] |= raw[k + 1] >> (64 - shift);
        }
    }
    let top = x.exp + 191 - 64 * first as i32 - shift as i32;
    (top, normalized)
}

fn velocity_component(dt: f64, inv: f64, x: f64, previous: f64, v: f64) -> Checked<()> {
    let d = calc(x, Minus, previous, Finite)?;
    let expected = calc(d, Times, inv, Finite)?;
    same(v, expected)?;
    if x == previous && v == 0.0 {
        return Ok(());
    }
    let delta = I::point(x).sub(I::point(previous))?;
    if x == previous || v == 0.0 || (x < previous) != (v < 0.0) {
        return Err(Uncertified);
    }
    let a = Dyadic::product(dt, v.abs());
    let abs = delta.abs();
    let low = Dyadic::new(abs.lo);
    let high = Dyadic::new(abs.hi);
    let m = 1u64 << ETA_SHIFT;
    let a_lo = motion_key(a, m - 1);
    let a_hi = motion_key(a, m);
    if a_lo <= motion_key(low, m) && motion_key(high, m - 1) <= a_hi {
        return Ok(());
    }
    Err(Uncertified)
}

pub(crate) struct FinalLoop<'w, S> {
    work: &'w mut S,
    next: usize,
    n: usize,
    dt: f64,
    inv: f64,
    failed: Option<CableFailure>,
}

impl<S: State> FinalLoop<'_, S> {
    pub(crate) fn state(&self) -> &S {
        &*self.work
    }

    fn check(&self, j: usize) -> Checked<()> {
        let work = self.state();

        dimensions(work, self.n, true)?;
        for k in 0..3 {
            let x = finite(work.positions()[j][k])?;
            let previous = finite(work.previous()[j][k])?;
            velocity_component(self.dt, self.inv, x, previous, work.velocities()[j][k])?;
        }
        Ok(())
    }

    pub(crate) fn store_velocity(&mut self, j: usize, value: V) -> Checked<()> {
        if let Some(err) = self.failed {
            return Err(err);
        }
        let result = self.write_and_check(j, value);
        match result {
            Ok(()) => self.next += 1,
            Err(err) => self.failed = Some(err),
        }
        result
    }

    fn write_and_check(&mut self, j: usize, value: V) -> Checked<()> {
        if j != self.next || j >= self.n {
            return Err(Uncertified);
        }
        for k in 0..3 {
            finite(value[k])?;
        }
        self.work.set_velocity(j, value);
        self.check(j)?;
        same_vector(self.work.velocities()[j], value)
    }
}

pub(crate) struct LoadFields {
    pub(crate) force: V,
    pub(crate) crossing: bool,
    pub(crate) anchor: f64,
    pub(crate) peak: f64,
    pub(crate) strain: f64,
    pub(crate) contacts: usize,
    pub(crate) clearance: f64,
    pub(crate) wrap: f64,
    pub(crate) floor_load: f64,
    pub(crate) floor_drag: f64,
    pub(crate) self_load: f64,
    pub(crate) hull_load: f64,
    pub(crate) hull_moment: V,
    pub(crate) hull_overlap: f64,
}

pub(crate) trait LoadView {
    fn fields(&self) -> LoadFields;
}

fn verify_load(cfg: Step, balance: &Balance, load: LoadFields, distributed: V) -> Checked<()> {
    for k in 0..3 {
        let part = finite(distributed[k])?;
        let axial = calc(balance.direction[k], Times, -balance.tail, Finite)?;
        let end = calc(axial, Plus, part, Finite)?;
        let expected = calc(cfg.bending[k], Plus, end, Finite)?;
        same(load.force[k], expected)?;
    }
    if load.crossing {
        return Err(Uncertified);
    }
    same(load.anchor, balance.first)?;
    same(load.peak, balance.peak)?;
    if (load.peak >= cfg.max_tension) != (balance.side == Side::AtOrAbove) {
        return Err(Uncertified);
    }
    same(load.strain, balance.strain)?;
    positive(load.strain)?;
    let strain = Measure::exact(load.strain);
    let expected = balance.geometric.div(Measure::exact(cfg.ea))?;
    relative(
        strain.sub(expected)?.abs(),
        strain.abs().max(expected.abs()),
    )?;
    if load.contacts != 0 {
        return Err(Uncertified);
    }
    if load.clearance != f64::INFINITY {
        finite(load.clearance)?;
        return Err(Uncertified);
    }
    same(load.wrap, 0.0)?;
    same(load.floor_load, 0.0)?;
    same(load.floor_drag, 0.0)?;
    same(load.self_load, 0.0)?;
    same(load.hull_load, 0.0)?;
    same_vector(load.hull_moment, [0.0; 3])?;
    same(load.hull_overlap, 0.0)
}

#[must_use]
pub(crate) struct Certified<S, L> {
    pub(crate) work: S,
    pub(crate) load: L,
    _sealed: (),
}

impl<'a, S: State> Pending<'a, S> {
    pub(crate) fn finish<L: LoadView>(
        self,
        common: impl FnOnce(&mut FinalLoop<'_, S>) -> Checked<(L, V)>,
    ) -> Checked<Certified<S, L>> {
        let Prepared { mut work, step, .. } = self.prepared;
        let n = work.spans();

        let mut checks = FinalLoop {
            work: &mut work,
            next: 1,
            n,
            dt: step.dt,
            inv: calc(1.0, Over, step.dt, Positive)?,
            failed: None,
        };
        let result = common(&mut checks);
        if let Some(err) = checks.failed {
            return Err(err);
        }
        let (load, distributed) = result?;
        if checks.next != n {
            return Err(Uncertified);
        }
        checks.check(n)?;
        verify_load(step, &self.balance, load.fields(), distributed)?;
        Ok(Certified {
            work,
            load,
            _sealed: (),
        })
    }
}
