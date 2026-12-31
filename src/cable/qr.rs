// SPDX-License-Identifier: Apache-2.0
//! One prepared, fixed-grid substep. No caller, contact, or event policy here.
//! Requires IEEE binary64, ties-to-even, gradual underflow and unfused operations.

use std::cmp::Ordering::{self, Equal, Greater, Less};

type V = [f64; 3];
type Checked<T> = Result<T, CableFailure>;
const UNIT_FLOOR: f64 = 1e-12;
const ETA_SHIFT: i32 = 26;

// A value view of one real Edge. The adapter must read the actual stored fields.
#[derive(Clone, Copy)]
pub(crate) struct Span {
    pub(crate) rest: f64,
    pub(crate) direction: V,
    pub(crate) lambda: f64,
    pub(crate) diagonal: f64,
    pub(crate) next: f64,
    pub(crate) rhs: f64,
}

// Implement on Cable. The prepared work object owns independent buffers.
// Reads are O(1), stable and pure. Setters change only the named field at
// the given index, never lengths, other elements or shared backing storage.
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

// The parent has already excluded moving length, obstacles, self correction,
// bending, water level, added mass and end damping, and prepared this copy once.
pub(crate) struct Prepared<'a, S> {
    pub(crate) original: &'a S,
    pub(crate) work: S,
    pub(crate) step: Step,
}

#[derive(Debug, Clone, Copy)]
pub(crate) enum Stage {
    Input, Prepared, Geometry, Coefficients, Outward, Inward, Select, Forward, Back,
    Position, Multiplier, State, Shape, Constitutive, BalanceT, BalanceG,
    Limit, Velocity, Load,
}

#[derive(Debug, Clone, Copy)]
pub(crate) enum Row {
    Global,
    Span(usize), // 1..=n
    Node(usize), // 0..=n
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct At {
    pub(crate) stage: Stage,
    pub(crate) row: Row,
    pub(crate) component: Option<usize>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Cause {
    InvalidState, CapacityFailure, ArithmeticBreakdown, InvariantBroken,
    PointFailure, OutsideTolerance, PrecisionUnresolved, LimitUnresolved,
    BoundRange,
}

#[derive(Debug, Clone, Copy)]
pub(crate) enum Evidence {
    Value(f64),
    Values(f64, f64),
    Arithmetic { left: f64, right: f64, result: f64 },
    Size(usize, usize),
    Row { error: f64, scale: f64, errors: [f64; 2], scales: [f64; 2] },
    Peak { p: f64, g: f64, limit: f64, e: f64, upper_e: f64, band: [f64; 2] },
    Motion { dt: f64, v: f64, x: f64, previous: f64, delta: [f64; 2] },
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct Failure {
    pub(crate) at: At,
    pub(crate) op: &'static str,
    pub(crate) cause: Cause,
    pub(crate) evidence: Evidence,
}

#[derive(Debug, Clone, Copy)]
pub(crate) enum CableFailure {
    Nonfinite(Failure),
    Uncertified(Failure),
}

#[derive(Debug, Clone, Copy)]
pub(crate) enum Exclusion {
    InexactDifference(At),
    NotOrdered(At),
    NotCollinear(At),
    TooShort(At),
    ProofRange(Failure),
    Insufficient { delta_lo: f64, deficit_hi: f64, k_hi: f64, rhs_hi: f64 },
}

#[must_use]
pub(crate) enum Outcome<'a, S> {
    Outside(Exclusion, Prepared<'a, S>),
    Pending(Pending<'a, S>),
}

// Only a future checked finalizer may release this state to the parent.
#[must_use]
pub(crate) struct Pending<'a, S> {
    prepared: Prepared<'a, S>,
    balance: Balance,
}

fn global(stage: Stage) -> At {
    At { stage, row: Row::Global, component: None }
}

fn node(stage: Stage, j: usize) -> At {
    At { stage, row: Row::Node(j), component: None }
}

fn span(stage: Stage, i: usize) -> At {
    At { stage, row: Row::Span(i), component: None }
}

#[derive(Clone, Copy)]
enum Arithmetic { Plus, Minus, Times, Over }

#[derive(Clone, Copy)]
enum Require { Finite, Coefficient, PositiveValue, Proof }

use self::Arithmetic::{Minus, Over, Plus, Times};
use self::Require::{Coefficient, Finite, PositiveValue, Proof};

impl At {
    fn calc(
        self, op: &'static str, left: f64, action: Arithmetic, right: f64, rule: Require,
    ) -> Checked<f64> {
        let result = match action {
            Plus => left + right,
            Minus => left - right,
            Times => left * right,
            Over if right > 0.0 => left / right,
            Over => return Err(self.fail(Cause::ArithmeticBreakdown, op, left, right)),
        };
        if matches!(rule, Proof) {
            return self.bound(op, result, left, right);
        }
        let evidence = Evidence::Arithmetic { left, right, result };
        if !result.is_finite() {
            return Err(CableFailure::Nonfinite(Failure {
                at: self, op, cause: Cause::ArithmeticBreakdown, evidence,
            }));
        }
        if result <= 0.0 {
            match rule {
                Coefficient => return Err(self.error(Cause::ArithmeticBreakdown, op, evidence)),
                PositiveValue => return Err(self.error(Cause::PointFailure, op, evidence)),
                _ => {}
            }
        }
        Ok(result)
    }

    fn axis(self, k: usize) -> Self {
        Self { component: Some(k), ..self }
    }

    fn error(self, cause: Cause, op: &'static str, evidence: Evidence) -> CableFailure {
        // Only a proof made before selection can return the work for iteration.
        let cause = match (cause, self.stage) {
            (Cause::BoundRange, Stage::Geometry | Stage::Coefficients | Stage::Outward
                | Stage::Inward | Stage::Select) => Cause::BoundRange,
            (Cause::BoundRange, _) => Cause::ArithmeticBreakdown,
            (other, _) => other,
        };
        CableFailure::Uncertified(Failure { at: self, op, cause, evidence })
    }

    fn fail(self, cause: Cause, op: &'static str, a: f64, b: f64) -> CableFailure {
        self.error(cause, op, Evidence::Values(a, b))
    }

    fn finite(self, op: &'static str, x: f64) -> Checked<f64> {
        if x.is_finite() {
            Ok(x)
        } else {
            Err(CableFailure::Nonfinite(Failure {
                at: self, op, cause: Cause::ArithmeticBreakdown,
                evidence: Evidence::Value(x),
            }))
        }
    }

    fn positive(self, op: &'static str, x: f64, cause: Cause) -> Checked<f64> {
        self.finite(op, x)?;
        if x > 0.0 { Ok(x) } else { Err(self.fail(cause, op, x, 0.0)) }
    }

    fn coefficient(self, op: &'static str, x: f64) -> Checked<f64> {
        self.positive(op, x, Cause::ArithmeticBreakdown)
    }

    fn same(self, op: &'static str, got: f64, want: f64) -> Checked<()> {
        self.finite(op, got)?;
        self.finite(op, want)?;
        if got == want { Ok(()) } else {
            Err(self.fail(Cause::InvariantBroken, op, got, want))
        }
    }

    fn size(self, op: &'static str, got: usize, want: usize) -> Checked<()> {
        if got == want { Ok(()) } else {
            let cause = match self.stage {
                Stage::Input => Cause::InvalidState,
                _ => Cause::InvariantBroken,
            };
            Err(self.error(cause, op, Evidence::Size(got, want)))
        }
    }

    fn bound(self, op: &'static str, value: f64, a: f64, b: f64) -> Checked<f64> {
        if value.is_finite() { Ok(value) } else {
            Err(self.error(Cause::BoundRange, op, Evidence::Arithmetic {
                left: a, right: b, result: value,
            }))
        }
    }
}

fn storage<T>(at: At, len: usize) -> Checked<Vec<T>> {
    let mut out = Vec::new();
    out.try_reserve_exact(len).map_err(|_| {
        at.error(Cause::CapacityFailure, "reserve", Evidence::Size(len, std::mem::size_of::<T>()))
    })?;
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
            return Self { neg: false, mant: 0, exp: 0 };
        }
        let shift = m.trailing_zeros();
        Self { neg: bits >> 63 != 0, mant: (m >> shift) as u128, exp: e + shift as i32 }
    }

    fn product(a: f64, b: f64) -> Self {
        let x = Self::new(a);
        let y = Self::new(b);
        let mant = x.mant * y.mant;
        Self { neg: mant != 0 && x.neg != y.neg, mant, exp: x.exp + y.exp }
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
            (self.exp - a as i32).cmp(&(other.exp - b as i32))
                .then_with(|| (self.mant << a).cmp(&(other.mant << b)))
        };
        if self.neg { order.reverse() } else { order }
    }
}

fn two_sum(at: At, a: f64, b: f64, rule: Require) -> Checked<(f64, f64)> {
    let (large, small) = if a.abs() >= b.abs() { (a, b) } else { (b, a) };
    let sum = at.calc("two sum", large, Plus, small, rule)?;
    let z = at.calc("two sum projection", sum, Minus, large, rule)?;
    let residual = at.calc("two sum residual", small, Minus, z, rule)?;
    Ok((sum, residual))
}

#[derive(Clone, Copy)]
enum Round { Down, Up }

impl Round {
    fn endpoint(self, at: At, r: f64, exact_vs_r: Ordering) -> Checked<f64> {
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
        at.bound("adjacent", next, r, next)
    }

    fn add(self, at: At, a: f64, b: f64) -> Checked<f64> {
        let (r, t) = two_sum(at, a, b, Proof)?;
        let side = if t < 0.0 { Less } else if t > 0.0 { Greater } else { Equal };
        self.endpoint(at, r, side)
    }

    fn mul(self, at: At, a: f64, b: f64) -> Checked<f64> {
        let r = at.bound("bound product", a * b, a, b)?;
        self.endpoint(at, r, Dyadic::product(a, b).compare(Dyadic::new(r)))
    }

    fn div(self, at: At, a: f64, b: f64) -> Checked<f64> {
        if b <= 0.0 {
            return Err(at.fail(Cause::BoundRange, "positive divisor", a, b));
        }
        let r = at.bound("bound quotient", a / b, a, b)?;
        self.endpoint(at, r, Dyadic::new(a).compare(Dyadic::product(r, b)))
    }

    fn sqrt(self, at: At, a: f64) -> Checked<f64> {
        if a < 0.0 {
            return Err(at.fail(Cause::InvariantBroken, "sqrt domain", a, 0.0));
        }
        let r = at.bound("bound sqrt", a.sqrt(), a, 0.0)?;
        self.endpoint(at, r, Dyadic::new(a).compare(Dyadic::product(r, r)))
    }

    fn norm(self, at: At, a: f64, b: f64) -> Checked<f64> {
        let big = a.max(b);
        let small = a.min(b);
        if small == 0.0 { return Ok(big); }
        let t = self.div(at, small, big)?;
        let z = self.mul(at, t, t)?;
        let y = self.add(at, 1.0, z)?;
        self.mul(at, big, self.sqrt(at, y)?)
    }
}

use self::Round::{Down, Up};

#[derive(Clone, Copy)]
struct I {
    lo: f64,
    hi: f64,
}

impl I {
    fn point(x: f64) -> Self { Self { lo: x, hi: x } }

    fn pair(self) -> [f64; 2] { [self.lo, self.hi] }

    fn ordered(at: At, lo: f64, hi: f64) -> Checked<Self> {
        if lo <= hi { Ok(Self { lo, hi }) } else {
            Err(at.fail(Cause::InvariantBroken, "interval order", lo, hi))
        }
    }

    fn positive(self, at: At) -> Checked<Self> {
        if self.lo > 0.0 { return Ok(self); }
        let cause = if self.hi <= 0.0 {
            Cause::OutsideTolerance
        } else {
            Cause::PrecisionUnresolved
        };
        Err(at.fail(cause, "positive interval", self.lo, self.hi))
    }

    fn abs(self) -> Self {
        let lo = if self.lo <= 0.0 && self.hi >= 0.0 {
            0.0
        } else {
            self.lo.abs().min(self.hi.abs())
        };
        Self { lo, hi: self.lo.abs().max(self.hi.abs()) }
    }

    fn max(self, b: Self) -> Self {
        Self { lo: self.lo.max(b.lo), hi: self.hi.max(b.hi) }
    }

    fn add(self, at: At, b: Self) -> Checked<Self> {
        Self::ordered(at, Down.add(at, self.lo, b.lo)?, Up.add(at, self.hi, b.hi)?)
    }

    fn sub(self, at: At, b: Self) -> Checked<Self> {
        Self::ordered(at, Down.add(at, self.lo, -b.hi)?, Up.add(at, self.hi, -b.lo)?)
    }

    fn corners(
        self, at: At, b: Self, op: fn(Round, At, f64, f64) -> Checked<f64>,
    ) -> Checked<Self> {
        let mut lo = f64::MAX;
        let mut hi = -f64::MAX;
        for x in self.pair() {
            for y in b.pair() {
                lo = lo.min(op(Down, at, x, y)?);
                hi = hi.max(op(Up, at, x, y)?);
            }
        }
        Self::ordered(at, lo, hi)
    }

    fn mul(self, at: At, b: Self) -> Checked<Self> {
        self.corners(at, b, Round::mul)
    }

    fn div(self, at: At, b: Self) -> Checked<Self> {
        self.corners(at, b.positive(at)?, Round::div)
    }

    fn square(self, at: At) -> Checked<Self> {
        let a = self.abs();
        Self::ordered(at, Down.mul(at, a.lo, a.lo)?, Up.mul(at, a.hi, a.hi)?)
    }

    fn norm(self, at: At, component: Self) -> Checked<Self> {
        let b = component.abs();
        Self::ordered(at, Down.norm(at, self.lo, b.lo)?, Up.norm(at, self.hi, b.hi)?)
    }
}

// Structural exclusion is decided before preparing any trial state.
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

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Structural {
    LengthChange, Posts, Mesh, Hull, WaterLevel, Floor, SelfContact,
    Bending, AddedMass, EndDamping,
}

#[must_use]
pub(crate) enum Gate {
    BeforeRemesh(Structural),
    Fixed(FixedGrid),
}

pub(crate) fn before_remesh(s: Scope) -> Checked<Gate> {
    let at = global(Stage::Input);
    at.positive("old length", s.old_length, Cause::InvalidState)?;
    at.positive("winch length", s.winch_length, Cause::InvalidState)?;
    at.same("paid", s.paid, s.winch_length - s.old_length)?;
    if let Some(level) = s.water_level {
        at.finite("water level", level)?;
    }
    if s.floor_z != f64::NEG_INFINITY {
        at.finite("floor", s.floor_z)?;
    }
    for (name, value) in [
        ("ei", s.ei), ("added mass", s.added_mass), ("end damping", s.end_damping),
    ] {
        if at.finite(name, value)? < 0.0 {
            return Err(at.fail(Cause::InvalidState, name, value, 0.0));
        }
    }
    let reason = if s.old_length != s.winch_length || s.paid != 0.0 {
        Structural::LengthChange
    } else if s.posts != 0 {
        Structural::Posts
    } else if s.mesh {
        Structural::Mesh
    } else if s.hull {
        Structural::Hull
    } else if s.water_level.is_some() {
        Structural::WaterLevel
    } else if s.floor_z != f64::NEG_INFINITY {
        Structural::Floor
    } else if s.resolve_self_contact {
        Structural::SelfContact
    } else if s.ei != 0.0 {
        Structural::Bending
    } else if s.added_mass != 0.0 {
        Structural::AddedMass
    } else if s.end_damping != 0.0 {
        Structural::EndDamping
    } else {
        return Ok(Gate::Fixed(FixedGrid { length: s.winch_length }));
    };
    Ok(Gate::BeforeRemesh(reason))
}

#[derive(Clone, Copy)]
struct Measure {
    value: f64,
    range: I,
}

impl Measure {
    fn exact(x: f64) -> Self {
        Self { value: x, range: I::point(x) }
    }

    fn sub(self, at: At, other: Self) -> Checked<Self> {
        let value = at.calc("difference", self.value, Minus, other.value, Finite)?;
        let range = self.range.sub(at, other.range)?;
        Ok(Self { value, range })
    }

    fn mul(self, at: At, other: Self) -> Checked<Self> {
        let value = at.calc("product", self.value, Times, other.value, Finite)?;
        let range = self.range.mul(at, other.range)?;
        Ok(Self { value, range })
    }

    fn div(self, at: At, other: Self) -> Checked<Self> {
        at.coefficient("divisor", other.value)?;
        let value = at.calc("quotient", self.value, Over, other.value, Finite)?;
        let range = self.range.div(at, other.range)?;
        Ok(Self { value, range })
    }

    fn abs(self) -> Self {
        Self { value: self.value.abs(), range: self.range.abs() }
    }

    fn max(self, other: Self) -> Self {
        Self { value: self.value.max(other.value), range: self.range.max(other.range) }
    }

    fn accumulate(self, at: At, component: Self) -> Checked<Self> {
        let value = norm2(at, self.value, component.value)?;
        let range = self.range.norm(at, component.range)?;
        Ok(Self { value, range })
    }
}

fn norm2(at: At, a: f64, b: f64) -> Checked<f64> {
    let big = a.abs().max(b.abs());
    let small = a.abs().min(b.abs());
    if small == 0.0 { return Ok(big); }
    let t = small / big;
    let z = t * t;
    let y = 1.0 + z;
    at.calc("scaled norm", big, Times, y.sqrt(), Finite)
}

// This is the stored M distance, distinct from the scaled proof norm.
fn distance(at: At, d: V) -> Checked<f64> {
    let x2 = at.axis(0).calc("distance square", d[0], Times, d[0], Finite)?;
    let y2 = at.axis(1).calc("distance square", d[1], Times, d[1], Finite)?;
    let xy = at.calc("distance xy", x2, Plus, y2, Finite)?;
    let z2 = at.axis(2).calc("distance square", d[2], Times, d[2], Finite)?;
    let xyz = at.calc("distance xyz", xy, Plus, z2, Finite)?;
    at.finite("distance", xyz.sqrt())
}

fn unit(at: At, d: V, length: f64) -> Checked<V> {
    let inv = at.calc("unit inverse", 1.0, Over, length.max(UNIT_FLOOR), Coefficient)?;
    let mut v = [0.0; 3];
    for k in 0..3 {
        v[k] = at.axis(k).calc("direction", d[k], Times, inv, Finite)?;
    }
    Ok(v)
}

fn difference(at: At, right: V, left: V) -> Checked<V> {
    let mut d = [0.0; 3];
    for k in 0..3 {
        d[k] = at.axis(k).calc("coordinate difference", right[k], Minus, left[k], Finite)?;
    }
    Ok(d)
}

fn same_vector(at: At, op: &'static str, a: V, b: V) -> Checked<()> {
    for k in 0..3 {
        at.axis(k).same(op, a[k], b[k])?;
    }
    Ok(())
}

fn dimensions<S: State>(at: At, state: &S, n: usize, prepared: bool) -> Checked<()> {
    let nodes = n.checked_add(1).ok_or_else(|| {
        at.error(Cause::CapacityFailure, "node count", Evidence::Size(n, 1))
    })?;
    at.size("spans", state.spans(), n)?;
    at.size("positions", state.positions().len(), nodes)?;
    at.size("velocities", state.velocities().len(), nodes)?;
    if prepared {
        at.size("previous", state.previous().len(), nodes)?;
        at.size("weights", state.weights().len(), nodes)?;
    }
    Ok(())
}

fn mass(at: At, density: f64, left: f64, right: f64) -> Checked<f64> {
    let sum = at.calc("adjacent rests", left, Plus, right, Coefficient)?;
    let ds = at.calc("tributary length", 0.5, Times, sum, Coefficient)?;
    at.calc("node mass", density, Times, ds, Coefficient)
}

fn validate<S: State>(grid: &FixedGrid, step: &Prepared<'_, S>) -> Checked<usize> {
    let cfg = step.step;
    let before = step.original;
    let work = &step.work;
    let n = before.spans();
    let at = global(Stage::Input);
    if n == 0 {
        return Err(at.error(Cause::InvalidState, "empty cable", Evidence::Size(0, 1)));
    }
    dimensions(at, before, n, false)?;
    let prepared = global(Stage::Prepared);
    dimensions(prepared, work, n, true)?;
    at.same("old length", before.length(), grid.length)?;
    prepared.same("work length", work.length(), grid.length)?;
    at.same("winch length", cfg.length, grid.length)?;
    at.same("paid", cfg.paid, 0.0)?;
    same_vector(prepared, "bending", cfg.bending, [0.0; 3])?;
    for (name, value) in [
        ("dt", cfg.dt), ("ea", cfg.ea), ("end stiffness", cfg.end_stiffness),
        ("mass per length", cfg.mass_per_m), ("limit", cfg.max_tension),
    ] {
        at.positive(name, value, Cause::InvalidState)?;
    }
    let inv = at.calc("inverse dt", 1.0, Over, cfg.dt, Coefficient)?;
    for i in 1..=n {
        let old = before.span(i - 1);
        span(Stage::Input, i).positive("rest", old.rest, Cause::InvalidState)?;
        let here = span(Stage::Prepared, i);
        let edge = work.span(i - 1);
        here.same("prepared rest", edge.rest, old.rest)?;
        here.same("prepared lambda", edge.lambda, 0.0)?;
    }
    for j in 0..=n {
        let here = node(Stage::Prepared, j);
        for k in 0..3 {
            let input = node(Stage::Input, j).axis(k);
            input.finite("old velocity", before.velocities()[j][k])?;
            input.finite("old position", before.positions()[j][k])?;
            let a = here.axis(k);
            a.same("previous", work.previous()[j][k], before.positions()[j][k])?;
            a.finite("predicted position", work.positions()[j][k])?;
            a.finite("prepared velocity", work.velocities()[j][k])?;
        }
        let weight = if j == 0 || j == n {
            0.0
        } else {
            let m = mass(here, cfg.mass_per_m, work.span(j - 1).rest, work.span(j).rest)?;
            here.calc("inverse mass", 1.0, Over, m, Coefficient)?
        };
        here.same("weight", work.weights()[j], weight)?;
    }
    let original = node(Stage::Input, 0);
    let guide = node(Stage::Prepared, 0);
    same_vector(original, "original guide", before.positions()[0], cfg.anchor)?;
    same_vector(guide, "fixed guide", work.positions()[0], cfg.anchor)?;
    same_vector(original, "old guide velocity", before.velocities()[0], [0.0; 3])?;
    same_vector(guide, "guide velocity", work.velocities()[0], [0.0; 3])?;
    let tip = node(Stage::Prepared, n);
    same_vector(tip, "prescribed end", work.positions()[n], cfg.end)?;
    for k in 0..3 {
        let a = tip.axis(k);
        let d = a.calc("end displacement", cfg.end[k], Minus, work.previous()[n][k], Finite)?;
        let expected = a.calc("imposed velocity", d, Times, inv, Finite)?;
        a.same("end velocity", work.velocities()[n][k], expected)?;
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

enum Selection {
    Skip(Exclusion),
    Use(Plan),
}

fn k_bound(edges: &[Axial], beta: &[Measure], forward: bool) -> Checked<f64> {
    let m = beta.len();
    let mut f = 0.0;
    let mut h = 0.0;
    for offset in 0..m {
        let (j, stage) = if forward {
            (offset + 1, Stage::Outward)
        } else {
            (m - offset, Stage::Inward)
        };
        let at = node(stage, j);
        let i = if forward { j + 1 } else { j };
        let scale = Up.add(at, 1.0, h)?;
        let df = Up.mul(at, beta[j - 1].range.hi, scale)?;
        f = Up.add(at, f, df)?;
        let dh = Up.mul(at, edges[i - 1].compliance.range.hi, f)?;
        h = Up.add(at, h, dh)?;
    }
    Ok(h)
}

fn select<S: State>(step: &Prepared<'_, S>, n: usize) -> Checked<Selection> {
    let work = &step.work;
    let cfg = step.step;
    let at = global(Stage::Coefficients);
    let tau2 = at.calc("dt squared", cfg.dt, Times, cfg.dt, Coefficient)?;
    let dt2 = Measure { value: tau2, range: I::point(cfg.dt).square(at)? };
    if dt2.range.lo <= 0.0 {
        return Err(at.fail(Cause::BoundRange, "dt squared lower", cfg.dt, dt2.range.lo));
    }
    let mut edges: Vec<Axial> = storage(at, n)?;
    let mut beta: Vec<Measure> = storage(at, n - 1)?;
    let mut first = [0.0; 3];
    let mut axis = [0.0; 3];
    let mut pivot = 0;
    let mut delta = 0.0;
    let mut deficit = 0.0;
    for i in 1..=n {
        let g = span(Stage::Geometry, i);
        let mut d = [0.0; 3];
        for k in 0..3 {
            let (x, t) = two_sum(
                g.axis(k), work.positions()[i][k], -work.positions()[i - 1][k], Finite,
            )?;
            d[k] = x;
            if t != 0.0 {
                return Ok(Selection::Skip(Exclusion::InexactDifference(g.axis(k))));
            }
        }
        if i == 1 {
            first = d;
            for k in 1..3 {
                if first[k].abs() > first[pivot].abs() { pivot = k; }
            }
        }
        if d[pivot] == 0.0 || (d[pivot] < 0.0) != (first[pivot] < 0.0) {
            return Ok(Selection::Skip(Exclusion::NotOrdered(g.axis(pivot))));
        }
        for k in 0..3 {
            if k == pivot { continue; }
            let left = Dyadic::product(first[pivot], d[k]);
            let right = Dyadic::product(d[pivot], first[k]);
            if left.compare(right) != Equal {
                return Ok(Selection::Skip(Exclusion::NotCollinear(g.axis(k))));
            }
        }
        let length = distance(g, d)?;
        let mut lengths = I::point(0.0);
        for k in 0..3 {
            lengths = lengths.norm(g.axis(k), I::point(d[k]))?;
        }
        let rest = work.span(i - 1).rest;
        if length <= UNIT_FLOOR || lengths.lo <= UNIT_FLOOR || rest <= UNIT_FLOOR {
            return Ok(Selection::Skip(Exclusion::TooShort(g)));
        }
        if i == 1 { axis = unit(g, d, length)?; }
        let here = span(Stage::Coefficients, i);
        let b = here.calc("predicted extension", length, Minus, rest, Finite)?;
        let b_lo = Down.add(here, lengths.lo, -rest)?;
        delta = Down.add(here, delta, b_lo)?;
        deficit = Up.add(here, deficit, (-b_lo).max(0.0))?;
        let mut c = here.calc("material compliance", rest, Over, cfg.ea, Coefficient)?;
        let mut ci = I::point(rest).div(here, I::point(cfg.ea))?;
        if i == n {
            let tail = here.calc("end compliance", 1.0, Over, cfg.end_stiffness, Coefficient)?;
            c = here.calc("series compliance", c, Plus, tail, Coefficient)?;
            ci = ci.add(here, I::point(1.0).div(here, I::point(cfg.end_stiffness))?)?;
        }
        if ci.lo <= 0.0 {
            return Err(here.fail(Cause::BoundRange, "compliance lower", ci.lo, ci.hi));
        }
        edges.push(Axial { b, compliance: Measure { value: c, range: ci } });
    }
    for j in 1..n {
        let here = node(Stage::Coefficients, j);
        let left = work.span(j - 1).rest;
        let right = work.span(j).rest;
        let m = mass(here, cfg.mass_per_m, left, right)?;
        let value = here.calc("inertia", m, Over, tau2, Coefficient)?;
        let sum = I::point(left).add(here, I::point(right))?;
        let ds = I::point(0.5).mul(here, sum)?;
        let range = I::point(cfg.mass_per_m).mul(here, ds)?.div(here, dt2.range)?;
        if range.lo <= 0.0 {
            return Err(here.fail(Cause::BoundRange, "inertia lower", range.lo, range.hi));
        }
        beta.push(Measure { value, range });
    }
    let out = k_bound(&edges, &beta, true)?;
    let back = k_bound(&edges, &beta, false)?;
    let k = out.max(back);
    let rhs = Up.mul(global(Stage::Select), k, deficit)?;
    if delta <= rhs {
        return Ok(Selection::Skip(Exclusion::Insufficient {
            delta_lo: delta, deficit_hi: deficit, k_hi: k, rhs_hi: rhs,
        }));
    }
    Ok(Selection::Use(Plan { first, axis, dt2, edges, beta }))
}

fn weight(at: At, c: f64) -> Checked<f64> {
    let root = at.coefficient("sqrt compliance", c.sqrt())?;
    at.calc("edge weight", 1.0, Over, root, Coefficient)
}

fn ratio(at: At, op: &'static str, numerator: f64, denominator: f64) -> Checked<f64> {
    let v = at.calc(op, numerator, Over, denominator, Coefficient)?;
    if v > 1.0 {
        return Err(at.fail(Cause::InvariantBroken, op, numerator, denominator));
    }
    Ok(v)
}

// Zero-based storage. Row 2j-2 is live, row 2j-1 is mass, row 2j is the next
// span. The retained equation is rho[k] * u[j] - sigma[k] * u[j+1] = xi[k].
fn solve(plan: &Plan) -> Checked<Vec<f64>> {
    let n = plan.edges.len();
    let m = plan.beta.len();
    let at = global(Stage::Forward);
    at.size("mass rows", m, n - 1)?;
    let mut u = storage(at, n + 1)?;
    u.resize(n + 1, 0.0);
    if m == 0 { return Ok(u); }

    let mut rho = storage(at, m)?;
    let mut xi = storage(at, m)?;
    let mut sigma = storage(at, m - 1)?;
    let start = span(Stage::Forward, 1);
    let mut f = weight(start, plan.edges[0].compliance.value)?;
    let mut g = start.calc("initial rhs", -f, Times, plan.edges[0].b, Finite)?;
    for j in 1..=m {
        let k = j - 1;
        let here = node(Stage::Forward, j);
        let d = here.coefficient("mass weight", plan.beta[k].value.sqrt())?;
        let a = here.coefficient("mass pivot", norm2(here, f, d)?)?;
        let c1 = ratio(here, "mass cosine", f, a)?;
        ratio(here, "mass sine", d, a)?;
        let y = here.calc("mass rhs", c1, Times, g, Finite)?;

        let edge = plan.edges[j];
        let w = weight(span(Stage::Forward, j + 1), edge.compliance.value)?;
        let pivot = here.coefficient("edge pivot", norm2(here, a, w)?)?;
        let c = ratio(here, "edge cosine", a, pivot)?;
        let s = ratio(here, "edge sine", w, pivot)?;
        let upper = here.calc("upper magnitude", s, Times, w, Coefficient)?;
        let cy = here.calc("upper rhs left", c, Times, y, Finite)?;
        let sb = here.calc("upper rhs right", upper, Times, edge.b, Finite)?;
        let rhs = here.calc("upper rhs", cy, Plus, sb, Finite)?;
        rho.push(pivot);
        xi.push(rhs);
        if j < m {
            sigma.push(upper);
            let next_f = here.calc("carry coefficient", c, Times, w, Coefficient)?;
            let sy = here.calc("carry rhs left", s, Times, y, Finite)?;
            let fb = here.calc("carry rhs right", next_f, Times, edge.b, Finite)?;
            let next_g = here.calc("carry rhs", sy, Minus, fb, Finite)?;
            f = next_f;
            g = next_g;
        }
    }

    u[m] = node(Stage::Back, m).calc("last displacement", xi[m - 1], Over, rho[m - 1], Finite)?;
    for j in (1..m).rev() {
        let k = j - 1;
        let here = node(Stage::Back, j);
        let z = here.calc("upper term", sigma[k], Times, u[j + 1], Finite)?;
        let rhs = here.calc("back rhs", xi[k], Plus, z, Finite)?;
        u[j] = here.calc("displacement", rhs, Over, rho[k], Finite)?;
    }
    Ok(u)
}

fn position(at: At, p: V, axis: V, u: f64) -> Checked<V> {
    let mut result = p;
    for k in 0..3 {
        let delta = at.axis(k).calc("axial correction", axis[k], Times, u, Finite)?;
        result[k] = at.axis(k).calc("final position", p[k], Plus, delta, Finite)?;
    }
    Ok(result)
}

fn extension(at: At, b: f64, right: f64, left: f64) -> Checked<f64> {
    let (v, t) = two_sum(at, right, -left, Finite)?;
    let (z, r) = two_sum(at, b, v, Finite)?;
    let low = at.calc("residual sum", t, Plus, r, Finite)?;
    at.calc("positive extension", z, Plus, low, PositiveValue)
}

fn store<S: State>(work: &mut S, plan: &Plan, p: &[V], u: &[f64]) -> Checked<()> {
    let n = plan.edges.len();
    for j in 1..n {
        let at = node(Stage::Position, j);
        work.set_position(j, position(at, p[j], plan.axis, u[j])?);
    }
    for i in 1..=n {
        let at = span(Stage::Multiplier, i);
        let material = plan.edges[i - 1];
        let e = extension(at, material.b, u[i], u[i - 1])?;
        let trial = at.calc("axial force", e, Over, material.compliance.value, PositiveValue)?;
        let lambda = at.calc("lambda", plan.dt2.value, Times, trial, PositiveValue)?;
        let d = difference(at, work.positions()[i], work.positions()[i - 1])?;
        let direction = unit(at, d, distance(at, d)?)?;
        let rest = work.span(i - 1).rest;
        work.set_span(i - 1, Span {
            rest, direction, lambda, diagonal: 0.0, next: 0.0, rhs: 0.0,
        });
        let read = work.span(i - 1);
        at.same("lambda readback", read.lambda, lambda)?;
        at.calc("stored force", read.lambda, Over, plan.dt2.value, PositiveValue)?;
    }
    Ok(())
}

fn check_state<S: State>(
    step: &Prepared<'_, S>, plan: &Plan, p: &[V], u: &[f64],
) -> Checked<()> {
    let work = &step.work;
    let old = step.original;
    let cfg = step.step;
    let n = plan.edges.len();
    let at = global(Stage::State);
    dimensions(at, work, n, true)?;
    at.same("fixed length", work.length(), old.length())?;
    for i in 1..=n {
        let edge = work.span(i - 1);
        let here = span(Stage::State, i);
        here.same("rest", edge.rest, old.span(i - 1).rest)?;
        here.same("diagonal", edge.diagonal, 0.0)?;
        here.same("next", edge.next, 0.0)?;
        here.same("rhs", edge.rhs, 0.0)?;
    }
    for j in 0..=n {
        let here = node(Stage::State, j);
        let (expected, weight) = if j == 0 {
            same_vector(here, "guide velocity", work.velocities()[j], [0.0; 3])?;
            same_vector(here, "predicted guide", p[j], cfg.anchor)?;
            (cfg.anchor, 0.0)
        } else if j == n {
            same_vector(here, "predicted tip", p[j], cfg.end)?;
            (cfg.end, 0.0)
        } else {
            let m = mass(here, cfg.mass_per_m, old.span(j - 1).rest, old.span(j).rest)?;
            let inverse = here.calc("inverse mass", 1.0, Over, m, Coefficient)?;
            (position(here, p[j], plan.axis, u[j])?, inverse)
        };
        same_vector(here, "position readback", work.positions()[j], expected)?;
        same_vector(here, "previous readback", work.previous()[j], old.positions()[j])?;
        here.same("weight readback", work.weights()[j], weight)?;
    }
    Ok(())
}

fn exceeds(error: f64, scale: f64) -> bool {
    let mut limit = Dyadic::new(scale);
    limit.exp -= ETA_SHIFT;
    Dyadic::new(error).compare(limit) == Greater
}

fn relative(at: At, error: Measure, scale: Measure) -> Checked<()> {
    let cause = if exceeds(error.range.lo, scale.range.hi) {
        Cause::OutsideTolerance
    } else if exceeds(error.value, scale.value) {
        Cause::PointFailure
    } else if exceeds(error.range.hi, scale.range.lo) {
        Cause::PrecisionUnresolved
    } else {
        return Ok(());
    };
    Err(at.error(cause, "relative certificate", Evidence::Row {
        error: error.value, scale: scale.value,
        errors: error.range.pair(), scales: scale.range.pair(),
    }))
}

#[derive(Clone, Copy)]
struct Physical {
    tension: Measure,
    geometric: Measure,
    tangent: [Measure; 3],
    strain: f64,
}

fn physical<S: State>(work: &S, plan: &Plan, cfg: Step, i: usize) -> Checked<Physical> {
    let at = span(Stage::Shape, i);
    let edge = work.span(i - 1);
    let c = plan.edges[i - 1].compliance;
    let left = work.positions()[i - 1];
    let right = work.positions()[i];
    let d = difference(at, right, left)?;
    let s = distance(at, d)?;
    if s <= UNIT_FLOOR {
        return Err(at.fail(Cause::PointFailure, "stored distance", s, UNIT_FLOOR));
    }
    let mut ds = [I::point(0.0); 3];
    let mut lengths = I::point(0.0);
    for k in 0..3 {
        let a = at.axis(k);
        ds[k] = I::point(right[k]).sub(a, I::point(left[k]))?;
        lengths = lengths.norm(a, ds[k])?;
    }
    if lengths.lo <= UNIT_FLOOR {
        let cause = if lengths.hi <= UNIT_FLOOR {
            Cause::OutsideTolerance
        } else {
            Cause::PrecisionUnresolved
        };
        return Err(at.fail(cause, "distance lower", lengths.lo, lengths.hi));
    }
    let mut dot = I::point(plan.first[0]).mul(at.axis(0), ds[0])?;
    for k in 1..3 {
        let a = at.axis(k);
        let term = I::point(plan.first[k]).mul(a, ds[k])?;
        dot = dot.add(a, term)?;
    }
    dot.positive(at)?;
    same_vector(at, "direction readback", edge.direction, unit(at, d, s)?)?;
    let mut tangent = [Measure::exact(0.0); 3];
    for k in 0..3 {
        let a = at.axis(k);
        tangent[k] = Measure {
            value: a.calc("tangent", d[k], Over, s, Finite)?,
            range: ds[k].div(a, lengths)?,
        };
    }

    at.positive("read lambda", edge.lambda, Cause::PointFailure)?;
    let t = at.calc("read tension", edge.lambda, Over, plan.dt2.value, PositiveValue)?;
    let tr = I::point(edge.lambda).div(at, plan.dt2.range)?;
    let tension = Measure {
        value: t,
        range: I::ordered(at, tr.lo.min(t), tr.hi.max(t))?.positive(at)?,
    };
    let extension = at.calc("stored extension", s, Minus, edge.rest, Finite)?;
    let g = at.calc("geometric tension", extension.max(0.0), Over, c.value, PositiveValue)?;
    let er = lengths.sub(at, I::point(edge.rest))?.max(I::point(0.0));
    let geometric = Measure { value: g, range: er.div(at, c.range)?.positive(at)? };
    let unloaded = if i == plan.edges.len() {
        // A rounded zero addend is valid. Only the full unloaded length is a divisor.
        let extra = at.calc("equivalent rest", cfg.ea, Over, cfg.end_stiffness, Finite)?;
        at.calc("unloaded end", edge.rest, Plus, extra, Coefficient)?
    } else {
        edge.rest
    };
    let strain = at.calc("span strain", extension, Over, unloaded, Finite)?;
    Ok(Physical { tension, geometric, tangent, strain })
}

fn equilibrium(
    at: At, inertia: &[Measure; 3], inertia_norm: Measure,
    left: Physical, right: Physical, total: Option<&mut Measure>,
) -> Checked<()> {
    let (l, r) = match at.stage {
        Stage::BalanceT => (left.tension, right.tension),
        Stage::BalanceG => (left.geometric, right.geometric),
        _ => return Err(at.fail(Cause::InvariantBroken, "balance kind", 0.0, 0.0)),
    };
    let mut norm = Measure::exact(0.0);
    let mut residual = [Measure::exact(0.0); 3];
    for k in 0..3 {
        let a = at.axis(k);
        let right_force = r.mul(a, right.tangent[k])?;
        let left_force = l.mul(a, left.tangent[k])?;
        let net = right_force.sub(a, left_force)?;
        residual[k] = inertia[k].sub(a, net)?;
        norm = norm.accumulate(a, residual[k])?;
    }
    relative(at, norm, inertia_norm.max(l.abs()).max(r.abs()))?;
    if let Some(all) = total {
        for k in 0..3 {
            *all = (*all).accumulate(at.axis(k), residual[k])?;
        }
    }
    Ok(())
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Side { Below, AtOrAbove }

struct Balance {
    first: f64,
    tail: f64,
    direction: V,
    peak: f64,
    peak_span: usize,
    geometric: Measure,
    strain: f64,
    side: Side,
    upper_e: f64,
}

fn limit_side(
    plan: &Plan, limit: f64, peak: Measure, geometric: Measure,
    max_r: Measure, total: Measure,
) -> Checked<(Side, f64)> {
    let at = global(Stage::Limit);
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
        let denom = at.calc("error denominator", beta, Times, c, Proof)?;
        if denom <= 0.0 {
            return Err(at.fail(Cause::ArithmeticBreakdown, "error denominator", beta, c));
        }
        let numer = at.calc("error numerator", 2.0_f64.sqrt(), Times, total.value, Proof)?;
        let term = at.calc("gradient bound", numer, Over, denom, Proof)?;
        e = at.calc("peak error", e, Plus, term, Proof)?;

        let lower = Down.mul(at, beta_lo, c_lo)?;
        if lower <= 0.0 {
            return Err(at.fail(Cause::PrecisionUnresolved, "error denominator lower", beta_lo, c_lo));
        }
        let upper = Up.mul(at, Up.sqrt(at, 2.0)?, total.range.hi)?;
        upper_e = Up.add(at, upper_e, Up.div(at, upper, lower)?)?;
    }
    let p = peak.value;
    let g = geometric.value;
    let lower = at.calc("peak minus error", p, Minus, e, Proof)?;
    let upper = at.calc("peak plus error", p, Plus, e, Proof)?;
    at.calc("peak margin", p, Minus, limit, Proof)?;
    let lo = Down.add(at, peak.range.lo, -upper_e)?;
    let hi = Up.add(at, peak.range.hi, upper_e)?;
    if lo >= limit && lower >= limit && p >= limit && g >= limit &&
        (p != limit || (upper_e == 0.0 && e == 0.0))
    {
        Ok((Side::AtOrAbove, upper_e))
    } else if hi < limit && upper < limit && p < limit && g < limit {
        Ok((Side::Below, upper_e))
    } else {
        Err(at.error(Cause::LimitUnresolved, "peak side", Evidence::Peak {
            p, g, limit, e, upper_e, band: [lo, hi],
        }))
    }
}

fn check_rows<S: State>(step: &Prepared<'_, S>, plan: &Plan, p: &[V]) -> Checked<Balance> {
    let work = &step.work;
    let n = plan.edges.len();
    let mut peak = Measure::exact(0.0);
    let mut peak_span = 0;
    let mut geometric = Measure::exact(0.0);
    let mut max_r = Measure::exact(0.0);
    let mut total = Measure::exact(0.0);
    let mut strain = 0.0_f64;
    let mut first = 0.0;
    let mut tail = 0.0;
    let mut previous: Option<Physical> = None;
    for i in 1..=n {
        let current = physical(work, plan, step.step, i)?;
        let at = span(Stage::Constitutive, i);
        let t = current.tension;
        let g = current.geometric;
        let error = t.sub(at, g)?.abs();
        relative(at, error, t.abs().max(g.abs()))?;
        max_r = max_r.max(error);
        if i == 1 { first = t.value; }
        if i == n { tail = t.value; }
        if t.value > peak.value { peak_span = i; }
        peak = peak.max(t);
        geometric = geometric.max(g);
        strain = strain.max(current.strain);

        if let Some(left) = previous {
            let j = i - 1;
            let here = node(Stage::BalanceT, j);
            let mut inertia = [Measure::exact(0.0); 3];
            let mut norm = Measure::exact(0.0);
            for k in 0..3 {
                let a = here.axis(k);
                let x = Measure::exact(work.positions()[j][k]);
                let dx = x.sub(a, Measure::exact(p[j][k]))?;
                inertia[k] = plan.beta[j - 1].mul(a, dx)?;
                norm = norm.accumulate(a, inertia[k])?;
            }
            equilibrium(here, &inertia, norm, left, current, None)?;
            equilibrium(node(Stage::BalanceG, j), &inertia, norm, left, current, Some(&mut total))?;
        }
        previous = Some(current);
    }
    let (side, upper_e) = limit_side(plan, step.step.max_tension, peak, geometric, max_r, total)?;
    Ok(Balance {
        first, tail, direction: work.span(n - 1).direction, peak: peak.value, peak_span,
        geometric, strain, side, upper_e,
    })
}

// Only the proof-building phase may convert a range failure into exclusion.
// No branch after solve starts can hand a prepared state back for iteration.
pub(crate) fn propose<'a, S: State>(
    grid: FixedGrid, mut step: Prepared<'a, S>,
) -> Checked<Outcome<'a, S>> {
    let n = validate(&grid, &step)?;
    let plan = match select(&step, n) {
        Ok(Selection::Skip(reason)) => return Ok(Outcome::Outside(reason, step)),
        Ok(Selection::Use(plan)) => plan,
        Err(CableFailure::Uncertified(f)) if f.cause == Cause::BoundRange => {
            return Ok(Outcome::Outside(Exclusion::ProofRange(f), step));
        }
        Err(e) => return Err(e),
    };
    let mut p = storage(global(Stage::Select), n + 1)?;
    p.extend_from_slice(step.work.positions());
    let u = solve(&plan)?;
    store(&mut step.work, &plan, &p, &u)?;
    check_state(&step, &plan, &p, &u)?;
    let balance = check_rows(&step, &plan, &p)?;
    Ok(Outcome::Pending(Pending { prepared: step, balance }))
}

// A positive dyadic times 2^26 or 2^26-1 has at most 132 significant bits.
// The comparison key has the true top exponent and three MSW-first limbs.
fn motion_key(x: Dyadic, multiplier: u64) -> (i32, [u64; 3]) {
    if x.mant == 0 { return (i32::MIN, [0; 3]); }
    let low = (x.mant as u64 as u128) * multiplier as u128;
    let high = (x.mant >> 64) * multiplier as u128 + (low >> 64);
    let raw = [(high >> 64) as u64, high as u64, low as u64];
    let first = if raw[0] != 0 { 0 } else if raw[1] != 0 { 1 } else { 2 };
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

fn velocity_component(at: At, dt: f64, inv: f64, x: f64, previous: f64, v: f64) -> Checked<()> {
    let d = at.calc("total movement", x, Minus, previous, Finite)?;
    let expected = at.calc("velocity", d, Times, inv, Finite)?;
    at.same("velocity readback", v, expected)?;
    if x == previous && v == 0.0 { return Ok(()); }
    let delta = I::point(x).sub(at, I::point(previous))?;
    let evidence = Evidence::Motion { dt, v, x, previous, delta: delta.pair() };
    if x == previous || v == 0.0 || (x < previous) != (v < 0.0) {
        return Err(at.error(Cause::OutsideTolerance, "movement sign", evidence));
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
    let cause = if a_lo > motion_key(high, m) || motion_key(low, m - 1) > a_hi {
        Cause::OutsideTolerance
    } else {
        Cause::PrecisionUnresolved
    };
    Err(at.error(cause, "movement relative error", evidence))
}

// The common loop sees immutable fields and one ordered interior velocity sink.
// The kernel checks the already imposed end velocity after the last iteration.
pub(crate) struct FinalLoop<'w, S> {
    work: &'w mut S,
    next: usize,
    n: usize,
    dt: f64,
    inv: f64,
    failed: Option<CableFailure>,
}

impl<S: State> FinalLoop<'_, S> {
    pub(crate) fn state(&self) -> &S { &*self.work }

    fn check(&self, j: usize) -> Checked<()> {
        let work = self.state();
        let at = node(Stage::Velocity, j);
        dimensions(at, work, self.n, true)?;
        for k in 0..3 {
            let a = at.axis(k);
            let x = a.finite("final position", work.positions()[j][k])?;
            let previous = a.finite("prior position", work.previous()[j][k])?;
            velocity_component(a, self.dt, self.inv, x, previous, work.velocities()[j][k])?;
        }
        Ok(())
    }

    pub(crate) fn store_velocity(&mut self, j: usize, value: V) -> Checked<()> {
        if let Some(err) = self.failed { return Err(err); }
        let result = self.write_and_check(j, value);
        match result {
            Ok(()) => self.next += 1,
            Err(err) => self.failed = Some(err),
        }
        result
    }

    fn write_and_check(&mut self, j: usize, value: V) -> Checked<()> {
        let at = node(Stage::Velocity, j);
        if j != self.next || j >= self.n {
            return Err(at.error(
                Cause::InvariantBroken, "velocity order", Evidence::Size(j, self.next),
            ));
        }
        for k in 0..3 {
            at.axis(k).finite("velocity write", value[k])?;
        }
        self.work.set_velocity(j, value);
        self.check(j)?;
        same_vector(at, "velocity writeback", self.work.velocities()[j], value)
    }
}

// A read-only snapshot of the actual local load, never a second load calculation.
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
    let at = global(Stage::Load);
    for k in 0..3 {
        let a = at.axis(k);
        let part = a.finite("end distribution", distributed[k])?;
        let axial = a.calc("end reaction", balance.direction[k], Times, -balance.tail, Finite)?;
        let end = a.calc("end force", axial, Plus, part, Finite)?;
        let expected = a.calc("total force", cfg.bending[k], Plus, end, Finite)?;
        a.same("force", load.force[k], expected)?;
    }
    if load.crossing {
        return Err(at.fail(Cause::InvariantBroken, "crossing", 1.0, 0.0));
    }
    at.same("anchor", load.anchor, balance.first)?;
    at.same("peak", load.peak, balance.peak)?;
    if (load.peak >= cfg.max_tension) != (balance.side == Side::AtOrAbove) {
        return Err(at.fail(Cause::InvariantBroken, "load side", load.peak, cfg.max_tension));
    }
    at.same("strain", load.strain, balance.strain)?;
    at.positive("positive strain", load.strain, Cause::PointFailure)?;
    let strain = Measure::exact(load.strain);
    let expected = balance.geometric.div(at, Measure::exact(cfg.ea))?;
    relative(at, strain.sub(at, expected)?.abs(), strain.abs().max(expected.abs()))?;
    if load.contacts != 0 {
        return Err(at.error(Cause::InvariantBroken, "contacts", Evidence::Size(load.contacts, 0)));
    }
    if load.clearance != f64::INFINITY {
        at.finite("clearance", load.clearance)?;
        return Err(at.fail(Cause::InvariantBroken, "clearance", load.clearance, f64::INFINITY));
    }
    at.same("wrap", load.wrap, 0.0)?;
    at.same("floor load", load.floor_load, 0.0)?;
    at.same("floor drag", load.floor_drag, 0.0)?;
    at.same("self load", load.self_load, 0.0)?;
    at.same("hull load", load.hull_load, 0.0)?;
    same_vector(at, "hull moment", load.hull_moment, [0.0; 3])?;
    at.same("hull overlap", load.hull_overlap, 0.0)
}

#[must_use]
pub(crate) struct Certified<S, L> {
    pub(crate) work: S,
    pub(crate) load: L,
    pub(crate) side: Side,
    pub(crate) peak: f64,
    pub(crate) peak_span: usize,
    pub(crate) upper_e: f64,
    _sealed: (),
}

impl<'a, S: State> Pending<'a, S> {
    // Adapter contract: run the common load loop once. Its only state writes
    // are final interior velocities. Return the actual load and the already
    // evaluated end distribution. No publication or re-entry inside the loop.
    pub(crate) fn finish<L: LoadView>(
        self,
        common: impl FnOnce(&mut FinalLoop<'_, S>) -> Checked<(L, V)>,
    ) -> Checked<Certified<S, L>> {
        let Prepared { mut work, step, .. } = self.prepared;
        let n = work.spans();
        let at = global(Stage::Velocity);
        let mut checks = FinalLoop {
            work: &mut work, next: 1, n, dt: step.dt,
            inv: at.calc("inverse dt", 1.0, Over, step.dt, Coefficient)?, failed: None,
        };
        let result = common(&mut checks);
        if let Some(err) = checks.failed { return Err(err); }
        let (load, distributed) = result?;
        if checks.next != n {
            return Err(at.error(Cause::InvariantBroken, "missing velocity", Evidence::Size(checks.next, n)));
        }
        checks.check(n)?;
        verify_load(step, &self.balance, load.fields(), distributed)?;
        Ok(Certified {
            work, load, side: self.balance.side, peak: self.balance.peak,
            peak_span: self.balance.peak_span, upper_e: self.balance.upper_e, _sealed: (),
        })
    }
}
