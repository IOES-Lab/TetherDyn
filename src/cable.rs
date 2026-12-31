// Copyright 2026 POSIM contributors
// SPDX-License-Identifier: Apache-2.0

use crate::{mesh::Mesh, Config, Cylinder, V};

mod qr;
pub(super) use self::qr::CableFailure;
use self::qr::{At, Cause, Evidence, Failure, Row, Stage};
use std::convert::Infallible;

impl CableFailure {
    pub(super) fn is_nonfinite(&self) -> bool {
        match self {
            Self::Nonfinite(_) => true,
            Self::Uncertified(_) => false,
        }
    }
}

pub const ZERO: V = [0.; 3];
pub fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
pub fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
pub fn mag(a: V) -> f64 {
    dot(a, a).sqrt()
}
pub fn scale(a: V, k: f64) -> V {
    [a[0] * k, a[1] * k, a[2] * k]
}
pub fn add(a: V, b: V) -> V {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
pub fn unit(a: V) -> V {
    scale(a, 1. / mag(a).max(1e-12))
}
fn lerp(a: V, b: V, s: f64) -> V {
    add(a, scale(sub(b, a), s))
}

#[derive(Default, Clone, Copy)]
struct Edge {
    rest: f64,
    direction: V,
    lambda: f64,
    diagonal: f64,
    next: f64,
    rhs: f64,
}

#[derive(Default)]
pub struct Load {
    pub force: V,
    pub crossing: bool,
    pub anchor: f64,
    pub peak: f64,
    pub strain: f64,
    pub contacts: usize,
    pub clearance: f64,
    pub wrap: f64,
    pub floor_load: f64,
    pub floor_drag: f64,
    pub self_load: f64,
    pub hull_load: f64,
    pub hull_moment: V,
    pub hull_overlap: f64,
}

pub struct Cable {
    pub mesh: Option<Mesh>,
    pub hull: Option<crate::hull::Hull>,
    pub x: Vec<V>,
    v: Vec<V>,
    edges: Vec<Edge>,
    previous: Vec<V>,
    weights: Vec<f64>,
    length: f64,
    pub water_level: Option<f64>,
}

impl qr::State for Cable {
    fn positions(&self) -> &[V] { &self.x }
    fn velocities(&self) -> &[V] { &self.v }
    fn previous(&self) -> &[V] { &self.previous }
    fn weights(&self) -> &[f64] { &self.weights }
    fn length(&self) -> f64 { self.length }
    fn spans(&self) -> usize { self.edges.len() }

    fn span(&self, index: usize) -> qr::Span {
        let Edge { rest, direction, lambda, diagonal, next, rhs } = self.edges[index];
        qr::Span { rest, direction, lambda, diagonal, next, rhs }
    }

    fn set_span(&mut self, index: usize, span: qr::Span) {
        let qr::Span { rest, direction, lambda, diagonal, next, rhs } = span;
        self.edges[index] = Edge { rest, direction, lambda, diagonal, next, rhs };
    }

    fn set_position(&mut self, index: usize, x: V) {
        self.x[index] = x;
    }

    fn set_velocity(&mut self, index: usize, v: V) {
        self.v[index] = v;
    }
}

impl qr::LoadView for Load {
    fn fields(&self) -> qr::LoadFields {
        qr::LoadFields {
            force: self.force,
            crossing: self.crossing,
            anchor: self.anchor,
            peak: self.peak,
            strain: self.strain,
            contacts: self.contacts,
            clearance: self.clearance,
            wrap: self.wrap,
            floor_load: self.floor_load,
            floor_drag: self.floor_drag,
            self_load: self.self_load,
            hull_load: self.hull_load,
            hull_moment: self.hull_moment,
            hull_overlap: self.hull_overlap,
        }
    }
}

fn location(stage: Stage, row: Row) -> At {
    At { stage, row, component: None }
}

fn reject(at: At, op: &'static str, cause: Cause, evidence: Evidence) -> CableFailure {
    CableFailure::Uncertified(Failure { at, op, cause, evidence })
}

// Both paths evaluate the same expressions. Only the fixed-grid preparation
// and the selected finalizer can reject an intermediate before a max hides it.
struct Legacy;
struct Checked;

#[derive(Clone, Copy)]
struct DotOps {
    base: &'static str,
    sum_xy: &'static str,
    sum_xyz: &'static str,
}

macro_rules! dot_ops {
    ($name:literal) => {
        DotOps {
            base: $name,
            sum_xy: concat!($name, ".sum_xy"),
            sum_xyz: concat!($name, ".sum_xyz"),
        }
    };
}

trait Math {
    type Error;

    fn inspect(
        at: At, op: &'static str, value: f64, evidence: Evidence, positive: bool,
    ) -> Result<f64, Self::Error>;

    fn finite(at: At, op: &'static str, value: f64) -> Result<f64, Self::Error> {
        Self::inspect(at, op, value, Evidence::Value(value), false)
    }

    fn positive(at: At, op: &'static str, value: f64) -> Result<f64, Self::Error> {
        Self::inspect(at, op, value, Evidence::Values(value, 0.), true)
    }

    fn calc(
        at: At, op: &'static str, left: f64, right: f64, result: f64,
    ) -> Result<f64, Self::Error> {
        Self::inspect(at, op, result, Evidence::Arithmetic { left, right, result }, false)
    }

    fn plus(at: At, op: &'static str, a: f64, b: f64) -> Result<f64, Self::Error> {
        Self::calc(at, op, a, b, a + b)
    }

    fn minus(at: At, op: &'static str, a: f64, b: f64) -> Result<f64, Self::Error> {
        Self::calc(at, op, a, b, a - b)
    }

    fn mul(at: At, op: &'static str, a: f64, b: f64) -> Result<f64, Self::Error> {
        Self::calc(at, op, a, b, a * b)
    }

    fn over(at: At, op: &'static str, a: f64, b: f64) -> Result<f64, Self::Error> {
        Self::positive(at, op, b)?;
        Self::calc(at, op, a, b, a / b)
    }

    fn vector(at: At, op: &'static str, value: V) -> Result<V, Self::Error> {
        for (k, x) in value.into_iter().enumerate() {
            Self::finite(At { component: Some(k), ..at }, op, x)?;
        }
        Ok(value)
    }

    // Finish checking each lane before evaluating the next. Only return a full vector.
    fn sum(at: At, op: &'static str, a: V, b: V) -> Result<V, Self::Error> {
        let mut result = ZERO;
        for k in 0..3 {
            result[k] = Self::plus(At { component: Some(k), ..at }, op, a[k], b[k])?;
        }
        Ok(result)
    }

    fn difference(at: At, op: &'static str, a: V, b: V) -> Result<V, Self::Error> {
        let mut result = ZERO;
        for k in 0..3 {
            result[k] = Self::minus(At { component: Some(k), ..at }, op, a[k], b[k])?;
        }
        Ok(result)
    }

    fn times(at: At, op: &'static str, v: V, factor: f64) -> Result<V, Self::Error> {
        let mut result = ZERO;
        for k in 0..3 {
            result[k] = Self::mul(At { component: Some(k), ..at }, op, v[k], factor)?;
        }
        Ok(result)
    }

    fn inner(at: At, ops: DotOps, a: V, b: V) -> Result<f64, Self::Error> {
        let product = |k: usize| {
            Self::mul(At { component: Some(k), ..at }, ops.base, a[k], b[k])
        };
        let x = product(0)?;
        let y = product(1)?;
        let xy = Self::plus(at, ops.sum_xy, x, y)?;
        let z = product(2)?;
        Self::plus(at, ops.sum_xyz, xy, z)
    }

    fn norm(at: At, ops: DotOps, v: V) -> Result<f64, Self::Error> {
        let squared = Self::inner(at, ops, v, v)?;
        Self::finite(at, ops.base, squared.sqrt())
    }

    fn tangent(at: At, ops: DotOps, v: V) -> Result<V, Self::Error> {
        let len = Self::norm(at, ops, v)?;
        Self::times(at, ops.base, v, 1. / len.max(1e-12))
    }
}

impl Math for Legacy {
    type Error = Infallible;

    fn inspect(
        _: At, _: &'static str, value: f64, _: Evidence, _: bool,
    ) -> Result<f64, Infallible> {
        Ok(value)
    }
}

impl Math for Checked {
    type Error = CableFailure;

    fn inspect(
        at: At, op: &'static str, value: f64, evidence: Evidence, positive: bool,
    ) -> Result<f64, CableFailure> {
        let cause = Cause::ArithmeticBreakdown;
        if !value.is_finite() {
            return Err(CableFailure::Nonfinite(Failure { at, op, cause, evidence }));
        }
        if positive && value <= 0. {
            return Err(reject(at, op, cause, evidence));
        }
        Ok(value)
    }
}

fn infallible<T>(result: Result<T, Infallible>) -> T {
    match result {
        Ok(value) => value,
        Err(never) => match never {},
    }
}

trait LoadTarget<P: Math> {
    fn line(&self) -> &Cable;
    fn write_velocity(&mut self, j: usize, value: V) -> Result<(), P::Error>;
}

impl LoadTarget<Legacy> for Cable {
    fn line(&self) -> &Cable { self }

    fn write_velocity(&mut self, j: usize, value: V) -> Result<(), Infallible> {
        self.v[j] = value;
        Ok(())
    }
}

impl LoadTarget<Checked> for qr::FinalLoop<'_, Cable> {
    fn line(&self) -> &Cable { self.state() }

    fn write_velocity(&mut self, j: usize, value: V) -> Result<(), CableFailure> {
        self.store_velocity(j, value)
    }
}

fn initial_load(bending: V) -> Load {
    Load { force: bending, clearance: f64::INFINITY, ..Load::default() }
}

fn crossing(c: &Config) -> Load {
    Load {
        crossing: true,
        clearance: -0.5 * c.diameter,
        contacts: 1,
        ..Load::default()
    }
}

// Hull overlap has already been checked on the iterative path. The selected
// path has no hull. Only the ordered interior velocity writes are mutable.
fn finish_load<P: Math>(
    target: &mut impl LoadTarget<P>, c: &Config, flow: V, dt: f64, mut out: Load,
) -> Result<(Load, V), P::Error> {
    let n = target.line().edges.len();
    let mut distributed = ZERO;
    for i in 0..n {
        let line = target.line();
        let at = location(Stage::Load, Row::Span(i + 1));
        let e = line.edges[i];
        let dt2 = P::mul(at, "dt squared", dt, dt)?;
        let force = P::over(at, "span force", e.lambda, dt2)?;
        let chord = P::difference(at, "chord", line.x[i + 1], line.x[i])?;
        let ds = P::norm(at, dot_ops!("chord length"), chord)?;
        let unloaded = if i + 1 == n {
            let extra = P::over(at, "end compliance length", c.ea, c.end_stiffness)?;
            P::plus(at, "unloaded length", e.rest, extra)?
        } else {
            e.rest
        };
        let extension = P::minus(at, "extension", ds, e.rest)?;
        let strain = P::over(at, "strain", extension, unloaded)?;
        out.strain = out.strain.max(strain);
        out.peak = out.peak.max(force);
        if i == 0 {
            out.anchor = force.max(0.);
        }
        if i + 1 == n {
            let reaction = P::times(at, "end reaction", e.direction, -force)?;
            distributed = line.end_load::<P>(c, flow, dt)?;
            let end = P::sum(at, "end force", reaction, distributed)?;
            out.force = P::sum(at, "load force", out.force, end)?;
        }
        if i > 0 {
            let here = location(Stage::Velocity, Row::Node(i));
            let delta = P::difference(here, "displacement", line.x[i], line.previous[i])?;
            let inv = P::over(here, "inverse dt", 1., dt)?;
            let value = P::times(here, "interior velocity", delta, inv)?;
            target.write_velocity(i, value)?;
        }
    }
    Ok((out, distributed))
}

fn reserve<T>(op: &'static str, len: usize) -> Result<Vec<T>, CableFailure> {
    let bytes = std::mem::size_of::<T>();
    let failure = || reject(
        location(Stage::Input, Row::Global), op, Cause::CapacityFailure,
        Evidence::Size(len, bytes),
    );
    if len.checked_mul(bytes).map_or(true, |size| size > isize::MAX as usize) {
        return Err(failure());
    }
    let mut buffer = Vec::new();
    buffer.try_reserve_exact(len).map_err(|_| failure())?;
    Ok(buffer)
}

fn copy_buffer<T: Copy>(op: &'static str, data: &[T]) -> Result<Vec<T>, CableFailure> {
    let mut buffer = reserve(op, data.len())?;
    buffer.extend_from_slice(data);
    Ok(buffer)
}

fn fixed_value(at: At, op: &'static str, got: f64, expected: f64) -> Result<(), CableFailure> {
    Checked::finite(at, op, got)?;
    if got != expected {
        return Err(reject(at, op, Cause::InvalidState, Evidence::Values(got, expected)));
    }
    Ok(())
}

impl Cylinder {
    // Nearest point of the *segment* in the finite barrel's axial slab.
    // End caps are outside this contact model.
    fn nearest(&self, a: V, b: V) -> Option<(f64, V)> {
        let q = sub(a, self.center);
        let d = sub(b, a);
        let z = dot(q, self.axis);
        let dz = dot(d, self.axis);
        let mut lo = 0.0_f64;
        let mut hi = 1.0_f64;
        if dz.abs() < 1e-12 {
            if z.abs() > self.half_height {
                return None;
            }
        } else {
            let t0 = (-self.half_height - z) / dz;
            let t1 = (self.half_height - z) / dz;
            lo = lo.max(t0.min(t1));
            hi = hi.min(t0.max(t1));
            if lo > hi {
                return None;
            }
        }
        let r = sub(q, scale(self.axis, z));
        let e = sub(d, scale(self.axis, dz));
        let t = (-dot(r, e) / dot(e, e).max(1e-24)).clamp(lo, hi);
        Some((t, add(r, scale(e, t))))
    }
}

// A tension-only span can go slack: its chord shrinks even though the
// material length does not. Extend the unit tangent smoothly to zero
// with magnitude 2s-s², s = chord/rest. Both the tangent and its derivative
// match the taut branch at s=1. Return the derivative applied to a vector
// so the discrete bending energy has a bounded gradient at a folded span.
fn bending_tangent(d: V, rest: f64) -> (V, impl Fn(V) -> V) {
    let length = mag(d);
    let denom = length.max(rest);
    let s = length / denom;
    let gain = (2. - s) / denom;
    let direction = unit(d);
    (scale(d, gain), move |v| {
        sub(
            scale(v, gain),
            scale(direction, dot(direction, v) * s / denom),
        )
    })
}

// Integral of the linear basis at a over the wet part of ab, divided
// by its full-span integral. A horizontal centreline on the plane is half wet.
fn wet_weight(a: f64, b: f64, level: f64) -> f64 {
    if a == b && a == level {
        return 0.5;
    }
    if a.max(b) <= level {
        return 1.;
    }
    if a.min(b) >= level {
        return 0.;
    }
    let fraction = (level - a) / (b - a);
    if a < level {
        fraction * (2. - fraction)
    } else {
        (1. - fraction).powi(2)
    }
}

impl Cable {
    pub fn new(c: &Config, end: V) -> Result<Self, &'static str> {
        let n = (c.initial_length / c.spacing).ceil() as usize;
        let delta = sub(end, c.anchor);
        let span = mag(delta);
        if span < 1e-5 || span > c.initial_length * 1.01 {
            return Err("invalid initial span");
        }
        let n = if span < c.initial_length - 1e-6 {
            n.max(2)
        } else {
            n
        };
        let mut x: Vec<V> = (0..=n)
            .map(|i| lerp(c.anchor, end, i as f64 / n as f64))
            .collect();
        // A circular arc gives equal chord lengths even with initial slack.
        if span < c.initial_length - 1e-6 {
            let tangent = unit(delta);
            let bias = if tangent[2].abs() > 0.999 {
                [1., 0., 0.]
            } else if c.density * c.displaced_area > c.mass_per_m {
                [0., 0., 1.]
            } else {
                [0., 0., -1.]
            };
            let normal = unit(sub(bias, scale(tangent, dot(tangent, bias))));
            let (mut a, mut b) = (0.0_f64, std::f64::consts::PI);
            let count = n as f64;
            for _ in 0..52 {
                let h = (a + b) * 0.5;
                if h.sin() / (count * (h / count).sin()) > span / c.initial_length {
                    a = h
                } else {
                    b = h
                }
            }
            let radius = span / (2. * b.sin());
            for (i, p) in x.iter_mut().enumerate().take(n).skip(1) {
                let theta = (2. * i as f64 / count - 1.) * b;
                *p = add(
                    add(c.anchor, scale(tangent, span * 0.5 + radius * theta.sin())),
                    scale(normal, radius * (theta.cos() - b.cos())),
                );
            }
        }
        let edge = Edge {
            rest: c.initial_length / n as f64,
            ..Edge::default()
        };
        Ok(Self {
            water_level: None,
            mesh: None,
            hull: None,
            x,
            v: vec![ZERO; n + 1],
            edges: vec![edge; n],
            previous: Vec::new(),
            weights: Vec::new(),
            length: c.initial_length,
        })
    }

    fn split(&mut self, i: usize, f: f64, c: &Config) {
        let rest = self.edges[i].rest;
        let length = mag(sub(self.x[i + 1], self.x[i]));
        // Leave the extension of the compliant fitting at the ROV. Splitting
        // that extension equally would preload the new, much stiffer span.
        let position = if i + 1 == self.edges.len() && length > rest {
            let strain = (length - rest) / (rest + c.ea / c.end_stiffness);
            f * rest * (1. + strain) / length
        } else {
            f
        };
        self.x
            .insert(i + 1, lerp(self.x[i], self.x[i + 1], position));
        self.v
            .insert(i + 1, lerp(self.v[i], self.v[i + 1], position));
        self.edges[i].rest = rest * f;
        self.edges.insert(
            i + 1,
            Edge {
                rest: rest * (1. - f),
                ..Edge::default()
            },
        );
    }

    // Only material at the guide changes. Interior contacts stay on their original spans.
    fn remesh(&mut self, length: f64, c: &Config, posts: &[Cylinder]) {
        let delta = length - self.length;
        self.edges[0].rest += delta;
        self.length = length;
        if delta < 0. {
            while self.edges.len() > 1 {
                // A locally refined span must not be merged and re-split
                // on every reel step. Preserve its position and momentum.
                let pitch = if self.mesh.is_some() || !posts.is_empty() {
                    self.edges[1].rest.min(c.spacing)
                } else {
                    c.spacing
                };
                if self.edges[0].rest >= 0.45 * pitch {
                    break;
                }
                let old = self.edges.remove(0);
                self.edges[0].rest += old.rest;
                self.x.remove(1);
                self.v.remove(1);
            }
        } else if delta > 0. {
            while self.edges[0].rest > 1.55 * c.spacing {
                self.split(0, 1. - c.spacing / self.edges[0].rest, c);
            }
        }
        if posts.is_empty() && self.mesh.is_none() {
            return;
        }
        let mut i = 0;
        while i < self.edges.len() {
            let rest = self.edges[i].rest;
            // At most three halvings of a nominal span near a mesh. A
            // physical lower bound keeps bending stable near fine triangles.
            let refine = rest > (0.125 * c.spacing).max(0.25).max(16. * c.diameter)
                && self
                    .mesh
                    .as_ref()
                    .is_some_and(|m| m.nearest(self.x[i], self.x[i + 1], rest * 0.5).is_some());
            if refine
                || posts.iter().any(|p| {
                    rest > (0.4 * p.radius).max(8. * c.diameter)
                        && p.nearest(self.x[i], self.x[i + 1])
                            .is_some_and(|(_, r)| mag(r) < p.radius + rest * 0.75)
                })
            {
                self.split(i, 0.5, c);
            } else {
                i += 1
            }
        }
    }

    // Half of the last span's distributed load belongs to the prescribed
    // attachment. Its velocity is imposed by Gazebo, so there is no drag solve.
    fn end_load<P: Math>(&self, c: &Config, flow: V, dt: f64) -> Result<V, P::Error> {
        let n = self.edges.len();
        let at = location(Stage::Load, Row::Node(n));
        let chord = P::difference(at, "end chord", self.x[n], self.x[n - 1])?;
        let tangent = P::tangent(at, dot_ops!("end tangent"), chord)?;
        let delta = P::difference(at, "end displacement", self.x[n], self.previous[n])?;
        let inv = P::over(at, "inverse dt", 1., dt)?;
        let velocity = P::times(at, "end velocity", delta, inv)?;
        let relative = P::difference(at, "end relative flow", flow, velocity)?;
        let along = P::inner(at, dot_ops!("end projection"), relative, tangent)?;
        let axial = P::times(at, "end axial", tangent, along)?;
        let normal = P::difference(at, "end normal", relative, axial)?;
        let wet = self.water_level.map_or(1., |level| {
            wet_weight(self.previous[n][2], self.previous[n - 1][2], level)
        });
        let half = P::mul(at, "half density", 0.5, c.density)?;
        let width = P::mul(at, "density diameter", half, c.diameter)?;
        let k = P::mul(at, "wet coefficient", width, wet)?;
        let kn = P::mul(at, "normal coefficient", k, c.cd_normal)?;
        let vn = P::norm(at, dot_ops!("normal speed"), normal)?;
        let fnorm = P::times(at, "normal drag", normal, P::mul(at, "normal factor", kn, vn)?)?;
        let kt = P::mul(at, "axial coefficient", k, c.cd_tangent)?;
        let kt = P::mul(at, "axial circumference", kt, std::f64::consts::PI)?;
        let vt = P::norm(at, dot_ops!("axial speed"), axial)?;
        let ftan = P::times(at, "axial drag", axial, P::mul(at, "axial factor", kt, vt)?)?;
        let mut f = P::sum(at, "combined drag", fnorm, ftan)?;
        let full = P::mul(at, "displacement", c.density, c.displaced_area)?;
        let displaced = P::mul(at, "wet displacement", full, wet)?;
        let z = At { component: Some(2), ..at };
        let excess = P::minus(z, "net mass", displaced, c.mass_per_m)?;
        let gravity = P::mul(z, "net weight", excess, 9.81)?;
        f[2] = P::plus(z, "vertical force", f[2], gravity)?;
        let length = P::mul(at, "last half span", self.edges[n - 1].rest, 0.5)?;
        P::times(at, "end distribution", f, length)
    }

    fn predict(&mut self, c: &Config, flow: V, dt: f64) -> V {
        infallible(self.predict_with::<Legacy>(c, flow, dt))
    }

    fn predict_with<P: Math>(
        &mut self, c: &Config, flow: V, dt: f64,
    ) -> Result<V, P::Error> {
        let n = self.edges.len();
        self.previous.clear();
        self.previous.extend_from_slice(&self.x);
        self.weights.resize(n + 1, 0.);
        self.weights[n] = 0.;
        for i in 1..n {
            let at = location(Stage::Prepared, Row::Node(i));
            let left = P::difference(at, "left chord", self.previous[i], self.previous[i - 1])?;
            let right = P::difference(at, "right chord", self.previous[i + 1], self.previous[i])?;
            let a = P::tangent(at, dot_ops!("left tangent"), left)?;
            let b = P::tangent(at, dot_ops!("right tangent"), right)?;
            let t = P::tangent(at, dot_ops!("tangent"), P::sum(at, "tangent sum", a, b)?)?;
            let sum = P::plus(at, "adjacent rests", self.edges[i - 1].rest, self.edges[i].rest)?;
            let ds = P::mul(at, "tributary length", 0.5, sum)?;
            let wet = self.water_level.map_or(1., |level| {
                let z = self.previous[i][2];
                let left = wet_weight(z, self.previous[i - 1][2], level);
                let right = wet_weight(z, self.previous[i + 1][2], level);
                (left * self.edges[i - 1].rest + right * self.edges[i].rest) / (2. * ds)
            });
            let full = P::mul(at, "displacement", c.density, c.displaced_area)?;
            let displaced = P::mul(at, "wet displacement", full, wet)?;
            let added = P::mul(at, "added mass", c.added_mass, displaced)?;
            let mass = P::plus(at, "linear mass", c.mass_per_m, added)?;
            let lumped = P::mul(at, "node mass", mass, ds)?;
            let inverse = P::over(at, "inverse mass", 1., lumped)?;
            self.weights[i] = P::positive(at, "weight", inverse)?;
            let relative = P::difference(at, "relative flow", flow, self.v[i])?;
            let along = P::inner(at, dot_ops!("projection"), relative, t)?;
            let axial = P::times(at, "axial", t, along)?;
            let normal = P::difference(at, "normal", relative, axial)?;
            let half = P::mul(at, "half density", 0.5, c.density)?;
            let width = P::mul(at, "density diameter", half, c.diameter)?;
            let wet_width = P::mul(at, "wet coefficient", width, wet)?;
            let impulse = P::mul(at, "drag impulse coefficient", wet_width, dt)?;
            let k = P::over(at, "drag coefficient", impulse, mass)?;
            // Implicit damping in each direction prevents drag reversing velocity.
            let drag = |w: V, cd: f64, speed: DotOps, names: [&'static str; 5]|
                -> Result<V, P::Error> {
                let [coefficient, damping, divisor, ratio, increment] = names;
                let factor = P::mul(at, coefficient, k, cd)?;
                let beta = P::mul(at, damping, factor, P::norm(at, speed, w)?)?;
                let denominator = P::plus(at, divisor, 1., beta)?;
                let fraction = P::over(at, ratio, beta, denominator)?;
                P::times(at, increment, w, fraction)
            };
            let dn = drag(normal, c.cd_normal, dot_ops!("normal speed"), [
                "normal coefficient", "normal beta",
                "normal denominator", "normal ratio", "normal drag",
            ])?;
            let ct = P::mul(at, "axial circumference", c.cd_tangent, std::f64::consts::PI)?;
            let da = drag(axial, ct, dot_ops!("axial speed"), [
                "axial coefficient", "axial beta",
                "axial denominator", "axial ratio", "axial drag",
            ])?;
            let dv = P::sum(at, "drag increment", dn, da)?;
            self.v[i] = P::sum(at, "drag velocity", self.v[i], dv)?;
            let z = At { component: Some(2), ..at };
            let excess = P::minus(z, "net mass", displaced, c.mass_per_m)?;
            let gravity = P::mul(z, "net weight", excess, 9.81)?;
            let impulse = P::mul(z, "weight impulse", gravity, dt)?;
            let vz = P::over(z, "vertical increment", impulse, mass)?;
            self.v[i][2] = P::plus(z, "vertical velocity", self.v[i][2], vz)?;
        }
        let mut tip_force = ZERO;
        // Bending energy EI |t_right - t_left|^2 / (2 ds) at each interior vertex.
        if c.ei > 0. {
            for i in 1..n {
                let left = sub(self.x[i], self.x[i - 1]);
                let right = sub(self.x[i + 1], self.x[i]);
                let ds = self.edges[i - 1].rest;
                let ds_next = self.edges[i].rest;
                let (l, left_gradient) = bending_tangent(left, ds);
                let (r, right_gradient) = bending_tangent(right, ds_next);
                let k = 2. * dt * c.ei / (ds + ds_next);
                let difference = scale(sub(l, r), k);
                let a = left_gradient(difference);
                let b = right_gradient(difference);
                if i + 1 == n {
                    // The prescribed endpoint has zero inverse mass but carries the reaction.
                    tip_force = scale(b, 1. / dt);
                }
                self.v[i - 1] = add(self.v[i - 1], scale(a, self.weights[i - 1]));
                self.v[i + 1] = add(self.v[i + 1], scale(b, self.weights[i + 1]));
                self.v[i] = sub(self.v[i], scale(add(a, b), self.weights[i]));
            }
        }
        for i in 1..n {
            let at = location(Stage::Prepared, Row::Node(i));
            let delta = P::times(at, "predicted motion", self.v[i], dt)?;
            self.x[i] = P::sum(at, "predicted position", self.x[i], delta)?;
        }
        Ok(tip_force)
    }

    // Compliant tension constraints. The shared node of neighboring edges
    // gives a tridiagonal system. Slack spans can buckle in contact mode.
    fn stretch(&mut self, dt: f64, c: &Config, paid: f64) {
        let n = self.edges.len();
        let mut last = Edge::default();
        for (i, e) in self.edges.iter_mut().enumerate() {
            let d = sub(self.x[i + 1], self.x[i]);
            let len = mag(d);
            // The strain relief remains compliant even at the minimum payout.
            // Series compliance and implicit Kelvin-Voigt damping on the last span.
            let terminal = i + 1 == n;
            let compliance = e.rest / c.ea + if terminal { 1. / c.end_stiffness } else { 0. };
            let ratio = if terminal {
                c.end_damping / c.end_stiffness / dt
            } else {
                0.
            };
            let alpha = compliance / (dt * dt * (1. + ratio));
            let w = self.weights[i];
            e.direction = unit(d);
            let extension = len - e.rest;
            e.diagonal = w + self.weights[i + 1] + alpha;
            let change = if terminal {
                len - mag(sub(self.previous[i + 1], self.previous[i]))
                    - if i == 0 { paid } else { 0. }
            } else {
                0.
            };
            e.rhs = (extension + ratio * change) / (1. + ratio) - alpha * e.lambda;
            e.next = 0.;
            if !c.resolve_self_contact && extension < 0. && e.lambda == 0. {
                e.rhs = 0.;
                e.direction = ZERO;
            }
            if i > 0 {
                let off = -w * dot(last.direction, e.direction);
                let f = off / last.diagonal;
                e.diagonal -= f * off;
                e.rhs -= f * last.rhs;
                e.next = off;
            }
            last = *e;
        }
        let mut correction = 0.;
        for (i, e) in self.edges.iter_mut().enumerate().rev() {
            let inc = (e.rhs - correction) / e.diagonal;
            // Finite-radius strands buckle at the joints. Keep the material
            // in each span instead of collapsing slack into zero length edges.
            let dl = if c.resolve_self_contact {
                inc
            } else {
                inc.max(-e.lambda)
            };
            correction = e.next * dl;
            e.lambda += dl;
            self.x[i] = add(self.x[i], scale(e.direction, dl * self.weights[i]));
            self.x[i + 1] = sub(self.x[i + 1], scale(e.direction, dl * self.weights[i + 1]));
        }
    }

    fn project(&mut self, c: &Config, i: usize, f: f64, r: V, depth: f64) {
        let wa = (1. - f) * self.weights[i];
        let wb = f * self.weights[i + 1];
        let w = (1. - f) * wa + f * wb;
        if w < 1e-12 {
            return;
        }
        let normal = unit(r);
        let shift = sub(
            lerp(self.x[i], self.x[i + 1], f),
            lerp(self.previous[i], self.previous[i + 1], f),
        );
        let slip = sub(shift, scale(normal, dot(shift, normal)));
        let friction = scale(slip, (c.friction * depth / mag(slip).max(1e-15)).min(1.));
        let impulse = sub(scale(normal, depth), friction);
        self.x[i] = add(self.x[i], scale(impulse, wa / w));
        self.x[i + 1] = add(self.x[i + 1], scale(impulse, wb / w));
    }

    // Frictionless moving hull. Feed equal and opposite force and moment
    // about the attachment to Gazebo together with the terminal reaction.
    fn hull_contact(&mut self, end: V, dt: f64, out: &mut Load, check: bool) {
        let Some(hull) = self.hull else {
            return;
        };
        for i in 0..self.edges.len() {
            let (a, b) = (sub(self.x[i], end), sub(self.x[i + 1], end));
            let Some((f, normal, depth)) = hull.contact(a, b) else {
                continue;
            };
            let wa = (1. - f) * self.weights[i];
            let wb = f * self.weights[i + 1];
            let w = (1. - f) * wa + f * wb;
            if check || w < 1e-12 {
                out.hull_overlap = out.hull_overlap.max(depth);
                continue;
            }
            let delta = scale(normal, depth / w);
            self.x[i] = add(self.x[i], scale(delta, wa));
            self.x[i + 1] = add(self.x[i + 1], scale(delta, wb));
            let reaction = scale(delta, -1. / (dt * dt));
            out.hull_load += mag(reaction);
            out.force = add(out.force, reaction);
            out.hull_moment = add(
                out.hull_moment,
                crate::guard::cross(lerp(a, b, f), reaction),
            );
        }
    }

    fn floor(&mut self, c: &Config, dt: f64, out: &mut Load) {
        let z = c.floor_z + 0.5 * c.diameter;
        for i in 1..self.edges.len() {
            let depth = z - self.x[i][2];
            if depth <= 0. {
                continue;
            }
            let mut slip = sub(self.x[i], self.previous[i]);
            slip[2] = 0.;
            let drag = mag(slip).min(c.friction * depth);
            self.x[i] = sub(self.x[i], scale(unit(slip), drag));
            self.x[i][2] = z;
            let factor = 1. / (self.weights[i] * dt * dt);
            out.floor_load += depth * factor;
            out.floor_drag += drag * factor;
        }
    }

    // Resolve a pair of capsules at their closest barycentric positions.
    // The signed weights apply equal and opposite impulses to the two spans.
    fn separate(&mut self, c: &Config, i: usize, j: usize, dt: f64) -> f64 {
        let (s, t, r) = crate::guard::closest(self.x[i], self.x[i + 1], self.x[j], self.x[j + 1]);
        let depth = c.diameter - mag(r);
        if depth <= 0. || mag(r) < 1e-12 {
            return 0.;
        }
        let terms = [(i, 1. - s), (i + 1, s), (j, t - 1.), (j + 1, -t)];
        let mut inv = 0.;
        let mut relative = ZERO;
        for (k, a) in terms {
            inv += a * a * self.weights[k];
            relative = add(relative, scale(sub(self.x[k], self.previous[k]), a));
        }
        if inv <= 0. {
            return 0.;
        }
        let normal = unit(r);
        let slip = sub(relative, scale(normal, dot(relative, normal)));
        let drag = mag(slip).min(c.friction * depth);
        let correction = sub(scale(normal, depth), scale(unit(slip), drag));
        for (k, a) in terms {
            self.x[k] = add(self.x[k], scale(correction, a * self.weights[k] / inv));
        }
        depth / (inv * dt * dt)
    }

    fn contact(&mut self, c: &Config, post: &Cylinder) {
        for i in 0..self.edges.len() {
            if let Some((f, r)) = post.nearest(self.x[i], self.x[i + 1]) {
                let depth = post.radius + 0.5 * c.diameter - mag(r);
                if depth > 0. {
                    self.project(c, i, f, r, depth);
                }
            }
        }
    }

    fn mesh_contact(&mut self, c: &Config) -> bool {
        let radius = c.diameter * 0.5;
        for i in 0..self.edges.len() {
            let Some(mesh) = &self.mesh else {
                return true;
            };
            if let Some(hit) = mesh.nearest(self.x[i], self.x[i + 1], radius) {
                let dist = mag(hit.offset);
                // A crossing has no unique separation normal. Stop
                // rather than projecting onto an arbitrary side.
                if dist < 1e-10 {
                    return false;
                }
                self.project(c, i, hit.fraction, hit.offset, radius - dist);
            }
        }
        true
    }

    // Only after before_remesh has proved that all optional objects are absent.
    fn fixed_copy(&self, c: &Config, flow: V, end: V, dt: f64) -> Result<Self, CableFailure> {
        let at = location(Stage::Input, Row::Global);
        let n = self.edges.len();
        let nodes = n.checked_add(1).ok_or_else(|| {
            reject(at, "nodes", Cause::CapacityFailure, Evidence::Size(n, 1))
        })?;
        if n == 0 {
            return Err(reject(at, "empty cable", Cause::InvalidState, Evidence::Size(0, 1)));
        }
        // Previous and weights are both empty on creation. After an accepted
        // substep only their boundary invariants matter for the new preparation.
        let old = if self.previous.is_empty() && self.weights.is_empty() { 0 } else { nodes };
        for (op, got, want) in [
            ("positions", self.x.len(), nodes),
            ("velocities", self.v.len(), nodes),
            ("old previous", self.previous.len(), old),
            ("old weights", self.weights.len(), old),
        ] {
            if got != want {
                return Err(reject(at, op, Cause::InvalidState, Evidence::Size(got, want)));
            }
        }
        Checked::vector(at, "flow", flow)?;
        Checked::vector(location(Stage::Input, Row::Node(n)), "end", end)?;
        for (op, value) in [
            ("dt", dt), ("diameter", c.diameter), ("mass per length", c.mass_per_m),
            ("area", c.displaced_area), ("density", c.density), ("ea", c.ea),
            ("end stiffness", c.end_stiffness), ("limit", c.max_tension),
        ] {
            if Checked::finite(at, op, value)? <= 0. {
                return Err(reject(at, op, Cause::InvalidState, Evidence::Values(value, 0.)));
            }
        }
        for (op, value) in [("normal drag", c.cd_normal), ("axial drag", c.cd_tangent)] {
            if Checked::finite(at, op, value)? < 0. {
                return Err(reject(at, op, Cause::InvalidState, Evidence::Values(value, 0.)));
            }
        }
        let guide = location(Stage::Input, Row::Node(0));
        Checked::vector(guide, "anchor", c.anchor)?;
        for k in 0..3 {
            let axis = At { component: Some(k), ..guide };
            fixed_value(axis, "guide", self.x[0][k], c.anchor[k])?;
            fixed_value(axis, "guide velocity", self.v[0][k], 0.)?;
            if old != 0 {
                fixed_value(axis, "prior guide", self.previous[0][k], c.anchor[k])?;
            }
        }
        if old != 0 {
            for j in [0, n] {
                let here = location(Stage::Input, Row::Node(j));
                fixed_value(here, "old boundary weight", self.weights[j], 0.)?;
            }
        }
        for i in 0..n {
            let span = location(Stage::Input, Row::Span(i + 1));
            let rest = Checked::finite(span, "rest", self.edges[i].rest)?;
            if rest <= 0. {
                return Err(reject(span, "rest", Cause::InvalidState, Evidence::Values(rest, 0.)));
            }
            let node = location(Stage::Input, Row::Node(i + 1));
            Checked::vector(node, "old position", self.x[i + 1])?;
            Checked::vector(node, "old velocity", self.v[i + 1])?;
        }
        Ok(Self {
            mesh: None,
            hull: None,
            water_level: None,
            length: self.length,
            x: copy_buffer("copy positions", &self.x)?,
            v: copy_buffer("copy velocities", &self.v)?,
            edges: copy_buffer("copy edges", &self.edges)?,
            previous: reserve("reserve previous", nodes)?,
            weights: reserve("reserve weights", nodes)?,
        })
    }

    fn remesh_and_cross(&mut self, length: f64, c: &Config, posts: &[Cylinder]) -> bool {
        self.remesh(length, c, posts);
        self.mesh.as_ref().is_some_and(|m| {
            self.x
                .windows(2)
                .any(|ab| m.nearest(ab[0], ab[1], 1e-10).is_some())
        })
    }

    fn prescribe<P: Math>(&mut self, end: V, dt: f64) -> Result<(), P::Error> {
        let n = self.edges.len();
        self.x[n] = end;
        let here = location(Stage::Prepared, Row::Node(n));
        let delta = P::difference(here, "end displacement", end, self.previous[n])?;
        let inv = P::over(here, "inverse dt", 1., dt)?;
        self.v[n] = P::times(here, "imposed velocity", delta, inv)?;
        for edge in &mut self.edges {
            edge.lambda = 0.;
        }
        Ok(())
    }

    pub(super) fn try_advance(
        &mut self,
        c: &Config,
        flow: V,
        end: V,
        length: f64,
        posts: &[Cylinder],
        dt: f64,
    ) -> Result<Load, CableFailure> {
        let paid = length - self.length;
        let grid = match qr::before_remesh(qr::Scope {
            old_length: self.length,
            winch_length: length,
            paid,
            posts: posts.len(),
            mesh: self.mesh.is_some(),
            hull: self.hull.is_some(),
            water_level: self.water_level,
            floor_z: c.floor_z,
            resolve_self_contact: c.resolve_self_contact,
            ei: c.ei,
            added_mass: c.added_mass,
            end_damping: c.end_damping,
        })? {
            qr::Gate::BeforeRemesh(_reason) => {
                return Ok(self.advance(c, flow, end, length, posts, dt));
            }
            qr::Gate::Fixed(grid) => grid,
        };

        let mut work = self.fixed_copy(c, flow, end, dt)?;
        if work.remesh_and_cross(length, c, posts) {
            // A real crossing is a physical record. A fixed grid has no mesh.
            return Ok(crossing(c));
        }
        let bending = work.predict_with::<Checked>(c, flow, dt)?;
        work.prescribe::<Checked>(end, dt)?;
        let step = qr::Step {
            anchor: c.anchor,
            end,
            dt,
            ea: c.ea,
            end_stiffness: c.end_stiffness,
            mass_per_m: c.mass_per_m,
            max_tension: c.max_tension,
            length,
            paid,
            bending,
        };
        let prepared = qr::Prepared { original: &*self, work, step };
        let (next, load) = match qr::propose(grid, prepared)? {
            qr::Outcome::Outside(_reason, prepared) => {
                let qr::Prepared { mut work, step, .. } = prepared;
                let load = work.iterate(c, flow, step.end, posts, step.dt, step.paid, step.bending);
                (work, load)
            }
            qr::Outcome::Pending(pending) => {
                let certified = pending.finish(|target| {
                    finish_load::<Checked>(target, c, flow, dt, initial_load(bending))
                })?;
                (certified.work, certified.load)
            }
        };
        *self = next;
        Ok(load)
    }

    pub fn advance(
        &mut self,
        c: &Config,
        flow: V,
        end: V,
        length: f64,
        posts: &[Cylinder],
        dt: f64,
    ) -> Load {
        let paid = length - self.length;
        if self.remesh_and_cross(length, c, posts) {
            return crossing(c);
        }
        let bending = self.predict(c, flow, dt);
        infallible(self.prescribe::<Legacy>(end, dt));
        self.iterate(c, flow, end, posts, dt, paid, bending)
    }

    fn iterate(
        &mut self,
        c: &Config,
        flow: V,
        end: V,
        posts: &[Cylinder],
        dt: f64,
        paid: f64,
        bending: V,
    ) -> Load {
        let mut out = initial_load(bending);
        let mut pairs = Vec::new();
        for _ in 0..c.iterations {
            self.stretch(dt, c, paid);
            for post in posts {
                self.contact(c, post);
            }
            if c.resolve_self_contact {
                crate::guard::visit_pairs(&self.x, c.diameter, |i, j| {
                    pairs.push((i, j));
                    false
                });
                for (i, j) in pairs.drain(..) {
                    out.self_load += self.separate(c, i, j, dt);
                }
            }
            self.hull_contact(end, dt, &mut out, false);
            if c.floor_z.is_finite() {
                self.floor(c, dt, &mut out);
            }
            if !self.mesh_contact(c) {
                return crossing(c);
            }
        }
        self.hull_contact(end, dt, &mut out, true);
        let (mut out, _) = infallible(finish_load::<Legacy>(self, c, flow, dt, out));
        if let Some(mesh) = &self.mesh {
            let radius = c.diameter * 0.5;
            // A node can cross a thin surface and end outside its
            // contact radius in one step. Check its trajectory as well.
            for (&a, &b) in self.previous.iter().zip(&self.x) {
                if mesh.nearest(a, b, 1e-10).is_some() {
                    return crossing(c);
                }
            }
            // On a general surface use the turning of the cable across a
            // connected patch, including entry and exit. No cylinder axis is assumed.
            let mut bend = 0.;
            let mut previous_contact = false;
            let mut previous_direction = ZERO;
            for (i, ab) in self.x.windows(2).enumerate() {
                let limit = radius + out.clearance.max(1e-4);
                let contact = mesh.nearest(ab[0], ab[1], limit).is_some_and(|hit| {
                    let gap = mag(hit.offset) - radius;
                    out.clearance = out.clearance.min(gap);
                    gap < 1e-4
                });
                let dir = unit(sub(ab[1], ab[0]));
                if i > 0 && (contact || previous_contact) {
                    bend += dot(dir, previous_direction).clamp(-1., 1.).acos();
                    out.wrap = out.wrap.max(bend);
                }
                if contact {
                    out.contacts += 1;
                } else {
                    bend = 0.;
                }
                previous_contact = contact;
                previous_direction = dir;
            }
        }
        for p in posts {
            let mut wrap = 0.;
            let mut previous = None;
            for ab in self.x.windows(2) {
                if let Some((_, r)) = p.nearest(ab[0], ab[1]) {
                    let gap = mag(r) - p.radius - c.diameter * 0.5;
                    out.clearance = out.clearance.min(gap);
                    if gap < 1e-4 {
                        out.contacts += 1;
                        // Count the arc between adjacent contact normals. A single
                        // grazing span does not constitute a wrap.
                        let normal = unit(r);
                        if let Some(last) = previous {
                            wrap += dot(last, normal).clamp(-1., 1.).acos();
                        }
                        previous = Some(normal);
                        continue;
                    }
                }
                previous = None;
            }
            out.wrap = out.wrap.max(wrap);
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn config() -> Config {
        Config {
            anchor: ZERO,
            initial_length: 1.,
            min_length: 1.,
            max_length: 300.,
            payout_on: 10.,
            payout_off: 6.,
            payout_speed: 1.2,
            reel_mass: 2.0,
            retrieve_speed: 0.85,
            retrieve_limit: 55.,
            spacing: 2.5,
            substep: 0.002,
            diameter: 0.01,
            mass_per_m: 0.085,
            displaced_area: std::f64::consts::PI * 0.005_f64.powi(2),
            density: 1025.,
            cd_normal: 1.2,
            cd_tangent: 0.02,
            added_mass: 1.,
            ea: 100000.,
            end_stiffness: 5000.,
            end_damping: 70.,
            ei: 0.01,
            gj: 0.05,
            friction: 0.2,
            max_tension: 200.,
            max_twist: 12.,
            max_wrap: 4.71,
            iterations: 4,
            floor_z: f64::NEG_INFINITY,
            resolve_self_contact: false,
            hull_size: ZERO,
            hull_offset: ZERO,
        }
    }

    #[test]
    fn wet_nodal_loads_recover_submerged_length_and_first_moment() {
        for f in [0., 0.1, 0.5, 0.9, 1.] {
            let a = wet_weight(0., 1., f) * 0.5;
            let b = wet_weight(1., 0., f) * 0.5;
            assert!((a + b - f).abs() < 1e-12);
            assert!((b - 0.5 * f * f).abs() < 1e-12);
        }
        assert_eq!(wet_weight(1., 1., 1.), 0.5);
    }

    #[test]
    fn emergent_span_keeps_dry_weight_and_loses_water_drag() {
        let c = config();
        let end = [0., 0., 1.];
        for (level, fraction) in [(-1., 0.), (0.5, 0.25), (2., 1.)] {
            let mut line = Cable::new(&c, end).unwrap();
            line.water_level = Some(level);
            let force = line.advance(&c, [1., 0., 0.], end, 1., &[], 0.001).force;
            let weight = 0.5 * 9.81 * (fraction * c.density * c.displaced_area - c.mass_per_m);
            let drag = fraction * 0.25 * c.density * c.diameter * c.cd_normal;
            assert!((force[2] - weight).abs() < 1e-10);
            assert!((force[0] - drag).abs() < 1e-10);
        }
    }

    #[test]
    fn attachment_reaction_includes_bending_work() {
        let c = Config { spacing: 0.5, ei: 0.2, ..config() };
        let end = [0.8, 0., 0.];
        let mut line = Cable::new(&c, end).unwrap();
        line.x[1] = [0.4, 0.32, 0.];
        let tip = line.x[1];
        let energy = |y| {
            let d = sub(unit(tip), unit(sub([0.8, y, 0.], tip)));
            c.ei * dot(d, d)
        };
        let h = 1e-6;
        let expected = (energy(-h) - energy(h)) / (2. * h);
        let dt = 0.001;
        let load = line.advance(&c, ZERO, end, 1., &[], dt);
        let edge = line.edges[1];
        let transverse = load.force[1] + edge.lambda * edge.direction[1] / (dt * dt);
        assert!((expected - transverse).abs() < 1e-8, "{expected} vs {transverse}");
    }

    #[test]
    fn self_response_conserves_center_of_mass_and_opposes_slide() {
        let c = config();
        let mut line = Cable::new(&c, [1., 0., 0.]).unwrap();
        line.x = vec![
            [-1., 0., 0.],
            [1., 0., 0.],
            [0., -1., 0.008],
            [0., 1., 0.008],
        ];
        line.previous = line.x.clone();
        line.previous[2][0] = -0.002;
        line.previous[3][0] = -0.002;
        line.weights = vec![1.; 4];
        let before = line.x.iter().copied().fold(ZERO, add);
        let load = line.separate(&c, 0, 2, 0.001);
        let after = line.x.iter().copied().fold(ZERO, add);
        assert!(mag(sub(before, after)) < 1e-12);
        assert!((load - 2000.).abs() < 1e-8);
        assert!(line.x[2][0] < 0. && line.x[0][0] > -1.);
        assert!((line.x[2][2] - line.x[0][2] - c.diameter).abs() < 1e-12);
        assert!(line.separate(&c, 0, 2, 0.001) < 1e-8);
    }

    #[test]
    fn seabed_friction_is_bounded_and_only_acts_in_contact() {
        let c = Config {
            floor_z: 0.,
            spacing: 0.5,
            ..config()
        };
        let mut line = Cable::new(&c, [1., 0., 0.]).unwrap();
        line.previous = line.x.clone();
        line.weights = vec![0., 2., 0.];
        line.x[1][0] += 0.1;
        let mut out = Load::default();
        line.floor(&c, 0.01, &mut out);
        assert!((out.floor_load - 25.).abs() < 1e-9);
        assert!((out.floor_drag - 5.).abs() < 1e-9);
        assert!((line.x[1][0] - 0.599).abs() < 1e-9);
        assert_eq!(line.x[1][2], 0.005);
        line.x[1][2] = 0.1;
        let mut out = Load::default();
        line.floor(&c, 0.01, &mut out);
        assert_eq!(out.floor_load, 0.);
        assert_eq!(out.floor_drag, 0.);
    }

    #[test]
    fn slack_arc_follows_net_buoyancy() {
        let end = [0.8, 0., 0.];
        for mass in [0.045, 0.050, 0.055] {
            let c = Config {
                spacing: 0.05,
                mass_per_m: mass,
                displaced_area: 0.00005,
                density: 1000.,
                ..config()
            };
            let line = Cable::new(&c, end).unwrap();
            assert_eq!(line.x[0], c.anchor);
            assert_eq!(*line.x.last().unwrap(), end);
            let mid = line.x[line.x.len() / 2][2];
            assert!(if mass < 0.05 { mid > 0. } else { mid < 0. });
            for edge in line.x.windows(2) {
                assert!((mag(sub(edge[1], edge[0])) - c.spacing).abs() < 1e-10);
            }
        }
    }

    #[test]
    fn buckled_line_preserves_length_of_slack_spans() {
        let c = Config {
            spacing: 0.1,
            resolve_self_contact: true,
            ei: 0.005,
            ..config()
        };
        let mut line = Cable::new(&c, [0.7, 0., 0.]).unwrap();
        for _ in 0..500 {
            line.advance(&c, ZERO, [0.5, 0., 0.], 1., &[], 0.001);
        }
        let length: f64 = line.x.windows(2).map(|ab| mag(sub(ab[0], ab[1]))).sum();
        assert!((length - 1.).abs() < 0.002, "measured {length}");
    }

    #[test]
    fn end_reaction_matches_half_span_weight_buoyancy_and_drag() {
        let end = [1., 0., 0.];
        for mass in [0.075, 0.085] {
            let c = Config {
                mass_per_m: mass,
                ..config()
            };
            for speed in [-0.5_f64, 0., 0.5] {
                let mut line = Cable::new(&c, end).unwrap();
                let load = line.advance(&c, [0., speed, 0.], end, 1., &[], c.substep);
                let lift = (1025. * std::f64::consts::PI * 0.005_f64.powi(2) - mass) * 9.81;
                assert!((load.force[2] - 0.5 * lift).abs() < 1e-10);
                assert!(
                    (load.force[1] - 0.25 * 1025. * 1.2 * 0.01 * speed * speed.abs()).abs() < 1e-10
                );
                assert_eq!(load.anchor, 0.);
            }
        }
    }

    #[test]
    fn payout_and_retrieval_preserve_unstretched_length() {
        let c = config();
        let mut line = Cable::new(&c, [1., 0., 0.]).unwrap();
        for length in (1..=300).chain((1..300).rev()) {
            line.remesh(length as f64, &c, &[]);
            assert!(line.edges.iter().all(|edge| edge.rest > 0.));
            assert!(
                (line.edges.iter().map(|edge| edge.rest).sum::<f64>() - length as f64).abs() < 1e-9
            );
            assert_eq!(line.edges.len() + 1, line.x.len());
        }
        assert_eq!(line.x.len(), 2);
    }

    #[test]
    fn splitting_a_loaded_terminal_span_preserves_tension() {
        let c = config();
        let tension = 25.;
        let extension = tension * (1. / c.ea + 1. / c.end_stiffness);
        let mut line = Cable::new(&c, [1. + extension, 0., 0.]).unwrap();
        line.split(0, 0.5, &c);
        let strain = (line.x[1][0] - line.edges[0].rest) / line.edges[0].rest;
        assert!((strain * c.ea - tension).abs() < 1e-8);
    }

    #[test]
    fn no_compression_or_impossible_initial_span() {
        let c = config();
        assert!(Cable::new(&c, [2., 0., 0.]).is_err());
        let mut line = Cable::new(&c, [1., 0., 0.]).unwrap();
        let load = line.advance(&c, ZERO, [0.999, 0., 0.], 1., &[], c.substep);
        assert_eq!(load.peak, 0.);
        assert!(load.force[0] >= 0.); // Only the drag opposing shortening.
    }

    // Patch covering the middle of a 1 m line, clear of both attachments.
    fn patch(z: f64) -> Mesh {
        Mesh::new(&[[0.1, -1., z], [0.9, -1., z], [0.5, 1., z]]).unwrap()
    }

    #[test]
    fn mesh_refinement_and_sliding_friction() {
        let mut slip = Vec::new();
        for friction in [0., 0.2] {
            let c = Config {
                friction,
                ..config()
            };
            let end = [1., 0., 0.];
            let mut line = Cable::new(&c, end).unwrap();
            line.mesh = Some(patch(-0.004));
            line.remesh(1., &c, &[]);
            assert_eq!(line.edges.len(), 4);
            line.v[2] = [0., 0.2, 0.];
            let load = line.advance(&c, ZERO, end, 1., &[], c.substep);
            assert!(
                load.contacts > 0 && load.clearance.abs() < 1e-5,
                "gap {}",
                load.clearance
            );
            assert!(line.x[2][2] > 0.);
            slip.push(line.x[2][1]);
        }
        assert!(slip[1] >= 0. && slip[1] < slip[0]);
    }

    #[test]
    fn neutral_profile_has_zero_fresh_water_load_and_positive_salt_water_load() {
        let mut c = Config {
            diameter: 0.0076,
            mass_per_m: 0.043,
            displaced_area: 0.000043,
            ..config()
        };
        let end = [1., 0., 0.];
        let mut line = Cable::new(&c, end).unwrap();
        let lift = line.advance(&c, ZERO, end, 1., &[], c.substep).force[2];
        assert!((lift - 0.5 * 9.81 * 0.001075).abs() < 1e-12);
        c.density = 1000.;
        assert!(line.advance(&c, ZERO, end, 1., &[], c.substep).force[2].abs() < 1e-12);
    }

    #[test]
    fn slack_at_the_reel_does_not_produce_an_impulse() {
        let c = Config {
            initial_length: 0.6,
            min_length: 0.6,
            spacing: 0.25,
            ei: 0.54,
            mass_per_m: 0.043,
            diameter: 0.0076,
            displaced_area: 0.000043,
            density: 1000.,
            ..config()
        };
        let mut line = Cable::new(&c, [0.6, 0., 0.]).unwrap();
        // A compressed span can have an arbitrarily short chord after overrun.
        line.x[1] = [0., 1e-5, 0.];
        line.x[2] = [0.19, 0., 0.];
        line.x[3] = [0.38, 0., 0.];
        line.predict(&c, ZERO, 0.001);
        for i in 1..3 {
            assert!(
                mag(line.v[i]) < 3.,
                "unbounded bending kick {:?}",
                line.v[i]
            );
        }
    }

    #[test]
    fn thin_post_does_not_trip_a_straight_clear_line() {
        let c = config();
        let post = Cylinder {
            center: [0.5, 0.016, 0.],
            axis: [0., 0., 1.],
            radius: 0.01,
            half_height: 1.,
        };
        let mut line = Cable::new(&c, [1., 0., 0.]).unwrap();
        line.remesh(1., &c, &[post]);
        assert!(!crate::guard::self_contact(&line.x, c.diameter));
    }

    #[test]
    fn splitting_moving_end_keeps_transverse_velocity() {
        let c = config();
        let mut line = Cable::new(&c, [1., 0., 0.]).unwrap();
        line.advance(&c, ZERO, [1., 0.001, 0.], 1., &[], 0.002);
        line.split(0, 0.5, &c);
        assert!((line.v[1][1] - 0.25).abs() < 1e-5);
    }

    #[test]
    fn clear_mesh_has_a_gap_and_no_force_change() {
        let c = config();
        let end = [1., 0., 0.];
        let mut line = Cable::new(&c, end).unwrap();
        line.mesh = Some(patch(-2.));
        let load = line.advance(&c, ZERO, end, 1., &[], c.substep);
        let reference = Cable::new(&c, end)
            .unwrap()
            .advance(&c, ZERO, end, 1., &[], c.substep);
        assert_eq!(load.force, reference.force);
        assert_eq!(load.contacts, 0);
        assert_eq!(load.clearance, 2. - c.diameter * 0.5);
        assert_eq!(line.edges.len(), 1);
    }

    #[test]
    fn initial_intersection_stops_without_ejecting_the_line() {
        use crate::{tether_set_mesh, Input, Output, System};
        let c = config();
        let input = Input {
            end: [1., 0., 0.],
            rotation: [1., 0., 0., 0.],
            flow: ZERO,
            dt: c.substep,
            retrieve: false,
        };
        let mut system = System::new(c, input.end).unwrap();
        let face = [[0.37, -1., -1.], [0.37, 1., -1.], [0.37, 0., 1.]];
        unsafe {
            assert!(tether_set_mesh(&mut system, face.as_ptr(), face.len()));
            assert!(!tether_set_mesh(&mut system, face.as_ptr(), 2));
        }
        let mut out = Output::default();
        assert_eq!(system.step(&input, &[], &mut out), Err("penetration"));
        assert_eq!(out.gap, -c.diameter * 0.5);
        assert_eq!(out.peak, 0.);
    }

    #[test]
    fn retrieving_near_mesh_keeps_interior_contact() {
        let c = Config {
            min_length: 0.5,
            ..config()
        };
        let mut line = Cable::new(&c, [1., 0., 0.]).unwrap();
        line.mesh = Some(patch(-0.005));
        line.remesh(1., &c, &[]);
        line.v[1] = [0., 0.05, 0.];
        line.remesh(0.999, &c, &[]);
        assert_eq!(line.v[1], [0., 0.05, 0.]);
    }
}
