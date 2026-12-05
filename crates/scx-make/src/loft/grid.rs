// Written for solidcorex. Apache-2.0.
//! The faces of a loft's skin (research 75 §4, task MK10; sheets, `PF123`): the skin cut at
//! parameters along its sections and across them, one face per cell, with the edges between
//! the faces shared and every pcurve an iso-line. A solid's walls and a lofted sheet are both
//! written here.
//!
//! A sheet's flat walls are planes: a cell whose control points all lie within the zone of one
//! plane, so the wall does too (its weights are positive, and it is in their hull). An edge
//! between flat walls only, or at the rim of one, whose control points run one way along their
//! chord is a line; any other edge is the skin's iso-line.

use std::sync::Arc;

use scx_brep::{EdgeId, EdgeUse, FaceId, LoopRecord, UseGeom, VertexId};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Plane, Surface};

use super::error::{LoftDefect, LoftError, LoftRefusal};
use crate::assembly::Assembly;
use crate::error::{Defect, MakeError};
use crate::face_nurbs::face_surface;

/// A skin, `u` along its sections and `v` across them, and where it is cut into faces.
pub(super) struct Grid<'a> {
    pub(super) skin: &'a NurbsSurface<3>,
    /// The columns' bounds in `u`, the domain's ends among them.
    pub(super) us: &'a [f64],
    /// The bands' bounds in `v`, the domain's ends among them.
    pub(super) vs: &'a [f64],
    /// The sections are closed: the last column runs on into the first.
    pub(super) round: bool,
    /// The last section is the first: the last band runs on into the first.
    pub(super) across: bool,
    /// The sides that are points.
    pub(super) points: Points,
    /// The distance (mm) within which a wall is flat and an edge straight; `None` to write
    /// every wall as its piece of the skin (a solid's).
    pub(super) flat: Option<f64>,
}

/// The sides of a skin that are collapsed on a point, and the point: its first and last row
/// (across), and an open skin's first and last column.
pub(super) struct Points {
    pub(super) rows: [Option<Point3>; 2],
    pub(super) columns: [Option<Point3>; 2],
}

/// A [`Grid`]'s faces, and the edges along its first and last row.
pub(super) struct Cells {
    /// Column after column, each from the first band to the last.
    pub(super) faces: Vec<FaceId>,
    /// The first row's edges and the last's (none at a tip, and none for the last when it is
    /// the first), column after column.
    pub(super) rows: [Vec<EdgeId>; 2],
}

const fn bad() -> MakeError {
    MakeError::Loft(LoftError::Defect(LoftDefect::Matching))
}

fn span(a: f64, b: f64) -> Result<Extent1d, MakeError> {
    Extent1d::new(a, b).ok_or(MakeError::Defect(Defect::Interval))
}

fn line(o: Point2, d: Vec2, interval: Extent1d) -> Result<UseGeom, MakeError> {
    Ok(UseGeom::Pcurve {
        curve: Curve2::Line(Line2::new(o, d)?),
        interval,
    })
}

/// One cell of the grid: its piece of the skin and, when it is flat, its plane.
struct Wall {
    skin: NurbsSurface<3>,
    plane: Option<Plane>,
    /// The sides that run straight, in the order `v0`, `u1`, `v1`, `u0`.
    straight: [bool; 4],
}

impl Grid<'_> {
    /// Writes the faces into `asm`.
    ///
    /// The order the entities are made in: the vertices of the sides that are points; each
    /// column's vertices by level; each column's edges along the rows by level and then across
    /// by band (an open skin's last column across after them); and the faces.
    pub(super) fn write(&self, asm: &mut Assembly<'_>) -> Result<Cells, MakeError> {
        let (n, bands) = (
            self.us.len().saturating_sub(1),
            self.vs.len().saturating_sub(1),
        );
        if n == 0 || bands == 0 {
            return Err(bad());
        }
        let walls = self.walls()?;
        let wall = |j: usize, i: usize| walls.get(j * bands + i).ok_or(bad());
        let failed = |e| MakeError::from(LoftError::from(e));
        let mut at = |p: Option<Point3>| p.map(|p| asm.vertex(p)).transpose();
        let [low, high] = self.points.rows;
        let [left, right] = self.points.columns;
        let (row_points, column_points) = ([at(low)?, at(high)?], [at(left)?, at(right)?]);
        let row_point = |i: usize| match i {
            0 => row_points[0],
            i if i == bands => row_points[1],
            _ => None,
        };
        let column_point = |j: usize| match j {
            0 => column_points[0],
            j if j == n => column_points[1],
            _ => None,
        };
        let levels = if self.across { bands } else { bands + 1 };
        let rows = self
            .vs
            .iter()
            .enumerate()
            .take(levels)
            .map(|(i, &v)| match row_point(i) {
                Some(_) => Ok(None),
                None => self.skin.iso(ParamAxis::V, v).map(|c| Some(Arc::new(c))),
            })
            .collect::<Result<Vec<_>, _>>()
            .map_err(failed)?;
        let lines = if self.round { n } else { n + 1 };
        let mut corners: Vec<Vec<VertexId>> = Vec::with_capacity(lines);
        for (j, &u) in self.us.iter().enumerate().take(lines) {
            let side = if j == n {
                Approach::Below
            } else {
                Approach::Above
            };
            let mut column = Vec::with_capacity(levels);
            for (i, row) in rows.iter().enumerate() {
                column.push(match (row_point(i).or_else(|| column_point(j)), row) {
                    (Some(v), _) => v,
                    (None, Some(row)) => asm.vertex(point(row, u, side)?)?,
                    (None, None) => return Err(bad()),
                });
            }
            corners.push(column);
        }
        let corner = |j: usize, i: usize| {
            let column = corners.get(j % lines).ok_or(bad())?;
            column.get(i % levels).copied().ok_or(bad())
        };
        // The edge is straight, and no wall it bounds is on the skin.
        let is_line = |beside: [Option<(usize, usize, usize)>; 2]| {
            beside.into_iter().flatten().all(|(j, i, side)| {
                walls.get(j * bands + i).is_some_and(|w| {
                    w.plane.is_some() && w.straight.get(side).copied().unwrap_or(false)
                })
            })
        };
        let mut along: Vec<Vec<Option<EdgeId>>> = vec![Vec::with_capacity(n); levels];
        let mut across: Vec<Vec<Option<EdgeId>>> = Vec::with_capacity(lines);
        for (j, &u) in self.us.iter().enumerate().take(lines) {
            if let Some(&next) = self.us.get(j + 1) {
                let on = span(u, next)?;
                for (i, (row, made)) in rows.iter().zip(&mut along).enumerate() {
                    let Some(row) = row else {
                        made.push(None);
                        continue;
                    };
                    let ends = [corner(j, i)?, corner(j + 1, i)?];
                    let below = match i.checked_sub(1) {
                        None if self.across => Some(bands - 1),
                        below => below,
                    };
                    let below = below.map(|i| (j, i, 2));
                    let above = (i < bands).then_some((j, i, 0));
                    let curve = if is_line([below, above]) {
                        straight_between(asm, ends)?
                    } else {
                        (Curve::Nurbs(Arc::clone(row)), on)
                    };
                    made.push(Some(asm.edge(curve.0, curve.1, ends)?));
                }
            }
            if column_point(j).is_some() {
                across.push(vec![None; bands]);
                continue;
            }
            let column = Arc::new(self.skin.iso(ParamAxis::U, u).map_err(failed)?);
            let mut made = Vec::with_capacity(bands);
            for (i, w) in self.vs.windows(2).enumerate() {
                let &[a, b] = w else { return Err(bad()) };
                let ends = [corner(j, i)?, corner(j, i + 1)?];
                let before = match j.checked_sub(1) {
                    None if self.round => Some(n - 1),
                    before => before,
                };
                let curve = if is_line([before.map(|j| (j, i, 1)), (j < n).then_some((j, i, 3))]) {
                    straight_between(asm, ends)?
                } else {
                    (Curve::Nurbs(Arc::clone(&column)), span(a, b)?)
                };
                made.push(Some(asm.edge(curve.0, curve.1, ends)?));
            }
            across.push(made);
        }
        let (x, y) = (Vec2::new(1.0, 0.0), Vec2::new(0.0, 1.0));
        let mut faces = Vec::with_capacity(n * bands);
        for (j, u) in self.us.windows(2).enumerate() {
            for (i, v) in self.vs.windows(2).enumerate() {
                let (&[u0, u1], &[v0, v1]) = (u, v) else {
                    return Err(bad());
                };
                let wall = wall(j, i)?;
                let row = |i: usize| {
                    let made = along.get(i % levels).ok_or(bad())?;
                    made.get(j).copied().ok_or(bad())
                };
                let column = |j: usize| {
                    let made = across.get(j % lines).ok_or(bad())?;
                    made.get(i).copied().ok_or(bad())
                };
                // The four sides round the cell: the edge, its sense and its pcurve as the
                // skin has it, or, for a side that is a point, its vertex and the face's own
                // collapsed edge over its length.
                let sides = [
                    (row(i)?, Sense::Forward, Point2::new(0.0, v0), x, (u0, u1)),
                    (
                        column(j + 1)?,
                        Sense::Forward,
                        Point2::new(u1, 0.0),
                        y,
                        (v0, v1),
                    ),
                    (
                        row(i + 1)?,
                        Sense::Reversed,
                        Point2::new(0.0, v1),
                        x,
                        (u0, u1),
                    ),
                    (
                        column(j)?,
                        Sense::Reversed,
                        Point2::new(u0, 0.0),
                        y,
                        (v0, v1),
                    ),
                ];
                if let Some(plane) = wall.plane {
                    let ring: Vec<(EdgeId, Sense)> = sides
                        .iter()
                        .filter_map(|&(e, sense, ..)| e.map(|e| (e, sense)))
                        .collect();
                    faces.push(asm.face(Surface::Plane(plane), &[ring])?);
                    continue;
                }
                let points = [
                    (Point2::new(u0, v0), x, row_point(i)),
                    (Point2::new(u1, v0), y, column_point(j + 1)),
                    (Point2::new(u1, v1), -x, row_point(i + 1)),
                    (Point2::new(u0, v1), -y, column_point(j)),
                ];
                let mut uses = Vec::with_capacity(4);
                for ((e, sense, o, d, (a, b)), (start, way, vertex)) in
                    sides.into_iter().zip(points)
                {
                    uses.push(match (e, vertex) {
                        (Some(e), _) => EdgeUse::new(e, sense, line(o, d, span(a, b)?)?),
                        (None, Some(v)) => EdgeUse::new(
                            asm.collapsed(v)?,
                            Sense::Forward,
                            line(start, way, span(0.0, b - a)?)?,
                        ),
                        (None, None) => return Err(bad()),
                    });
                }
                faces.push(asm.face_records(
                    face_surface(Arc::new(wall.skin.clone())),
                    vec![LoopRecord::new(uses)],
                )?);
            }
        }
        let mut row = |i: usize| -> Vec<EdgeId> {
            along
                .get_mut(i)
                .map(core::mem::take)
                .into_iter()
                .flatten()
                .flatten()
                .collect()
        };
        Ok(Cells {
            faces,
            rows: [row(0), row(bands)],
        })
    }

    /// The cells, column after column, each from the first band to the last.
    fn walls(&self) -> Result<Vec<Wall>, MakeError> {
        let mut out = Vec::new();
        for (j, u) in self.us.windows(2).enumerate() {
            for (i, v) in self.vs.windows(2).enumerate() {
                let (&[u0, u1], &[v0, v1]) = (u, v) else {
                    return Err(bad());
                };
                let cell = Extent2d::from_bounds(u0, v0, u1, v1)
                    .ok_or(MakeError::Defect(Defect::Interval))?;
                let skin = self
                    .skin
                    .restrict(&cell)
                    .map_err(|e| MakeError::from(LoftError::from(e)))?;
                let mut wall = Wall {
                    skin,
                    plane: None,
                    straight: [false; 4],
                };
                if let Some(zone) = self.flat {
                    let refused = |r| MakeError::from(LoftError::Refused(r));
                    let sides = wall.sides();
                    let declared = [
                        i == 0 && self.points.rows[0].is_some(),
                        j + 2 == self.us.len() && self.points.columns[1].is_some(),
                        i + 2 == self.vs.len() && self.points.rows[1].is_some(),
                        j == 0 && self.points.columns[0].is_some(),
                    ];
                    let met = |(side, &declared): (&Vec<Point3>, &bool)| {
                        !declared && one_point(side, zone)
                    };
                    if sides.iter().zip(&declared).any(met) {
                        return Err(refused(LoftRefusal::SectionsMeet { at: [u0, v0] }));
                    }
                    // A wall that closes on itself is no region of a plane.
                    let closed =
                        (self.round && self.us.len() == 2) || (self.across && self.vs.len() == 2);
                    if !closed {
                        wall.flatten(&sides, zone)
                            .map_err(|Folded| refused(LoftRefusal::Folded { at: [u0, v0] }))?;
                    }
                }
                out.push(wall);
            }
        }
        Ok(out)
    }
}

/// A flat wall whose sides cross, or that has no area.
struct Folded;

impl Wall {
    /// The control points of the four sides round the wall: `v0`, `u1`, `v1`, `u0`, each the
    /// way the loop runs.
    fn sides(&self) -> [Vec<Point3>; 4] {
        let net = self.skin.points();
        let (u, v) = (net.nrows() - 1, net.ncols() - 1);
        let side = |count: usize, at: &dyn Fn(usize) -> (usize, usize)| {
            (0..=count)
                .filter_map(|k| {
                    let (i, j) = at(k);
                    net.get(i, j).copied().map(Point3::from_array)
                })
                .collect()
        };
        [
            side(u, &|k| (k, 0)),
            side(v, &|k| (u, k)),
            side(u, &|k| (u - k, v)),
            side(v, &|k| (0, v - k)),
        ]
    }

    /// Gives the wall its plane when it is flat within `zone`, facing the way the skin does.
    fn flatten(&mut self, sides: &[Vec<Point3>; 4], zone: f64) -> Result<(), Folded> {
        let corners: Vec<Point3> = sides.iter().filter_map(|s| s.first().copied()).collect();
        let ring: Vec<Point3> = sides
            .iter()
            .flat_map(|s| s.iter().take(s.len() - 1).copied())
            .collect();
        let net = self.skin.points().points();
        let all = || net.iter().map(|&p| Point3::from_array(p));
        let middle = mean(&ring);
        let mut twice = Vec3::new(0.0, 0.0, 0.0);
        for (&p, &q) in ring.iter().zip(ring.iter().cycle().skip(1)) {
            twice += (p - middle).cross(q - middle);
        }
        let area = twice.length() > zone * zone;
        // With no area round the ring, the plane of the widest pair of points from the middle.
        let across = if area {
            twice
        } else {
            let far = all().map(|p| p - middle).max_by(longer).unwrap_or(twice);
            all()
                .map(|p| far.cross(p - middle))
                .max_by(longer)
                .unwrap_or(twice)
        };
        let Some(normal) = across.normalized().map(Vec3::from) else {
            return Err(Folded);
        };
        if all().any(|p| (p - middle).dot(normal).abs() > zone) {
            return Ok(());
        }
        self.straight = [0, 1, 2, 3].map(|k| sides.get(k).is_some_and(|s| straight(s, zone)));
        let Some(x) = sides
            .iter()
            .filter_map(|s| Some(*s.last()? - *s.first()?))
            .max_by(longer)
        else {
            return Err(Folded);
        };
        let quad = self.straight.iter().all(|&s| s);
        if !area || (quad && crosses(&corners, normal)) {
            return Err(Folded);
        }
        let frame = Frame::new(middle, normal, x).ok_or(Folded)?;
        self.plane = Some(Plane::new(frame));
        Ok(())
    }
}

fn longer(a: &Vec3, b: &Vec3) -> core::cmp::Ordering {
    a.length_squared().total_cmp(&b.length_squared())
}

pub(super) fn mean(points: &[Point3]) -> Point3 {
    let sum = points
        .iter()
        .fold(Vec3::new(0.0, 0.0, 0.0), |s, &p| s + (p - Point3::ORIGIN));
    Point3::ORIGIN + sum / points.len().max(1) as f64
}

/// Whether the points are one within `zone` of the first.
pub(super) fn one_point(points: &[Point3], zone: f64) -> bool {
    points
        .first()
        .is_some_and(|&a| points.iter().all(|p| p.distance(a) <= zone))
}

/// Whether the control points run one way along the chord of their ends, within `zone` of it.
fn straight(points: &[Point3], zone: f64) -> bool {
    let (Some(&a), Some(&b)) = (points.first(), points.last()) else {
        return false;
    };
    let chord = b - a;
    let Some(way) = chord.normalized().map(Vec3::from) else {
        // A side that is a point is on every line through it.
        return one_point(points, zone);
    };
    let mut reached = 0.0;
    points.iter().all(|&p| {
        let t = (p - a).dot(way);
        let on = (p - a - way * t).length() <= zone && t >= reached - zone;
        reached = reached.max(t);
        on && t <= chord.length() + zone
    })
}

/// Whether two opposite sides of the quadrilateral `corners` cross, seen along `normal`.
fn crosses(corners: &[Point3], normal: Vec3) -> bool {
    let &[a, b, c, d] = corners else { return false };
    let left = |p: Point3, q: Point3, r: Point3| (q - p).cross(r - p).dot(normal);
    let cut =
        |p, q, r, s| left(p, q, r) * left(p, q, s) < 0.0 && left(r, s, p) * left(r, s, q) < 0.0;
    cut(a, b, c, d) || cut(b, c, d, a)
}

/// The line between two vertices.
fn straight_between(
    asm: &Assembly<'_>,
    [a, b]: [VertexId; 2],
) -> Result<(Curve, Extent1d), MakeError> {
    let (p, q) = (asm.point(a)?, asm.point(b)?);
    Ok((Curve::Line(Line::new(p, q - p)?), span(0.0, 1.0)?))
}

fn point(c: &NurbsCurve<3>, u: f64, side: Approach) -> Result<Point3, MakeError> {
    c.point(u, side)
        .map(Point3::from_array)
        .map_err(|e| MakeError::from(LoftError::from(e)))
}
