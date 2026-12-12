/*!
Defines the [`Shape`] type, a [`Composite`] representing the external boundaries
of an object in 2D space.

A [`Shape`] is made up of multiple [`Contour`]s, where one contour describes the
object extents ("outer contour"), whereas all other contours define "holes"
within the object.

Most users should interact with this module through the [`Shape`] type
itself; see its documentation for details on construction, invariants, and
usage.
 */

use crate::CentroidData;
use crate::Context;
use crate::WithContext;
use crate::composite::*;
use crate::contour::Contour;
use crate::error::ShapeConstructorError;
use crate::geometry::GeometryRef;
use crate::polysegment::Polysegment;
use crate::segment::{Segment, SegmentRef};
use crate::{DEFAULT_EPSILON, DEFAULT_MAX_RELATIVE};
use bounding_box::{BoundingBox, ToBoundingBox};
#[cfg(feature = "rayon")]
use rayon::prelude::*;

#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

/**
A collection of [`Contour`]s which describe the boundaries / extents of a
geometric body in 2D space.

*/
#[doc = ""]
#[cfg_attr(feature = "doc-images", doc = "![Shape example][example_shape]")]
#[cfg_attr(
    feature = "doc-images",
    embed_doc_image::embed_doc_image("example_shape", "docs/img/example_shape.svg")
)]
#[cfg_attr(
    not(feature = "doc-images"),
    doc = "**Doc images not enabled**. Compile docs with
    `cargo doc --features 'doc-images'` and Rust version >= 1.54."
)]
/**

A [`Shape`] always has at least one [`Contour`] which describes the outer
extents of the body represented. Any additional contours are interpreted
as "holes" within the "outer" contour. These contours need to fulfill the
following invariants:
- The outer contour contains all holes (see [`Contour::contains`]).
- No hole may contain another hole
- No contour may intersect with itself or any other contour.
- No contour can be empty (i.e. contain no [`Segment`](Segment)).

# Constructing and modifying a shape

The standard constructor which checks all the aforementioned invariants is
[`new`](Shape::new), which takes a [`Vec<Contour`](Contour), interprets the first
element as the outer contour and all other elements as holes. Alternatively, a
shape can be constructed from its outer contour via
[`from_outer`](Shape::from_outer) and holes can be added incrementally with
[`add_hole`](Shape::add_hole). Holes can also be removed with
[`remove_hole`](Shape::remove_hole).

# Access of individual contours and segments

Individual segments can be retrieved with [`Composite::segment`]. The outer
contour is available with [`contour`](Shape::contour) method, while a slice
of all holes can be accessed with [`holes`](Shape::holes). The
[`contours`](Shape::contours) method returns a slice where the first element is
the outer contour and all other elements are the holes. A shape can also be
converted into the underlying [`Vec<Contour>`](Contour) with its [`From`]
implementation.

# Serialization and deserialization

When the `serde` feature is enabled, a shape can be serialized and
deserialized using the [serde] crate. It uses the same serialized
representation as a [`Vec<Contour>`].
 */
#[derive(Debug, Clone)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize))]
pub struct Shape(Vec<Contour>);

impl Shape {
    /**
    Creates a new [`Shape`] out of the given `contours`. The first element is
    interpreted as the outer contour of the shape, the other elements are
    interpreted as holes.

    The given vector of [`Contour`]s must fulfill the following conditions:
    - It must not be empty.
    - None of its elements (contours) must be empty.
    - None of the contours must intersect itself or each other.
    - The first ("outer") contour must contain all other contours / "holes".
    - No hole is contained within another hole.

    # Examples

    ```
    use planar_geo::prelude::*;

    // Shape fulfills all conditions
    let vertices = &[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let c1 = Contour::new(Polysegment::from_points(vertices));
    let vertices = &[[0.1, 0.1], [0.9, 0.1], [0.9, 0.9], [0.1, 0.9]];
    let c2 = Contour::new(Polysegment::from_points(vertices));
    assert!(Shape::new(vec![c1, c2]).is_ok());

    // Given vector is empty
    assert!(Shape::new(Vec::new()).is_err());

    // One of the contours is empty
    let vertices = &[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let c1 = Contour::new(Polysegment::from_points(vertices));
    let c2 = Contour::new(Polysegment::new());
    assert!(Shape::new(vec![c1, c2]).is_err());

    // The contours intersect
    let vertices = &[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let c1 = Contour::new(Polysegment::from_points(vertices));
    let vertices = &[[0.1, 0.1], [1.1, 0.1], [1.1, 0.9], [0.1, 0.9]];
    let c2 = Contour::new(Polysegment::from_points(vertices));
    assert!(Shape::new(vec![c1, c2]).is_err());

    // Second contour is not inside the first contour
    let vertices = &[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let c1 = Contour::new(Polysegment::from_points(vertices));
    let vertices = &[[1.0, 0.1], [2.0, 0.1], [2.0, 0.9], [1.0, 0.9]];
    let c2 = Contour::new(Polysegment::from_points(vertices));
    assert!(Shape::new(vec![c1, c2]).is_err());
    ```
     */
    pub fn new(contours: Vec<Contour>) -> Result<Self, ShapeConstructorError<Vec<Contour>>> {
        if contours.is_empty() {
            return Err(ShapeConstructorError::EmptyVec);
        }
        for (idx, contour) in contours.iter().enumerate() {
            if contour.is_empty() {
                return Err(ShapeConstructorError::EmptyContour {
                    input: contours,
                    idx,
                });
            }
        }
        let this = Shape(contours);

        let outer = this.contour();
        for (first_hole_idx, first_hole) in this.holes().iter().enumerate() {
            if let Err(e) = outer.contains(first_hole) {
                return Err(ShapeConstructorError::HoleOutsideContour {
                    input: this.0,
                    reason: e,
                    idx: first_hole_idx + 1, // First element of this.0 is the outer contour.
                });
            }

            for (second_hole_idx, second_hole) in
                this.holes()[(first_hole_idx + 1)..].iter().enumerate()
            {
                if let Ok(reason) = first_hole.contains(second_hole) {
                    return Err(ShapeConstructorError::HoleInsideHole {
                        input: this.0,
                        reason,
                        outer_hole_idx: first_hole_idx,
                        inner_hole_idx: second_hole_idx,
                    });
                }

                if let Ok(reason) = second_hole.contains(first_hole) {
                    return Err(ShapeConstructorError::HoleInsideHole {
                        input: this.0,
                        reason,
                        outer_hole_idx: second_hole_idx,
                        inner_hole_idx: first_hole_idx,
                    });
                }
            }
        }

        // Check if the shape intersects itself
        let intersection = this.intersections_shape(&this).next();
        if let Some(intersection) = intersection {
            return Err(ShapeConstructorError::Intersection {
                input: this.0,
                intersection,
            });
        }

        Ok(this)
    }

    /**
    Creates a contour with no holes from its outer contour.

    The contour must not be empty and must not intersect itself.

    # Examples

    ```
    use planar_geo::prelude::*;

    // Contour fulfill al criteria
    let vertices = &[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let c = Contour::new(Polysegment::from_points(vertices));
    assert!(Shape::from_outer(c).is_ok());

    // Contour is empty
    let c = Contour::new(Polysegment::new());
    assert!(Shape::from_outer(c).is_err());

    // Contour intersects itself
    let vertices = &[[0.0, 0.0], [1.0, 1.0], [1.0, 0.0], [0.0, 1.0]];
    let c = Contour::new(Polysegment::from_points(vertices));
    assert!(Shape::from_outer(c).is_err());
    ```
     */
    pub fn from_outer(outer: Contour) -> Result<Self, ShapeConstructorError<Vec<Contour>>> {
        if outer.is_empty() {
            return Err(ShapeConstructorError::EmptyContour {
                input: vec![outer],
                idx: 0,
            });
        }
        let intersection = outer.intersections_contour(&outer).next();
        if let Some(i) = intersection {
            return Err(ShapeConstructorError::Intersection {
                input: vec![outer],
                intersection: Intersection {
                    point: i.point,
                    left: i.left,
                    right: i.right,
                },
            });
        }

        Ok(Shape(vec![outer]))
    }

    /**
    Returns a reference to all [`Contour`]s defining `self`. The first contour
    is the "outer" contour (see [`Shape::contour`]), all other contours are
    interpreted as "holes" (see [`Shape::holes`]).
     */
    pub fn contours(&self) -> &[Contour] {
        &self.0
    }

    /**
    Returns the "outer" [`Contour`] of `self`. This is the first element of the
    underlying [`Vec<Contour>`].
     */
    pub fn contour(&self) -> &Contour {
        /*
        Safety: This function is safe since it is guaranteed during the Shape
        element construction that it contains at least the contour.
        */
        unsafe { self.0.get_unchecked(0) }
    }

    /**
    Returns all "holes" of `self`. If the [`Shape`] has no holes, the returned
    slice is empty.

    # Examples

    ```
    use planar_geo::prelude::*;

    let vertices = &[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let c1 = Contour::new(Polysegment::from_points(vertices));

    let vertices = &[[0.1, 0.1], [0.4, 0.1], [0.4, 0.9], [0.1, 0.9]];
    let c2 = Contour::new(Polysegment::from_points(vertices));

    let vertices = &[[0.6, 0.1], [0.9, 0.1], [0.9, 0.9], [0.6, 0.9]];
    let c3 = Contour::new(Polysegment::from_points(vertices));

    let shape = Shape::new(vec![c1, c2, c3]).expect("valid input");
    assert_eq!(shape.holes().len(), 2);
    assert_eq!(shape.holes().len() + 1, shape.contours().len());
    ```
     */
    pub fn holes(&self) -> &[Contour] {
        &self.0[1..self.0.len()] // Skip first element since it is the contour of the shape
    }

    /**
    Returns the surface area of `self`.

    This function calculates the surface area of all contours (via
    [`Contour::area`]) and then subtracts the areas of all holes from that of
    the outer contour.

    # Examples

    ```
    use planar_geo::prelude::*;

    let vertices = &[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let contour = Contour::new(Polysegment::from_points(vertices));

    let vertices = &[[0.1, 0.1], [0.9, 0.1], [0.9, 0.9], [0.1, 0.9]];
    let hole = Contour::new(Polysegment::from_points(vertices));

    let shape = Shape::new(vec![contour.clone(), hole.clone()]).expect("valid input");
    assert_eq!(shape.area(), contour.area() - hole.area());
    ```
     */
    pub fn area(&self) -> f64 {
        self.area_with_execution(false)
    }

    fn area_with_execution(&self, in_parallel: bool) -> f64 {
        let (contour_area, holes) = crate::execution::dispatch!(
            in_parallel,
            (
                self.contour().area(),
                self.holes().iter().map(Contour::area).sum::<f64>(),
            ),
            rayon::join(
                || self.contour().area_with_execution(true),
                || self
                    .holes()
                    .par_iter()
                    .map(|contour| contour.area_with_execution(true))
                    .sum::<f64>(),
            ),
        );
        contour_area - holes
    }

    fn centroid_data(&self, in_parallel: bool) -> CentroidData {
        let contour_centroid = self.contour().polysegment().centroid_data(in_parallel);
        self.holes()
            .iter()
            .map(|contour| contour.polysegment().centroid_data(in_parallel))
            .fold(contour_centroid, |prev, curr| prev.subtract(&curr))
    }

    /**
    Tries to add a hole to `self`. The given contour must fulfill the following
    conditions:
    - It must be within the outer contour of `self`.
    - It must not be empty.
    - It must not intersect any of the contours making up the shape.
    - It must not be within another hole.

    If any of these conditions are not met, an error is returned which contains
    the input `hole`.

    # Examples

    ```
    use planar_geo::prelude::*;

    // Shaoe without an hole
    let vertices = &[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let mut shape = Shape::new(vec![Contour::new(Polysegment::from_points(vertices))]).expect("valid input");
    assert_eq!(shape.holes().len(), 0);

    // Add a hole to the shape - this works
    let vertices = &[[0.1, 0.1], [0.9, 0.1], [0.9, 0.9], [0.1, 0.9]];
    let hole = Contour::new(Polysegment::from_points(vertices));
    assert!(shape.add_hole(hole).is_ok());
    assert_eq!(shape.holes().len(), 1);

    // Adding this hole does not work because it intersects with the outer contour
    let vertices = &[[1.0, 0.1], [1.0, 0.1], [2.0, 0.9], [2.0, 0.9]];
    let hole = Contour::new(Polysegment::from_points(vertices));
    assert!(shape.add_hole(hole).is_err());
    assert_eq!(shape.holes().len(), 1);
    ```
     */
    pub fn add_hole(&mut self, hole: Contour) -> Result<(), ShapeConstructorError<Contour>> {
        if hole.is_empty() {
            return Err(ShapeConstructorError::EmptyContour {
                input: hole,
                idx: 0,
            });
        }

        // Is the hole self-intersecting?
        let intersection = hole.intersections_contour(&hole).next();
        if let Some(i) = intersection {
            return Err(ShapeConstructorError::Intersection {
                input: hole,
                intersection: Intersection {
                    point: i.point,
                    left: i.left,
                    right: i.right,
                },
            });
        }

        let outer = self.contour();

        if let Err(e) = outer.contains(&hole) {
            return Err(ShapeConstructorError::HoleOutsideContour {
                input: hole,
                reason: e,
                idx: 0, // Dummy value
            });
        }

        for (shape_hole_idx, shape_hole) in self.holes().iter().enumerate() {
            if let Ok(reason) = hole.contains(shape_hole) {
                return Err(ShapeConstructorError::HoleInsideHole {
                    input: hole,
                    reason,
                    outer_hole_idx: shape_hole_idx,
                    inner_hole_idx: 0,
                });
            }

            if let Ok(reason) = shape_hole.contains(&hole) {
                return Err(ShapeConstructorError::HoleInsideHole {
                    input: hole,
                    reason,
                    outer_hole_idx: 0,
                    inner_hole_idx: shape_hole_idx,
                });
            }
        }

        let intersection = self.intersections_contour(&hole).next();
        if let Some(intersection) = intersection {
            return Err(ShapeConstructorError::Intersection {
                input: hole,
                intersection,
            });
        }

        self.0.push(hole);

        Ok(())
    }

    /**
    Removes the hole with the given `index` from `self` and returns the
    associated contour. If no hole exists for the given `index`, `None` is
    returned instead.

    This operation performs a [`Vec::swap_remove`] on the underlying vector.
    This means that the order of holes can change (but the first element of
    the vector which represents the contour will not change position).

    # Examples

    ```
    use planar_geo::prelude::*;

    let vertices = &[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let c1 = Contour::new(Polysegment::from_points(vertices));

    let vertices = &[[0.1, 0.1], [0.4, 0.1], [0.4, 0.9], [0.1, 0.9]];
    let c2 = Contour::new(Polysegment::from_points(vertices));

    let vertices = &[[0.6, 0.1], [0.9, 0.1], [0.9, 0.9], [0.6, 0.9]];
    let c3 = Contour::new(Polysegment::from_points(vertices));

    let mut shape = Shape::new(vec![c1, c2, c3]).unwrap();

    assert_eq!(shape.holes().len(), 2);
    assert!(shape.remove_hole(2).is_none());

    assert!(shape.remove_hole(1).is_some());
    assert_eq!(shape.holes().len(), 1);

    assert!(shape.remove_hole(0).is_some());
    assert_eq!(shape.holes().len(), 0);

    assert!(shape.remove_hole(0).is_none());
    assert_eq!(shape.holes().len(), 0);
    ```
     */
    pub fn remove_hole(&mut self, index: usize) -> Option<Contour> {
        if self.holes().len() > index {
            return Some(self.0.swap_remove(index + 1));
        }
        None
    }

    /**
    Returns the convex hull of the polygonized outer [`contour`](Shape::contour)
    of `self`.

    This method is implemented as `self.contour().convex_hull(polygonizer)`, see
    [`Contour::convex_hull`] for details and examples.
     */
    #[cfg(feature = "convex_hull")]
    pub fn convex_hull(
        &self,
        polygonizer: crate::composite::Polygonizer,
    ) -> planar_convex_hull::ConvexHullIter {
        self.contour().convex_hull(polygonizer)
    }
}

impl crate::private::Sealed for Shape {
    fn transform(&mut self, operation: crate::execution::Transform, in_parallel: bool) {
        let apply = |contour: &mut Contour| contour.transform(operation, in_parallel);
        crate::execution::dispatch!(
            in_parallel,
            self.0.iter_mut().for_each(apply),
            self.0.par_iter_mut().for_each(apply),
        );
    }
}
impl<'p> crate::private::Sealed for Context<'p, Shape> {}

impl WithContext for Shape {}

impl Composite for Shape {
    fn segment(&self, key: SegmentKey) -> Option<&crate::segment::Segment> {
        let contour = self.0.get(key.contour_idx)?;
        contour.segment(key)
    }

    fn num_segments(&self) -> usize {
        self.0.iter().map(Composite::num_segments).sum()
    }

    fn centroid(&self) -> [f64; 2] {
        CentroidData::from(self).into()
    }

    fn iter(&self) -> impl Iterator<Item = (SegmentKey, &crate::segment::Segment)> {
        self.0.iter().enumerate().flat_map(|(i, c)| {
            c.iter().map(move |(mut k, s)| {
                k.contour_idx = i;
                (k, s)
            })
        })
    }

    #[cfg(feature = "rayon")]
    fn par_iter(&self) -> impl ParallelIterator<Item = (SegmentKey, &crate::segment::Segment)> {
        self.0.par_iter().enumerate().flat_map(|(i, c)| {
            c.par_iter().map(move |(mut k, s)| {
                k.contour_idx = i;
                (k, s)
            })
        })
    }

    fn contains<'a, T: Into<GeometryRef<'a>>>(&self, other: T) -> Result<Contained, NotContained> {
        self.with_tolerance(DEFAULT_EPSILON, DEFAULT_MAX_RELATIVE)
            .contains(other)
    }

    fn contains_any<'a, T: Into<GeometryRef<'a>>>(&self, other: T) -> Result<Overlap, NoOverlap> {
        self.with_tolerance(DEFAULT_EPSILON, DEFAULT_MAX_RELATIVE)
            .contains_any(other)
    }

    fn covers<'a, T: Into<GeometryRef<'a>>>(&self, other: T) -> Result<Covered, NotCovered> {
        self.with_tolerance(DEFAULT_EPSILON, DEFAULT_MAX_RELATIVE)
            .covers(other)
    }

    fn intersections_polysegment<'a>(
        &'a self,
        polysegment: &'a Polysegment,
    ) -> impl Iterator<Item = Intersection> + 'a {
        self.intersections_polysegment_tol(polysegment, DEFAULT_EPSILON, DEFAULT_MAX_RELATIVE)
    }

    #[cfg(feature = "rayon")]
    fn intersections_polysegment_par<'a>(
        &'a self,
        polysegment: &'a Polysegment,
    ) -> impl ParallelIterator<Item = Intersection> + 'a {
        self.intersections_polysegment_par_tol(polysegment, DEFAULT_EPSILON, DEFAULT_MAX_RELATIVE)
    }

    fn intersections_contour<'a>(
        &'a self,
        contour: &'a Contour,
    ) -> impl Iterator<Item = Intersection> + 'a {
        self.intersections_contour_tol(contour, DEFAULT_EPSILON, DEFAULT_MAX_RELATIVE)
    }

    #[cfg(feature = "rayon")]
    fn intersections_contour_par<'a>(
        &'a self,
        contour: &'a Contour,
    ) -> impl ParallelIterator<Item = Intersection> + 'a {
        self.intersections_contour_par_tol(contour, DEFAULT_EPSILON, DEFAULT_MAX_RELATIVE)
    }

    fn intersections_shape<'a>(
        &'a self,
        shape: &'a crate::prelude::Shape,
    ) -> impl Iterator<Item = Intersection> + 'a {
        self.intersections_shape_tol(shape, DEFAULT_EPSILON, DEFAULT_MAX_RELATIVE)
    }

    #[cfg(feature = "rayon")]
    fn intersections_shape_par<'a>(
        &'a self,
        shape: &'a crate::prelude::Shape,
    ) -> impl ParallelIterator<Item = Intersection> + 'a {
        self.intersections_shape_par_tol(shape, DEFAULT_EPSILON, DEFAULT_MAX_RELATIVE)
    }

    fn intersections_point<'a>(
        &'a self,
        point: &[f64; 2],
    ) -> impl Iterator<Item = Intersection> + 'a {
        self.intersections_point_tol(point, DEFAULT_EPSILON, DEFAULT_MAX_RELATIVE)
    }

    #[cfg(feature = "rayon")]
    fn intersections_point_par<'a>(
        &'a self,
        point: &[f64; 2],
    ) -> impl ParallelIterator<Item = Intersection> + 'a {
        self.intersections_point_par_tol(point, DEFAULT_EPSILON, DEFAULT_MAX_RELATIVE)
    }

    fn intersections_line<'a>(
        &'a self,
        line: &'a crate::prelude::Line,
    ) -> impl Iterator<Item = Intersection> + 'a {
        self.intersections_line_tol(line, DEFAULT_EPSILON, DEFAULT_MAX_RELATIVE)
    }

    #[cfg(feature = "rayon")]
    fn intersections_line_par<'a>(
        &'a self,
        line: &'a crate::prelude::Line,
    ) -> impl ParallelIterator<Item = Intersection> + 'a {
        self.intersections_line_par_tol(line, DEFAULT_EPSILON, DEFAULT_MAX_RELATIVE)
    }

    fn intersections_segment<'a, T>(&'a self, segment: T) -> impl Iterator<Item = Intersection> + 'a
    where
        T: Into<SegmentRef<'a>>,
    {
        self.intersections_segment_tol(segment, DEFAULT_EPSILON, DEFAULT_MAX_RELATIVE)
    }

    #[cfg(feature = "rayon")]
    fn intersections_segment_par<'a, T>(
        &'a self,
        segment: T,
    ) -> impl ParallelIterator<Item = Intersection> + 'a
    where
        T: Into<SegmentRef<'a>>,
    {
        self.intersections_segment_par_tol(segment, DEFAULT_EPSILON, DEFAULT_MAX_RELATIVE)
    }

    fn intersections<'a, T: Into<crate::geometry::GeometryRef<'a>>>(
        &self,
        other: T,
    ) -> Vec<Intersection>
    where
        Self: Sized,
    {
        GeometryRef::from(self).intersections(other)
    }

    #[cfg(feature = "rayon")]
    fn intersections_par<'a, T: Into<crate::geometry::GeometryRef<'a>>>(
        &self,
        other: T,
    ) -> Vec<Intersection>
    where
        Self: Sized,
    {
        GeometryRef::from(self).intersections_par(other)
    }
}

impl<'c> Composite for Context<'c, Shape> {
    fn segment(&self, key: SegmentKey) -> Option<&Segment> {
        self.inner.segment(key)
    }

    fn iter(&self) -> impl Iterator<Item = (SegmentKey, &Segment)> {
        self.inner.iter()
    }

    #[cfg(feature = "rayon")]
    fn par_iter(&self) -> impl ParallelIterator<Item = (SegmentKey, &Segment)> {
        self.inner.par_iter()
    }

    fn num_segments(&self) -> usize {
        self.inner.num_segments()
    }

    fn centroid(&self) -> [f64; 2] {
        self.inner.centroid_data(self.in_parallel).into()
    }

    fn contains<'a, T: Into<GeometryRef<'a>>>(&self, other: T) -> Result<Contained, NotContained> {
        self.inner
            .contains_tol(other, self.epsilon, self.max_relative, self.in_parallel)
    }

    fn contains_any<'a, T: Into<GeometryRef<'a>>>(&self, other: T) -> Result<Overlap, NoOverlap> {
        self.inner
            .contains_any_tol(other, self.epsilon, self.max_relative, self.in_parallel)
    }

    fn covers<'a, T: Into<GeometryRef<'a>>>(&self, other: T) -> Result<Covered, NotCovered> {
        self.inner
            .covers_tol(other, self.epsilon, self.max_relative, self.in_parallel)
    }

    fn intersections_polysegment<'a>(
        &'a self,
        polysegment: &'a Polysegment,
    ) -> impl Iterator<Item = Intersection> + 'a {
        self.inner
            .intersections_polysegment_tol(polysegment, self.epsilon, self.max_relative)
    }

    fn intersections_contour<'a>(
        &'a self,
        contour: &'a Contour,
    ) -> impl Iterator<Item = Intersection> + 'a {
        self.inner
            .intersections_contour_tol(contour, self.epsilon, self.max_relative)
    }

    #[cfg(feature = "rayon")]
    fn intersections_contour_par<'a>(
        &'a self,
        contour: &'a Contour,
    ) -> impl ParallelIterator<Item = Intersection> + 'a {
        self.inner
            .intersections_contour_par_tol(contour, self.epsilon, self.max_relative)
    }

    #[cfg(feature = "rayon")]
    fn intersections_polysegment_par<'a>(
        &'a self,
        polysegment: &'a Polysegment,
    ) -> impl ParallelIterator<Item = Intersection> + 'a {
        self.inner
            .intersections_polysegment_par_tol(polysegment, self.epsilon, self.max_relative)
    }

    fn intersections_shape<'a>(
        &'a self,
        shape: &'a crate::prelude::Shape,
    ) -> impl Iterator<Item = Intersection> + 'a {
        self.inner
            .intersections_shape_tol(shape, self.epsilon, self.max_relative)
    }

    #[cfg(feature = "rayon")]
    fn intersections_shape_par<'a>(
        &'a self,
        shape: &'a crate::prelude::Shape,
    ) -> impl ParallelIterator<Item = Intersection> + 'a {
        self.inner
            .intersections_shape_par_tol(shape, self.epsilon, self.max_relative)
    }

    fn intersections_point<'a>(
        &'a self,
        point: &[f64; 2],
    ) -> impl Iterator<Item = Intersection> + 'a {
        self.inner
            .intersections_point_tol(point, self.epsilon, self.max_relative)
    }

    #[cfg(feature = "rayon")]
    fn intersections_point_par<'a>(
        &'a self,
        point: &[f64; 2],
    ) -> impl ParallelIterator<Item = Intersection> + 'a {
        self.inner
            .intersections_point_par_tol(point, self.epsilon, self.max_relative)
    }

    fn intersections_line<'a>(
        &'a self,
        line: &'a crate::prelude::Line,
    ) -> impl Iterator<Item = Intersection> + 'a {
        self.inner
            .intersections_line_tol(line, self.epsilon, self.max_relative)
    }

    #[cfg(feature = "rayon")]
    fn intersections_line_par<'a>(
        &'a self,
        line: &'a crate::prelude::Line,
    ) -> impl ParallelIterator<Item = Intersection> + 'a {
        self.inner
            .intersections_line_par_tol(line, self.epsilon, self.max_relative)
    }

    fn intersections_segment<'a, T>(&'a self, segment: T) -> impl Iterator<Item = Intersection> + 'a
    where
        T: Into<SegmentRef<'a>>,
    {
        self.inner
            .intersections_segment_tol(segment, self.epsilon, self.max_relative)
    }

    #[cfg(feature = "rayon")]
    fn intersections_segment_par<'a, T>(
        &'a self,
        segment: T,
    ) -> impl ParallelIterator<Item = Intersection> + 'a
    where
        T: Into<SegmentRef<'a>>,
    {
        self.inner
            .intersections_segment_par_tol(segment, self.epsilon, self.max_relative)
    }

    fn intersections<'a, T: Into<crate::geometry::GeometryRef<'a>>>(
        &self,
        other: T,
    ) -> Vec<Intersection>
    where
        Self: Sized,
    {
        GeometryRef::from(self.inner).intersections_tol(
            other,
            self.epsilon,
            self.max_relative,
            self.in_parallel,
        )
    }

    #[cfg(feature = "rayon")]
    fn intersections_par<'a, T: Into<crate::geometry::GeometryRef<'a>>>(
        &self,
        other: T,
    ) -> Vec<Intersection>
    where
        Self: Sized,
    {
        GeometryRef::from(self.inner).intersections_tol(
            other,
            self.epsilon,
            self.max_relative,
            true,
        )
    }
}

impl CompositeWithTol for Shape {
    fn intersections_polysegment_tol<'a>(
        &'a self,
        polysegment: &'a crate::prelude::Polysegment,
        epsilon: f64,
        max_relative: f64,
    ) -> impl Iterator<Item = Intersection> + 'a {
        self.contours()
            .iter()
            .enumerate()
            .flat_map(move |(c1, contour_1)| {
                contour_1
                    .polysegment()
                    .intersections_polysegment_tol(polysegment, epsilon, max_relative)
                    .map(move |i| Intersection {
                        point: i.point,
                        left: SegmentKey {
                            contour_idx: c1,
                            segment_idx: i.left.segment_idx,
                        },
                        right: i.right,
                    })
            })
    }

    #[cfg(feature = "rayon")]
    fn intersections_polysegment_par_tol<'a>(
        &'a self,
        polysegment: &'a crate::prelude::Polysegment,
        epsilon: f64,
        max_relative: f64,
    ) -> impl ParallelIterator<Item = Intersection> + 'a {
        self.contours()
            .par_iter()
            .enumerate()
            .flat_map(move |(c1, contour_1)| {
                contour_1
                    .polysegment()
                    .intersections_polysegment_par_tol(polysegment, epsilon, max_relative)
                    .map(move |i| Intersection {
                        point: i.point,
                        left: SegmentKey {
                            contour_idx: c1,
                            segment_idx: i.left.segment_idx,
                        },
                        right: i.right,
                    })
            })
    }

    fn intersections_shape_tol<'a>(
        &'a self,
        shape: &'a Shape,
        epsilon: f64,
        max_relative: f64,
    ) -> impl Iterator<Item = Intersection> + 'a {
        self.contours()
            .iter()
            .enumerate()
            .flat_map(move |(idx_1, contour_1)| {
                shape
                    .contours()
                    .iter()
                    .enumerate()
                    .flat_map(move |(idx_2, contour_2)| {
                        contour_1
                            .intersections_contour_tol(contour_2, epsilon, max_relative)
                            .map(move |i| Intersection {
                                point: i.point,
                                left: SegmentKey {
                                    contour_idx: idx_1,
                                    segment_idx: i.left.segment_idx,
                                },
                                right: SegmentKey {
                                    contour_idx: idx_2,
                                    segment_idx: i.right.segment_idx,
                                },
                            })
                    })
            })
    }

    #[cfg(feature = "rayon")]
    fn intersections_shape_par_tol<'a>(
        &'a self,
        shape: &'a Shape,
        epsilon: f64,
        max_relative: f64,
    ) -> impl ParallelIterator<Item = Intersection> + 'a {
        self.contours()
            .par_iter()
            .enumerate()
            .flat_map(move |(idx_1, contour_1)| {
                shape
                    .contours()
                    .par_iter()
                    .enumerate()
                    .map(move |(idx_2, contour_2)| {
                        contour_1
                            .intersections_contour_par_tol(contour_2, epsilon, max_relative)
                            .map(move |i| Intersection {
                                point: i.point,
                                left: SegmentKey {
                                    contour_idx: idx_1,
                                    segment_idx: i.left.segment_idx,
                                },
                                right: SegmentKey {
                                    contour_idx: idx_2,
                                    segment_idx: i.right.segment_idx,
                                },
                            })
                    })
                    .flatten()
            })
    }

    fn contains_point_tol(
        &self,
        point: &[f64; 2],
        epsilon: f64,
        max_relative: f64,
        in_parallel: bool,
    ) -> Result<Contained, NotContained> {
        let find = |(i, c): (usize, &Contour)| {
            if i == 0 {
                // Special handling of outer contour
                if let Err(noc) = c.contains_point_tol(point, epsilon, max_relative, in_parallel) {
                    return Some(noc);
                }
            } else {
                if let Ok(con) = c.covers_point_tol(point, epsilon, max_relative, in_parallel) {
                    match con {
                        Covered::Inside => return Some(NotContained::InsideHole(i)),
                        Covered::OnBoundary(segment_key) => {
                            return Some(NotContained::OnBoundary(SegmentKey {
                                contour_idx: i,
                                segment_idx: segment_key.segment_idx,
                            }));
                        }
                    }
                }
            }
            None
        };
        match crate::execution::dispatch!(
            in_parallel,
            self.contours().iter().enumerate().find_map(find),
            self.contours().par_iter().enumerate().find_map_first(find),
        ) {
            Some(n) => Err(n),
            None => Ok(Contained::Inside),
        }
    }

    fn contains_segment_tol<'a, T: Into<crate::prelude::SegmentRef<'a>>>(
        &self,
        segment: T,
        epsilon: f64,
        max_relative: f64,
        in_parallel: bool,
    ) -> Result<Contained, NotContained> {
        let segment: SegmentRef = segment.into();
        let find = |(i, c): (usize, &Contour)| {
            if i == 0 {
                // Special handling of outer contour
                if let Err(noc) =
                    c.contains_segment_tol(segment, epsilon, max_relative, in_parallel)
                {
                    return Some(noc);
                }
            } else {
                if c.covers_segment_tol(segment, epsilon, max_relative, in_parallel)
                    .is_ok()
                {
                    return Some(NotContained::InsideHole(i));
                }
            }
            None
        };
        match crate::execution::dispatch!(
            in_parallel,
            self.contours().iter().enumerate().find_map(find),
            self.contours().par_iter().enumerate().find_map_first(find),
        ) {
            Some(n) => Err(n),
            None => Ok(Contained::Inside),
        }
    }

    fn contains_tol<'a, T: Into<GeometryRef<'a>>>(
        &self,
        other: T,
        epsilon: f64,
        max_relative: f64,
        in_parallel: bool,
    ) -> Result<Contained, NotContained> {
        match other.into() {
            GeometryRef::Point(pt) => {
                self.contains_point_tol(pt, epsilon, max_relative, in_parallel)
            }
            GeometryRef::ArcSegment(arc_segment) => {
                self.contains_segment_tol(arc_segment, epsilon, max_relative, in_parallel)
            }
            GeometryRef::LineSegment(line_segment) => {
                self.contains_segment_tol(line_segment, epsilon, max_relative, in_parallel)
            }
            GeometryRef::Line(_) => Err(NotContained::OutsideBoundingBox),
            GeometryRef::Segment(segment) => {
                self.contains_segment_tol(segment, epsilon, max_relative, in_parallel)
            }
            GeometryRef::Polysegment(polysegment) => {
                self.contains_polysegment_tol(polysegment, epsilon, max_relative, in_parallel)
            }
            GeometryRef::Contour(contour) => {
                self.contains_contour_tol(contour, epsilon, max_relative, in_parallel)
            }
            GeometryRef::Shape(shape) => {
                self.contains_shape_tol(shape, epsilon, max_relative, in_parallel)
            }
            GeometryRef::BoundingBox(bounding_box) => {
                let contour = Contour::from(bounding_box);
                self.contains_contour_tol(&contour, epsilon, max_relative, in_parallel)
            }
        }
    }

    fn covers_point_tol(
        &self,
        point: &[f64; 2],
        epsilon: f64,
        max_relative: f64,
        in_parallel: bool,
    ) -> Result<Covered, NotCovered> {
        let find = |(i, c): (usize, &Contour)| {
            if i == 0 {
                // Special handling of outer contour
                if let Err(noc) = c.covers_point_tol(point, epsilon, max_relative, in_parallel) {
                    return Some(noc);
                }
            } else {
                if c.contains_point_tol(point, epsilon, max_relative, in_parallel)
                    .is_ok()
                {
                    return Some(NotCovered::InsideHole(i));
                }
            }
            None
        };
        match crate::execution::dispatch!(
            in_parallel,
            self.contours().iter().enumerate().find_map(find),
            self.contours().par_iter().enumerate().find_map_first(find),
        ) {
            Some(n) => Err(n),
            None => Ok(Covered::Inside),
        }
    }

    fn covers_segment_tol<'a, T: Into<SegmentRef<'a>>>(
        &self,
        segment: T,
        epsilon: f64,
        max_relative: f64,
        in_parallel: bool,
    ) -> Result<Covered, NotCovered> {
        let segment: SegmentRef = segment.into();

        let result =
            self.contour()
                .covers_segment_tol(segment, epsilon, max_relative, in_parallel)?;

        for (i, hole) in self.holes().iter().enumerate() {
            if hole
                .contains_any_segment_tol(segment, epsilon, max_relative, in_parallel)
                .is_ok()
            {
                return Err(NotCovered::InsideHole(i));
            }
        }
        Ok(result)
    }

    fn contains_any_segment_tol<'a, T: Into<SegmentRef<'a>>>(
        &self,
        segment: T,
        epsilon: f64,
        max_relative: f64,
        in_parallel: bool,
    ) -> Result<Overlap, NoOverlap> {
        let segment: SegmentRef = segment.into();
        /*
        The segment overlaps the shape if it overlaps the outer contour and is
        not contained in one of the shape's holes
         */
        let overlaps =
            self.contour()
                .contains_any_segment_tol(segment, epsilon, max_relative, in_parallel)?;

        let find = |(i, hole): (usize, &Contour)| {
            if hole
                .covers_segment_tol(segment, epsilon, max_relative, in_parallel)
                .is_ok()
            {
                return Some(i);
            }
            None
        };
        if let Some(i) = crate::execution::dispatch!(
            in_parallel,
            self.holes().iter().enumerate().find_map(find),
            self.holes().par_iter().enumerate().find_map_first(find),
        ) {
            return Err(NoOverlap::InsideHole(i));
        }

        Ok(overlaps)
    }

    fn contains_any_contour_tol(
        &self,
        contour: &Contour,
        epsilon: f64,
        max_relative: f64,
        in_parallel: bool,
    ) -> Result<Overlap, NoOverlap> {
        // If other either not overlaps the outer contour of the shape or if it
        // is completely covered by one of the holes, then there is no overlap
        let overlaps =
            self.contour()
                .contains_any_contour_tol(contour, epsilon, max_relative, in_parallel)?;

        let find = |(i, hole): (usize, &Contour)| {
            if hole
                .covers_contour_tol(contour, epsilon, max_relative, in_parallel)
                .is_ok()
            {
                return Some(i);
            }
            None
        };
        if let Some(i) = crate::execution::dispatch!(
            in_parallel,
            self.holes().iter().enumerate().find_map(find),
            self.holes().par_iter().enumerate().find_map_first(find),
        ) {
            return Err(NoOverlap::InsideHole(i));
        }

        Ok(overlaps)
    }

    fn contains_any_shape_tol(
        &self,
        other: &Self,
        epsilon: f64,
        max_relative: f64,
        in_parallel: bool,
    ) -> Result<Overlap, NoOverlap> {
        if std::ptr::eq(self, other) {
            // A Shape naturally overlaps itself -> Just return the key to the
            // first segment of self / other (any other segment would also work)
            return Ok(Overlap::Identical);
        }

        if other
            .contains_any_contour_tol(self.contour(), epsilon, max_relative, in_parallel)
            .is_ok()
        {
            return self.contains_any_contour_tol(
                other.contour(),
                epsilon,
                max_relative,
                in_parallel,
            );
        }
        Err(NoOverlap::NoPointContained)
    }

    fn contains_any_tol<'a, T: Into<GeometryRef<'a>>>(
        &self,
        other: T,
        epsilon: f64,
        max_relative: f64,
        in_parallel: bool,
    ) -> Result<Overlap, NoOverlap> {
        match other.into() {
            GeometryRef::Point(pt) => {
                match self.contains_point_tol(pt, epsilon, max_relative, in_parallel) {
                    Ok(_) => Ok(Overlap::Point(*pt)),
                    Err(_) => Err(NoOverlap::DisjointBoundingBoxes),
                }
            }
            GeometryRef::ArcSegment(arc_segment) => {
                self.contains_any_segment_tol(arc_segment, epsilon, max_relative, in_parallel)
            }
            GeometryRef::LineSegment(line_segment) => {
                self.contains_any_segment_tol(line_segment, epsilon, max_relative, in_parallel)
            }
            GeometryRef::Line(line) => {
                self.contains_any_line_tol(line, epsilon, max_relative, in_parallel)
            }
            GeometryRef::Segment(segment) => {
                self.contains_any_segment_tol(segment, epsilon, max_relative, in_parallel)
            }
            GeometryRef::Polysegment(polysegment) => {
                self.contains_any_polysegment_tol(polysegment, epsilon, max_relative, in_parallel)
            }
            GeometryRef::Contour(contour) => {
                self.contains_any_contour_tol(contour, epsilon, max_relative, in_parallel)
            }
            GeometryRef::Shape(shape) => {
                self.contains_any_shape_tol(shape, epsilon, max_relative, in_parallel)
            }
            GeometryRef::BoundingBox(bounding_box) => {
                let contour = Contour::from(bounding_box);
                self.contains_any_contour_tol(&contour, epsilon, max_relative, in_parallel)
            }
        }
    }

    fn covers_tol<'a, T: Into<GeometryRef<'a>>>(
        &self,
        other: T,
        epsilon: f64,
        max_relative: f64,
        in_parallel: bool,
    ) -> Result<Covered, NotCovered> {
        match other.into() {
            GeometryRef::Point(pt) => self.covers_point_tol(pt, epsilon, max_relative, in_parallel),
            GeometryRef::ArcSegment(arc_segment) => {
                self.covers_segment_tol(arc_segment, epsilon, max_relative, in_parallel)
            }
            GeometryRef::LineSegment(line_segment) => {
                self.covers_segment_tol(line_segment, epsilon, max_relative, in_parallel)
            }
            GeometryRef::Line(_) => Err(NotCovered::OutsideBoundingBox),
            GeometryRef::Segment(segment) => {
                self.covers_segment_tol(segment, epsilon, max_relative, in_parallel)
            }
            GeometryRef::Polysegment(polysegment) => {
                self.covers_polysegment_tol(polysegment, epsilon, max_relative, in_parallel)
            }
            GeometryRef::Contour(contour) => {
                self.covers_contour_tol(contour, epsilon, max_relative, in_parallel)
            }
            GeometryRef::Shape(shape) => {
                self.covers_shape_tol(shape, epsilon, max_relative, in_parallel)
            }
            GeometryRef::BoundingBox(bounding_box) => {
                let contour = Contour::from(bounding_box);
                self.covers_contour_tol(&contour, epsilon, max_relative, in_parallel)
            }
        }
    }
}

impl TryFrom<Contour> for Shape {
    type Error = ShapeConstructorError<Vec<Contour>>;

    fn try_from(value: Contour) -> Result<Self, Self::Error> {
        Shape::new(vec![value])
    }
}

impl TryFrom<Polysegment> for Shape {
    type Error = ShapeConstructorError<Vec<Contour>>;

    fn try_from(value: Polysegment) -> Result<Self, Self::Error> {
        Shape::new(vec![value.into()])
    }
}

crate::execution::impl_transformation!(Shape);

impl ToBoundingBox for Shape {
    fn bounding_box(&self) -> BoundingBox {
        self.contour().bounding_box()
    }
}

impl Context<'_, Shape> {
    /// Returns the area of the outer contour minus the areas of the holes.
    ///
    /// With the `rayon` feature and `in_parallel` set, both contours and their
    /// segment contributions are evaluated in parallel. Floating-point rounding
    /// may differ from [`Shape::area`] because the sums can be evaluated in a
    /// different order.
    pub fn area(&self) -> f64 {
        self.inner.area_with_execution(self.in_parallel)
    }
}

impl ToBoundingBox for Context<'_, Shape> {
    fn bounding_box(&self) -> BoundingBox {
        Context {
            inner: self.inner.contour(),
            epsilon: self.epsilon,
            max_relative: self.max_relative,
            in_parallel: self.in_parallel,
        }
        .bounding_box()
    }
}

impl From<&Shape> for CentroidData {
    fn from(value: &Shape) -> Self {
        value.centroid_data(false)
    }
}

impl From<Shape> for Vec<Contour> {
    fn from(value: Shape) -> Self {
        value.0
    }
}
