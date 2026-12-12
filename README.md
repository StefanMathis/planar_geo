planar_geo
==========

<!-- This file has ben generated with build.rs by concatenating docs/links.md,
docs/main.md and (if available docs/end.md). Do not modify this file, instead
modify the components. -->

[`ArcSegment`]: https://docs.rs/planar_geo/0.7.1/planar_geo/segment/arc_segment/struct.ArcSegment.html
[`LineSegment`]: https://docs.rs/planar_geo/0.7.1/planar_geo/segment/line_segment/struct.LineSegment.html
[`Segment`]: https://docs.rs/planar_geo/0.7.1/planar_geo/segment/enum.Segment.html
[`Polysegment`]: https://docs.rs/planar_geo/0.7.1/planar_geo/polysegment/struct.Polysegment.html
[`Contour`]: https://docs.rs/planar_geo/0.7.1/planar_geo/contour/struct.Contour.html
[`Shape`]: https://docs.rs/planar_geo/0.7.1/planar_geo/shape/struct.Shape.html
[`Primitive`]: https://docs.rs/planar_geo/0.7.1/planar_geo/primitive/trait.Primitive.html
[`Composite`]: https://docs.rs/planar_geo/0.7.1/planar_geo/composite/trait.Composite.html
[`Transformation`]: https://docs.rs/planar_geo/0.7.1/planar_geo/trait.Transformation.html
[`Geometry`]: https://docs.rs/planar_geo/0.7.1/planar_geo/geometry/enum.Geometry.html
[`intersections`]: https://docs.rs/planar_geo/0.7.1/planar_geo/geometry/enum.GeometryRef.html#method.intersections
[`DEFAULT_EPSILON`]: https://docs.rs/planar_geo/0.7.1/planar_geo/constant.DEFAULT_EPSILON.html
[`DEFAULT_MAX_RELATIVE`]: https://docs.rs/planar_geo/0.7.1/planar_geo/constant.DEFAULT_MAX_RELATIVE.html
[`Context`]: https://docs.rs/planar_geo/0.7.1/planar_geo/struct.Context.html
[`with_tolerance`]: https://docs.rs/planar_geo/0.7.1/planar_geo/trait.WithContext.html#method.with_tolerance
[`in_parallel`]: https://docs.rs/planar_geo/0.7.1/planar_geo/trait.WithContext.html#method.in_parallel
[`in_parallel_mut`]: https://docs.rs/planar_geo/0.7.1/planar_geo/trait.WithContext.html#method.in_parallel_mut
[crate_index]: https://docs.rs/planar_geo/0.7.1/planar_geo/.
[draw]: https://docs.rs/planar_geo/0.7.1/planar_geo/draw/index.html.
[`cairo::Context`]: https://gtk-rs.org/gtk-rs-core/stable/latest/docs/cairo/struct.Context.html
[cairo]: https://gtk-rs.org/gtk-rs-core/stable/latest/docs/cairo
[approxim]: https://docs.rs/approxim/latest/approxim/
[serde]: https://serde.rs/
[intersection_composites.svg]: https://raw.githubusercontent.com/StefanMathis/planar_geo/refs/heads/main/docs/img/intersection_composites.svg
[intersection_segments.svg]: https://raw.githubusercontent.com/StefanMathis/planar_geo/refs/heads/main/docs/img/intersection_segments.svg
[shape.svg]: https://raw.githubusercontent.com/StefanMathis/planar_geo/refs/heads/main/docs/img/shape.svg
[type_overview.svg]: https://raw.githubusercontent.com/StefanMathis/planar_geo/refs/heads/main/docs/img/type_overview.svg

[![Documentation](https://docs.rs/planar_geo/badge.svg)](https://docs.rs/planar_geo)
[![CI](https://github.com/StefanMathis/planar_geo/actions/workflows/ci.yml/badge.svg)](https://github.com/StefanMathis/planar_geo/actions/workflows/ci.yml)

A computational geometry library that treats circular arcs as first-class
geometric primitives rather than approximating them with straight line segments.

The full API documentation is available at https://docs.rs/planar_geo/0.7.1/planar_geo.
> **Feedback welcome!**  
> Found a bug, missing docs, or have a feature request?  
> Please open an issue on [GitHub](https://github.com/StefanMathis/planar_geo.git).

# Why another computational geometry library?

Many CAD, CAM, CNC, robotics, and engineering applications contain true circular
geometry. However, most computational geometry libraries ultimately represent
circular arcs as a collection of straight line segments. While this simplifies
many algorithms, it introduces approximation errors and often requires storing
large numbers of points to achieve acceptable accuracy.

planar_geo takes a different approach: circular arcs are treated as first-class
geometric primitives rather than discretized approximations.
Computations involving arc segments (e.g. finding the intersections between
two arc segments or a circle and a line) are therefore as exact as possible
within the limits of float precision. Another advantage is the compactness of
the memory representation, because storing an arc (center, radius, start and
stop angle) is much cheaper than storing a lot of points representing a
discretized arc.

Of course, there are downsides to this approach as well. Usually, algorithms
which only need to deal with straight line segments tend to be faster as those
which need to account for both straight and arc line segments (e.g. when
calculating the area of a contour, albeit the one with "true" arc segments will
probably be more precise). To some extent, this can be mitigated by discretizing
the arc segment for those specific cases where speed is paramount (and
planar_geo does offer algorithms for that). Supporting both straight and arc
segments within the same contour requires runtime dispatch between segment
types, introducing a small amount of branching overhead compared to libraries
that only operate on line segments. If your workload consists exclusively of
straight-line geometry, libraries specialized for line segment operations such
as [geo](https://crates.io/crates/geo) or [geos](https://crates.io/crates/geos)
may offer better performance.

# Overview

This library is based on the basic "point" `[f64; 2]` type, whose first element
represents its x-coordinate and the second element represents its y-coordinate.
Building upon this, a variety of [`Primitive`] and [`Composite`] types are
defined:

![Overview geometric types of the planar_geo crate][type_overview.svg]

_This image was created with examples/type_overview.rs_

The "segment" types are so-called [`Primitive`]s: Simple straight
([`LineSegment`]) or arc ([`ArcSegment`]) connections between two points. They
form the basis for the [`Composite`] types [`Polysegment`], [`Contour`] (a
closed polysegment) and [`Shape`] (composed of one or more contours). Different
geometric types can be grouped together in a collection like a `Vec` by
wrapping them in the [`Geometry`] enum.

For these types, this crate offers the following features:
- Property calculation (e.g. length, surface area, centroids),
- [`Transformation`] (scaling, shifting, rotation, mirroring),
- Determining relationships: Are two [`Contour`]s overlapping, is a [`Segment`]
covered by a [`Shape`], does a [`LineSegment`] contain a point etc.
- Intersection calculation between all combinations of the aforementioned types,
see the [`Primitive`] and [`Composite`] traits.
- ... and many more!

If the corresponding features are activated, it is also possible to serialize
and deserialize via [serde] and to draw these types using [cairo].
See the [Features](#features) section for more.

## Construction and property calculation

The following code snippet shows how to construct the shape shown in the image
below and calculate some of its properties, e.g. centroid and surface area. The
image itself has been created by running `examples/shape.rs`.

![Example of a shape][shape.svg]

```rust
use planar_geo::prelude::*;
use std::f64::consts::{PI, FRAC_PI_2};
use approxim;

// Construct an arc, a line and another arc using various constructors. These
// constructors can fail for invalid input data, see the expect() strings.
let first_arc =
    ArcSegment::from_center_radius_start_sweep_angle([1.5, 0.0], 1.5, PI, -FRAC_PI_2)
        .expect("radius is positive and sweep angle is not zero");
let line = LineSegment::new([1.5, 1.5], [3.5, 1.5])
    .expect("start and stop are not identical");
let second_arc = ArcSegment::from_start_center_angle([3.5, 1.5], [3.5, 0.0], -FRAC_PI_2)
    .expect("radius is positive and sweep angle is not zero");

// Build a polysegment from these three segments
let mut polysegment = Polysegment::new();

// Initially, the polysegment is empty (has no segments)
assert_eq!(polysegment.num_segments(), 0);

// Now add the three segments
polysegment.push_back(first_arc.into());
polysegment.push_back(line.into());
polysegment.push_back(second_arc.into());
assert_eq!(polysegment.num_segments(), 3);

// Create a contour out of the polysegment. If start and end of the polysegment are not
// identical, a line segment is automatically added.
let contour = Contour::new(polysegment);

// During the conversion to a contour, a line segment has been added which closes the polysegment
assert_eq!(contour.num_segments(), 4);

// Create a second contour by creating multiple line segments directly from vertices.
let hole = Contour::new(Polysegment::from_points(&[[1.5, 0.2], [3.5, 0.2], [3.5, 1.3], [1.5, 1.3]]));

// First element of the vector is interpreted as outer contour, all further
// elements are holes. The resulting shape is drawn below the code snippet.
let shape = Shape::new(vec![contour, hole]).expect("inputs form a valid shape");

// Calculate the surface area: Area of outer contour minus hole area
let quarter_circle_area = 0.25 * PI * (1.5f64).powi(2);
let center_rect_area = 1.5 * 2.0;
let hole_area = 1.1 * 2.0;

// Exact match except for floating point rounding errors (arcs are not
// approximated as polylines)
approxim::assert_abs_diff_eq!(shape.area(), 2.0 * quarter_circle_area + center_rect_area - hole_area, epsilon = 1e-15);

// Length of the hole contour
approxim::assert_abs_diff_eq!(shape.holes()[0].length(), 2.0 * (1.1 + 2.0), epsilon = 1e-15);

// Length of the first arc -> Is the first segment of the contour
// 0.5 * 1.5 * PI = Quarter circle circumference times radius.
approxim::assert_abs_diff_eq!(shape.contour()[0].length(), 0.5 * 1.5 * PI, epsilon = 1e-15); 

// Centroid of the hole
approxim::assert_abs_diff_eq!(shape.holes()[0].centroid(), [2.5, 0.75], epsilon = 1e-15);
```

## Transformation

The [`Transformation`] trait allows translating, rotating, scaling and mirroring
all [`Primitive`] and [`Composite`] types:

```rust
use planar_geo::prelude::*;
use std::f64::consts::PI;

// Translate a point
let mut pt = [2.0, 2.0];
pt.translate([1.0, 2.0]);

assert_eq!(pt, [3.0, 4.0]);

// Rotate a line segment
let mut ls = LineSegment::new([1.0, 0.0], [2.0, 0.0]).expect("start and stop are not identical");
ls.rotate([1.0, 1.0], PI);

approxim::assert_abs_diff_eq!(ls.start(), [1.0, 2.0], epsilon = 1e-15);
approxim::assert_abs_diff_eq!(ls.stop(), [0.0, 2.0], epsilon = 1e-15);

// Scale a polysegment
let mut polysegment = Polysegment::from_points(&[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0]]);
polysegment.scale(3.0);

let mut pts = polysegment.points();
assert_eq!(pts.next(), Some([0.0, 0.0]));
assert_eq!(pts.next(), Some([3.0, 0.0]));
assert_eq!(pts.next(), Some([3.0, 3.0]));

// Mirror a contour
let mut contour = Contour::new(polysegment);
contour.line_reflection([0.0, 0.0], [0.0, 1.0]);

let mut pts = contour.points();
assert_eq!(pts.next(), Some([0.0, 0.0]));
assert_eq!(pts.next(), Some([-3.0, 0.0]));
assert_eq!(pts.next(), Some([-3.0, 3.0]));
```

## Intersections, containment, coverage - Relationships between geometric entities

A major feature of this crate are the various methods available for defining
relationships between different geometric types, e.g. if they intersect, contain
or cover one another etc.

For example, the following code returns if points are covered by segments and
where those segments intersect:

![Intersection between segments][intersection_segments.svg]

_This image was created with examples/intersection_segments.rs_

```rust
use planar_geo::prelude::*;
use std::f64::consts::PI;

let line_1: Segment = LineSegment::new([0.0, 0.0], [3.0, 0.0])
    .expect("start and stop are not identical").into();
let line_2: Segment = LineSegment::new([2.0, -0.5], [2.0, 0.5])
    .expect("start and stop are not identical").into();
let arc: Segment = ArcSegment::from_center_radius_start_sweep_angle(
    [1.0, 0.0],
    0.5,
    -0.25*PI,
    1.5*PI
).expect("radius is positive and sweep angle is not zero").into();

// Are the following points part of the respective segment?
let pt1 = [2.3, 0.0];
let pt2 = [2.0, 0.1];
let pt3 = [1.0, 0.5];

assert!(line_1.covers(&pt1));
assert!(!line_1.covers(&pt2));
assert!(line_2.covers(&pt2));
assert!(arc.covers(&pt3));

// Find intersections between the segments. The order doesn't matter, i.e.
// line_1.intersections_primitive(&line_2) produces the same result as
// line_2.intersections_primitive(&line_1).

// line_1 and line_2 intersect once in point (2, 0)
assert_eq!(line_1.intersections_primitive(&line_2), PrimitiveIntersections::One([2.0, 0.0]));

// line_1 and arc intersect twice (in (0.5, 0.0) and (1.5, 0.0))
assert_eq!(line_1.intersections_primitive(&arc), PrimitiveIntersections::Two([[1.5, 0.0], [0.5, 0.0]]));

// line_2 and arc don't intersect at all
assert_eq!(line_2.intersections_primitive(&arc), PrimitiveIntersections::Zero);
```

It is also possible to calculate the intersections between composite types, as
shown in `examples/intersection_composites.rs`:

![Intersection between composite types][intersection_composites.svg]

These intersections have been calculated using the generic [`intersections`]
interface, which is available for any of the geometric types defined in this
crate:

```rust
use planar_geo::prelude::*;

let vertices = &[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
let contour = Contour::new(Polysegment::from_points(vertices));
let vertices = &[[0.1, 0.1], [0.9, 0.1], [0.9, 0.9], [0.1, 0.9]];
let hole = Contour::new(Polysegment::from_points(vertices));
let shape = Shape::new(vec![contour, hole]).expect("valid inputs");

let vertices = &[[2.0, 1.0], [2.0, 0.5], [0.0, 0.5]];
let polysegment = Polysegment::from_points(vertices);

let intersections: Vec<Intersection> = polysegment.intersections(&shape);
assert_eq!(intersections.len(), 4);
```

If the geometric entity has a surface area such as a [`Contour`] or a [`Shape`],
it is also possible to check if another entity is contained within or if they
overlap:

```rust
use planar_geo::prelude::*;

let vertices = &[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
let contour = Contour::new(Polysegment::from_points(vertices));

assert!(contour.contains(&[0.5, 0.5]).is_ok());
assert!(contour.contains(&[1.5, 0.5]).is_err());

let ls = LineSegment::new([-1.0, 0.5], [0.5, 0.5]).expect("valid line segment");

// ls is not fully contained within the contour ...
assert!(contour.contains(&ls).is_err());

// but at least one point of ls is contained within the contour (= they overlap)
assert!(contour.contains_any(&ls).is_ok());
```

# Customizing tolerances

A lot of the operations shown so far require comparing floating point numbers
for equality. To ensure numerical robustness, these comparisons test for
approximate equality (using the [approxim] crate as a backend). This raises the
question: Which tolerances should be used?

planar_geo aims to strike a balance between convenience and control in this
matter: By default, the [`DEFAULT_EPSILON`] and [`DEFAULT_MAX_RELATIVE`]
tolerances are used, which are selected to provide reasonable behaviour for
normal use cases. If it is necessary to customize the tolerances, a
[`Context`] can be created with [`with_tolerance`]:

```rust
use planar_geo::prelude::*;

let vertices = &[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
let contour = Contour::new(Polysegment::from_points(vertices));

let pt = [-1e-5, -1e-5];

// Default tolerances: Point is just outside the contour
assert!(contour.covers(&pt).is_err());

// Coarse tolerances: Point is regarded as being "approximately" covered
assert!(contour.with_tolerance(1e-4, 1e-4).covers(&pt).is_ok());
```

One might wonder why the default tolerances aren't simply zero: Shouldn't
that produce the most accurate results? Unfortunately, exact floating-point
comparisons can lead to surprising and unintuitive behaviour:

```rust
use planar_geo::prelude::*;

// ArcSegment::same_circle checks if center and radius of two ArcSegments are
// identical (i.e., if they lay on the same underlying circle).

let as1 = ArcSegment::new([0.1, 0.1], 0.1, 0.0, 1.0).expect("valid inputs");
let as2 = ArcSegment::from_start_middle_stop([0.2, 0.1], [0.1, 0.2], [0.0, 0.1]).expect("valid inputs");

// Intuitively, both arc segments are on the same circle with center [0.1, 0.1]
// and radius 0.1. With the default tolerances, this is indeed the case.
assert!(as1.same_circle(&as2));

// Using zero tolerances runs into the problem that 0.1 is not exactly
// representable in f64. Since the center of as2 needs to be calculated from
// three points, this leads to slight differences:
assert!(!as1.with_tolerance(0.0, 0.0).same_circle(&as2));
```

As shown above, the default tolerances deliver the result that corresponds to
the mathematical intent. Unless there is a specific reason to customize them, it
is therefore recommended to use the defaults.

# Features

## Parallel execution

Enable the `rayon` feature to opt into parallel execution:

```toml
planar_geo = { version = "0.7", features = ["rayon"] }
```

Queries and in-place transformations run sequentially by default. Call
[`in_parallel`] for a query or [`in_parallel_mut`] for an in-place
transformation. These methods are only available with the `rayon` feature.
Operations on a single primitive, such as translating a line segment, still
run sequentially.

```rust
use planar_geo::prelude::*;

let mut contour = Contour::new(Polysegment::from_points(&[
    [0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0],
]));
let point = [-1e-5, -1e-5];

assert!(contour.with_tolerance(1e-4, 1e-4).in_parallel().covers(&point).is_ok());
assert!(contour.in_parallel().with_tolerance(1e-4, 1e-4).covers(&point).is_ok());

contour.in_parallel_mut().translate([1.0, 1.0]);
assert!(contour.contains(&[1.5, 1.5]).is_ok());
```

In [Relationships between geometric entities](#intersections-containment-coverage---relationships-between-geometric-entities),
we used `polysegment.intersections(&shape)` to find where a polysegment crosses
a shape. With `rayon` enabled, it is possible to use
`polysegment.in_parallel().intersections(&shape)` for running the same
calculation in parallel. Note that the order of returned intersections may
differ from that of the serial computation.

The `rayon` feature also provides parallel iterator equivalents for the
specialized intersection methods, such as `intersections_line_par()` for
`intersections_line()`. If you only need a count, the parallel iterator avoids
allocating a `Vec` for the results. Call these methods without `in_parallel()`.

To run this example, add `rayon = "1"` to your own dependencies. The Rayon
prelude brings parallel iterator methods such as `count()` into scope.

```rust
use planar_geo::prelude::*;
use rayon::prelude::*;

let contour = Contour::new(Polysegment::from_points(&[
    [0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0],
]));

assert_eq!(contour.intersections_point_par(&[0.5, 0.0]).count(), 1);

let line = Line::from_point_angle([0.5, 0.5], 0.0);
assert_eq!(contour.intersections_line_par(&line).count(), 2);
```

When `convex_hull` is also enabled, `rayon` parallelizes the divide-and-conquer
step of the `planar_convex_hull` algorithm. Call `convex_hull()` as usual; this
does not require an `in_parallel()` context.

## Convex hull

When the `convex_hull` feature is enabled (true by default), [`Contour`]
and [`Shape`] have `convex_hull` methods which return the convex hulls of their
corner points. Under the hood, this feature uses the
[planar_convex_hull](https://crates.io/crates/planar_convex_hull) crate.

## Serialization and deserialization

When the `serde` feature is enabled, all geometric objects can be serialized and
deserialized using the [serde](https://crates.io/crates/serde) crate.

## Visualization

When the `cairo` feature is enabled, all geometric objects have a `draw`
method which can be used to draw them onto a 
[cairo](https://gtk-rs.org/gtk-rs-core/stable/latest/docs/cairo/) [`cairo::Context`].
See the [module-level documentation][draw]
for more. All images used in the documentation were created using this
functionality.

## Embedded images in documentation

When building the documentation with `doc-images` enabled integrates images
into the docstrings of items using the 
[embed-doc-image](https://crates.io/crates/embed-doc-image) crate.

# Documentation

## Building

When building the documentation, it is recommended to enable all features with
`cargo doc --all-features`; otherwise the generated documentation will not have
any images and will miss the items hidden behind feature flags.

## Additional resources

Some algorithms deserve a more thorough documentation than is possible in a
Rust function docstring. Therefore, the `docs` folder contains standalone
documents with detailed algorithm descriptions.

Currently, the following documents are available:
- `docs/point_inside_contour/point_inside_contour.md` describes how to use the
ray casting algorithm to determine if a point is inside or outside a contour.
