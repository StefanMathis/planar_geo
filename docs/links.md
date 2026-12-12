planar_geo
==========

<!-- This file has ben generated with build.rs by concatenating docs/links.md,
docs/main.md and (if available docs/end.md). Do not modify this file, instead
modify the components. -->

[`ArcSegment`]: https://docs.rs/planar_geo/{{VERSION}}/planar_geo/segment/arc_segment/struct.ArcSegment.html
[`LineSegment`]: https://docs.rs/planar_geo/{{VERSION}}/planar_geo/segment/line_segment/struct.LineSegment.html
[`Segment`]: https://docs.rs/planar_geo/{{VERSION}}/planar_geo/segment/enum.Segment.html
[`Polysegment`]: https://docs.rs/planar_geo/{{VERSION}}/planar_geo/polysegment/struct.Polysegment.html
[`Contour`]: https://docs.rs/planar_geo/{{VERSION}}/planar_geo/contour/struct.Contour.html
[`Shape`]: https://docs.rs/planar_geo/{{VERSION}}/planar_geo/shape/struct.Shape.html
[`Primitive`]: https://docs.rs/planar_geo/{{VERSION}}/planar_geo/primitive/trait.Primitive.html
[`Composite`]: https://docs.rs/planar_geo/{{VERSION}}/planar_geo/composite/trait.Composite.html
[`Transformation`]: https://docs.rs/planar_geo/{{VERSION}}/planar_geo/trait.Transformation.html
[`Geometry`]: https://docs.rs/planar_geo/{{VERSION}}/planar_geo/geometry/enum.Geometry.html
[`intersections`]: https://docs.rs/planar_geo/{{VERSION}}/planar_geo/geometry/enum.GeometryRef.html#method.intersections
[`DEFAULT_EPSILON`]: https://docs.rs/planar_geo/{{VERSION}}/planar_geo/constant.DEFAULT_EPSILON.html
[`DEFAULT_MAX_RELATIVE`]: https://docs.rs/planar_geo/{{VERSION}}/planar_geo/constant.DEFAULT_MAX_RELATIVE.html
[`Context`]: https://docs.rs/planar_geo/{{VERSION}}/planar_geo/struct.Context.html
[`with_tolerance`]: https://docs.rs/planar_geo/{{VERSION}}/planar_geo/trait.WithContext.html#method.with_tolerance
[`in_parallel`]: https://docs.rs/planar_geo/{{VERSION}}/planar_geo/trait.WithContext.html#method.in_parallel
[`in_parallel_mut`]: https://docs.rs/planar_geo/{{VERSION}}/planar_geo/trait.WithContext.html#method.in_parallel_mut
[crate_index]: https://docs.rs/planar_geo/{{VERSION}}/planar_geo/.
[draw]: https://docs.rs/planar_geo/{{VERSION}}/planar_geo/draw/index.html.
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

The full API documentation is available at https://docs.rs/planar_geo/{{VERSION}}/planar_geo.
