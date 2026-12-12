use planar_geo::prelude::*;

fn square(min: f64, max: f64) -> Contour {
    Contour::new(Polysegment::from_points(&[
        [min, min],
        [max, min],
        [max, max],
        [min, max],
    ]))
}

#[test]
fn tolerance_and_execution_preference_compose() {
    let contour = square(0.0, 4.0);
    let point = [2.0, -1e-5];
    let expected = Ok(Covered::OnBoundary(SegmentKey::from_segment_idx(0)));

    assert!(contour.covers(&point).is_err());
    let mut context = contour.with_tolerance(1e-4, 0.0);
    assert!(!context.in_parallel);
    assert_eq!(context.covers(&point), expected);

    context.in_parallel = true;
    assert_eq!(context.covers(&point), expected);

    #[cfg(feature = "rayon")]
    {
        let tolerance_first = contour.with_tolerance(1e-4, 0.0).in_parallel();
        let execution_first = contour.in_parallel().with_tolerance(1e-4, 0.0);

        assert!(tolerance_first.in_parallel && execution_first.in_parallel);
        assert_eq!(tolerance_first.covers(&point), expected);
        assert_eq!(execution_first.covers(&point), expected);
    }
}

#[test]
fn shape_area_context_handles_many_segments_and_holes() {
    // Each side of the 64-by-64 square consists of 64 unit segments.
    let mut points = Vec::with_capacity(256);
    for side in 0..4 {
        for offset in 0..64 {
            let offset = f64::from(offset);
            points.push(match side {
                0 => [offset, 0.0],
                1 => [64.0, offset],
                2 => [64.0 - offset, 64.0],
                _ => [0.0, 64.0 - offset],
            });
        }
    }
    let outer = Contour::new(Polysegment::from_points(&points));

    for reverse_outer in [false, true] {
        let mut outer = outer.clone();
        if reverse_outer {
            outer.reverse();
        }
        let mut hole = square(8.0, 16.0);
        hole.reverse();

        let shapes = [
            (Shape::from_outer(outer.clone()).unwrap(), 4096.0),
            (
                Shape::new(vec![outer, hole, square(32.0, 48.0)]).unwrap(),
                4096.0 - 64.0 - 256.0,
            ),
        ];
        for (shape, expected) in shapes {
            assert_eq!(shape.area(), expected);
            for in_parallel in [false, true] {
                let mut context = shape.with_tolerance(0.0, 0.0);
                context.in_parallel = in_parallel;
                // The integer-valued segment contributions are exactly representable.
                assert_eq!(context.area(), expected);
            }
        }
    }
}

#[test]
fn shape_area_context_preserves_arc_areas_and_orientation() {
    use std::f64::consts::PI;

    // A radius-4 semicircle, split into 64 arcs and closed by a straight diameter.
    let arcs = (0..64).map(|i| {
        Segment::from(
            ArcSegment::from_center_radius_start_sweep_angle(
                [0.0, 0.0],
                4.0,
                f64::from(i) * PI / 64.0,
                PI / 64.0,
            )
            .unwrap(),
        )
    });
    let outer = Contour::new(Polysegment::from_iter(arcs));

    for reverse_outer in [false, true] {
        let mut outer = outer.clone();
        if reverse_outer {
            outer.reverse();
        }
        let mut hole = Contour::circle([-1.0, 1.0], 0.25);
        hole.reverse();
        let shape = Shape::new(vec![outer, hole, Contour::circle([1.0, 1.0], 0.5)]).unwrap();
        let expected = PI * (0.5 * 4.0_f64.powi(2) - 0.25_f64.powi(2) - 0.5_f64.powi(2));
        // Allow for rounding in each segment's area and in the reduction over segments.
        let max_relative = 8.0 * shape.num_segments() as f64 * f64::EPSILON;
        approxim::assert_relative_eq!(shape.area(), expected, max_relative = max_relative);
        for in_parallel in [false, true] {
            let mut context = shape.with_tolerance(0.0, 0.0);
            context.in_parallel = in_parallel;
            approxim::assert_relative_eq!(context.area(), expected, max_relative = max_relative);
        }
    }
}

#[cfg(feature = "rayon")]
#[test]
fn mutable_context_translates_a_shape_in_place() {
    let mut shape = Shape::new(vec![square(0.0, 4.0), square(1.0, 3.0)]).unwrap();
    let mut translated = shape.clone();
    translated.translate([5.0, -1.0]);

    shape.in_parallel_mut().translate([5.0, -1.0]);

    for (actual, expected) in shape.contours().iter().zip(translated.contours()) {
        assert_eq!(
            actual.segments().collect::<Vec<_>>(),
            expected.segments().collect::<Vec<_>>()
        );
        let segments: Vec<_> = actual.segments().collect();
        for (first, second) in segments.iter().zip(segments.iter().cycle().skip(1)) {
            assert_eq!(first.stop(), second.start());
        }
    }

    assert!(shape.in_parallel().contains(&[5.5, -0.5]).is_ok());
    assert_eq!(
        shape.in_parallel().contains(&[7.0, 1.0]),
        shape.contains(&[7.0, 1.0]),
    );
    assert!(shape.contains(&[7.0, 1.0]).is_err());
    assert_eq!(shape.in_parallel().area(), 12.0);
    // The centroid involves floating-point sums and division of area moments.
    approxim::assert_relative_eq!(
        shape.in_parallel().centroid(),
        [7.0, 1.0],
        max_relative = 8.0 * f64::EPSILON
    );
    assert_eq!(
        shape.in_parallel().bounding_box(),
        BoundingBox::new(5.0, 9.0, -1.0, 3.0)
    );
    assert_eq!(shape.contour().in_parallel().length(), 16.0);
}

#[test]
fn contains_any_line_uses_the_context_tolerance() {
    let contour = square(1e-5, 1.0);
    let shape = Shape::from_outer(contour.clone()).unwrap();
    let polysegment = contour.polysegment();
    let line = Line::from_point_angle([0.0, 0.0], 0.0);

    assert!(polysegment.contains_any(&line).is_err());
    assert!(contour.contains_any(&line).is_err());
    assert!(shape.contains_any(&line).is_err());

    for in_parallel in [false, true] {
        let mut path_context = polysegment.with_tolerance(1e-4, 0.0);
        let mut contour_context = contour.with_tolerance(1e-4, 0.0);
        let mut shape_context = shape.with_tolerance(1e-4, 0.0);

        path_context.in_parallel = in_parallel;
        contour_context.in_parallel = in_parallel;
        shape_context.in_parallel = in_parallel;

        let expected = Ok(Overlap::Point([1.0, 0.0]));
        assert_eq!(path_context.contains_any(&line), expected);
        assert_eq!(contour_context.contains_any(&line), expected);
        assert_eq!(shape_context.contains_any(&line), expected);
    }
}

#[cfg(feature = "rayon")]
#[test]
fn intersection_execution_preserves_points_and_segment_keys() {
    let shape = Shape::new(vec![square(0.0, 4.0), square(1.0, 3.0)]).unwrap();
    let line = Line::from_point_angle([0.0, 2.0], 0.0);
    let expected: Vec<_> = [
        ([0.0, 2.0], SegmentKey::new(0, 3)),
        ([1.0, 2.0], SegmentKey::new(1, 3)),
        ([3.0, 2.0], SegmentKey::new(1, 1)),
        ([4.0, 2.0], SegmentKey::new(0, 1)),
    ]
    .into_iter()
    .map(|(point, left)| Intersection {
        point,
        left,
        right: SegmentKey::default(),
    })
    .collect();

    for mut intersections in [
        shape.intersections(&line),
        shape.in_parallel().intersections(&line),
        line.in_parallel()
            .intersections(&shape)
            .into_iter()
            .map(Intersection::switch)
            .collect(),
    ] {
        intersections.sort_by(|a, b| a.point[0].total_cmp(&b.point[0]));
        assert_eq!(intersections, expected);
    }
}
