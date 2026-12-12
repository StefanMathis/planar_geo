use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use cairo_viewport::{SideLength, Viewport};
use planar_geo::{
    contour::ArrowHeadSize,
    draw::{Color, LineCap, LineJoin, LineStyle, Style},
    prelude::*,
};

#[test]
fn test_horizontal_arrow() {
    {
        let arrow = Contour::arrow_from_head_length_angle(
            [0.0, 0.0],
            1.0,
            0.0,
            0.0,
            ArrowHeadSize::Height(0.5),
        )
        .unwrap();
        let style = Style {
            line_style: LineStyle::Solid,
            background_color: Color::new(1.0, 1.0, 1.0, 1.0),
            line_cap: LineCap::Round,
            line_join: LineJoin::Miter,
            ..Default::default()
        };

        let view = Viewport::from_bounding_box(&arrow.bounding_box(), SideLength::Long(500));

        assert!(
            view.compare_or_create(
                std::path::Path::new("tests/img/horizontal_arrow.png"),
                |cr| {
                    // Set the background to white
                    cr.set_source_rgb(1.0, 1.0, 1.0);
                    cr.paint()?;
                    arrow.draw(&style, cr)
                },
                0.99
            )
            .is_ok()
        );
    }
    {
        let arrow = Contour::arrow_from_head_length_angle(
            [0.0, 0.0],
            1.0,
            0.0,
            0.2,
            ArrowHeadSize::Height(0.5),
        )
        .unwrap();
        let style = Style {
            line_style: LineStyle::Solid,
            background_color: Color::new(1.0, 1.0, 1.0, 1.0),
            ..Default::default()
        };

        let view = Viewport::from_bounding_box(&arrow.bounding_box(), SideLength::Long(500));

        assert!(
            view.compare_or_create(
                std::path::Path::new("tests/img/horizontal_arrow_with_stem.png"),
                |cr| {
                    // Set the background to white
                    cr.set_source_rgb(1.0, 1.0, 1.0);
                    cr.paint()?;
                    arrow.draw(&style, cr)
                },
                0.99
            )
            .is_ok()
        );
    }
}

#[test]
fn test_vertical_arrow() {
    {
        let arrow = Contour::arrow_from_head_length_angle(
            [0.0, 0.0],
            1.0,
            FRAC_PI_2,
            0.0,
            ArrowHeadSize::Height(0.5),
        )
        .unwrap();
        let style = Style {
            line_style: LineStyle::Solid,
            background_color: Color::new(1.0, 1.0, 1.0, 1.0),
            ..Default::default()
        };

        let view = Viewport::from_bounding_box(&arrow.bounding_box(), SideLength::Long(500));

        assert!(
            view.compare_or_create(
                std::path::Path::new("tests/img/vertical_arrow.png"),
                |cr| {
                    // Set the background to white
                    cr.set_source_rgb(1.0, 1.0, 1.0);
                    cr.paint()?;
                    arrow.draw(&style, cr)
                },
                0.99
            )
            .is_ok()
        );
    }
    {
        let arrow = Contour::arrow_from_head_length_angle(
            [0.0, 0.0],
            1.0,
            FRAC_PI_2,
            0.2,
            ArrowHeadSize::Height(0.5),
        )
        .unwrap();
        let style = Style {
            line_style: LineStyle::Solid,
            background_color: Color::new(1.0, 1.0, 1.0, 1.0),
            ..Default::default()
        };

        let view = Viewport::from_bounding_box(&arrow.bounding_box(), SideLength::Long(500));

        assert!(
            view.compare_or_create(
                std::path::Path::new("tests/img/vertical_arrow_with_stem.png"),
                |cr| {
                    // Set the background to white
                    cr.set_source_rgb(1.0, 1.0, 1.0);
                    cr.paint()?;
                    arrow.draw(&style, cr)
                },
                0.99
            )
            .is_ok()
        );
    }
}

#[test]
fn test_diagonal_arrow() {
    {
        let arrow = Contour::arrow_from_head_length_angle(
            [0.0, 0.0],
            1.0,
            FRAC_PI_4,
            0.0,
            ArrowHeadSize::Height(0.5),
        )
        .unwrap();
        let style = Style {
            line_style: LineStyle::Solid,
            background_color: Color::new(1.0, 1.0, 1.0, 1.0),
            ..Default::default()
        };

        let view = Viewport::from_bounding_box(&arrow.bounding_box(), SideLength::Long(500));

        assert!(
            view.compare_or_create(
                std::path::Path::new("tests/img/diagonal_arrow.png"),
                |cr| {
                    // Set the background to white
                    cr.set_source_rgb(1.0, 1.0, 1.0);
                    cr.paint()?;
                    arrow.draw(&style, cr)
                },
                0.99
            )
            .is_ok()
        );
    }
    {
        let arrow = Contour::arrow_from_head_length_angle(
            [0.0, 0.0],
            1.0,
            FRAC_PI_4,
            0.2,
            ArrowHeadSize::Height(0.5),
        )
        .unwrap();
        let style = Style {
            line_style: LineStyle::Solid,
            background_color: Color::new(1.0, 1.0, 1.0, 1.0),
            ..Default::default()
        };

        let view = Viewport::from_bounding_box(&arrow.bounding_box(), SideLength::Long(500));

        assert!(
            view.compare_or_create(
                std::path::Path::new("tests/img/diagonal_arrow_with_stem.png"),
                |cr| {
                    // Set the background to white
                    cr.set_source_rgb(1.0, 1.0, 1.0);
                    cr.paint()?;
                    arrow.draw(&style, cr)
                },
                0.99
            )
            .is_ok()
        );
    }
}

#[test]
fn test_arrow_with_dashed_tail() {
    let angle = 20.0 / 180.0 * PI;
    let arrow = Contour::arrow_from_head_length_angle(
        [0.0, 0.0],
        1.0,
        angle,
        0.0,
        ArrowHeadSize::Height(0.1),
    )
    .unwrap();
    let style = Style {
        line_style: LineStyle::default_dashed(),
        ..Default::default()
    };

    let polysegment = Contour::rectangle([0.0, 0.0], [1.0, 1.0]);
    let rectangle = Shape::new(vec![polysegment]).unwrap();

    let view = Viewport::from_bounded_entities(
        [BoundingBox::from(&arrow), BoundingBox::from(&rectangle)].into_iter(),
        SideLength::Long(500),
    )
    .unwrap();

    assert!(
        view.compare_or_create(
            std::path::Path::new("tests/img/arrow_with_dashed_tail.png"),
            |cr| {
                // Set the background to white
                cr.set_source_rgb(1.0, 1.0, 1.0);
                cr.paint()?;
                arrow.draw(&style, cr)?;
                rectangle.draw(&style, cr)?;
                Ok(())
            },
            0.99
        )
        .is_ok()
    );
}
