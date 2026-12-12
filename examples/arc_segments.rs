use cairo_viewport::{SideLength, Viewport};
use planar_geo::prelude::*;
use std::path::PathBuf;

fn file_path(filename: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join(format!("docs/img/{filename}.svg"))
}

fn main() {
    let start = [0.0, 2.0];
    let stop = [2.0, 0.0];
    let radius: f64 = 2.0;

    // Counter-clockwise small arc (positive)
    let mut red_arc = ArcSegment::from_start_stop_radius(start, stop, radius, true, false).unwrap();
    red_arc.line_reflection([0.0, 0.0], [1.0, 0.0]);
    let red_style = Style {
        line_color: Color::new(1.0, 0.0, 0.0, 1.0),
        line_width: 2.0,
        ..Default::default()
    };

    // Counter-clockwise large arc (positive)
    let mut blue_arc = ArcSegment::from_start_stop_radius(start, stop, radius, true, true).unwrap();
    blue_arc.line_reflection([0.0, 0.0], [1.0, 0.0]);
    let blue_style = Style {
        line_color: Color::new(0.0, 0.0, 1.0, 1.0),
        line_width: 2.0,
        ..Default::default()
    };

    let mut green_arc =
        ArcSegment::from_start_stop_radius(start, stop, radius, false, false).unwrap();
    green_arc.line_reflection([0.0, 0.0], [1.0, 0.0]);
    let green_style = Style {
        line_color: Color::new(0.0, 1.0, 0.0, 1.0),
        line_width: 2.0,
        ..Default::default()
    };

    // Clockwise small arc (negative)
    let mut yellow_arc =
        ArcSegment::from_start_stop_radius(start, stop, radius, false, true).unwrap();
    yellow_arc.line_reflection([0.0, 0.0], [1.0, 0.0]);
    let yellow_style = Style {
        line_color: Color::new(1.0, 1.0, 0.0, 1.0),
        line_width: 2.0,
        ..Default::default()
    };

    let bb = BoundingBox::new(-2.1, 4.1, -4.1, 2.1);
    let view = Viewport::from_bounding_box(&bb, SideLength::Long(600));

    let grid_style = Style {
        line_color: Color {
            r: 0.3,
            g: 0.3,
            b: 0.3,
            a: 1.0,
        },
        ..Default::default()
    };

    let cs_style = Style {
        line_color: Color {
            r: 0.0,
            g: 0.0,
            b: 0.0,
            a: 1.0,
        },
        background_color: Color {
            r: 0.0,
            g: 0.0,
            b: 0.0,
            a: 1.0,
        },
        line_width: 2.0,
        line_cap: cairo::LineCap::Square,
        ..Default::default()
    };

    let fp = file_path("example_four_arcs");
    view.write_to_file(&fp, |cr| {
        cr.set_source_rgb(1.0, 1.0, 1.0);
        cr.paint()?;

        grid(&bb, 1.0, [0.0, 0.0], &grid_style, cr)?;

        red_arc.draw(&red_style, cr)?;
        blue_arc.draw(&blue_style, cr)?;
        green_arc.draw(&green_style, cr)?;
        yellow_arc.draw(&yellow_style, cr)?;

        coordinate_system(
            [0.0, 0.0],
            0.5,
            -0.5,
            ArrowHeadSize::Height(0.125),
            &cs_style,
            cr,
        )
    })
    .expect("image creation failed");
}
