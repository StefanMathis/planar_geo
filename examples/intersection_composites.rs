use cairo_viewport::{SideLength, Viewport};
use planar_geo::prelude::*;

fn main() {
    let vertices = vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let c1 = Contour::new(Polysegment::from_points(&vertices));

    let vertices = vec![[0.1, 0.1], [0.9, 0.1], [0.9, 0.9], [0.1, 0.9]];
    let c2 = Contour::new(Polysegment::from_points(&vertices));

    let shape = Shape::new(vec![c1, c2]).unwrap();

    let polysegment = Polysegment::from_points(&[[-1.0, 1.0], [-0.5, 0.5], [1.5, 0.5], [2.0, 1.0]]);

    let view = Viewport::from_bounding_box(
        &BoundingBox::new(-1.2, 2.2, -0.1, 1.1),
        SideLength::Long(500),
    );

    let style = Style {
        line_color: Color::new(0.0, 0.0, 0.0, 1.0),
        line_width: 2.0,
        line_style: LineStyle::Solid,
        background_color: Color::from_rgba8(144, 213, 255, 255),
        ..Default::default()
    };

    let intersected_segments_style = Style {
        line_color: Color::new(1.0, 1.0, 0.0, 1.0),
        line_width: 3.0,
        line_style: LineStyle::Solid,
        ..Default::default()
    };

    let intersection_style = IntersectionStyle::default();

    let draw_fn = |cr: &cairo::Context| {
        // Set the background to white
        cr.set_source_rgb(1.0, 1.0, 1.0);
        cr.paint()?;

        shape.draw(&style, cr)?;
        polysegment.draw(&style, cr)?;
        for i in shape.intersections_polysegment(&polysegment) {
            i.draw(
                &intersection_style,
                Some(DrawableRef::new(&shape, intersected_segments_style.clone())),
                Some(DrawableRef::new(
                    &polysegment,
                    intersected_segments_style.clone(),
                )),
                cr,
            )?;
        }

        Ok(())
    };

    let path = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("docs/img/intersection_composites.svg");

    view.write_to_file(path, draw_fn)
        .expect("image could not be created");
}
