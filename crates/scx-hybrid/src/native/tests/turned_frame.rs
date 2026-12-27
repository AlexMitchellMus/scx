// Written for solidcorex. Apache-2.0.
//! The same solids in the coordinate frame and turned off it, where the stored axes carry roundings.
use super::*;
use scx_num::frame::Sense;

#[test]
fn a_turned_balls_cut_through_its_centre_holds_the_nearest_place() -> Result<(), Error> {
    let doc = Document::default();
    let mut plain = PlainCx::with_budget(50_000_000);
    let mut cx = plain.cx(&doc);
    let frame = Frame::new(Point3::ORIGIN, Axis::Z, Axis::new(1., 1., 0.)).ok_or(Error::Invalid)?;
    let ball = scx_make::sphere(&frame, Length::from_mm(2.), &mut cx).map_err(|_| Error::Defect)?;
    let at = Frame::from_axes(Point3::new(-4., 0., -4.), Axis::X, Axis::Z)
        .map_err(|_| Error::Invalid)?;
    let half =
        scx_make::block(&at, [Length::from_mm(8.); 3], &mut cx).map_err(|_| Error::Invalid)?;
    let cut = scx_boolean::boolean(
        &ball.body,
        &half.body,
        scx_boolean::BooleanOp::Intersect,
        &mut cx,
    )
    .map_err(|_| Error::Defect)?;
    let solid = BrepSolid::metered_only(cut.body)?;
    let stop = Stop::new();
    for (x, z) in [(3., 1.), (-2.5, 1.5), (0.25, -3.), (-3., -0.5)] {
        let p = [x, 0., z];
        let got = solid.query(p, &mut Budget::unlimited(), &stop)?;
        assert!((got - (hypot(x, z) - 2.)).abs() < 1e-12, "{p:?} {got}");
    }
    Ok(())
}

#[test]
fn a_skewed_balls_seam_ties_with_its_nominal_sphere() -> Result<(), Error> {
    use scx_surface::Sphere;
    let e = f64::EPSILON;
    let frame = Frame::from_axes(Point3::ORIGIN, Axis::new(1., 0., 6. * e), Axis::Z)
        .map_err(|_| Error::Invalid)?;
    let p = Point3::new(0., 1., 0.);
    let ball = |r| Sphere::new(frame, Length::from_mm(r), Sense::Forward);
    let small = ball(2.).map_err(|_| Error::Invalid)?;
    assert!(support::sphere(&small, p).mig() < 1.);
    assert!(support::sphere_beyond(&small, p, 1., 1e-5));
    assert!(!support::sphere_beyond(&small, p, 1_f64.next_up(), 1e-5));
    // A larger one can come nearer by more than is admitted.
    let r = 1_073_741_824.;
    let large = ball(r).map_err(|_| Error::Invalid)?;
    assert!(!support::sphere_beyond(&large, p, r - 1., 1e-5));
    Ok(())
}
