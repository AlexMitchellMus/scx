// Written for solidcorex. Apache-2.0.
use super::*;

#[test]
fn a_raised_row_is_the_same_curve() {
    let row = [
        [0.0, 0.0, 0.0, 1.0],
        [1.0, 2.0, 0.0, 0.5],
        [2.0, 0.0, 1.0, 1.0],
    ];
    let up = raise(&row, 5).expect("raised");
    assert_eq!(up.len(), 6);
    for t in [0.0, 0.3, 0.5, 0.9, 1.0] {
        let a = pt(hom_at(&row, t).expect("at"));
        let b = pt(hom_at(&up, t).expect("at"));
        assert!((a - b).length() < 1e-14, "{t}");
    }
}

#[test]
fn a_moved_face_moves_its_points() {
    let f = FillFace {
        form: Quadric::Sphere {
            o: Vec3::new(1.0, 2.0, 3.0),
            r: 2.0,
            sign: 1.0,
        },
        normal: Vec3::new(0.0, 0.0, 1.0),
    };
    let by = Vec3::new(0.5, -1.0, 2.0);
    let g = f.shifted(by);
    let p = Point3::new(3.0, 2.0, 3.0);
    assert!(f.distance(p).abs() < 1e-15);
    assert!(g.distance(p - by).abs() < 1e-15);
}
