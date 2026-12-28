// Written for solidcorex. Apache-2.0.
//! Synthetic cubic faces, with a stated row order, not a producer sample.

use scx_brep::Document;
use scx_num::units::Length;
use scx_p21::parse;
use scx_step::tessellated::{CubicMesh, CubicOrder, Malformed, TessellatedError, cubic_mesh};

use crate::fixture::{coords, exchange, near};

const ROW: &str = "(1,2,3,4,5,6,7,8,9,10)";
const REVERSED: &str = "(4,3,2,1,9,8,7,6,5,10)";

fn perimeter() -> CubicOrder {
    CubicOrder::new([0, 1, 2, 3, 4, 5, 6, 7, 8, 9]).unwrap()
}

// Pole ijk is at (i,j,0), except 111 at (1,1,h).
fn net(h: f64) -> [[f64; 3]; 10] {
    [
        [3., 0., 0.],
        [2., 1., 0.],
        [1., 2., 0.],
        [0., 3., 0.],
        [0., 2., 0.],
        [0., 1., 0.],
        [0., 0., 0.],
        [1., 0., 0.],
        [2., 0., 0.],
        [1., 1., h],
    ]
}

fn face(points: &[[f64; 3]], rows: &str) -> String {
    let count = points.len();
    format!(
        "#30=COORDINATES_LIST('',{count},({}));\
         #51=CUBIC_BEZIER_TRIANGULATED_FACE('Patch',#30,{count},(),$,({rows}));",
        coords(points)
    )
}

fn read(
    data: &str,
    edition_arc: u8,
    order: CubicOrder,
    mm: f64,
    distance: f64,
) -> Result<CubicMesh, TessellatedError> {
    let file = format!(
        "ISO-10303-21;HEADER;FILE_DESCRIPTION(('t'),'2;1');FILE_NAME('t','',(''),(''),'','','');\
         FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF {{ 1 0 10303 442 {edition_arc} 1 4 }}'));\
         ENDSEC;DATA;{data}ENDSEC;END-ISO-10303-21;"
    );
    let ex = parse(&file).unwrap().exchange;
    cubic_mesh(
        &ex,
        51,
        mm,
        order,
        Length::from_mm(distance),
        &Document::default(),
    )
}

// The centre of the patch is the centroid of one cell of every dyadic grid.
// Measure it on the returned triangles, independently of the reader's evaluator.
fn check(got: &CubicMesh, centre: f64, sign: f64) {
    let mesh = &got.mesh;
    let bound = got.deviation.mm();
    assert!(bound > 0. && bound <= 0.01);
    assert_eq!(mesh.accuracy(), Length::ZERO);
    let mut found = false;
    for t in mesh.triangles() {
        let [a, b, c] = t.map(|i| mesh.positions()[i.index()]);
        assert!(sign * (b - a).cross(c - a).z > 0.);
        let x = (a.x + b.x + c.x) / 3.;
        let y = (a.y + b.y + c.y) / 3.;
        let z = (a.z + b.z + c.z) / 3.;
        near(z, centre * x * y * (3. - x - y), bound);
        if x == 1. && y == 1. {
            near(z, centre, bound);
            found = true;
        }
    }
    assert!(found);
    for p in mesh.positions() {
        if p.x == 0. || p.y == 0. || p.x + p.y == 3. {
            assert_eq!(p.z, 0.);
        }
    }
}

#[test]
fn the_raised_pole_survives_faceting_an_edit_and_a_reversal() {
    // z = 5.4uvw gives 0.2 mm at u = v = w = 1/3, even with three flat edges.
    let data = face(&net(0.9), ROW);
    let fine = read(&data, 3, perimeter(), 1., 0.01).unwrap();
    check(&fine, 0.2, 1.);
    let coarse = read(&data, 3, perimeter(), 1., 0.1).unwrap();
    assert!(coarse.mesh.triangles().len() < fine.mesh.triangles().len());
    check(
        &read(&face(&net(1.8), REVERSED), 4, perimeter(), 1., 0.01).unwrap(),
        0.4,
        -1.,
    );

    let shifted = CubicOrder::new([1, 2, 3, 4, 5, 6, 7, 8, 9, 0]).unwrap();
    let data = face(&net(0.9), "(10,1,2,3,4,5,6,7,8,9)");
    assert_eq!(read(&data, 7, shifted, 1., 0.01).unwrap(), fine);
}

#[test]
fn an_affine_patch_needs_one_triangle_in_file_units_scaled_to_mm() {
    let got = read(&face(&net(0.), ROW), 3, perimeter(), 25.4, 0.01).unwrap();
    assert_eq!(got.mesh.triangles().len(), 1);
    let far = got.mesh.positions().iter().map(|p| p.x).fold(0., f64::max);
    near(far, 76.2, got.deviation.mm());
    assert!(got.deviation.mm() <= 0.01);
}

#[test]
fn a_curved_edge_welds_in_reverse_between_differently_curved_patches() {
    let mut points = net(0.9).to_vec();
    points[1][2] = 0.2;
    points[2][2] = -0.1;
    points.extend([
        [3., 1., 0.],
        [3., 2., 0.],
        [3., 3., 0.],
        [2., 3., 0.],
        [1., 3., 0.],
        [2., 2., 0.],
    ]);
    let data = face(&points, &format!("{ROW},(4,3,2,1,11,12,13,14,15,16)"));
    let got = read(&data, 3, perimeter(), 1., 0.01).unwrap();
    let vertices = got.mesh.positions();
    let edge: Vec<_> = vertices.iter().filter(|p| p.x + p.y == 3.).collect();
    let n = edge.len() - 1;
    assert!(n > 1);
    assert_eq!(vertices.len(), (n + 1) * (n + 1));
    assert_eq!(got.mesh.triangles().len(), 2 * n * n);
    for p in edge {
        let t = p.y / 3.;
        near(p.z, 3. * t * (1. - t) * (0.2 * (1. - t) - 0.1 * t), 1e-14);
    }
}

#[test]
fn the_ordinary_reader_does_not_guess_the_order() {
    let ex = exchange(&face(&net(0.9), ROW));
    let mut reader = scx_step::tessellated::Reader::new(&ex);
    assert!(matches!(
        reader.read(51, 1., &Document::default()),
        Err(TessellatedError::Unsupported { entity: 51, .. })
    ));
}

#[test]
fn malformed_or_unsupported_faces_do_not_fall_back_to_the_corners() {
    use TessellatedError::{Malformed as Bad, Unsupported};
    let read_row = |row: &str| read(&face(&net(0.9), row), 3, perimeter(), 1., 0.01);
    assert!(CubicOrder::new([0; 10]).is_none());
    for last in ["0", "11", "1.5"] {
        assert!(matches!(
            read_row(&ROW.replace("10", last)),
            Err(Bad {
                entity: 51,
                what: Malformed::Index
            })
        ));
    }
    assert!(matches!(
        read_row("(1,4,7)"),
        Err(Bad {
            what: Malformed::CubicFace,
            ..
        })
    ));
    let data = face(&net(0.9), ROW);
    let normals = data.replace("(),$", "((0.,0.,1.)),$");
    assert!(matches!(
        read(&normals, 3, perimeter(), 1., 0.01),
        Err(Bad {
            what: Malformed::CubicFace,
            ..
        })
    ));
    for arc in [1, 99] {
        assert!(matches!(
            read(&data, arc, perimeter(), 1., 0.01),
            Err(Unsupported { entity: 51, .. })
        ));
    }
    assert!(read(&data, 3, perimeter(), 1., f64::NAN).is_err());
    assert!(read(&data, 3, perimeter(), 1., 0.).is_err());
    assert!(read(&data, 3, perimeter(), 0., 0.01).is_err());
}

#[test]
fn neither_a_grid_over_budget_nor_lost_triangles_receive_a_bound() {
    let huge = face(&net(1e8), ROW);
    assert!(matches!(
        read(&huge, 3, perimeter(), 1., 0.01),
        Err(TessellatedError::TooMany { .. })
    ));
    let fins = face(&net(0.), &format!("{ROW},{REVERSED}"));
    assert!(matches!(
        read(&fins, 3, perimeter(), 1., 0.01),
        Err(TessellatedError::Approximation { .. })
    ));
}
