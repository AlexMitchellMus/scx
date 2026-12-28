// Written for solidcorex. Apache-2.0.
//! `certified.rs`, `limits.rs`, `matrix.rs`, the small-matrix helpers of
//! `geom_utility` and `transform.rs`.

use crate::facade::TfR;
use crate::harness::Law;
use crate::harness::{List, MatR};
use crate::{diff, holds};
use scx_testkit::Rat;

type V = [f64; 3];
type M = [[f64; 4]; 4];

// --- certified
// `UNIT` is `2^-53` and `gamma(n)` Higham's `n u / (1 - n u)`, held to the exact quotient
// (80 QK12b: was against the pin).
holds!(unit_and_gamma, higham_gamma, |n: usize| (
    scx_num::certified::UNIT,
    scx_num::certified::gamma(n)
));

/// `UNIT` is `2^-53`; where `n u < 1` (`n u` is exact: a power-of-two scaling of `n`'s
/// double) `gamma(n)` is the exact `n u / (1 - n u)` to its two roundings (`1 - n u` and the
/// quotient, within `3 u` of it), and past that it is no bound (not positive and finite).
fn higham_gamma() -> Law<(usize,), (f64, f64)> {
    Law::new(
        "UNIT = 2^-53, gamma(n) = n u / (1 - n u)",
        |&(n,), &(u, g)| {
            if u.to_bits() != 0x3CA0_0000_0000_0000 {
                return Err(format!("UNIT is {u:e}, not 2^-53"));
            }
            #[allow(clippy::cast_precision_loss)]
            let nu = n as f64 * u;
            if nu >= 1.0 {
                return if g > 0.0 && g.is_finite() {
                    Err(format!("a bound {g:e} where n u = {nu:e} >= 1"))
                } else {
                    Ok(())
                };
            }
            let r = Rat::from_f64(nu).ok_or("n u is finite")?;
            let w = r
                .checked_div(&(&Rat::one() - &r))
                .ok_or("1 - n u > 0")?
                .to_f64();
            if (g - w).abs() <= 3.0 * u * w {
                Ok(())
            } else {
                Err(format!("the exact quotient is {w:e}"))
            }
        },
    )
}

holds!(gamma_large, higham_gamma_large, |n: f64| {
    m::certified::gamma((n.abs() * 1.0e6) as usize)
});

/// [`higham_gamma`] at `n = |x| 10^6`.
fn higham_gamma_large() -> Law<(f64,), f64> {
    Law::new("gamma(n) = n u / (1 - n u)", |&(x,), &g| {
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let n = (x.abs() * 1.0e6) as usize;
        (higham_gamma().check)(&(n,), &(scx_num::certified::UNIT, g))
    })
}
// `next_up` and `next_down` are `pub(crate)` at the pin: no counterpart to call; they are
// covered through `distance`, `difference`, `dot` and the scx-num property test.
diff!(c_above, recorded, |a: f64, b: f64| m::certified::above(
    a, b
));
diff!(c_underflow_root, recorded, || m::certified::UNDERFLOW_ROOT);
diff!(c_verdict, recorded, |a: f64, b: f64, t: f64| {
    let x = m::certified::difference(a, b);
    let (p, q) = (x.at_most(t), x.above(t));
    (p, q, p.and(q), q.and(p), p.is_yes(), q.is_yes())
});
diff!(c_distance, recorded, |a: V, b: V| m::certified::distance(
    m::p3(a),
    m::p3(b)
));
diff!(c_unit, recorded, |a: V| m::certified::unit(m::v3(a)));
diff!(c_errors, recorded, |a: f64, b: f64| (
    m::certified::unit_error(),
    m::certified::unit_error_of(a, b),
    m::certified::dot_error(a, b)
));
diff!(c_products, recorded, |a: V, b: V, ea: f64, eb: f64| {
    let (a, b) = (m::v3(a), m::v3(b));
    (
        m::certified::dot(a, b, ea, eb),
        m::certified::one_minus_dot(a, b, ea, eb),
        m::certified::cross_length(a, b, ea, eb),
    )
});
diff!(c_scaled, recorded, |a: f64, b: f64, s: f64| {
    m::certified::scaled(m::certified::difference(a, b), s)
});

// --- limits
diff!(l_consts, recorded, || (
    m::limits::MAX_ALLOC_BYTES,
    m::limits::MAX_COORDINATE_MAGNITUDE
));
diff!(l_exceeds_coordinate_bound, recorded, |x: f64| {
    m::limits::exceeds_coordinate_bound(x)
});
diff!(l_fits, recorded, |k: usize| {
    let n = [0usize, 1, 1000, 1 << 27, (1 << 27) + 1, 1 << 30, usize::MAX][k % 7];
    (
        m::limits::fits::<f64>(n),
        m::limits::fits::<u8>(n),
        m::limits::fits::<[f64; 4]>(n),
    )
});
diff!(l_try_filled, recorded, |k: usize, x: f64| {
    let n = [0usize, 1, 7, 1000, 1 << 28, usize::MAX][k % 6];
    m::limits::try_filled(n, x).map(|v| (v.len(), v.first().copied()))
});
diff!(l_try_reserve_total, recorded, |k: usize, pre: usize| {
    let n = [0usize, 1, 7, 1000, 1 << 28, usize::MAX][k % 6];
    let mut v = vec![0.0f64; pre];
    (m::limits::try_reserve_total(&mut v, n), v.len())
});

// --- matrix
diff!(mx_consts, recorded, || (
    m::matrix::MAX_MATRIX_SIZE,
    m::matrix::SVD_MAX_ITERATIONS
));
diff!(mx_new, recorded, |r: usize, c: usize| (
    m::matrix::Matrix::new(r, c),
    m::matrix::Matrix::try_new(r, c),
    m::matrix::Matrix::try_new(r * 20, c * 20).map(|x| x.num_rows())
));
diff!(
    mx_from_row_major,
    recorded,
    |r: usize, c: usize, d: List<f64>| m::matrix::Matrix::from_row_major(r, c, d.0)
);
diff!(mx_at, recorded, |a: MatR, r: usize, c: usize, x: f64| {
    let mut p = m::mat(&a);
    let mut q = m::mat(&a);
    let s = p.set_at(r, c, x);
    let t = q.add_to(r, c, x);
    (m::mat(&a).at(r, c), (s, p), (t, q))
});
diff!(mx_row, recorded, |a: MatR, r: usize, x: f64| {
    let mut p = m::mat(&a);
    if let Some(row) = p.row_mut(r) {
        for v in row.iter_mut() {
            *v += x;
        }
    }
    (m::mat(&a).row(r).map(<[f64]>::to_vec), p)
});
diff!(mx_set_size, recorded, |a: MatR, r: usize, c: usize| {
    let mut p = m::mat(&a);
    (p.set_size(r, c), p)
});
diff!(mx_unary, recorded, |a: MatR| {
    let (mut p, mut q, mut t) = (m::mat(&a), m::mat(&a), m::mat(&a));
    p.clear();
    let i = q.make_identity();
    let tr = t.transpose();
    (m::mat(&a).is_symmetric(), p, (i, q), (tr, t))
});
diff!(mx_lu, recorded, |a: MatR, b: List<f64>| {
    let mut p = m::mat(&a);
    let lu = p.lu_decompose();
    let solved = lu.as_ref().ok().map(|d| p.solve_with_lu(&d.index, &b.0));
    (lu, p, solved)
});
diff!(
    mx_solve_with_lu_index,
    recorded,
    |a: MatR, b: List<f64>, idx: List<usize>| m::mat(&a).solve_with_lu(&idx.0, &b.0)
);
diff!(mx_solve_linear_system, recorded, |a: MatR, b: List<f64>| {
    m::mat(&a).solve_linear_system(&b.0)
});
diff!(
    mx_eigen,
    recorded,
    pin_defect = crate::pin_defects::mx_eigen,
    |a: MatR| {
        let (mut p, mut q) = (m::mat(&a), m::mat(&a));
        (
            (p.eigen_system_jacobi(), p),
            (q.compute_3x3_eigen_vectors(), q),
        )
    }
);
diff!(
    mx_svd,
    recorded,
    pin_defect = crate::pin_defects::mx_svd,
    |a: MatR| {
        let mut p = m::mat(&a);
        (p.sv_decompose(), p)
    }
);

// --- small matrices (geom_utility)
diff!(sm_vec_triple_product, recorded, |a: V, b: V, c: V| {
    m::small_matrix::vec_triple_product(&a, &b, &c)
});
diff!(sm_determinate_3x3, recorded, |a: V, b: V, c: V| {
    m::small_matrix::determinate_3x3(a[0], a[1], a[2], b[0], b[1], b[2], c[0], c[1], c[2])
});
diff!(sm_inverse_3x3, recorded, |a: V, b: V, c: V| {
    m::small_matrix::inverse_3x3(&a, &b, &c)
});
diff!(sm_determinate_4x4, recorded, |a: M| {
    m::small_matrix::determinate_4x4(&a)
});
diff!(sm_mult_4x4, recorded, |a: M, b: M| {
    m::small_matrix::mult_4x4(&a, &b)
});
diff!(sm_inverse_4x4, recorded, |a: M| {
    m::small_matrix::inverse_4x4(&a)
});

// --- transform (`SmTransform`, the matrix part)
diff!(tf_consts, recorded, || (
    m::transform::MAX_DERIV,
    m::transform::Transform::IDENTITY,
    <m::transform::Transform as Default>::default()
));
diff!(tf_new, recorded, |r: TfR| m::tf(&r));
diff!(tf_queries, recorded, |r: TfR| {
    let t = m::tf(&r);
    (
        (t.to_origin(), t.to_x_axis(), t.to_y_axis()),
        (
            t.to_z_axis(),
            t.to_disp(),
            t.is_bounded_simple(),
            t.is_curve_in_param_domain_simple(),
        ),
    )
});
diff!(tf_approx_eq, recorded, |a: TfR, b: TfR| m::tf(&a)
    .approx_eq(&m::tf(&b)));
diff!(
    tf_init,
    recorded,
    |r: TfR| {
        // `Init` resets whatever was there to the identity.
        (
            m::tf(&r).with_affine_column(),
            m::transform::Transform::IDENTITY,
        )
    },
    {
        let (mut p, mut q) = (m::tf(&r), m::tf(&r));
        p.init_ext();
        q.init();
        (p, q)
    }
);
diff!(
    tf_setters,
    recorded,
    |r: TfR, v: V| {
        let t = m::tf(&r);
        [
            t.with_to_origin(m::p3(v)),
            t.with_to_x_axis(m::v3(v)),
            t.with_to_y_axis(m::v3(v)),
            t.with_to_z_axis(m::v3(v)),
            t.with_to_disp(m::v3(v)),
        ]
    },
    {
        let mut t = [m::tf(&r), m::tf(&r), m::tf(&r), m::tf(&r), m::tf(&r)];
        t[0].set_to_origin(m::p3(v));
        t[1].set_to_x_axis(m::v3(v));
        t[2].set_to_y_axis(m::v3(v));
        t[3].set_to_z_axis(m::v3(v));
        t[4].set_to_disp(m::v3(v));
        t
    }
);
diff!(
    tf_set_canonical,
    recorded,
    |r: TfR, s: TfR| {
        // `SetCanonical` writes every entry, so the transform it starts from does not matter.
        m::transform::Transform::new(m::p3(s.0), m::v3(s.1), m::v3(s.2), s.3.map(m::v3))
    },
    {
        let mut t = m::tf(&r);
        t.set_canonical(m::p3(s.0), m::v3(s.1), m::v3(s.2), s.3.map(m::v3));
        t
    }
);
diff!(tf_transform_vector, recorded, |r: TfR, v: V| {
    let t = m::tf(&r);
    (
        t.transform_vector(m::v3(v)),
        t.inv_transform_point(m::p3(v)),
        t.inv_transform_vector(m::v3(v)),
    )
});
diff!(
    tf_concat_transform,
    recorded,
    |a: TfR, b: TfR| m::tf(&a).then(&m::tf(&b)),
    {
        let mut t = m::tf(&a);
        t.concat_transform(&m::tf(&b));
        t
    }
);
diff!(
    tf_scale_simple,
    recorded,
    |r: TfR, s: V, c: Option<V>| m::tf(&r).scaled(m::v3(s), c.map(m::p3)),
    {
        let mut t = m::tf(&r);
        t.scale_simple(m::v3(s), c.map(m::p3));
        t
    }
);
diff!(
    tf_mirror_simple,
    recorded,
    pin_defect = crate::pin_defects::tf_mirror_simple,
    |r: TfR, p: V, n: V| {
        let t = m::tf(&r);
        match t.mirrored(m::p3(p), m::v3(n)) {
            Ok(after) => (Ok(()), after),
            Err(e) => (Err(e), t),
        }
    },
    {
        let mut t = m::tf(&r);
        (t.mirror_simple(m::p3(p), m::v3(n)), t)
    }
);
diff!(
    tf_invert_simple,
    recorded,
    |r: TfR| {
        let t = m::tf(&r);
        match t.inverted() {
            Ok(after) => (Ok(()), after),
            Err(e) => (Err(e), t),
        }
    },
    {
        let mut t = m::tf(&r);
        (t.invert_simple(), t)
    }
);
diff!(tf_evaluate_simple, recorded, |r: TfR, p: V, d: usize| {
    m::tf(&r).evaluate_simple(m::p3(p), d)
});
diff!(
    tf_inv_evaluate_guess_point_simple,
    recorded,
    |r: TfR, p: V| m::tf(&r).inv_evaluate_guess_point_simple(m::p3(p))
);

crate::diff_recorder!(
    c_above,
    c_underflow_root,
    c_verdict,
    c_distance,
    c_unit,
    c_errors,
    c_products,
    c_scaled,
    l_consts,
    l_exceeds_coordinate_bound,
    l_fits,
    l_try_filled,
    l_try_reserve_total,
    mx_consts,
    mx_new,
    mx_from_row_major,
    mx_at,
    mx_row,
    mx_set_size,
    mx_unary,
    mx_lu,
    mx_solve_with_lu_index,
    mx_solve_linear_system,
    mx_eigen,
    mx_svd,
    sm_vec_triple_product,
    sm_determinate_3x3,
    sm_inverse_3x3,
    sm_determinate_4x4,
    sm_mult_4x4,
    sm_inverse_4x4,
    tf_consts,
    tf_new,
    tf_queries,
    tf_approx_eq,
    tf_init,
    tf_setters,
    tf_set_canonical,
    tf_transform_vector,
    tf_concat_transform,
    tf_scale_simple,
    tf_mirror_simple,
    tf_invert_simple,
    tf_evaluate_simple,
    tf_inv_evaluate_guess_point_simple,
);
