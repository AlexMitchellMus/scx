// Written for solidcorex. Apache-2.0.
//! One radius law for the two rounds between parallel cylinders. Its parameter is axial
//! distance from one end of the overlap. The vertex picks that end before any union.
//! Station planes locate the centres. The circles of contact on the balls generally lie
//! in different planes (see the station in the track module).

use scx_brep::Brep;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::{Law, LawRound, Measure};

use super::track::root;
use super::{BetweenAsk, BetweenError, LEAST_ZONES, Pair, Size};

/// The radius for the initial wall read and, for a varying ball, the start of the law.
/// A constant law follows the existing analytic route even if passed directly in `Size::Law`.
pub(super) fn read(
    body: &Brep,
    request: &BetweenAsk,
    ask: usize,
) -> Result<(Length, Option<Point3>), BetweenError> {
    match &request.size {
        Size::Radius(r) => Ok((*r, None)),
        Size::Law(law) if law.measure() == Measure::Radius => {
            if let Some(r) = law.constant() {
                return Ok((Length::from_mm(r), None));
            }
            if law.round() != LawRound::RollingBall || law.pieces() != 1 || request.near.is_some() {
                return Err(BetweenError::SizeKind { ask });
            }
            let start = body
                .vertex(law.from())
                .ok_or(BetweenError::LawStart { ask })?;
            Ok((Length::from_mm(law.largest()), Some(start.point())))
        }
        _ => Err(BetweenError::SizeKind { ask }),
    }
}

/// Place the polynomial on the common height and check the whole run before fitting.
/// In the seat, x = a + b r and y² = (R + r)² - x². The ball in front stays clear
/// of the midplane by d if y² - (r + d)² > 0. This is concave in r, so it suffices to
/// check the two extremes of the radius. Even two balls at different heights are then
/// separated. At equality at an interior minimum, r' vanishes and the two arcs touch.
pub(super) fn place(
    pair: Pair,
    size: &Size,
    ask: usize,
    start: f64,
    [lo, hi]: [f64; 2],
    zone: f64,
) -> Result<Law, BetweenError> {
    let Size::Law(input) = size else {
        return Err(BetweenError::Definition);
    };
    if pair.gap() <= LEAST_ZONES * zone {
        return Err(BetweenError::WallsCross);
    }
    if !hi.is_finite() {
        return Err(BetweenError::Apart);
    }
    let (from, to) = if (start - lo).abs() <= zone {
        (lo, hi)
    } else if (start - hi).abs() <= zone {
        (hi, lo)
    } else {
        return Err(BetweenError::LawStart { ask });
    };
    let law = Law::new(
        input.measure(),
        input.round(),
        input.values(0),
        from,
        1.0 / (to - from),
    )
    .map_err(|_| BetweenError::Definition)?;
    check(pair, &law, ask, [lo, hi], zone)?;
    Ok(law)
}

/// Apply the same clearance test to the working interval of the fitted net.
/// Its margin is outside the ask, so failure there makes the extension unsupported.
pub(super) fn check(
    pair: Pair,
    law: &Law,
    ask: usize,
    [lo, hi]: [f64; 2],
    zone: f64,
) -> Result<(), BetweenError> {
    for z in extrema(law, lo, hi) {
        let r = law.at(z);
        if !crate::radius_supported(r, zone) {
            return Err(BetweenError::Size {
                size: Length::from_mm(r),
            });
        }
        let ball = pair.ball(r, false).ok_or(BetweenError::TooSmall {
            ask,
            gap: Length::from_mm(pair.gap()),
            fits: None,
        })?;
        // Keep both contacts on the facing halves of the walls.
        if !(ball.centre.x > 0.0 && ball.centre.x < pair.apart)
            || r * f64::EPSILON * 64.0 > zone
            || ball.bow() <= zone
        {
            return Err(BetweenError::TooLarge { ask });
        }
        if 2.0 * (ball.centre.y - r) <= LEAST_ZONES * zone {
            return Err(BetweenError::RollsThroughAt {
                ask,
                height: Length::from_mm((z - law.origin()).abs()),
            });
        }
    }
    Ok(())
}

/// Endpoints and stationary radii. A cubic's rate is quadratic. Split at its turning
/// point so each sign change brackets one root, including two between adjacent samples.
fn extrema(law: &Law, lo: f64, hi: f64) -> Vec<f64> {
    let mut places = vec![lo, hi];
    let mut split = lo;
    if let &[a, b, c, d] = law.values() {
        let (u, v, w) = (b - a, c - b, d - c);
        let turn = law.origin() + (u - v) / ((u - v) + (w - v)) / law.scale();
        if lo < turn && turn < hi {
            split = turn;
            places.push(turn);
        }
    }
    for (a, b) in [(lo, split), (split, hi)] {
        let (da, db) = (law.rate(a), law.rate(b));
        if da.is_sign_positive() != db.is_sign_positive() {
            let sign = db.signum();
            if let Some(z) = root(|z| Some(sign * law.rate(z)), a, b) {
                places.push(z);
            }
        }
    }
    places
}

/// Cut a characteristic arc by a cap. Its middle may meet the plane on a ball
/// a little beyond the overlap. Extend the same polynomial and require a bracket
/// before calling the root finder (which otherwise accepts the nearer endpoint).
pub(super) fn at_level(above: impl Fn(f64) -> Option<f64>, z: f64, radius: f64) -> Option<f64> {
    let offset = above(z)?;
    let mut step = 2.0 * offset;
    for _ in 0..f64::MANTISSA_DIGITS {
        let other = z - step;
        if other == z {
            return Some(z);
        }
        if above(other)?.is_sign_positive() != offset.is_sign_positive() {
            return root(above, z.min(other), z.max(other));
        }
        if step.abs() >= radius {
            break;
        }
        step *= 2.0;
    }
    None
}
