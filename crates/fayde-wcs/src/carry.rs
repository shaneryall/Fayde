//! Carrying a solved WCS to another frame: the reference point turned by the change in pointing,
//! the CD matrix by the change in roll.
//!
//! [`rotation_between`] is the rotation taking direction `a` to `b` about `a × b`, `d·I + [c]ₓ + c
//! cᵀ / (1 + d)` with `c = a × b`, `d = a · b` (Rodrigues 1840, *J. Math. Pures Appl.* 5, 380),
//! exact near the poles; nearly opposite directions get a half turn. [`carry_wcs`] keeps `CRPIX`,
//! the SIP terms and, without a roll change, the CD matrix: Fayde's own choice; see
//! docs/references.md. A roll change is in radians and turns the axes from north through east.

use fayde_core::Portable;
use fayde_core::{SkyPos, UnitVector};

use crate::{TanWcs, Wcs, WcsError};

const OPPOSITE: f64 = 1e-12;

pub fn rotation_between(from: UnitVector, to: UnitVector) -> [[f64; 3]; 3] {
    let c = from.cross(to);
    let d = from.dot(to);
    if 1.0 + d <= OPPOSITE {
        let p = from.0;
        let pick = if p[0].abs() <= p[1].abs() && p[0].abs() <= p[2].abs() {
            [1.0, 0.0, 0.0]
        } else if p[1].abs() <= p[2].abs() {
            [0.0, 1.0, 0.0]
        } else {
            [0.0, 0.0, 1.0]
        };
        let k = UnitVector::normalize(from.cross(UnitVector(pick))).unwrap_or(UnitVector(pick));
        let k = k.0;
        return [0, 1, 2]
            .map(|i| [0, 1, 2].map(|j| 2.0 * k[i] * k[j] - if i == j { 1.0 } else { 0.0 }));
    }
    let f = 1.0 / (1.0 + d);
    [
        [
            d + c[0] * c[0] * f,
            -c[2] + c[0] * c[1] * f,
            c[1] + c[0] * c[2] * f,
        ],
        [
            c[2] + c[1] * c[0] * f,
            d + c[1] * c[1] * f,
            -c[0] + c[1] * c[2] * f,
        ],
        [
            -c[1] + c[2] * c[0] * f,
            c[0] + c[2] * c[1] * f,
            d + c[2] * c[2] * f,
        ],
    ]
}

pub fn rotate(m: &[[f64; 3]; 3], u: UnitVector) -> UnitVector {
    let v = m.map(|row| row[0] * u.0[0] + row[1] * u.0[1] + row[2] * u.0[2]);
    UnitVector::normalize(v).unwrap_or(u)
}

pub fn carry_wcs(
    previous: &Wcs,
    pointing: Option<(SkyPos, SkyPos)>,
    roll_change: Option<f64>,
) -> Result<Wcs, WcsError> {
    let crval = match pointing {
        Some((from, to)) => {
            let finite = |s: SkyPos| s.ra.is_finite() && s.dec.is_finite();
            if !(finite(from) && finite(to)) {
                return Err(WcsError::NonFinite("pointing"));
            }
            let m = rotation_between(from.to_unit_vector(), to.to_unit_vector());
            rotate(&m, previous.crval().to_unit_vector()).to_sky()
        }
        None => previous.crval(),
    };
    let cd = previous.cd();
    let cd = match roll_change {
        Some(dr) => {
            if !dr.is_finite() {
                return Err(WcsError::NonFinite("roll change"));
            }
            let (s, c) = dr.psin_cos();
            [
                [c * cd[0][0] + s * cd[1][0], c * cd[0][1] + s * cd[1][1]],
                [c * cd[1][0] - s * cd[0][0], c * cd[1][1] - s * cd[0][1]],
            ]
        }
        None => cd,
    };
    Ok(Wcs {
        tan: TanWcs::new(crval, previous.crpix(), cd)?,
        sip: previous.sip.clone(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Parity, Poly, Sip};
    use fayde_core::PixelPos;
    use std::f64::consts::PI;

    fn sky(ra: f64, dec: f64) -> SkyPos {
        SkyPos::from_degrees(ra, dec).unwrap()
    }

    fn roll_deg(w: &Wcs) -> f64 {
        let cd = w.cd();
        cd[0][1].patan2(cd[1][1]).to_degrees()
    }

    fn solved(crval: SkyPos, roll: f64) -> Wcs {
        let s = 3.0 / 3600.0;
        let (sr, cr) = roll.to_radians().psin_cos();
        let tan = TanWcs::new(
            crval,
            PixelPos::new(511.5, 511.5),
            [[-s * cr, s * sr], [s * sr, s * cr]],
        )
        .unwrap();
        let empty = Poly {
            order: 0,
            terms: vec![],
        };
        Wcs {
            tan,
            sip: Some(Sip {
                a: Poly {
                    order: 2,
                    terms: vec![(2, 0, 1e-6)],
                },
                b: Poly {
                    order: 2,
                    terms: vec![(0, 2, -2e-6)],
                },
                ap: empty.clone(),
                bp: empty,
            }),
        }
    }

    fn close(a: SkyPos, b: SkyPos, tol_rad: f64) {
        let d = a.separation(b);
        assert!(
            d < tol_rad,
            "{:?} vs {:?}: {d:e} rad",
            a.to_degrees(),
            b.to_degrees()
        );
    }

    #[test]
    fn rotation_takes_from_to_to() {
        for (a, b) in [
            ((10.0, 0.0), (20.0, 0.0)),
            ((150.0, 2.0), (151.3, 1.1)),
            ((359.9, -30.0), (0.2, -29.5)),
            ((0.0, 89.9), (180.0, 89.9)),
            ((12.0, -90.0), (40.0, -88.0)),
            ((80.0, 10.0), (260.0, -10.0)),
        ] {
            let (from, to) = (sky(a.0, a.1), sky(b.0, b.1));
            let m = rotation_between(from.to_unit_vector(), to.to_unit_vector());
            close(rotate(&m, from.to_unit_vector()).to_sky(), to, 1e-14);
            for i in 0..3 {
                for j in 0..3 {
                    let dot: f64 = (0..3).map(|k| m[i][k] * m[j][k]).sum();
                    let want = if i == j { 1.0 } else { 0.0 };
                    assert!((dot - want).abs() < 1e-14, "{a:?} {b:?}");
                }
            }
            let det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
                - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
            assert!((det - 1.0).abs() < 1e-14);
        }
        let p = sky(33.0, 44.0).to_unit_vector();
        let m = rotation_between(p, p);
        assert_eq!(rotate(&m, p), p);
    }

    #[test]
    fn reference_point_moves_with_the_pointing() {
        let prev = solved(sky(12.0, 1.0), 30.0);
        let w = carry_wcs(&prev, Some((sky(10.0, 0.0), sky(20.0, 0.0))), None).unwrap();
        close(w.crval(), sky(22.0, 1.0), 1e-14);
        let w = carry_wcs(&prev, Some((sky(12.0, 0.0), sky(12.0, 5.0))), None).unwrap();
        close(w.crval(), sky(12.0, 6.0), 1e-14);
        let (from, to) = (sky(150.0, 2.0), sky(151.2, 2.7));
        let prev = solved(sky(150.1, 2.05), 30.0);
        let w = carry_wcs(&prev, Some((from, to)), None).unwrap();
        let (a, b) = (prev.crval().separation(from), w.crval().separation(to));
        assert!((a - b).abs() < 1e-14, "{a} {b}");
        let axis = UnitVector::normalize(from.to_unit_vector().cross(to.to_unit_vector())).unwrap();
        let on = |s: SkyPos| s.to_unit_vector().dot(axis);
        assert!((on(prev.crval()) - on(w.crval())).abs() < 1e-14);
        let w = carry_wcs(&prev, None, None).unwrap();
        assert_eq!(w, prev);
    }

    #[test]
    fn pointing_change_keeps_scale_parity_and_distortion() {
        for parity in [Parity::Negative, Parity::Positive] {
            let mut prev = solved(sky(150.1, 2.05), -63.0);
            if parity == Parity::Positive {
                let cd = prev.cd();
                prev.tan = TanWcs::new(
                    prev.crval(),
                    prev.crpix(),
                    [[-cd[0][0], cd[0][1]], [-cd[1][0], cd[1][1]]],
                )
                .unwrap();
            }
            assert_eq!(prev.parity(), parity);
            let w = carry_wcs(&prev, Some((sky(150.0, 2.0), sky(153.0, -1.0))), None).unwrap();
            assert_eq!(w.cd(), prev.cd());
            assert_eq!(w.parity(), parity);
            assert_eq!(w.pixel_scale_arcsec(), prev.pixel_scale_arcsec());
            assert_eq!(w.crpix(), prev.crpix());
            assert_eq!(w.sip, prev.sip);
        }
    }

    #[test]
    fn roll_change_turns_the_axes() {
        for (roll, delta) in [(30.0, 0.5), (-170.0, -25.0), (179.0, 3.0), (0.0, 90.0)] {
            let prev = solved(sky(150.1, 2.05), roll);
            let w = carry_wcs(&prev, None, Some(f64::to_radians(delta))).unwrap();
            let turned = (roll_deg(&w) - roll_deg(&prev) + 540.0).rem_euclid(360.0) - 180.0;
            assert!((turned - delta).abs() < 1e-9, "{roll} {delta}: {turned}");
            let pa_x = |w: &Wcs| w.cd()[0][0].patan2(w.cd()[1][0]).to_degrees();
            let turned_x = (pa_x(&w) - pa_x(&prev) + 540.0).rem_euclid(360.0) - 180.0;
            assert!((turned_x - delta).abs() < 1e-9);
            assert!((w.pixel_scale_arcsec() / prev.pixel_scale_arcsec() - 1.0).abs() < 1e-14);
            assert_eq!(w.parity(), prev.parity());
            assert_eq!(w.crval(), prev.crval());
        }
        assert_eq!(
            carry_wcs(&solved(sky(1.0, 1.0), 0.0), None, Some(f64::NAN)),
            Err(WcsError::NonFinite("roll change"))
        );
    }

    #[test]
    fn near_the_pole() {
        let (from, to) = (sky(0.0, 89.9), sky(180.0, 89.9));
        let prev = solved(sky(0.0, 89.95), 10.0);
        let w = carry_wcs(&prev, Some((from, to)), None).unwrap();
        close(w.crval(), sky(180.0, 89.85), 1e-12);
        let prev = solved(sky(30.0, 89.8), 10.0);
        let w = carry_wcs(&prev, Some((from, to)), None).unwrap();
        let (a, b) = (prev.crval().separation(from), w.crval().separation(to));
        assert!((a - b).abs() < 1e-13, "{a} {b}");
        assert!(w.crval().dec.is_finite() && w.crval().dec <= PI / 2.0);
        let prev = solved(sky(0.0, 90.0), 10.0);
        let w = carry_wcs(&prev, Some((sky(0.0, 90.0), sky(45.0, 89.5))), None).unwrap();
        close(w.crval(), sky(45.0, 89.5), 1e-12);
        assert_eq!(w.cd(), prev.cd());
    }
}
