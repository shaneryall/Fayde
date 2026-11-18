mod common;

use common::{field, Field};
use fayde_catalog::memory::MemoryCatalog;
use fayde_core::{to_arcsec, PixelPos, Portable, SkyPos};
use fayde_solve::{solve_auto, Outcome, RollPrior, Solution, SolveMethod};
use fayde_wcs::{carry_wcs, rotate, rotation_between, Parity, TanWcs, Wcs};

const CENTRE: (f64, f64) = (150.0, 2.0);
const ROLL: f64 = 37.0;

fn setup(seed: u64) -> (MemoryCatalog, Field) {
    field(CENTRE, ROLL, Parity::Negative, seed)
}

fn stages(search: &[fayde_solve::StageTrace]) -> Vec<(&str, &str)> {
    search
        .iter()
        .map(|s| (s.stage.as_str(), s.outcome))
        .collect()
}

fn solved(out: Outcome) -> Box<Solution> {
    match out {
        Outcome::Solved(s) => s,
        o => panic!("{o:?}"),
    }
}

fn accurate(sol: &Solution, f: &Field) {
    let p = PixelPos::new(0.0, 0.0);
    let err = to_arcsec(sol.wcs.pixel_to_sky(p).separation(f.truth.pixel_to_sky(p)));
    assert!(err < 5.0 * sol.covariance.radial_sigma_arcsec(p), "{err}″");
}

fn off_by(truth: &Wcs, dx: f64, dy: f64, turn_deg: f64) -> Wcs {
    let t = truth.tan;
    let crval = t.pixel_to_sky(PixelPos::new(t.crpix().x + dx, t.crpix().y + dy));
    let moved = Wcs::from(TanWcs::new(crval, t.crpix(), t.cd()).unwrap());
    carry_wcs(&moved, None, Some(turn_deg.to_radians())).unwrap()
}

#[test]
fn a_prediction_solves_a_frame_the_search_cannot_attempt() {
    let (cat, mut f) = setup(3);
    f.request.priors.pointing = None;
    match solve_auto(&f.request, &cat, &[]).unwrap() {
        Outcome::Abstained { reason, search, .. } => {
            assert!(reason.starts_with("nothing to search"), "{reason}");
            assert!(search.is_empty());
        }
        o => panic!("{o:?}"),
    }
    f.request.previous = Some(off_by(&f.truth, 15.0, -10.0, 0.3));
    let sol = solved(solve_auto(&f.request, &cat, &[]).unwrap());
    assert_eq!(sol.method, SolveMethod::Sequence);
    assert_eq!(stages(&sol.search), [("previous frame", "solved")]);
    assert_eq!(sol.search[0].hypotheses, 1);
    assert_eq!(sol.hypotheses_tested, 1);
    assert!(!sol.prior_violated && sol.index_hash.is_none());
    accurate(&sol, &f);
    f.request.policy.accept_log_odds = 1e6;
    match solve_auto(&f.request, &cat, &[]).unwrap() {
        Outcome::Abstained { best_log_odds, .. } => {
            assert!(best_log_odds.is_some_and(|b| b > 20.0), "{best_log_odds:?}")
        }
        o => panic!("{o:?}"),
    }
}

#[test]
fn a_neighbour_carried_by_the_pointing_change_solves_the_frame() {
    let (cat, mut f) = setup(5);
    f.request.priors.pointing = None;
    let to = SkyPos::from_degrees(CENTRE.0 + 0.012, CENTRE.1 - 0.009).unwrap();
    let from = SkyPos::from_degrees(CENTRE.0 - 0.45, CENTRE.1 + 0.4 + 40.0 / 3600.0).unwrap();
    let from_true = SkyPos::from_degrees(CENTRE.0 - 0.45, CENTRE.1 + 0.4).unwrap();
    let back = rotation_between(to.to_unit_vector(), from_true.to_unit_vector());
    let t = f.truth.tan;
    let prev = carry_wcs(
        &Wcs::from(
            TanWcs::new(
                rotate(&back, t.crval().to_unit_vector()).to_sky(),
                t.crpix(),
                t.cd(),
            )
            .unwrap(),
        ),
        None,
        Some(-0.5f64.to_radians()),
    )
    .unwrap();
    let predicted = carry_wcs(&prev, Some((from, to)), Some(0.5f64.to_radians())).unwrap();
    let c = PixelPos::new(511.5, 511.5);
    let off = f.truth.sky_to_pixel(predicted.pixel_to_sky(c)).unwrap();
    let px = (off.x - c.x).phypot(off.y - c.y);
    assert!((10.0..16.0).contains(&px), "{px} px");
    f.request.previous = Some(predicted);
    let sol = solved(solve_auto(&f.request, &cat, &[]).unwrap());
    assert_eq!(sol.method, SolveMethod::Sequence);
    accurate(&sol, &f);
}

#[test]
fn a_wrong_prediction_is_not_accepted() {
    let (cat, mut f) = setup(3);
    f.request.priors.pointing = None;
    let far = {
        let t = f.truth.tan;
        let c = SkyPos::from_degrees(CENTRE.0 + 0.0, CENTRE.1 + 3.0).unwrap();
        Wcs::from(TanWcs::new(c, t.crpix(), t.cd()).unwrap())
    };
    for wrong in [far, off_by(&f.truth, 0.0, 0.0, 40.0)] {
        f.request.previous = Some(wrong);
        match solve_auto(&f.request, &cat, &[]).unwrap() {
            Outcome::Abstained {
                reason,
                search,
                hypotheses_tested,
                ..
            } => {
                assert_eq!(stages(&search), [("previous frame", "exhausted")]);
                assert_eq!(hypotheses_tested, 1);
                assert!(
                    reason.starts_with(
                        "the previous frame's WCS did not pass verification; nothing to search"
                    ),
                    "{reason}"
                );
            }
            o => panic!("{o:?}"),
        }
    }
}

#[test]
fn a_prediction_does_not_solve_random_sources() {
    for seed in 1..=20u64 {
        let (cat, mut f) = setup(seed);
        f.request.priors.pointing = None;
        let mut rng = common::Rng(seed * 7919);
        for s in &mut f.request.sources {
            (s.x, s.y) = (rng.uniform() * 1023.0, rng.uniform() * 1023.0);
        }
        f.request.previous = Some(off_by(&f.truth, 3.0, -2.0, 0.1));
        let out = solve_auto(&f.request, &cat, &[]).unwrap();
        assert!(
            matches!(out, Outcome::Abstained { .. }),
            "seed {seed}: {out:?}"
        );
    }
}

#[test]
fn a_frame_the_search_solves_is_unchanged_by_a_prediction() {
    let (cat, mut f) = setup(1);
    let base = solved(solve_auto(&f.request, &cat, &[]).unwrap());
    assert_eq!(base.method, SolveMethod::PairSeeds);
    for prediction in [off_by(&f.truth, 0.0, 0.0, 40.0), f.truth.clone()] {
        f.request.previous = Some(prediction);
        let sol = solved(solve_auto(&f.request, &cat, &[]).unwrap());
        assert_eq!(sol.method, SolveMethod::PairSeeds);
        assert_eq!(stages(&sol.search), stages(&base.search));
        assert_eq!(sol.hypotheses_tested, base.hypotheses_tested);
        assert_eq!(sol.wcs, base.wcs);
        assert_eq!(sol.matches, base.matches);
        accurate(&sol, &f);
    }
}

#[test]
fn a_prediction_outside_the_hard_limits_is_refused() {
    let (cat, mut f) = setup(3);
    f.request.priors.pointing = None;
    f.request.priors.roll = Some(RollPrior {
        angle: (ROLL + 10.0).to_radians(),
        sigma: 20f64.to_radians(),
        max_dev: 1f64.to_radians(),
    });
    f.request.previous = Some(off_by(&f.truth, 5.0, 5.0, 0.0));
    match solve_auto(&f.request, &cat, &[]).unwrap() {
        Outcome::Abstained { reason, search, .. } => {
            assert_eq!(stages(&search), [("previous frame", "exhausted")]);
            assert!(reason.contains("1 refined fits rejected"), "{reason}");
        }
        o => panic!("{o:?}"),
    }
    f.request.priors.roll.as_mut().unwrap().angle = (ROLL + 0.3).to_radians();
    let sol = solved(solve_auto(&f.request, &cat, &[]).unwrap());
    assert_eq!(sol.method, SolveMethod::Sequence);
    assert!(sol.violated_priors.is_empty());
}

#[test]
fn too_few_sources_and_bad_input() {
    let (cat, mut f) = setup(3);
    f.request.previous = Some(off_by(&f.truth, 0.0, 0.0, 0.0));
    f.request.sources.truncate(3);
    match solve_auto(&f.request, &cat, &[]).unwrap() {
        Outcome::Abstained { reason, search, .. } => {
            assert_eq!(reason, "fewer than 4 usable sources");
            assert!(search.is_empty());
        }
        o => panic!("{o:?}"),
    }
    let mut bad = off_by(&f.truth, 0.0, 0.0, 0.0);
    let empty = fayde_wcs::Poly {
        order: 0,
        terms: vec![],
    };
    bad.sip = Some(fayde_wcs::Sip {
        a: fayde_wcs::Poly {
            order: 2,
            terms: vec![(2, 0, f64::NAN)],
        },
        b: empty.clone(),
        ap: empty.clone(),
        bp: empty,
    });
    f.request.previous = Some(bad);
    assert!(solve_auto(&f.request, &cat, &[]).is_err());
}
