//! The plate-solving search: stages planned from the request, hypotheses, and the final fit.
//!
//! Pair seeds match two sources to catalog pairs by separation (k-vector idea: Mortari 1997, *J.
//! Astronaut. Sci.* 45(2)), pattern seeds look up 4-source patterns in an index (Brown & Stubis
//! 2017, *AIAA/USU Conference on Small Satellites*), both from the best-ranked sources first (Chum
//! & Matas 2005, CVPR); a previous frame's WCS is the last stage of a plan (Samaan et al. 2005,
//! *IEEE Trans. Aerosp. Electron. Syst.* 41(4)). A seed is refitted before it is scored (Chum et
//! al. 2003, DAGM, LNCS 2781) and passes when its log-odds less ln(hypotheses tested) reaches the
//! threshold (Moisan & Stival 2004, *IJCV* 57(3)); its final fit, IRLS weighted by inlier
//! probability, must pass the threshold and the hard priors again (Hogg et al. 2010,
//! arXiv:1008.4686). Full list of sources: docs/references.md.

use fayde_core::Portable;
use std::{f64::consts::PI, time::Instant};

use fayde_catalog::{Catalog, Star, StarQuery};
use fayde_core::{Epoch, PixelPos, SkyPos, UnitVector};
use fayde_index::{
    build_from_catalog, image_shape,
    kdtree::{chord, KdTree},
    pattern::angle,
    BuildParams, Index, Region,
};
use fayde_wcs::{gnomonic, gnomonic_inverse, Parity, TanWcs, Wcs};

use crate::{
    fit::{
        self, fit_best_order, held_out_order, LinearPrior, Pair, WcsCovariance,
        FINAL_OBS_PER_PARAM, GROWTH_OBS_PER_PARAM,
    },
    grid::Grid,
    refset::RefSet,
    request::{
        Match, Outcome, PointingPrior, Priors, ScalePrior, Solution, SolveError, SolveMethod,
        SolveRequest, StageTrace, Verification,
    },
    verify::{assess, assess_leave_one_out, Assessment, RefStar, TestSource},
};

const SEED_STARS_PER_SOURCE: f64 = 3.0;
const MIN_SEED_PAIR_PX: f64 = 20.0;
const PREFILTER_SOURCES: usize = 12;
const TIGHT_SCALE: f64 = 0.03;
const DUPLICATE_PX: f64 = 3.0;
const MIN_PATTERN_EDGE_PX: f64 = 10.0;
const AFFINE_MIN_MATCHES: usize = 8;
const TUNE_RADIUS_PX: f64 = 12.0;
const TUNE_MIN_MATCHES: usize = 12;
const TUNE_SUSPECT_FACTOR: f64 = 1.25;
const TUNE_WIDE_PASSES: usize = 8;
const SIP_CELLS: usize = 3;
const SIP_CELL_MIN_SOURCES: usize = 6;
const SIP_CELL_MIN_FRACTION: f64 = 0.25;
const HELD_OUT_MARGIN: f64 = 1.05;
const FINAL_FIT_MAX_ITERATIONS: usize = 20;
const RANKED_REFIT_MIN_SOURCES: usize = 12;
const RANKED_REFIT_MIN_RMS_PX: f64 = 2.;
const TRUNCATED_SIGMA_FACTOR: f64 = 4.0;
const SIMILARITY_TANGENT_PASSES: usize = 8;
const PREVIOUS_RADII_PX: [f64; 4] = [24.0, 12.0, 6.0, 3.0];
const PREVIOUS_MAX_ERROR_SCALE: f64 = 3.0;
const PAIR_INNER_SIGMAS: f64 = 3.0;
const PAIR_INNER_MAX_FRACTION: f64 = 0.5;

struct Ranked {
    input: usize,
    px: [f64; 2],
    sigma: f64,
    distractor: f64,
    truncated: bool,
}

struct Converged {
    wcs: Wcs,
    error_scale: f64,
    covariance: WcsCovariance,
    /// [`fit::PolyFit::prior_inverse`] of the last fit.
    prior_inverse: Option<Vec<f64>>,
    refs: Vec<RefStar>,
    assessment: Assessment,
    log_odds: f64,
}

enum Stop {
    Solved(Box<Solution>),
    Budget,
}

struct CenterRefit<'a> {
    positions: &'a [[f64; 2]],
    used: std::cell::Cell<bool>,
}

#[derive(Clone, Copy)]
enum Refit<'a> {
    Centers(&'a CenterRefit<'a>),
    Ranked(&'a std::cell::Cell<Option<usize>>),
}

struct Ctx<'a> {
    refit: Option<Refit<'a>>,
    req: &'a SolveRequest,
    catalog: &'a dyn Catalog,
    query: StarQuery,
    ranked: Vec<Ranked>,
    tests: Vec<TestSource>,
    w: f64,
    h: f64,
    crpix: PixelPos,
    n_ref: usize,
    s_lo: f64,
    s_hi: f64,
    started: Instant,
    method: SolveMethod,
    index_hash: Option<u64>,
    deadline: Option<Instant>,
    tested: u64,
    best: Option<f64>,
    outside_pointing: bool,
    prior_cone: Option<std::rc::Rc<RefSet<'a>>>,
    trace: Vec<StageTrace>,
    limit_seeds: std::cell::Cell<u64>,
    limit_fits: std::cell::Cell<u64>,
}

impl<'a> Ctx<'a> {
    fn half_diag_px(&self) -> f64 {
        0.5 * self.w.phypot(self.h)
    }

    fn out_of_budget(&self) -> bool {
        self.tested >= self.req.policy.max_hypotheses || self.past_deadline()
    }

    fn past_deadline(&self) -> bool {
        self.deadline.is_some_and(|d| Instant::now() > d)
    }

    fn refit_deadline(&mut self) -> Outcome {
        let stage = "refit around the given WCS";
        self.trace.push(StageTrace {
            stage: stage.into(),
            hypotheses: 1,
            seconds: self.started.elapsed().as_secs_f64(),
            outcome: "deadline",
        });
        self.abstain(&format!(
            "deadline reached during {stage}, {:.2} s after the start",
            self.started.elapsed().as_secs_f64()
        ))
    }

    fn budget_stop(&self, stage: &str) -> (&'static str, String) {
        if self.tested >= self.req.policy.max_hypotheses {
            (
                "hypothesis limit",
                format!(
                    "hypothesis limit ({}) reached during {stage}",
                    self.req.policy.max_hypotheses
                ),
            )
        } else {
            (
                "deadline",
                format!(
                    "deadline reached during {stage}, {:.2} s after the start, {} hypotheses tested",
                    self.started.elapsed().as_secs_f64(),
                    self.tested
                ),
            )
        }
    }

    fn footprint(&self, wcs: &Wcs) -> (SkyPos, f64) {
        let (x0, y0, x1, y1) = (-0.5, -0.5, self.w - 0.5, self.h - 0.5);
        let (xm, ym) = (0.5 * (x0 + x1), 0.5 * (y0 + y1));
        let centre = wcs.pixel_to_sky(PixelPos::new(xm, ym));
        let r = [
            (x0, y0),
            (x1, y0),
            (x0, y1),
            (x1, y1),
            (xm, y0),
            (xm, y1),
            (x0, ym),
            (x1, ym),
        ]
        .into_iter()
        .map(|(x, y)| centre.separation(wcs.pixel_to_sky(PixelPos::new(x, y))))
        .fold(0.0, f64::max);
        (centre, r)
    }

    fn refs(&self, set: &RefSet, wcs: &Wcs) -> Vec<RefStar> {
        let scale = wcs.pixel_scale_arcsec();
        let (centre, r) = self.footprint(wcs);
        let mut out = Vec::new();
        set.within(centre, r * 1.05, |k, star, v| {
            if let Some(px) = wcs.vector_to_pixel(UnitVector(*v)) {
                if px.x > -0.5 && px.y > -0.5 && px.x < self.w - 0.5 && px.y < self.h - 0.5 {
                    let e = star.pos_err_mas;
                    let sigma_mas =
                        (0.5 * (f64::from(e[0]).ppowi(2) + f64::from(e[1]).ppowi(2))).sqrt();
                    out.push(RefStar {
                        px: [px.x, px.y],
                        star: k,
                        sigma_px: sigma_mas / 1000.0 / scale,
                    });
                }
            }
            out.len() < self.n_ref
        });
        out
    }

    fn covers_sources(&self, matched: impl Iterator<Item = usize>) -> bool {
        let cell = |px: [f64; 2]| {
            let at = |v: f64, size: f64| {
                (((v + 0.5) / size * SIP_CELLS as f64) as usize).min(SIP_CELLS - 1)
            };
            at(px[1], self.h) * SIP_CELLS + at(px[0], self.w)
        };
        let mut sources = [0usize; SIP_CELLS * SIP_CELLS];
        let mut hits = [0usize; SIP_CELLS * SIP_CELLS];
        for r in &self.ranked {
            sources[cell(r.px)] += 1;
        }
        let mut total = 0usize;
        for i in matched {
            hits[cell(self.ranked[i].px)] += 1;
            total += 1;
        }
        let overall = total as f64 / self.ranked.len().max(1) as f64;
        (0..SIP_CELLS * SIP_CELLS).all(|c| {
            sources[c] < SIP_CELL_MIN_SOURCES
                || hits[c] as f64 >= SIP_CELL_MIN_FRACTION * overall * sources[c] as f64
        })
    }

    fn linear_prior(&self, error_scale: f64) -> LinearPrior {
        let pr = &self.req.priors;
        LinearPrior {
            scale: pr.scale.filter(|s| s.sigma > 0.0).map(|s| {
                (
                    (s.arcsec_per_px / 3600.0).to_radians(),
                    (s.sigma / 3600.0).to_radians(),
                )
            }),
            roll: pr
                .roll
                .filter(|r| r.sigma > 0.0)
                .map(|r| (r.angle, r.sigma)),
            parity: pr.parity,
            weight_scale2: error_scale * error_scale,
        }
    }

    fn within_priors(&self, wcs: &TanWcs) -> bool {
        let s = wcs.pixel_scale_arcsec();
        if s < self.s_lo || s > self.s_hi {
            return false;
        }
        let pr = &self.req.priors;
        if !self.outside_pointing
            && pr
                .pointing
                .is_some_and(|pt| wcs.crval().separation(pt.centre) > pt.max_radius)
        {
            return false;
        }
        if pr.parity.is_some_and(|par| wcs.parity() != par) {
            return false;
        }
        if let Some(roll) = pr.roll {
            let cd = wcs.cd();
            let r = cd[0][1].patan2(cd[1][1]);
            let d = (r - roll.angle + PI).rem_euclid(2.0 * PI) - PI;
            if d.abs() > roll.max_dev {
                return false;
            }
        }
        true
    }

    fn prefilter(
        &self,
        wcs: &TanWcs,
        used: &[usize],
        anchor: [f64; 2],
        any_within: impl Fn([f64; 3], f64) -> bool,
        need: usize,
    ) -> bool {
        let scale = (wcs.pixel_scale_arcsec() / 3600.0).to_radians();
        let mut hits = 0;
        for (k, r) in self
            .ranked
            .iter()
            .enumerate()
            .take(PREFILTER_SOURCES + used.len())
        {
            if used.contains(&k) {
                continue;
            }
            let dist = (r.px[0] - anchor[0]).phypot(r.px[1] - anchor[1]);
            let tol_px = 3.0 * r.sigma + 2.0 + 0.01 * dist;
            let sky = wcs.pixel_to_sky(PixelPos::new(r.px[0], r.px[1]));
            if any_within(sky.to_unit_vector().0, chord(tol_px * scale)) {
                hits += 1;
                if hits >= need {
                    return true;
                }
            }
        }
        false
    }

    fn match_sources(
        &self,
        refs: &[RefStar],
        radius: impl Fn(&Ranked) -> f64,
    ) -> Vec<(usize, usize)> {
        let grid = Grid::build(refs.iter().map(|r| r.px).collect());
        let mut used = vec![false; refs.len()];
        let mut out = Vec::new();
        let mut c = Vec::new();
        for (i, r) in self.ranked.iter().enumerate() {
            grid.within(r.px, radius(r), &mut c);
            let d2 =
                |k: usize| (refs[k].px[0] - r.px[0]).ppowi(2) + (refs[k].px[1] - r.px[1]).ppowi(2);
            c.sort_by(|&x, &y| d2(x).total_cmp(&d2(y)).then(x.cmp(&y)));
            if let Some(k) = c.iter().copied().find(|&k| !used[k]) {
                used[k] = true;
                out.push((i, k));
            }
        }
        out
    }

    fn rematch_fit(
        &self,
        set: &RefSet,
        wcs: &Wcs,
        radius_px: f64,
        max_order: usize,
        obs_per_param: f64,
    ) -> Option<(usize, Wcs)> {
        let refs = self.refs(set, wcs);
        let m: Vec<(usize, usize)> = self
            .match_sources(&refs, |r| radius_px.max(3.0 * r.sigma))
            .into_iter()
            .filter(|&(i, _)| !self.ranked[i].truncated)
            .collect();
        if m.len() < 4 {
            return None;
        }
        if m.len() < AFFINE_MIN_MATCHES {
            let pairs: Vec<([f64; 2], SkyPos)> = m
                .iter()
                .map(|&(i, k)| (self.ranked[i].px, set.star(refs[k].star).pos))
                .collect();
            let (fitted, _) = similarity_seed(&pairs, wcs.parity(), self.crpix)?;
            return Some((m.len(), fitted.into()));
        }
        let pairs: Vec<Pair> = m
            .iter()
            .map(|&(i, k)| {
                let px = self.ranked[i].px;
                let variance = self.ranked[i].sigma.ppowi(2) + refs[k].sigma_px.ppowi(2);
                let r2 = (px[0] - refs[k].px[0]).ppowi(2) + (px[1] - refs[k].px[1]).ppowi(2);
                Pair {
                    px,
                    vec: set.vec(refs[k].star),
                    w: 1.0 / (variance * (1.0 + r2 / (9.0 * variance))),
                }
            })
            .collect();
        let (fit, _) = fit_best_order(
            wcs.crval(),
            self.crpix,
            &pairs,
            m.len() as f64,
            max_order,
            obs_per_param,
            None,
        )?;
        Some((m.len(), fit.wcs))
    }

    fn local_refit(&self, set: &RefSet, seed: TanWcs) -> Option<TanWcs> {
        let mut wcs = Wcs::from(seed);
        for radius_px in [12.0f64, 6.0, 3.0] {
            wcs = self
                .rematch_fit(set, &wcs, radius_px, 1, FINAL_OBS_PER_PARAM)?
                .1;
        }
        Some(wcs.tan)
    }

    fn tune(&self, set: &RefSet, linear: &TanWcs) -> Option<Wcs> {
        let max = self.req.policy.max_sip_order;
        let mut wcs = Wcs::from(*linear);
        let mut prev = 0usize;
        for _ in 0..TUNE_WIDE_PASSES {
            let (n, fitted) =
                self.rematch_fit(set, &wcs, TUNE_RADIUS_PX, max, GROWTH_OBS_PER_PARAM)?;
            if n < TUNE_MIN_MATCHES {
                return None;
            }
            wcs = fitted;
            if n <= prev {
                break;
            }
            prev = n;
        }
        let order = wcs.sip.as_ref()?.a.order;
        for radius_px in [6.0f64, 3.0] {
            wcs = self
                .rematch_fit(set, &wcs, radius_px, order, GROWTH_OBS_PER_PARAM)?
                .1;
        }
        Some(wcs)
    }

    fn prior_log_ratio(&self, wcs: &Wcs) -> f64 {
        let pr = &self.req.priors;
        let mut lr = 0.0;
        if let (Some(pt), false) = (pr.pointing, self.outside_pointing) {
            if pt.sigma > 0.0 && pt.max_radius > 0.0 {
                let d = wcs.crval().separation(pt.centre);
                lr += (pt.max_radius.ppowi(2) / (2.0 * pt.sigma.ppowi(2))).pln()
                    - d * d / (2.0 * pt.sigma.ppowi(2));
            }
        }
        if let Some(sc) = pr.scale {
            if sc.sigma > 0.0 && self.s_hi.is_finite() {
                let width = self.s_hi - self.s_lo;
                let z = (wcs.pixel_scale_arcsec() - sc.arcsec_per_px) / sc.sigma;
                lr += (width / ((2.0 * PI).sqrt() * sc.sigma)).pln() - 0.5 * z * z;
            }
        }
        if let Some(roll) = pr.roll {
            if roll.sigma > 0.0 && roll.max_dev > 0.0 {
                let cd = wcs.cd();
                let r = cd[0][1].patan2(cd[1][1]);
                let d = (r - roll.angle + PI).rem_euclid(2.0 * PI) - PI;
                lr += (2.0 * roll.max_dev / ((2.0 * PI).sqrt() * roll.sigma)).pln()
                    - d * d / (2.0 * roll.sigma.ppowi(2));
            }
        }
        lr
    }

    fn try_hypothesis(
        &mut self,
        set: &RefSet,
        seed: TanWcs,
        seed_sources: &[usize],
    ) -> Result<Option<Box<Solution>>, SolveError> {
        let found = self.refit_and_verify(set, seed, seed_sources);
        set.check()?;
        Ok(found)
    }

    fn refit_and_verify(
        &mut self,
        set: &RefSet,
        seed: TanWcs,
        seed_sources: &[usize],
    ) -> Option<Box<Solution>> {
        let linear = self.local_refit(set, seed)?;
        if !self.within_priors(&linear) {
            self.limit_fits.set(self.limit_fits.get() + 1);
            return None;
        }
        let area = self.w * self.h;
        let accept = self.req.policy.accept_log_odds;
        let refined = Wcs::from(linear);
        let refs = self.refs(set, &refined);
        let gated = assess(&self.tests, &refs, area, 1.0, seed_sources);
        let mut score = gated.log_odds + self.prior_log_ratio(&refined);
        let mut distorted = None;
        let suspect = self.req.policy.max_sip_order >= 2
            && (!passes(score, self.tested, accept) || {
                let wide = self.match_sources(&refs, |_| TUNE_RADIUS_PX).len();
                wide >= TUNE_MIN_MATCHES
                    && wide as f64 > TUNE_SUSPECT_FACTOR * gated.hits.len() as f64 + 3.0
            });
        if suspect && !self.out_of_budget() {
            if let Some(tuned) = self
                .tune(set, &linear)
                .filter(|t| self.within_priors(&t.tan))
            {
                self.tested += 1;
                let tuned_score = assess(
                    &self.tests,
                    &self.refs(set, &tuned),
                    area,
                    1.0,
                    seed_sources,
                )
                .log_odds
                    + self.prior_log_ratio(&tuned);
                if tuned_score > score {
                    (score, distorted) = (tuned_score, Some(tuned));
                }
            }
        }
        self.best = Some(self.best.map_or(score, |b| b.max(score)));
        if !passes(score, self.tested, accept) {
            return None;
        }
        let mut solution = self.final_fit(set, distorted.unwrap_or(refined), seed_sources)?;
        match self.refit {
            Some(Refit::Ranked(used)) => {
                let count = gated.prefix_len.max(RANKED_REFIT_MIN_SOURCES);
                if let Some(candidate) =
                    self.try_ranked(set, linear, seed_sources, count, &mut solution)
                {
                    used.set(Some(count));
                    solution = candidate;
                }
            }
            Some(Refit::Centers(refit)) => {
                self.try_centers(set, seed_sources, refit, &mut solution)
            }
            None => {}
        }
        Some(Box::new(solution))
    }

    fn reserve_refit(&mut self, original: &mut Solution) -> bool {
        // Only spend another trial if the original still passes with the larger trial count.
        if self.out_of_budget()
            || !passes(
                original.log_odds,
                self.tested + 1,
                self.req.policy.accept_log_odds,
            )
        {
            return false;
        }
        self.tested += 1;
        original.hypotheses_tested = self.tested;
        original.nfa = self.tested as f64 * (-original.log_odds).pexp();
        true
    }

    fn try_ranked(
        &mut self,
        set: &RefSet,
        linear: TanWcs,
        seeds: &[usize],
        count: usize,
        original: &mut Solution,
    ) -> Option<Solution> {
        // The verification score can peak before faint detections start inflating
        // the fitted scatter. Fit that prefix, but verify against every source.
        let loo = original.loo_rms_px?;
        if original.wcs.sip.is_some()
            || original.rms_px <= RANKED_REFIT_MIN_RMS_PX
            || count >= self.tests.len()
            || !self.reserve_refit(original)
        {
            return None;
        }
        let candidate = self.final_fit_on(set, Wcs::from(linear), seeds, count)?;
        (candidate.log_odds > original.log_odds
            && candidate.rms_px < original.rms_px
            && candidate.loo_rms_px? < loo)
            .then_some(candidate)
    }

    fn try_centers(
        &mut self,
        set: &RefSet,
        seeds: &[usize],
        refit: &CenterRefit,
        original: &mut Solution,
    ) {
        // Truncated sources outside the image never entered the ranked list.
        if self.ranked.iter().any(|r| {
            let [x, y] = refit.positions[r.input];
            !(x > -0.5 && x < self.w - 0.5 && y > -0.5 && y < self.h - 0.5)
        }) || !self.reserve_refit(original)
        {
            return;
        }
        // The search is over. Keep the same ranking, seed exclusions and catalog for both fits.
        for (r, test) in self.ranked.iter_mut().zip(&mut self.tests) {
            r.px = refit.positions[r.input];
            test.px = r.px;
        }
        if let Some(candidate) = self.final_fit(set, original.wcs.clone(), seeds) {
            if candidate.log_odds > original.log_odds
                && candidate.rms_px < original.rms_px
                && candidate.matches.len() * 10 >= original.matches.len() * 9
            {
                refit.used.set(true);
                *original = candidate;
            }
        }
    }

    fn converge(
        &self,
        set: &RefSet,
        start: Wcs,
        seed_sources: &[usize],
        count: usize,
    ) -> Option<Converged> {
        let fit = self.converge_with(set, start, seed_sources, false, count)?;
        let priors = &self.req.priors;
        if fit.wcs.sip.is_none() || (priors.scale.is_none() && priors.roll.is_none()) {
            return Some(fit);
        }
        let Some(tan) = self.converge_with(set, Wcs::from(fit.wcs.tan), seed_sources, true, count)
        else {
            return Some(fit);
        };
        let area = self.w * self.h;
        let scale = fit.error_scale;
        let data = |c: &Converged| assess(&self.tests, &c.refs, area, scale, seed_sources).log_odds;
        let (d_fit, d_tan) = (data(&fit), data(&tan));
        if !self.within_priors(&tan.wcs.tan) {
            return Some(if d_tan >= d_fit { tan } else { fit });
        }
        let post = |d: f64, c: &Converged| d + self.prior_log_ratio(&c.wcs);
        Some(if post(d_tan, &tan) > post(d_fit, &fit) {
            tan
        } else {
            fit
        })
    }

    /// Refits and rematches until the matches and the error scale settle or the iterations run
    /// out, then scores the fit. The score uses each fitted source's leave-one-out offset, from
    /// its leverage (its weight on its own predicted position), so a source that the fit can place
    /// exactly by itself, such as one of a few with very small position errors, adds no evidence
    /// for the fit.
    fn converge_with(
        &self,
        set: &RefSet,
        start: Wcs,
        seed_sources: &[usize],
        free_linear: bool,
        count: usize,
    ) -> Option<Converged> {
        let area = self.w * self.h;
        let tuned = start.sip.is_some();
        let mut cap = if free_linear || count < self.tests.len() {
            1
        } else {
            self.req.policy.max_sip_order
        };
        loop {
            let mut wcs = start.clone();
            let mut error_scale = 1.0f64;
            let mut covariance = None;
            let mut last: Option<(Vec<(usize, usize)>, f64)> = None;
            let mut last_pairs = Vec::new();
            let mut last_sources = Vec::new();
            let mut prior_inverse = None;
            for iteration in 0..FINAL_FIT_MAX_ITERATIONS {
                let refs = self.refs(set, &wcs);
                let a = assess(&self.tests[..count], &refs, area, error_scale, seed_sources);
                let matched: Vec<(usize, usize)> = a
                    .hits
                    .iter()
                    .map(|h| (h.source, refs[h.reference].star))
                    .collect();
                if iteration >= 4
                    && last
                        .as_ref()
                        .is_some_and(|(m, s)| *m == matched && (s - error_scale).abs() < 1e-3)
                {
                    break;
                }
                last = Some((matched, error_scale));
                let pairs: Vec<Pair> = a
                    .hits
                    .iter()
                    .map(|h| Pair {
                        px: self.ranked[h.source].px,
                        vec: set.vec(refs[h.reference].star),
                        w: if self.ranked[h.source].truncated {
                            0.0
                        } else {
                            h.inlier_prob / h.sigma.ppowi(2) * error_scale.ppowi(2)
                        },
                    })
                    .collect();
                let inlier_sum: f64 = a
                    .hits
                    .iter()
                    .filter(|h| !self.ranked[h.source].truncated)
                    .map(|h| h.inlier_prob)
                    .sum();
                let max_order = if iteration < 2 && !tuned { 1 } else { cap };
                let prior = self.linear_prior(error_scale);
                let (fit, chi2) = fit_best_order(
                    wcs.crval(),
                    self.crpix,
                    &pairs,
                    inlier_sum,
                    max_order,
                    FINAL_OBS_PER_PARAM,
                    (!free_linear).then_some(&prior),
                )?;
                let floor = if a.hits.iter().all(|h| !self.tests[h.source].sigma_defaulted) {
                    1.0
                } else {
                    f64::EPSILON
                };
                let k = fit.cov.terms.len() as f64;
                error_scale = (chi2 / (2.0 * inlier_sum - 2.0 * k).max(1.0))
                    .sqrt()
                    .max(floor);
                wcs = fit.wcs;
                prior_inverse = fit.prior_inverse;
                let mut cov = fit.cov;
                cov.scale2 = error_scale * error_scale;
                covariance = Some(cov);
                last_pairs = pairs;
                last_sources = a.hits.iter().map(|h| h.source).collect();
            }
            if wcs.sip.is_some() {
                let keep = self.supported_order(&wcs, &last_pairs, error_scale);
                if keep < wcs.sip_order() {
                    cap = keep;
                    continue;
                }
            }
            let covariance = covariance?;
            let mut leverage = vec![0.0; self.tests.len()];
            for (pair, &source) in last_pairs.iter().zip(&last_sources) {
                if pair.w > 0.0 {
                    leverage[source] = fit::leverage(
                        &covariance,
                        prior_inverse.as_deref(),
                        pair.w,
                        PixelPos::new(pair.px[0], pair.px[1]),
                    );
                }
            }
            let refs = self.refs(set, &wcs);
            let assessment = assess_leave_one_out(
                &self.tests,
                &refs,
                area,
                error_scale,
                seed_sources,
                &leverage,
            );
            if count < self.tests.len()
                && assessment
                    .hits
                    .iter()
                    .filter(|h| {
                        h.source < count && !self.ranked[h.source].truncated && h.inlier_prob > 0.5
                    })
                    .count()
                    < AFFINE_MIN_MATCHES
            {
                return None;
            }
            let confident = assessment
                .hits
                .iter()
                .filter(|h| h.inlier_prob > 0.5)
                .map(|h| h.source);
            if wcs.sip.is_some() && !self.covers_sources(confident) {
                if tuned {
                    return None;
                }
                cap = 1;
                continue;
            }
            let log_odds = assessment.log_odds + self.prior_log_ratio(&wcs);
            return Some(Converged {
                wcs,
                error_scale,
                covariance,
                prior_inverse,
                refs,
                assessment,
                log_odds,
            });
        }
    }

    fn supported_order(&self, wcs: &Wcs, pairs: &[Pair], error_scale: f64) -> usize {
        let prior = self.linear_prior(error_scale);
        held_out_order(
            wcs.crval(),
            self.crpix,
            pairs,
            wcs.sip_order(),
            Some(&prior),
            SIP_CELLS,
            [self.w, self.h],
            GROWTH_OBS_PER_PARAM,
            HELD_OUT_MARGIN,
        )
    }

    fn final_fit(&self, set: &RefSet, start: Wcs, seed_sources: &[usize]) -> Option<Solution> {
        self.final_fit_on(set, start, seed_sources, self.tests.len())
    }

    fn final_fit_on(
        &self,
        set: &RefSet,
        start: Wcs,
        seed_sources: &[usize],
        count: usize,
    ) -> Option<Solution> {
        let accept = self.req.policy.accept_log_odds;
        let best = self.converge(set, start, seed_sources, count);
        let Converged {
            mut wcs,
            error_scale,
            covariance,
            prior_inverse,
            refs,
            assessment: a,
            log_odds,
        } = best?;
        if !passes(log_odds, self.tested, accept) {
            return None;
        }
        if !self.within_priors(&wcs.tan) {
            self.limit_fits.set(self.limit_fits.get() + 1);
            return None;
        }
        if wcs.sip.is_some() {
            let order = wcs.sip_order() + 2;
            wcs.fit_inverse(self.w, self.h, order);
        }
        let mut matches = Vec::new();
        let (mut ss, mut wsum) = (0.0f64, 0.0f64);
        for h in &a.hits {
            let r = &self.ranked[h.source];
            let star = set.star(refs[h.reference].star);
            let px = wcs.sky_to_pixel(star.pos)?;
            let res = [r.px[0] - px.x, r.px[1] - px.y];
            ss += h.inlier_prob * (res[0] * res[0] + res[1] * res[1]);
            wsum += h.inlier_prob;
            matches.push(Match {
                source: r.input,
                star_id: star.id,
                star_pos: star.pos,
                star_mag: star.mag,
                residual_px: res,
                inlier_prob: h.inlier_prob,
            });
        }
        matches.sort_by_key(|m| m.source);
        let mut loo = Vec::new();
        for h in a.hits.iter().filter(|h| h.inlier_prob > 0.5) {
            let r = &self.ranked[h.source];
            if r.truncated {
                continue;
            }
            let star = set.star(refs[h.reference].star);
            let Some(px) = wcs.sky_to_pixel(star.pos) else {
                continue;
            };
            let w_fit = h.inlier_prob / h.sigma.ppowi(2) * error_scale.ppowi(2);
            // A match outside the fitted prefix has no leverage on its own prediction.
            let lev = if h.source >= count {
                0.0
            } else {
                fit::leverage(
                    &covariance,
                    prior_inverse.as_deref(),
                    w_fit,
                    PixelPos::new(r.px[0], r.px[1]),
                )
            };
            if lev < 0.999 {
                let res2 = (r.px[0] - px.x).ppowi(2) + (r.px[1] - px.y).ppowi(2);
                loo.push(res2 / (1.0 - lev).ppowi(2));
            }
        }
        let loo_rms_px = (loo.len() > covariance.terms.len() + 1)
            .then(|| (loo.iter().sum::<f64>() / loo.len() as f64).sqrt());
        let worst_sigma_arcsec = covariance.worst_radial_sigma_arcsec(self.w, self.h);
        let violated_priors = violated_priors(&self.req.priors, &wcs.tan);
        Some(Solution {
            worst_sigma_arcsec,
            loo_rms_px,
            method: self.method,
            search: self.trace.clone(),
            prior_violated: !violated_priors.is_empty(),
            violated_priors,
            index_hash: self.index_hash,
            wcs,
            covariance,
            log_odds,
            nfa: self.tested as f64 * (-log_odds).pexp(),
            hypotheses_tested: self.tested,
            matches,
            rms_px: (ss / wsum.max(1e-12)).sqrt(),
            error_scale,
            catalog: self.catalog.id(),
            elapsed: self.started.elapsed(),
        })
    }

    fn abstain(&self, reason: &str) -> Outcome {
        let (seeds, fits) = (self.limit_seeds.get(), self.limit_fits.get());
        let reason = if seeds + fits > 0 {
            format!(
                "{reason}; outside the prior hard limits: {fits} refined fits rejected, \
                 {seeds} seeds skipped"
            )
        } else {
            reason.to_string()
        };
        Outcome::Abstained {
            reason,
            best_log_odds: self.best,
            hypotheses_tested: self.tested,
            search: self.trace.clone(),
        }
    }

    fn prior_cone(&mut self) -> Option<std::rc::Rc<RefSet<'a>>> {
        let (Some(pt), true) = (self.req.priors.pointing, self.s_hi.is_finite()) else {
            return None;
        };
        if self.prior_cone.is_none() {
            let r = pt.max_radius + self.half_diag_px() * (self.s_hi / 3600.0).to_radians();
            self.prior_cone = Some(std::rc::Rc::new(RefSet::on_demand(
                self.catalog,
                pt.centre,
                r,
                self.query,
            )));
        }
        self.prior_cone.clone()
    }
}

fn new_ctx<'a>(
    req: &'a SolveRequest,
    catalog: &'a dyn Catalog,
    priors: &Priors,
    previous: Option<&Wcs>,
) -> Result<Ctx<'a>, SolveError> {
    let started = Instant::now();
    let p = &req.policy;
    if req.frame.width == 0 || req.frame.height == 0 {
        return Err(SolveError::InvalidInput("frame has zero size".into()));
    }
    if !(0.0..1.0).contains(&p.distractor) || p.default_sigma_px <= 0.0 {
        return Err(SolveError::InvalidInput(
            "distractor must be in [0,1), sigma > 0".into(),
        ));
    }
    let (w, h) = (f64::from(req.frame.width), f64::from(req.frame.height));
    let (s_lo, s_hi) = match priors.scale {
        Some(sc) => {
            if !(sc.arcsec_per_px > 0.0 && sc.sigma >= 0.0) {
                return Err(SolveError::InvalidInput(
                    "scale prior must be positive".into(),
                ));
            }
            let half_diag = 0.5 * w.phypot(h) * (sc.arcsec_per_px / 3600.0).to_radians();
            if half_diag >= std::f64::consts::FRAC_PI_2 {
                return Err(SolveError::InvalidInput(format!(
                    "scale prior {} arcsec/px implies a field wider than a hemisphere",
                    sc.arcsec_per_px
                )));
            }
            scale_limits(sc)
        }
        None => (0.0, f64::INFINITY),
    };
    validate(req, priors, previous)?;

    let n = req.sources.len();
    let mut ranked: Vec<((u8, f64), f64, Ranked)> = req
        .sources
        .iter()
        .enumerate()
        .filter(|(_, s)| {
            s.x.is_finite()
                && s.y.is_finite()
                && s.x > -0.5
                && s.y > -0.5
                && s.x < w - 0.5
                && s.y < h - 0.5
        })
        .map(|(i, s)| {
            let p_star = s.p_star.unwrap_or(1.0).clamp(0.0, 1.0);
            let key = match s.flux.filter(|f| f.is_finite()) {
                Some(f) => (1u8, p_star * f.max(0.0)),
                None => (0u8, p_star * (n - i) as f64),
            };
            let sigma = s
                .sigma_px
                .filter(|v| *v > 0.0)
                .unwrap_or(p.default_sigma_px);
            (
                key,
                p_star,
                Ranked {
                    input: i,
                    px: [s.x, s.y],
                    sigma,
                    distractor: 0.0,
                    truncated: s.truncated,
                },
            )
        })
        .collect();
    let order = |a: &((u8, f64), f64, Ranked), b: &((u8, f64), f64, Ranked)| {
        b.0 .0
            .cmp(&a.0 .0)
            .then(b.0 .1.total_cmp(&a.0 .1))
            .then(a.2.input.cmp(&b.2.input))
    };
    ranked.sort_by(order);
    let mut demoted = Vec::new();
    let mut grid: crate::hash::Map<(i64, i64), Vec<[f64; 2]>> = Default::default();
    let cell = |v: f64| (v / DUPLICATE_PX).floor() as i64;
    for (i, r) in ranked.iter_mut().enumerate() {
        let (x, y) = (r.2.px[0], r.2.px[1]);
        let (cx, cy) = (cell(x), cell(y));
        let dup = (cx - 1..=cx + 1)
            .flat_map(|gx| (cy - 1..=cy + 1).map(move |gy| (gx, gy)))
            .filter_map(|k| grid.get(&k))
            .flatten()
            .any(|p| (p[0] - x).phypot(p[1] - y) < DUPLICATE_PX);
        grid.entry((cx, cy)).or_default().push([x, y]);
        if dup {
            r.1 *= 0.1;
            demoted.push(i);
        }
    }
    for &i in &demoted {
        ranked[i].0 = (0, -1.0);
    }
    for r in ranked
        .iter_mut()
        .filter(|r| r.2.truncated && r.0 != (0, -1.0))
    {
        r.0 = (0, -0.5);
    }
    ranked.sort_by(order);
    for r in &mut ranked {
        r.2.distractor = (1.0 - (1.0 - p.distractor) * r.1).clamp(1e-6, 1.0 - 1e-6);
    }
    let effective_sources: f64 = ranked.iter().map(|r| r.1).sum();
    let ranked: Vec<Ranked> = ranked.into_iter().map(|(_, _, r)| r).collect();
    let tests = ranked
        .iter()
        .map(|r| {
            let (sigma, along, angle) = match (r.truncated, req.frame.trail) {
                (false, _) => (r.sigma, 0.0, 0.0),
                (true, Some(t)) => (r.sigma, 0.5 * t.length_px, t.angle),
                (true, None) => (TRUNCATED_SIGMA_FACTOR * r.sigma, 0.0, 0.0),
            };
            TestSource {
                px: r.px,
                sigma,
                sigma_defaulted: req.sources[r.input].sigma_px.is_none(),
                distractor: r.distractor,
                along,
                angle,
            }
        })
        .collect();
    Ok(Ctx {
        refit: None,
        req,
        catalog,
        query: StarQuery {
            epoch: p.epoch,
            ..StarQuery::default()
        },
        n_ref: ((1.5 * effective_sources).round() as usize).clamp(10, 2000),
        ranked,
        tests,
        w,
        h,
        crpix: PixelPos::new((w - 1.0) / 2.0, (h - 1.0) / 2.0),
        s_lo,
        s_hi,
        started,
        method: SolveMethod::PairSeeds,
        index_hash: None,
        deadline: p.deadline.and_then(|d| started.checked_add(d)),
        tested: 0,
        best: None,
        outside_pointing: false,
        prior_cone: None,
        limit_seeds: std::cell::Cell::new(0),
        limit_fits: std::cell::Cell::new(0),
        trace: Vec::new(),
    })
}

#[derive(Debug, Clone)]
enum Stage {
    Previous,
    PairSeeds {
        radius: f64,
    },
    Hash {
        indexes: Vec<usize>,
        region: Option<(SkyPos, f64)>,
        outside: bool,
    },
    /// Patterns built from the catalog around the pointing at solve time, one tier per field.
    CatalogPatterns {
        fovs: Vec<f64>,
        centre: SkyPos,
        radius: f64,
    },
}

/// The narrowest and widest tier fields (degrees) that patterns built from the catalog at solve
/// time use: the 2^(k/2)° series from 0.125° to 2.83°, for frames whose diagonal is 0.125° to
/// 5.7°. A tier of a 1° region builds in about 40 ms from Gaia DR3 to G = 15, catalogue read
/// included. Fayde choice.
const CATALOG_TIER_MIN_DEG: f64 = 0.125;
const CATALOG_TIER_MAX_DEG: f64 = 2.83;

/// The shortest pattern edge of a tier built at solve time, as a share of its field, as for a
/// tier set (`fayde index build --fov lo:hi`).
const CATALOG_TIER_MIN_EDGE: f64 = 0.04;

/// Stars per field of view kept by a tier built at solve time, and those of them that form
/// patterns: the options of the recommended all-sky tier set (docs/index-set.md).
const CATALOG_TIER_STARS_PER_FOV: f64 = 23.7;

/// The widest region, as its radius over the tier field, that a tier is built for at solve time;
/// a narrower tier for a wider pointing radius is left out, since its cost grows with the square
/// of that ratio. Of 71 narrow public frames with a pointing radius of 1° or 1.5° and no scale,
/// 12 solved only from five tiers of 0.125° to 0.5° (ratios up to 13) built from Gaia DR3 to
/// G = 17, in 2.5 to 3.4 s per frame with every stage. Fayde choice.
const CATALOG_TIER_MAX_REACH: f64 = 16.0;

/// The tier fields to build from the catalog for a frame with pointing `pt`: those whose band
/// (frame diagonals of 1 to 2 times the field) can hold the frame's diagonal at a scale the
/// matcher accepts, or every field from [`CATALOG_TIER_MIN_DEG`] to [`CATALOG_TIER_MAX_DEG`]
/// without a scale, less the fields that a loaded index already serves around the pointing and
/// those too narrow for the pointing radius ([`CATALOG_TIER_MAX_REACH`]).
fn catalog_tier_fovs(ctx: &Ctx<'_>, indexes: &[Index], pt: PointingPrior) -> Vec<f64> {
    let (lo, hi) = if ctx.s_hi.is_finite() {
        let diag_px = 2.0 * ctx.half_diag_px();
        (
            diag_px * ctx.s_lo / 3600.0 / 2.0,
            diag_px * ctx.s_hi / 3600.0,
        )
    } else {
        (CATALOG_TIER_MIN_DEG, CATALOG_TIER_MAX_DEG)
    };
    let radius_deg = pt.max_radius.to_degrees();
    let served = |fov: f64| {
        indexes.iter().any(|i| {
            let p = &i.meta().params;
            let near = (p.fov_deg / fov).pln().abs() < 0.05;
            let covers = match p.region {
                None => true,
                Some([ra, dec, r]) => SkyPos::from_degrees(ra, dec)
                    .is_some_and(|c| c.separation(pt.centre) + pt.max_radius <= r.to_radians()),
            };
            near && covers && i.pattern_count() > 0
        })
    };
    fayde_index::set::tier_fovs(lo.max(CATALOG_TIER_MIN_DEG), hi.min(CATALOG_TIER_MAX_DEG))
        .into_iter()
        .filter(|&f| !served(f) && (radius_deg + f) / f <= CATALOG_TIER_MAX_REACH)
        .collect()
}

/// The tiers that [`catalog_indexes`] built, the first error of a tier it couldn't build or that
/// held no patterns, and whether the budget ran out while it built them.
struct CatalogTiers {
    built: Vec<Index>,
    failed: Option<(f64, String)>,
    out_of_budget: bool,
}

/// Builds the tiers `fovs` from the catalog around `centre`, out to `radius` plus the field, at
/// the epoch that verification uses (J2000 for an undated frame). A tier the catalog can't
/// supply, such as one with too few stars or one that needs a part of the catalog that isn't
/// there, or one with no patterns, is left out, and the first such error comes back with the
/// tiers. The budget is checked before and after each tier.
fn catalog_indexes(ctx: &Ctx<'_>, fovs: &[f64], centre: SkyPos, radius: f64) -> CatalogTiers {
    let (ra, dec) = centre.to_degrees();
    let defaults = BuildParams::default();
    let epoch_year = ctx.query.epoch.unwrap_or(Epoch::J2000).year();
    let mut tiers = CatalogTiers {
        built: Vec::new(),
        failed: None,
        out_of_budget: false,
    };
    for &fov in fovs {
        if ctx.out_of_budget() {
            tiers.out_of_budget = true;
            break;
        }
        let params = BuildParams {
            fov_deg: fov,
            min_edge_deg: CATALOG_TIER_MIN_EDGE * fov,
            stars_per_fov: CATALOG_TIER_STARS_PER_FOV,
            pattern_stars_per_fov: CATALOG_TIER_STARS_PER_FOV,
            epoch_year,
            region: Some([ra, dec, radius.to_degrees() + fov]),
            ..defaults.clone()
        };
        match build_from_catalog(ctx.catalog, &params) {
            Ok(index) if index.meta().pattern_count > 0 => tiers.built.push(index),
            Ok(_) => {
                tiers
                    .failed
                    .get_or_insert_with(|| (fov, "too few stars for a pattern".into()));
            }
            Err(e) => {
                tiers.failed.get_or_insert_with(|| (fov, e.to_string()));
            }
        }
    }
    tiers.out_of_budget |= ctx.out_of_budget();
    tiers
}

/// Frame diagonal over index field at the middle of an index's band. An index finds patterns in
/// frames whose diagonal is about 1 to 2 times its field (the upper end is the half-diagonal
/// test in [`pattern_hash`]). Blind, 400 real frames whose diagonal was 0.9, 1.13, 1.41 and 1.8
/// times the field of an index (at two densities) solved 68 to 80%, 95 to 97%, 97% and 93%.
const BAND_CENTER: f64 = std::f64::consts::SQRT_2;

fn plan(ctx: &Ctx<'_>, indexes: &[Index]) -> Vec<Stage> {
    let pr = &ctx.req.priors;
    let mut stages = Vec::new();
    let tight = matches!((pr.pointing, pr.scale), (Some(_), Some(sc)) if sc.sigma <= TIGHT_SCALE * sc.arcsec_per_px);
    if let (true, Some(pt)) = (tight, pr.pointing) {
        let inner = PAIR_INNER_SIGMAS * pt.sigma;
        if pt.sigma > 0.0 && inner <= PAIR_INNER_MAX_FRACTION * pt.max_radius {
            stages.push(Stage::PairSeeds { radius: inner });
        }
        stages.push(Stage::PairSeeds {
            radius: pt.max_radius,
        });
    }
    let mut order: Vec<usize> = (0..indexes.len())
        .filter(|&i| indexes[i].pattern_count() > 0)
        .collect();
    match pr.scale {
        Some(sc) => {
            let diag_deg = 2.0 * ctx.half_diag_px() * sc.arcsec_per_px / 3600.0;
            let d = |i: &usize| {
                (indexes[*i].meta().params.fov_deg * BAND_CENTER / diag_deg)
                    .pln()
                    .abs()
            };
            order.sort_by(|a, b| d(a).total_cmp(&d(b)).then(a.cmp(b)));
        }
        None => order.sort_by(|a, b| {
            indexes[*b]
                .meta()
                .params
                .fov_deg
                .total_cmp(&indexes[*a].meta().params.fov_deg)
                .then(a.cmp(b))
        }),
    }
    let known_scale = pr.scale.is_some();
    let groups = |order: &[usize]| -> Vec<Vec<usize>> {
        if known_scale || order.is_empty() {
            order.iter().map(|&i| vec![i]).collect()
        } else {
            vec![order.to_vec()]
        }
    };
    let covers = |i: usize, centre: SkyPos, radius: f64| match indexes[i].meta().params.region {
        None => true,
        Some([ra, dec, r]) => SkyPos::from_degrees(ra, dec)
            .is_some_and(|c| c.separation(centre) <= r.to_radians() + radius),
    };
    match pr.pointing {
        Some(pt) => {
            let inner = 2.0 * pt.sigma;
            let rings: Vec<f64> = if inner < 0.8 * pt.max_radius {
                vec![inner, pt.max_radius]
            } else {
                vec![pt.max_radius]
            };
            for r in rings {
                let covering: Vec<usize> = order
                    .iter()
                    .copied()
                    .filter(|&i| covers(i, pt.centre, r))
                    .collect();
                for indexes in groups(&covering) {
                    stages.push(Stage::Hash {
                        indexes,
                        region: Some((pt.centre, r)),
                        outside: false,
                    });
                }
            }
            let fovs = catalog_tier_fovs(ctx, indexes, pt);
            if !fovs.is_empty() {
                stages.push(Stage::CatalogPatterns {
                    fovs,
                    centre: pt.centre,
                    radius: pt.max_radius,
                });
            }
            if ctx.req.policy.search_outside_pointing {
                for indexes in groups(&order) {
                    stages.push(Stage::Hash {
                        indexes,
                        region: None,
                        outside: true,
                    });
                }
            }
        }
        None => {
            for indexes in groups(&order) {
                stages.push(Stage::Hash {
                    indexes,
                    region: None,
                    outside: false,
                });
            }
        }
    }
    stages
}

fn passes(log_odds: f64, tested: u64, accept: f64) -> bool {
    log_odds - (tested.max(1) as f64).pln() >= accept
}

fn validate(req: &SolveRequest, priors: &Priors, previous: Option<&Wcs>) -> Result<(), SolveError> {
    let bad = |what: &str| Err(SolveError::InvalidInput(what.into()));
    let fin = |v: f64| v.is_finite();
    if let Some(pt) = priors.pointing {
        let (ra, dec) = pt.centre.to_degrees();
        let ok = fin(ra)
            && fin(dec)
            && fin(pt.sigma)
            && pt.sigma >= 0.0
            && fin(pt.max_radius)
            && pt.max_radius >= 0.0;
        if !ok {
            return bad("pointing prior needs a finite centre, sigma >= 0 and max_radius >= 0");
        }
    }
    if let Some(sc) = priors.scale {
        if !(fin(sc.arcsec_per_px) && fin(sc.sigma)) {
            return bad("scale prior must be finite");
        }
    }
    if let Some(r) = priors.roll {
        if !(fin(r.angle) && fin(r.sigma) && r.sigma >= 0.0 && fin(r.max_dev) && r.max_dev >= 0.0) {
            return bad("roll prior needs a finite angle, sigma >= 0 and max_dev >= 0");
        }
    }
    if let Some(t) = req.frame.trail {
        if !(fin(t.length_px) && t.length_px >= 0.0 && fin(t.angle)) {
            return bad("trail needs a finite length >= 0 and angle");
        }
    }
    let p = &req.policy;
    if !fin(p.accept_log_odds) || !fin(p.default_sigma_px) || !fin(p.distractor) {
        return bad("policy values must be finite");
    }
    if p.default_sigma_px <= 0.0 {
        return bad("default_sigma_px (pixel error) must be > 0");
    }
    if p.epoch.is_some_and(|e| !e.is_plausible()) {
        return bad("epoch must be within 1800 to 2200 (Julian year)");
    }
    if p.max_sip_order > 9 {
        return bad("max_sip_order must be at most 9, the limit of the SIP convention");
    }
    if let Some(w) = previous {
        let (ra, dec) = w.crval().to_degrees();
        let sip_finite = w.sip.as_ref().is_none_or(|s| {
            [&s.a, &s.b, &s.ap, &s.bp]
                .iter()
                .all(|p| p.terms.iter().all(|t| fin(t.2)))
        });
        if !(fin(ra) && fin(dec) && sip_finite) {
            return bad("previous WCS must be finite");
        }
    }
    Ok(())
}

fn scale_limits(sc: ScalePrior) -> (f64, f64) {
    (
        (sc.arcsec_per_px - 3.0 * sc.sigma).max(sc.arcsec_per_px * 0.1),
        sc.arcsec_per_px + 3.0 * sc.sigma,
    )
}

fn violated_priors(priors: &Priors, wcs: &TanWcs) -> Vec<&'static str> {
    let mut out = Vec::new();
    if priors
        .pointing
        .is_some_and(|pt| wcs.crval().separation(pt.centre) > pt.max_radius)
    {
        out.push("pointing");
    }
    if let Some(sc) = priors.scale {
        let (lo, hi) = scale_limits(sc);
        let s = wcs.pixel_scale_arcsec();
        if s < lo || s > hi {
            out.push("scale");
        }
    }
    if let Some(roll) = priors.roll {
        let cd = wcs.cd();
        let d = (cd[0][1].patan2(cd[1][1]) - roll.angle + PI).rem_euclid(2.0 * PI) - PI;
        if d.abs() > roll.max_dev {
            out.push("roll");
        }
    }
    if priors.parity.is_some_and(|p| wcs.parity() != p) {
        out.push("parity");
    }
    out
}

const RELAXED_SCALE_SIGMA: f64 = 0.01;

/// Work allowed to the relaxed-prior retry, counted as hypotheses × sources, since checking a
/// hypothesis costs about one source comparison per source. On an archive of real frames every
/// rescue by the retry needed under 3 × 10⁷, while failed retries used a median of 3.5 × 10⁸ and
/// ran for minutes on cluttered frames. Fayde choice, see references.md.
const RELAXED_SOURCE_CHECKS: u64 = 30_000_000;

/// Ceiling on the relaxed-prior retry's hypotheses, for frames with few sources, where each
/// hypothesis costs more than its source count suggests. The largest rescue on the same archive
/// tested about 1.6 × 10⁵. Fayde choice, see references.md.
const RELAXED_MAX_HYPOTHESES: u64 = 200_000;

/// Hypotheses the relaxed-prior retry may test for a request with `n_sources` sources. A count of
/// hypotheses, not a time, so the retry stops at the same point on every computer.
fn relaxed_budget(n_sources: usize) -> u64 {
    (RELAXED_SOURCE_CHECKS / n_sources.max(1) as u64).min(RELAXED_MAX_HYPOTHESES)
}

fn relaxed_request(req: &SolveRequest) -> Option<SolveRequest> {
    let mut r = req.clone();
    r.previous = None;
    r.priors.roll = None;
    r.priors.parity = None;
    if let Some(sc) = r.priors.scale.as_mut() {
        sc.sigma = sc.sigma.max(RELAXED_SCALE_SIGMA * sc.arcsec_per_px);
    }
    r.policy.search_outside_pointing |= r.priors.pointing.is_some();
    r.policy.relax_priors_on_failure = false;
    (r.priors != req.priors
        || r.policy.search_outside_pointing != req.policy.search_outside_pointing)
        .then_some(r)
}

/// Search using the available priors and indexes. [`Outcome::Abstained`] means the search returned no
/// accepted WCS.
pub fn solve_auto(
    req: &SolveRequest,
    catalog: &dyn Catalog,
    indexes: &[Index],
) -> Result<Outcome, SolveError> {
    solve_auto_after(req, catalog, indexes, 0)
}

pub fn solve_auto_after(
    req: &SolveRequest,
    catalog: &dyn Catalog,
    indexes: &[Index],
    already_tested: u64,
) -> Result<Outcome, SolveError> {
    search_after(req, catalog, indexes, already_tested, None)
}

/// After a seed passes verification, try one more fit with alternative source centers.
/// Supply one zero-based position per input source in the same order. The flag tells
/// the caller which positions to use for the returned matches. A previous frame's WCS
/// uses the original positions.
pub fn solve_auto_after_with_centers(
    req: &SolveRequest,
    catalog: &dyn Catalog,
    indexes: &[Index],
    already_tested: u64,
    positions: &[[f64; 2]],
) -> Result<(Outcome, bool), SolveError> {
    if positions.len() != req.sources.len() {
        return Err(SolveError::InvalidInput(
            "expected one center per source".into(),
        ));
    }
    let refit = CenterRefit {
        positions,
        used: std::cell::Cell::new(false),
    };
    let outcome = search_after(
        req,
        catalog,
        indexes,
        already_tested,
        Some(Refit::Centers(&refit)),
    )?;
    Ok((outcome, refit.used.get()))
}

/// After a linear solution passes verification, try fitting the strongest sources if
/// the RMS exceeds 2 pixels. Both fits use the full list for verification. Returns
/// the number of leading sources considered for fitting if the second fit wins.
pub fn solve_auto_after_with_ranked_refit(
    req: &SolveRequest,
    catalog: &dyn Catalog,
    indexes: &[Index],
    already_tested: u64,
) -> Result<(Outcome, Option<usize>), SolveError> {
    let used = std::cell::Cell::new(None);
    let outcome = search_after(
        req,
        catalog,
        indexes,
        already_tested,
        Some(Refit::Ranked(&used)),
    )?;
    Ok((outcome, used.get()))
}

fn search_after(
    req: &SolveRequest,
    catalog: &dyn Catalog,
    indexes: &[Index],
    already_tested: u64,
    refit: Option<Refit<'_>>,
) -> Result<Outcome, SolveError> {
    let started = Instant::now();
    let first = solve_auto_once(req, catalog, indexes, already_tested, refit)?;
    let Outcome::Abstained {
        reason: reason0,
        best_log_odds: best0,
        hypotheses_tested: tested0,
        search: search0,
    } = &first
    else {
        return Ok(first);
    };
    let Some(mut relaxed) = req
        .policy
        .relax_priors_on_failure
        .then(|| relaxed_request(req))
        .flatten()
    else {
        return Ok(first);
    };
    if let Some(d) = req.policy.deadline {
        let left = d.saturating_sub(started.elapsed());
        if left.is_zero() {
            return Ok(first);
        }
        relaxed.policy.deadline = Some(left);
    }
    if *tested0 >= req.policy.max_hypotheses {
        return Ok(first);
    }
    let budget = relaxed_budget(req.sources.len());
    let budget_binds = tested0.saturating_add(budget) < req.policy.max_hypotheses;
    if budget_binds {
        relaxed.policy.max_hypotheses = tested0 + budget;
    }
    let second = solve_auto_once(&relaxed, catalog, indexes, *tested0, refit)?;
    let tag = |t: Vec<StageTrace>| {
        t.into_iter().map(|mut s| {
            s.stage = format!("relaxed priors: {}", s.stage);
            s
        })
    };
    let mut search = search0.clone();
    Ok(match second {
        Outcome::Solved(mut s) => {
            search.extend(tag(std::mem::take(&mut s.search)));
            s.search = search;
            s.elapsed = started.elapsed();
            s.violated_priors = violated_priors(&req.priors, &s.wcs.tan);
            s.prior_violated = !s.violated_priors.is_empty();
            Outcome::Solved(s)
        }
        Outcome::Abstained {
            mut reason,
            best_log_odds,
            hypotheses_tested,
            search: mut s2,
        } => {
            if let Some(last) = s2
                .last_mut()
                .filter(|s| budget_binds && s.outcome == "hypothesis limit")
            {
                last.outcome = "retry budget";
                reason = format!(
                    "retry budget of {budget} hypotheses reached during {}",
                    last.stage
                );
            }
            search.extend(tag(s2));
            Outcome::Abstained {
                reason: format!("{reason0}; relaxed priors: {reason}"),
                best_log_odds: match (*best0, best_log_odds) {
                    (Some(a), Some(b)) => Some(a.max(b)),
                    (a, b) => a.or(b),
                },
                hypotheses_tested,
                search,
            }
        }
    })
}

fn solve_auto_once(
    req: &SolveRequest,
    catalog: &dyn Catalog,
    indexes: &[Index],
    already_tested: u64,
    refit: Option<Refit<'_>>,
) -> Result<Outcome, SolveError> {
    let mut ctx = new_ctx(req, catalog, &req.priors, req.previous.as_ref())?;
    ctx.refit = refit;
    ctx.tested = already_tested;
    let mut stages = plan(&ctx, indexes);
    let nothing = match (stages.is_empty(), indexes.is_empty()) {
        (false, _) => None,
        (true, false) => Some("no index covers the pointing prior"),
        (true, true) if req.priors.pointing.is_some() => Some(
            "nothing to search: no pattern index was given, and the frame's size or the pointing \
             radius is outside what patterns built from the catalog at solve time serve",
        ),
        (true, true) => Some("nothing to search: without a pointing, a pattern index is needed"),
    };
    if let (Some(reason), None) = (nothing, &req.previous) {
        return Ok(ctx.abstain(reason));
    }
    if ctx.ranked.len() < 4 {
        return Ok(ctx.abstain("fewer than 4 usable sources"));
    }
    if req.previous.is_some() {
        stages.push(Stage::Previous);
    }
    let mut not_built: Option<String> = None;
    for stage in stages {
        let (t0, h0) = (Instant::now(), ctx.tested);
        let (label, result) = match stage {
            Stage::Previous => ("previous frame".to_string(), previous_frame(&mut ctx)?),
            Stage::PairSeeds { radius } => (
                format!("pair seeds r<{:.2}°", radius.to_degrees()),
                pair_seeds(&mut ctx, radius)?,
            ),
            Stage::Hash {
                indexes: chosen,
                region,
                outside,
            } => {
                ctx.outside_pointing = outside;
                let fovs: Vec<f64> = chosen
                    .iter()
                    .map(|&i| indexes[i].meta().params.fov_deg)
                    .collect();
                let lo = fovs.iter().copied().fold(f64::INFINITY, f64::min);
                let hi = fovs.iter().copied().fold(0.0, f64::max);
                let which = if fovs.len() == 1 {
                    format!("{lo:.2}° index")
                } else {
                    format!("{} indexes {lo:.2}–{hi:.2}°", fovs.len())
                };
                let label = match (region, outside) {
                    (Some((_, r)), _) => {
                        format!("pattern hash {which} r<{:.2}°", r.to_degrees())
                    }
                    (None, true) => format!("pattern hash {which} outside pointing limit"),
                    (None, false) => format!("pattern hash {which} all sky"),
                };
                let chosen: Vec<&Index> = chosen.iter().map(|&i| &indexes[i]).collect();
                (label, pattern_hash(&mut ctx, &chosen, region)?)
            }
            Stage::CatalogPatterns {
                fovs,
                centre,
                radius,
            } => {
                let tiers = catalog_indexes(&ctx, &fovs, centre, radius);
                let lo = fovs.first().copied().unwrap_or(0.0);
                let hi = fovs.last().copied().unwrap_or(0.0);
                let mut label = format!(
                    "catalog patterns {} of {} tiers {lo:.2}–{hi:.2}° r<{:.2}°",
                    tiers.built.len(),
                    fovs.len(),
                    radius.to_degrees()
                );
                if let Some((fov, e)) = &tiers.failed {
                    label.push_str(&format!(" (the {fov:.2}° tier was not built: {e})"));
                    not_built.get_or_insert_with(|| format!("the {fov:.2}° tier: {e}"));
                }
                let chosen: Vec<&Index> = tiers.built.iter().collect();
                let result = if tiers.out_of_budget {
                    Some(Stop::Budget)
                } else if chosen.is_empty() {
                    None
                } else {
                    pattern_hash(&mut ctx, &chosen, Some((centre, radius)))?
                };
                (label, result)
            }
        };
        let (outcome, budget_reason) = match &result {
            Some(Stop::Solved(_)) => ("solved", None),
            Some(Stop::Budget) => {
                let (o, r) = ctx.budget_stop(&label);
                (o, Some(r))
            }
            None => ("exhausted", None),
        };
        ctx.trace.push(StageTrace {
            stage: label,
            hypotheses: ctx.tested - h0,
            seconds: t0.elapsed().as_secs_f64(),
            outcome,
        });
        match result {
            Some(Stop::Solved(mut s)) => {
                s.search = ctx.trace.clone();
                return Ok(Outcome::Solved(s));
            }
            Some(Stop::Budget) => {
                return Ok(ctx.abstain(&budget_reason.expect("budget stop has a reason")))
            }
            None => ctx.outside_pointing = false,
        }
    }
    Ok(match nothing {
        Some(reason) => ctx.abstain(&format!(
            "the previous frame's WCS did not pass verification; {reason}"
        )),
        None => match not_built {
            Some(e) => ctx.abstain(&format!(
                "no hypothesis passed verification; patterns from the catalog around the pointing \
                 were not built for every field size, {e}"
            )),
            None => ctx.abstain("no hypothesis passed verification"),
        },
    })
}

fn previous_frame(ctx: &mut Ctx<'_>) -> Result<Option<Stop>, SolveError> {
    let req = ctx.req;
    let predicted = req.previous.as_ref().expect("checked by caller");
    if ctx.out_of_budget() {
        return Ok(Some(Stop::Budget));
    }
    ctx.method = SolveMethod::Sequence;
    ctx.index_hash = None;
    ctx.tested += 1;
    let set = cone_around(ctx, predicted)?;
    let mut start = predicted.clone();
    for radius_px in PREVIOUS_RADII_PX {
        if ctx.past_deadline() {
            return Ok(Some(Stop::Budget));
        }
        match ctx.rematch_fit(&set, &start, radius_px, 1, FINAL_OBS_PER_PARAM) {
            Some((_, fitted)) => start = fitted,
            None => return Ok(None),
        }
    }
    if ctx.past_deadline() {
        return Ok(Some(Stop::Budget));
    }
    let score = assess(&ctx.tests, &ctx.refs(&set, &start), ctx.w * ctx.h, 1.0, &[]).log_odds
        + ctx.prior_log_ratio(&start);
    ctx.best = Some(ctx.best.map_or(score, |b| b.max(score)));
    Ok(ctx
        .final_fit(&set, start, &[])
        .filter(|s| s.error_scale <= PREVIOUS_MAX_ERROR_SCALE)
        .map(|s| Stop::Solved(Box::new(s))))
}

fn cone_around<'a>(ctx: &Ctx<'a>, wcs: &Wcs) -> Result<RefSet<'a>, SolveError> {
    let (centre, r) = ctx.footprint(wcs);
    RefSet::from_cone(ctx.catalog, centre, r * 1.2, &ctx.query)
}

/// Score a supplied WCS against catalogue stars at the request epoch, without refitting it.
pub fn verify_wcs(
    req: &SolveRequest,
    catalog: &dyn Catalog,
    wcs: &Wcs,
) -> Result<Verification, SolveError> {
    let ctx = new_ctx(req, catalog, &Priors::default(), None)?;
    let set = cone_around(&ctx, wcs)?;
    let refs = ctx.refs(&set, wcs);
    let a = assess(&ctx.tests, &refs, ctx.w * ctx.h, 1.0, &[]);
    let mut matches = Vec::new();
    let (mut ss, mut wsum) = (0.0f64, 0.0f64);
    for h in &a.hits {
        let r = &ctx.ranked[h.source];
        let star = set.star(refs[h.reference].star);
        let Some(px) = wcs.sky_to_pixel(star.pos) else {
            continue;
        };
        let res = [r.px[0] - px.x, r.px[1] - px.y];
        ss += h.inlier_prob * (res[0] * res[0] + res[1] * res[1]);
        wsum += h.inlier_prob;
        matches.push(Match {
            source: r.input,
            star_id: star.id,
            star_pos: star.pos,
            star_mag: star.mag,
            residual_px: res,
            inlier_prob: h.inlier_prob,
        });
    }
    matches.sort_by_key(|m| m.source);
    Ok(Verification {
        log_odds: a.log_odds,
        accepted: a.log_odds >= req.policy.accept_log_odds,
        matches,
        rms_px: (ss / wsum.max(1e-12)).sqrt(),
        references: refs.len(),
    })
}

pub fn refine_wcs(
    req: &SolveRequest,
    catalog: &dyn Catalog,
    wcs: &Wcs,
) -> Result<Outcome, SolveError> {
    let mut ctx = new_ctx(req, catalog, &req.priors, req.previous.as_ref())?;
    ctx.method = SolveMethod::Refit;
    ctx.tested = 1;
    if ctx.ranked.len() < 4 {
        return Ok(ctx.abstain("fewer than 4 usable sources"));
    }
    let set = cone_around(&ctx, wcs)?;
    let mut start = wcs.clone();
    for radius_px in [12.0f64, 6.0, 3.0] {
        if ctx.past_deadline() {
            return Ok(ctx.refit_deadline());
        }
        match ctx.rematch_fit(&set, &start, radius_px, 1, FINAL_OBS_PER_PARAM) {
            Some((_, fitted)) => start = fitted,
            None => return Ok(ctx.abstain("too few matches around the given WCS")),
        }
    }
    if ctx.past_deadline() {
        return Ok(ctx.refit_deadline());
    }
    let t0 = Instant::now();
    let solution = ctx.final_fit(&set, start, &[]);
    ctx.trace.push(StageTrace {
        stage: "refit around the given WCS".into(),
        hypotheses: 1,
        seconds: t0.elapsed().as_secs_f64(),
        outcome: if solution.is_some() {
            "solved"
        } else {
            "exhausted"
        },
    });
    Ok(match solution {
        Some(mut s) => {
            s.search = ctx.trace.clone();
            Outcome::Solved(Box::new(s))
        }
        None => ctx.abstain("the refitted WCS did not pass verification"),
    })
}

/// Solve from a pointing prior and a scale prior with at most 3% relative uncertainty. For indexed
/// searches use [`solve_auto`].
pub fn solve(req: &SolveRequest, catalog: &dyn Catalog) -> Result<Outcome, SolveError> {
    let tight = matches!((req.priors.pointing, req.priors.scale), (Some(_), Some(sc)) if sc.sigma <= TIGHT_SCALE * sc.arcsec_per_px);
    if req.priors.pointing.is_none() || req.priors.scale.is_none() || !tight {
        return Err(SolveError::Unsupported(
            "pair seeds need a pointing and a tight (σ ≤ 3%) scale prior; use solve_auto with an index".into(),
        ));
    }
    solve_auto(req, catalog, &[])
}

pub fn solve_with_index(
    req: &SolveRequest,
    catalog: &dyn Catalog,
    index: &Index,
) -> Result<Outcome, SolveError> {
    solve_auto(req, catalog, std::slice::from_ref(index))
}

pub fn solve_with_indexes(
    req: &SolveRequest,
    catalog: &dyn Catalog,
    indexes: &[Index],
) -> Result<Outcome, SolveError> {
    solve_auto(req, catalog, indexes)
}

fn pair_seeds(ctx: &mut Ctx<'_>, radius: f64) -> Result<Option<Stop>, SolveError> {
    if ctx.out_of_budget() {
        return Ok(Some(Stop::Budget));
    }
    ctx.method = SolveMethod::PairSeeds;
    let pointing = ctx.req.priors.pointing.expect("checked by caller");
    let scale = ctx.req.priors.scale.expect("checked by caller");
    let as2rad = |a: f64| (a / 3600.0).to_radians();
    let field_r_max = ctx.half_diag_px() * as2rad(ctx.s_hi);
    let cone_r = radius + field_r_max;

    let field_area = ctx.w * ctx.h * as2rad(scale.arcsec_per_px).ppowi(2);
    let cone_area = 2.0 * PI * (1.0 - cone_r.pcos());
    let n_seed_src = ctx.req.policy.seed_sources.clamp(3, ctx.ranked.len());
    let wanted = ((SEED_STARS_PER_SOURCE * n_seed_src as f64 * cone_area / field_area).ceil()
        as usize)
        .max(n_seed_src);
    let seeds = SeedStars::brightest(ctx, pointing.centre, cone_r, wanted.max(4))?;
    if ctx.out_of_budget() {
        return Ok(Some(Stop::Budget));
    }
    if seeds.stars.len() < 4 {
        return Ok(None);
    }
    let n_seed_cat = wanted.min(seeds.stars.len());
    let set = ctx.prior_cone().expect("pointing and scale priors given");
    let seed_tree = KdTree::build(seeds.vecs[..n_seed_cat].to_vec());
    let Some(mut cat_pairs) =
        PairTable::new(&seeds.vecs[..n_seed_cat], chord(2.0 * field_r_max), || {
            ctx.out_of_budget()
        })
    else {
        return Ok(Some(Stop::Budget));
    };
    let parities: Vec<Parity> = match ctx.req.priors.parity {
        Some(par) => vec![par],
        None => vec![Parity::Negative, Parity::Positive],
    };

    for b in 1..n_seed_src {
        if ctx.out_of_budget() {
            return Ok(Some(Stop::Budget));
        }
        for a in 0..b {
            if ctx.ranked[a].truncated || ctx.ranked[b].truncated {
                continue;
            }
            let (pa, pb) = (ctx.ranked[a].px, ctx.ranked[b].px);
            let d_px = (pb[0] - pa[0]).phypot(pb[1] - pa[1]);
            if d_px < MIN_SEED_PAIR_PX {
                continue;
            }
            let tol = 3.0 * (ctx.ranked[a].sigma + ctx.ranked[b].sigma) * as2rad(ctx.s_hi);
            let lo = d_px * as2rad(ctx.s_lo) - tol;
            let hi = d_px * as2rad(ctx.s_hi) + tol;
            let candidates = cat_pairs.between(lo, hi);
            let mean = d_px * as2rad(scale.arcsec_per_px);
            for &(_, ci, cj) in pairs_from_mean(&candidates, mean) {
                for (c1, c2) in [(ci, cj), (cj, ci)] {
                    for &parity in &parities {
                        if ctx.out_of_budget() {
                            return Ok(Some(Stop::Budget));
                        }
                        let Some(seed) = seed_wcs(
                            &seeds.stars,
                            c1 as usize,
                            c2 as usize,
                            pa,
                            pb,
                            parity,
                            ctx.crpix,
                        ) else {
                            continue;
                        };
                        if !ctx.within_priors(&seed) {
                            ctx.limit_seeds.set(ctx.limit_seeds.get() + 1);
                            continue;
                        }
                        ctx.tested += 1;
                        let anchor = [(pa[0] + pb[0]) / 2.0, (pa[1] + pb[1]) / 2.0];
                        if !ctx.prefilter(
                            &seed,
                            &[a, b],
                            anchor,
                            |q, r| seed_tree.any_within(q, r),
                            2,
                        ) {
                            continue;
                        }
                        if let Some(sol) = ctx.try_hypothesis(&set, seed, &[a, b])? {
                            return Ok(Some(Stop::Solved(sol)));
                        }
                    }
                }
            }
        }
    }
    Ok(None)
}

struct SeedStars {
    stars: Vec<Star>,
    vecs: Vec<[f64; 3]>,
}

impl SeedStars {
    fn brightest(ctx: &Ctx<'_>, centre: SkyPos, radius: f64, n: usize) -> Result<Self, SolveError> {
        let radius = radius.min(std::f64::consts::PI - 1e-9);
        let stars = ctx.catalog.cone_brightest(centre, radius, &ctx.query, n)?;
        let vecs = stars.iter().map(|s| s.pos.to_unit_vector().0).collect();
        Ok(Self { stars, vecs })
    }
}

const PAIR_BINS: usize = 1024;

struct PairTable<'s> {
    vecs: &'s [[f64; 3]],
    reach2: f64,
    pairs: Vec<(f64, u32, u32)>,
    start: Vec<u32>,
    ready: Vec<bool>,
}

impl<'s> PairTable<'s> {
    fn new(vecs: &'s [[f64; 3]], reach: f64, expired: impl Fn() -> bool) -> Option<Self> {
        if expired() {
            return None;
        }
        let reach2 = reach * reach;
        let mut table = Self {
            vecs,
            reach2,
            pairs: Vec::new(),
            start: vec![0; PAIR_BINS + 1],
            ready: vec![false; PAIR_BINS],
        };
        let mut found: Vec<(u16, u32, u32)> = Vec::new();
        let spread = |axis: usize| {
            let (lo, hi) = vecs
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), v| {
                    (lo.min(v[axis]), hi.max(v[axis]))
                });
            hi - lo
        };
        let axis = (0..3)
            .max_by(|&a, &b| spread(a).total_cmp(&spread(b)))
            .expect("three axes");
        let mut order: Vec<u32> = (0..vecs.len() as u32).collect();
        order.sort_by(|&a, &b| {
            vecs[a as usize][axis]
                .total_cmp(&vecs[b as usize][axis])
                .then(a.cmp(&b))
        });
        for (at, &i) in order.iter().enumerate() {
            if expired() {
                return None;
            }
            let p = &vecs[i as usize];
            for &j in &order[at + 1..] {
                let q = &vecs[j as usize];
                let along = q[axis] - p[axis];
                if along * along > reach2 {
                    break;
                }
                let d2: f64 = (0..3).map(|k| (q[k] - p[k]) * (q[k] - p[k])).sum();
                if d2 <= reach2 {
                    found.push((table.bin(d2) as u16, i.min(j), i.max(j)));
                }
            }
        }
        for (at, &(bin, ..)) in found.iter().enumerate() {
            if at % 16384 == 0 && expired() {
                return None;
            }
            table.start[bin as usize + 1] += 1;
        }
        for b in 0..PAIR_BINS {
            table.start[b + 1] += table.start[b];
        }
        let mut next = table.start.clone();
        table.pairs = vec![(f64::NAN, 0, 0); found.len()];
        for (n, (bin, i, j)) in found.into_iter().enumerate() {
            if n % 16384 == 0 && expired() {
                return None;
            }
            let at = &mut next[bin as usize];
            table.pairs[*at as usize] = (f64::NAN, i, j);
            *at += 1;
        }
        Some(table)
    }

    fn bin(&self, chord2: f64) -> usize {
        ((chord2 / self.reach2 * PAIR_BINS as f64) as usize).min(PAIR_BINS - 1)
    }

    fn between(&mut self, lo: f64, hi: f64) -> Vec<(f64, u32, u32)> {
        let order = |a: &(f64, u32, u32), b: &(f64, u32, u32)| {
            a.0.total_cmp(&b.0).then((a.1, a.2).cmp(&(b.1, b.2)))
        };
        let bin_of = |angle: f64| {
            let c = chord(angle.clamp(0.0, PI));
            self.bin(c * c)
        };
        let first = bin_of(lo).saturating_sub(1);
        let last = (bin_of(hi) + 1).min(PAIR_BINS - 1);
        let mut out = Vec::new();
        for b in first..=last {
            let bin = &mut self.pairs[self.start[b] as usize..self.start[b + 1] as usize];
            if !self.ready[b] {
                for pair in bin.iter_mut() {
                    pair.0 = angle(&self.vecs[pair.1 as usize], &self.vecs[pair.2 as usize]);
                }
                bin.sort_by(order);
                self.ready[b] = true;
            }
            out.extend_from_slice(bin);
        }
        out.sort_by(order);
        let start = out.partition_point(|c| c.0 < lo);
        let end = out.partition_point(|c| c.0 <= hi);
        out.truncate(end);
        out.drain(..start.min(end));
        out
    }
}

fn pairs_from_mean(pairs: &[(f64, u32, u32)], mean: f64) -> impl Iterator<Item = &(f64, u32, u32)> {
    let mut right = pairs.partition_point(|p| p.0 < mean);
    let mut left = right;
    let mut take_left =
        left > 0 && (right == pairs.len() || mean - pairs[left - 1].0 <= pairs[right].0 - mean);
    std::iter::from_fn(move || {
        let index = if left > 0 && (take_left || right == pairs.len()) {
            left -= 1;
            take_left = false;
            left
        } else if right < pairs.len() {
            let i = right;
            right += 1;
            take_left = true;
            i
        } else {
            return None;
        };
        Some(&pairs[index])
    })
}

/// One index in a pattern-hash stage, with what its lookups need.
struct HashTier<'i> {
    index: &'i Index,
    stars: fayde_index::StarTable<'i>,
    /// The index's field of view in radians.
    fov: f64,
    /// The pointing region widened by the index's field (see [`pattern_hash`]).
    lookup_region: Option<Region>,
}

impl HashTier<'_> {
    /// The unit vector of a matched star. Lookups return only patterns whose stars are in the
    /// table.
    fn star_vec(&self, s: u32) -> [f64; 3] {
        self.stars
            .vec(s as usize)
            .expect("a match names stars in the table")
    }
}

/// Looks up the shapes of four-source patterns in `indexes` and tests the hypotheses they give.
/// Each pattern of the frame is looked up in every index before the next pattern, so when the
/// scale is unknown, the index that fits the frame is reached from the brightest sources on.
/// The per-match test requires every star to lie within `r + half_diag_px() * implied` of the
/// pointing and rejects matches with `half_diag_px() * implied` above the index field, so a
/// lookup region of `r` plus the index field holds every match the test keeps.
fn pattern_hash(
    ctx: &mut Ctx<'_>,
    indexes: &[&Index],
    region: Option<(SkyPos, f64)>,
) -> Result<Option<Stop>, SolveError> {
    ctx.method = SolveMethod::PatternHash;
    if let [only] = indexes {
        ctx.index_hash = Some(only.content_hash());
    }
    let as2rad = |a: f64| (a / 3600.0).to_radians();
    let shared = if ctx.outside_pointing {
        None
    } else {
        ctx.prior_cone()
    };
    let region = region.map(|(c, r)| (c.to_unit_vector().0, r));
    let tiers: Vec<HashTier<'_>> = indexes
        .iter()
        .map(|&index| {
            let fov = index.meta().params.fov_deg.to_radians();
            HashTier {
                index,
                stars: index.stars(),
                fov,
                lookup_region: region.map(|(c, r)| Region::new(UnitVector(c), r + fov)),
            }
        })
        .collect();
    let m = ctx.req.policy.pattern_sources.max(4).min(ctx.ranked.len());
    let mut cones: std::collections::HashMap<(u64, i32), std::rc::Rc<RefSet<'_>>> =
        std::collections::HashMap::new();
    for n in 4..=m {
        let last = n - 1;
        for i in 0..last {
            for j in i + 1..last {
                for k in j + 1..last {
                    if ctx.out_of_budget() {
                        return Ok(Some(Stop::Budget));
                    }
                    let ids = [i, j, k, last];
                    if ids.iter().any(|&q| ctx.ranked[q].truncated) {
                        continue;
                    }
                    let pts = ids.map(|q| ctx.ranked[q].px);
                    let (shape, _) = image_shape(&pts);
                    if shape.ratios[0] * shape.largest < MIN_PATTERN_EDGE_PX {
                        continue;
                    }
                    let sig = ids.iter().map(|&q| ctx.ranked[q].sigma).fold(0.0, f64::max);
                    let tol = (8.5 * sig / shape.largest).clamp(0.002, 0.02);
                    let range = ctx.s_hi.is_finite().then(|| {
                        (
                            shape.largest * as2rad(ctx.s_lo),
                            shape.largest * as2rad(ctx.s_hi),
                        )
                    });
                    for tier in &tiers {
                        if range.is_some_and(|(lo, _)| lo > tier.fov) {
                            continue;
                        }
                        let Some(matches) = tier.index.lookup_in(
                            &shape,
                            tol,
                            range,
                            tier.lookup_region.as_ref(),
                            || ctx.past_deadline(),
                        ) else {
                            return Ok(Some(Stop::Budget));
                        };
                        let star_vec = |s: u32| tier.star_vec(s);
                        for found in matches {
                            if ctx.out_of_budget() {
                                return Ok(Some(Stop::Budget));
                            }
                            let implied = found.largest / shape.largest;
                            if implied.is_nan()
                                || implied <= 0.0
                                || ctx.half_diag_px() * implied > tier.fov
                            {
                                continue;
                            }
                            if let Some((c, r)) = region {
                                let reach = r + ctx.half_diag_px() * implied;
                                if found.stars.iter().any(|&s| angle(&star_vec(s), &c) > reach) {
                                    continue;
                                }
                            }
                            let skies = found.stars.map(|s| UnitVector(star_vec(s)).to_sky());
                            for (_, seed) in pattern_seeds(&pts, &skies, tol, sig, ctx.crpix) {
                                if ctx.out_of_budget() {
                                    return Ok(Some(Stop::Budget));
                                }
                                if !ctx.within_priors(&seed) {
                                    ctx.limit_seeds.set(ctx.limit_seeds.get() + 1);
                                    continue;
                                }
                                let index_tree = tier.index.star_tree();
                                if ctx.past_deadline() {
                                    return Ok(Some(Stop::Budget));
                                }
                                ctx.tested += 1;
                                let used: Vec<usize> = ids.to_vec();
                                let anchor = [
                                    pts.iter().map(|p| p[0]).sum::<f64>() / 4.0,
                                    pts.iter().map(|p| p[1]).sum::<f64>() / 4.0,
                                ];
                                if !ctx.prefilter(
                                    &seed,
                                    &used,
                                    anchor,
                                    |q, r| index_tree.any_within(q, r),
                                    1,
                                ) {
                                    continue;
                                }
                                let local: std::rc::Rc<RefSet<'_>>;
                                let set = match &shared {
                                    Some(s) => s,
                                    None => {
                                        let field_r =
                                            ctx.half_diag_px() * as2rad(seed.pixel_scale_arcsec());
                                        let bucket =
                                            (field_r.pln() / std::f64::consts::SQRT_2.pln()).ceil()
                                                as i32;
                                        let r_bucket = std::f64::consts::SQRT_2.ppowi(bucket);
                                        let hp = fayde_index::healpix::Healpix::for_pixel_side(
                                            r_bucket / 4.0,
                                        );
                                        let cell = hp.pixel(seed.crval().to_unit_vector());
                                        local = match cones.get(&(cell, bucket)) {
                                            Some(c) => c.clone(),
                                            None => {
                                                let centre = hp.centre(cell).to_sky();
                                                let r = r_bucket * 1.05 + hp.pixel_side() * 0.75;
                                                let c = match RefSet::from_cone(
                                                    ctx.catalog,
                                                    centre,
                                                    r,
                                                    &ctx.query,
                                                ) {
                                                    Ok(set) => std::rc::Rc::new(set),
                                                    Err(SolveError::Catalog(
                                                        fayde_catalog::CatalogError::InvalidQuery(
                                                            _,
                                                        ),
                                                    )) => continue,
                                                    Err(e) => return Err(e),
                                                };
                                                cones.insert((cell, bucket), c.clone());
                                                c
                                            }
                                        };
                                        &local
                                    }
                                };
                                ctx.index_hash = Some(tier.index.content_hash());
                                if let Some(sol) = ctx.try_hypothesis(set, seed, &ids)? {
                                    return Ok(Some(Stop::Solved(sol)));
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    Ok(None)
}

fn seed_wcs(
    stars: &[Star],
    c1: usize,
    c2: usize,
    pa: [f64; 2],
    pb: [f64; 2],
    parity: Parity,
    crpix: PixelPos,
) -> Option<TanWcs> {
    similarity_seed(&[(pa, stars[c1].pos), (pb, stars[c2].pos)], parity, crpix)
        .map(|(seed, _)| seed)
}

fn similarity_seed(
    pairs: &[([f64; 2], SkyPos)],
    parity: Parity,
    crpix: PixelPos,
) -> Option<(TanWcs, f64)> {
    let mut tangent = UnitVector::normalize(pairs.iter().fold([0.0; 3], |mut sum, (_, sky)| {
        let v = sky.to_unit_vector().0;
        for k in 0..3 {
            sum[k] += v[k];
        }
        sum
    }))?
    .to_sky();
    let flip = if matches!(parity, Parity::Negative) {
        -1.0
    } else {
        1.0
    };
    let n = pairs.len() as f64;
    for pass in 0..SIMILARITY_TANGENT_PASSES {
        let projected: Vec<_> = pairs
            .iter()
            .map(|(p, sky)| {
                gnomonic(tangent, *sky)
                    .map(|(x, y)| ([p[0] - crpix.x, flip * (p[1] - crpix.y)], [x, y]))
            })
            .collect::<Option<_>>()?;
        let mut mp = [0.0; 2];
        let mut mc = [0.0; 2];
        for (p, c) in &projected {
            for k in 0..2 {
                mp[k] += p[k] / n;
                mc[k] += c[k] / n;
            }
        }
        let (mut den, mut ar, mut ai) = (0.0, 0.0, 0.0);
        for (p, c) in &projected {
            let (px, py) = (p[0] - mp[0], p[1] - mp[1]);
            let (cx, cy) = (c[0] - mc[0], c[1] - mc[1]);
            den += px * px + py * py;
            ar += cx * px + cy * py;
            ai += cy * px - cx * py;
        }
        if den <= 0.0 {
            return None;
        }
        ar /= den;
        ai /= den;
        let scale2 = ar * ar + ai * ai;
        if scale2 <= 0.0 {
            return None;
        }
        let bx = mc[0] - (ar * mp[0] - ai * mp[1]);
        let by = mc[1] - (ai * mp[0] + ar * mp[1]);
        let crval = gnomonic_inverse(tangent, bx, by);
        if bx.phypot(by) > 1e-10 && pass + 1 < SIMILARITY_TANGENT_PASSES {
            tangent = crval;
            continue;
        }
        let ss: f64 = projected
            .iter()
            .map(|(p, c)| {
                (c[0] - (ar * p[0] - ai * p[1] + bx)).ppowi(2)
                    + (c[1] - (ai * p[0] + ar * p[1] + by)).ppowi(2)
            })
            .sum();
        let cd = [[ar, -flip * ai], [ai, flip * ar]];
        let wcs = TanWcs::new(crval, crpix, cd.map(|r| r.map(f64::to_degrees))).ok()?;
        return Some((wcs, (ss / (n * scale2)).sqrt()));
    }
    None
}

fn pattern_seeds(
    pts: &[[f64; 2]; 4],
    skies: &[SkyPos; 4],
    tolerance: f64,
    sigma: f64,
    crpix: PixelPos,
) -> Vec<(f64, TanWcs)> {
    let mut image_edges = [[0.0f64; 4]; 4];
    let mut cat_edges = [[0.0f64; 4]; 4];
    let (mut image_max, mut cat_max) = (0.0f64, 0.0f64);
    for i in 0..4 {
        for j in i + 1..4 {
            let dp = (pts[i][0] - pts[j][0]).phypot(pts[i][1] - pts[j][1]);
            let dc = skies[i].separation(skies[j]);
            image_edges[i][j] = dp;
            image_edges[j][i] = dp;
            cat_edges[i][j] = dc;
            cat_edges[j][i] = dc;
            image_max = image_max.max(dp);
            cat_max = cat_max.max(dc);
        }
    }
    if image_max <= 0.0 || cat_max <= 0.0 {
        return Vec::new();
    }
    let mut seeds = Vec::new();
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                if a == b || a == c || b == c {
                    continue;
                }
                let order = [a, b, c, 6 - a - b - c];
                if (0..4).any(|i| {
                    (i + 1..4).any(|j| {
                        (image_edges[order[i]][order[j]] / image_max - cat_edges[i][j] / cat_max)
                            .abs()
                            > tolerance
                    })
                }) {
                    continue;
                }
                let pairs = std::array::from_fn::<_, 4, _>(|i| (pts[order[i]], skies[i]));
                for parity in [Parity::Negative, Parity::Positive] {
                    if let Some((seed, rms)) = similarity_seed(&pairs, parity, crpix) {
                        if rms <= 3.0 * sigma {
                            seeds.push((rms, seed));
                        }
                    }
                }
            }
        }
    }
    seeds.sort_by(|a, b| a.0.total_cmp(&b.0));
    seeds
}

#[cfg(test)]
mod tests;
