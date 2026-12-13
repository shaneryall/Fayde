use std::{
    error::Error,
    fmt,
    time::{Duration, Instant},
};

use fayde_detect::{FrameMode, GuidedFilter};
use fayde_fits::{header_priors, Image};
use fayde_solve::{solve_auto_after, Outcome};
use serde_json::{json, Value};

use crate::{
    build_request, detect_image, use_trail, Built, DetectOptions, Operation, Report,
    RequestOptions, Solver,
};

#[derive(Debug)]
pub enum ImageRequestError {
    Detect(String),
    Request(String),
}

impl fmt::Display for ImageRequestError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Detect(message) | Self::Request(message) => f.write_str(message),
        }
    }
}

impl Error for ImageRequestError {}

pub struct PreparedImage {
    image: Image,
    request: RequestOptions,
    detect: DetectOptions,
    first: ImageAttempt,
}

struct ImageAttempt {
    trail: Option<fayde_detect::FrameTrail>,
    saturation: Option<f64>,
    centers: Option<Vec<[f64; 2]>>,
    guided: bool,
    built: Built,
    mode: FrameMode,
    wider_fwhm: Option<f64>,
    detection: Value,
}

enum Retry {
    Points,
    Wider(f64),
    Clip,
    Guided(fayde_solve::Trail, GuidedFilter),
}

impl PreparedImage {
    pub fn new(
        image: Image,
        mut request: RequestOptions,
        mut detect: DetectOptions,
    ) -> Result<Self, ImageRequestError> {
        detect.epoch = detect.epoch.or(request.epoch).or_else(|| {
            request
                .header
                .as_ref()
                .and_then(|h| header_priors(h).epoch)
                .map(|(e, _)| e.year())
        });
        if request.header.is_none() {
            request.header = Some(image.header.clone());
        }
        let first =
            ImageAttempt::new(&image, &request, &detect, None, None)?.expect("unlimited detection");
        Ok(Self {
            image,
            request,
            detect,
            first,
        })
    }

    pub fn warnings(&self) -> &[String] {
        &self.first.built.warnings
    }

    pub fn run(
        self,
        solver: &Solver,
        operation: &Operation,
    ) -> Result<(Built, Report), ImageRequestError> {
        let mut first = self.first;
        if !matches!(operation, Operation::Solve) {
            let report = solver.run(&first.built, operation);
            return Ok(first.with_report(report));
        }
        let automatic = self.detect.fwhm.is_none() && !self.detect.points_only;
        let fallback = if FrameMode::POINT_RETRY_MODES.contains(&first.mode) {
            Some(Retry::Points)
        } else {
            first.wider_fwhm.filter(|_| automatic).map(Retry::Wider)
        };
        let started = Instant::now();
        let deadline = self
            .request
            .deadline
            .and_then(|limit| started.checked_add(limit));
        let remaining = || deadline.map(|end| end.saturating_duration_since(Instant::now()));
        let mut outcome = first.solve(solver, 0);
        let first_stages = match &outcome {
            Ok(Outcome::Abstained { search, .. }) => search.len(),
            _ => 0,
        };
        let mut notes = serde_json::Map::new();
        let mut image = self.image;
        // Use only the supplied geometry. The first detection may have measured a different trail.
        let guided = self
            .request
            .trail_length
            .zip(self.request.trail_angle)
            .filter(|_| {
                automatic
                    && self.detect.charge_transfer.is_none()
                    && self.detect.periodic_pattern.is_none()
            })
            .map(|(length_px, angle)| fayde_solve::Trail {
                length_px,
                angle: angle.to_radians(),
            });
        for pass in [
            fallback,
            automatic.then_some(Retry::Clip),
            guided.map(|t| Retry::Guided(t, GuidedFilter::Clip)),
            guided.map(|t| Retry::Guided(t, GuidedFilter::Mask)),
        ]
        .into_iter()
        .flatten()
        {
            let Ok(Outcome::Abstained {
                hypotheses_tested,
                search,
                best_log_odds,
                reason,
            }) = &mut outcome
            else {
                break;
            };
            if *hypotheses_tested >= first.built.request.policy.max_hypotheses
                || remaining() == Some(Duration::ZERO)
            {
                break;
            }
            let mut options = self.detect;
            let mut original = None;
            let detecting = Instant::now();
            let mut timed_out = |label: &str| {
                let stage = format!("{label} retry: detection");
                *reason = format!("deadline reached during {stage}, {:.2} s after the start, {} hypotheses tested", started.elapsed().as_secs_f64(), hypotheses_tested);
                search.push(fayde_solve::StageTrace {
                    stage,
                    hypotheses: 0,
                    seconds: detecting.elapsed().as_secs_f64(),
                    outcome: "deadline",
                });
            };
            let (field, label, mut note) = match pass {
                Retry::Guided(trail, filter) => {
                    let (field, label) = match filter {
                        GuidedFilter::Clip => ("retried_with_trail_prior", "guided trail"),
                        GuidedFilter::Mask => ("retried_with_masked_trails", "masked trail"),
                    };
                    (
                        field,
                        label,
                        json!({
                            "length_px": trail.length_px,
                            "angle_deg": trail.angle.to_degrees(),
                            "first_census": first.detection["census"],
                        }),
                    )
                }
                Retry::Clip => {
                    let filtered = fayde_detect::suppress_trail_clutter(
                        &image.data,
                        image.width,
                        image.height,
                    );
                    if remaining() == Some(Duration::ZERO) {
                        timed_out("clipping");
                        break;
                    }
                    let Some(filtered) = filtered else {
                        continue;
                    };
                    original = Some(std::mem::replace(&mut image.data, filtered.pixels));
                    (
                        "retried_after_clipping",
                        "clipping",
                        json!({
                            "angle_deg": filtered.angle.to_degrees(),
                            "clipped_pixels": filtered.clipped,
                            "first_census": first.detection["census"],
                        }),
                    )
                }
                Retry::Wider(fwhm) => {
                    options.fwhm = Some(fwhm);
                    (
                        "retried_with_wider_filter",
                        "wider filter",
                        json!({
                            "fwhm_px": fwhm,
                            "first_fwhm_px": first.detection["fwhm_px"],
                            "first_census": first.detection["census"],
                        }),
                    )
                }
                Retry::Points => {
                    options.points_only = true;
                    (
                        "retried_as_points",
                        "point",
                        json!({
                            "trails_census": first.detection["census"],
                        }),
                    )
                }
            };
            let attempt = if let Retry::Guided(trail, filter) = pass {
                ImageAttempt::guided(&image, &self.request, &options, trail, filter, deadline)?
            } else {
                ImageAttempt::new(
                    &image,
                    &self.request,
                    &options,
                    original.as_deref(),
                    deadline,
                )?
            };
            if let Some(raw) = original {
                image.data = raw;
            }
            let budget = remaining();
            if budget == Some(Duration::ZERO) {
                timed_out(label);
                break;
            }
            let Some(mut next) = attempt else {
                continue;
            };
            if matches!(pass, Retry::Guided(..)) {
                note["count"] = json!(next.built.request.sources.len());
                if let Some(masked) = next.detection.get("masked_pixels") {
                    note["masked_pixels"] = masked.clone();
                }
            }
            next.built.request.policy.deadline = budget;
            let retry = next.solve(solver, *hypotheses_tested);
            note["solved"] = json!(matches!(retry, Ok(Outcome::Solved(_))));
            notes.insert(field.into(), note);
            let result = match retry {
                Ok(Outcome::Solved(mut solution)) => {
                    for stage in search.iter_mut().take(first_stages) {
                        stage.stage = format!("{} detection: {}", first.mode.name(), stage.stage);
                    }
                    search.append(&mut solution.search);
                    solution.search = std::mem::take(search);
                    solution.elapsed = started.elapsed();
                    Ok(Outcome::Solved(solution))
                }
                Ok(Outcome::Abstained {
                    hypotheses_tested: total,
                    search: stages,
                    best_log_odds: best,
                    reason: retry_reason,
                }) => {
                    // A retry may be the first detection with enough sources to search.
                    // A later empty detection must not hide why that search stopped.
                    if !stages.is_empty() {
                        *reason = format!("{retry_reason} ({label} retry)");
                    }
                    *hypotheses_tested = total;
                    *best_log_odds = best
                        .into_iter()
                        .chain(*best_log_odds)
                        .max_by(f64::total_cmp);
                    search.extend(stages.into_iter().map(|mut stage| {
                        stage.stage = format!("{label} retry: {}", stage.stage);
                        stage
                    }));
                    continue;
                }
                Err(error) => {
                    notes[field]["first_search"] = crate::trace_json(search);
                    notes[field]["first_hypotheses_tested"] = json!(*hypotheses_tested);
                    Err(error)
                }
            };
            let trail = next.trail;
            let saturation = next.saturation;
            let (built, mut report) = next.solve_report(solver, result, notes);
            if let (Retry::Clip, Some(t)) = (pass, trail) {
                add_photometry(&mut report, &built, &image.data, t, saturation, deadline);
            }
            return Ok((built, report));
        }
        Ok(first.solve_report(solver, outcome, notes))
    }
}

fn add_photometry(
    report: &mut Report,
    built: &Built,
    data: &[f32],
    t: fayde_detect::FrameTrail,
    saturation: Option<f64>,
    deadline: Option<Instant>,
) {
    let Some(solution) = report.solution.as_ref() else {
        return;
    };
    let Some(pairs) = report.json["pairs"].as_array_mut() else {
        return;
    };
    let frame = built.request.frame;
    let mut lengths = Vec::new();
    for (pair, m) in pairs.iter_mut().zip(&solution.matches).take(512) {
        if deadline.is_some_and(|end| Instant::now() >= end) {
            break;
        }
        let source = &built.request.sources[m.source];
        if source.truncated || m.inlier_prob <= 0.5 {
            continue;
        }
        if let Some(p) = t.original_photometry(
            data,
            (frame.width as usize, frame.height as usize),
            (source.x, source.y),
            saturation,
        ) {
            pair["original_trail"] = json!({"length_px": p.length_px, "flux": p.flux});
            lengths.push(p.length_px);
        }
    }
    if lengths.len() >= 3 {
        lengths.sort_unstable_by(f64::total_cmp);
        let n = lengths.len();
        report.json["detection"]["original_trail"] = json!({
            "length_px": (lengths[(n-1)/2]+lengths[n/2])*0.5,
            "measured": n,
        });
    }
}

impl ImageAttempt {
    fn guided(
        image: &Image,
        request: &RequestOptions,
        detect: &DetectOptions,
        trail: fayde_solve::Trail,
        filter: GuidedFilter,
        deadline: Option<Instant>,
    ) -> Result<Option<Self>, ImageRequestError> {
        let start = Instant::now();
        let threshold = detect.threshold.unwrap_or(4.);
        let Some((mut peaks, masked)) = fayde_detect::filter_guided_trails(
            &image.data,
            [image.width, image.height],
            trail.length_px,
            trail.angle,
            threshold,
            filter,
            deadline,
        ) else {
            return Ok(None);
        };
        if let Some(limit) = detect.max_sources.filter(|n| *n != 0) {
            peaks.centers.truncate(limit);
        }
        if peaks.centers.len() < 4 {
            return Ok(None);
        }
        let sources = peaks
            .centers
            .into_iter()
            .map(|[x, y]| fayde_solve::Source::at(x, y))
            .collect();
        let mut opts = request.clone();
        // Keep the tighter initial tolerance after removing bright hits. The fit
        // can estimate the scatter because these are defaults, not measured errors.
        opts.pixel_error.get_or_insert(match filter {
            GuidedFilter::Clip => 2.,
            GuidedFilter::Mask => 1.,
        });
        let built = build_request(
            sources,
            (image.width.try_into().ok(), image.height.try_into().ok()),
            &opts,
        )
        .map_err(ImageRequestError::Request)?;
        let mut detection = json!({
            "image": {"width": image.width, "height": image.height, "hdu": image.hdu},
            "count": built.request.sources.len(), "mode":"trails",
            "trail": {"length_px":trail.length_px, "angle_deg":trail.angle.to_degrees(), "fitted":0, "origin":"supplied"},
            "threshold_sigma":threshold,"background":peaks.background,"noise":peaks.noise,
            "seconds": start.elapsed().as_secs_f64(),
        });
        if masked > 0 {
            detection["masked_pixels"] = json!(masked);
        }
        Ok(Some(Self {
            built,
            detection,
            mode: FrameMode::Trails,
            wider_fwhm: None,
            trail: None,
            saturation: None,
            centers: None,
            guided: true,
        }))
    }

    fn solve(&mut self, solver: &Solver, tested: u64) -> Result<Outcome, fayde_solve::SolveError> {
        let catalog = solver.catalog_for(&self.built);
        let req = &mut self.built.request;
        if self.guided {
            let (outcome, count) = fayde_solve::solve_auto_after_with_ranked_refit(
                req,
                &*catalog,
                &solver.indexes,
                tested,
            )?;
            if let Some(count) = count {
                self.detection["fit_source_limit"] = json!(count);
            }
            return Ok(outcome);
        }
        let Some(positions) = self.centers.take() else {
            return solve_auto_after(req, &*catalog, &solver.indexes, tested);
        };
        let (outcome, used) = fayde_solve::solve_auto_after_with_centers(
            req,
            &*catalog,
            &solver.indexes,
            tested,
            &positions,
        )?;
        if used {
            let mut count = 0;
            for (source, [x, y]) in req.sources.iter_mut().zip(positions) {
                if (source.x, source.y) != (x, y) {
                    (source.x, source.y) = (x, y);
                    count += 1;
                }
            }
            self.detection["recentered_trails"] = json!(count);
        }
        Ok(outcome)
    }

    fn solve_report(
        self,
        solver: &Solver,
        outcome: Result<Outcome, fayde_solve::SolveError>,
        notes: serde_json::Map<String, Value>,
    ) -> (Built, Report) {
        let mut report = solver.outcome(
            &*solver.catalog_for(&self.built),
            outcome,
            &self.built,
            true,
        );
        for (field, note) in notes {
            report.json[field] = note;
        }
        self.with_report(report)
    }

    fn with_report(self, mut report: Report) -> (Built, Report) {
        report.json["detection"] = self.detection;
        (self.built, report)
    }

    fn new(
        image: &Image,
        request: &RequestOptions,
        detect: &DetectOptions,
        original: Option<&[f32]>,
        deadline: Option<Instant>,
    ) -> Result<Option<Self>, ImageRequestError> {
        let Some(detection) = detect_image(
            image,
            detect,
            crate::DetectionReport::Summary,
            original,
            deadline,
        )
        .map_err(ImageRequestError::Detect)?
        else {
            return Ok(None);
        };
        let mut opts = request.clone();
        use_trail(
            &mut opts,
            detection.trail.map(|t| (t.length, t.angle.to_degrees())),
        );
        let size = (
            u32::try_from(image.width).ok(),
            u32::try_from(image.height).ok(),
        );
        let built =
            build_request(detection.sources, size, &opts).map_err(ImageRequestError::Request)?;
        Ok(Some(Self {
            trail: detection.trail.filter(|_| {
                detection.mode == FrameMode::Trails && detect.charge_transfer.is_none()
            }),
            saturation: detection.saturation,
            centers: detection.centers,
            guided: false,
            built,
            mode: detection.mode,
            wider_fwhm: detection.wider_fwhm,
            detection: detection.report,
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fayde_detect::synth::{Scene, Star};

    #[test]
    fn point_retry_catalogue_failure_reaches_the_report() {
        let dir = std::env::temp_dir().join(format!("fayde-retry-error-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("z001"), []).unwrap();
        let solver = Solver::open(dir.to_str().unwrap(), &[]).unwrap();
        let mut scene = Scene::new(128, 128);
        for (x, y) in [
            (16., 25.),
            (90., 40.),
            (55., 70.),
            (32., 108.),
            (100., 104.),
        ] {
            scene.stars.push(Star { x, y, flux: 20000. });
        }
        let image = Image {
            width: 128,
            height: 128,
            header: Default::default(),
            data: scene.render(42),
            hdu: 0,
        };
        let request = RequestOptions {
            ra: Some(150.),
            dec: Some(2.),
            scale: Some(2.),
            radius: Some(0.1),
            ..Default::default()
        };
        let mut prep = PreparedImage::new(image, request, DetectOptions::default()).unwrap();
        assert!(prep.first.built.request.sources.len() >= 4);
        prep.first.mode = FrameMode::Trails;
        prep.first.built.request.sources.truncate(3);
        let (_, report) = prep.run(&solver, &Operation::Solve).unwrap();
        assert!(report.error, "{}", report.json);
        assert!(report.json["reason"].as_str().unwrap().contains("zone"));
        assert_eq!(report.json["detection"]["mode"], "points");
        assert_eq!(
            report.json["retried_as_points"]["first_hypotheses_tested"],
            0
        );
        std::fs::remove_dir_all(dir).unwrap();
    }
}
