//! Suppress isolated bright hits before measuring the width and direction of trailed stars.
//! The filter and the original-pixel measurements are Fayde's choices. A median across
//! slices limits the influence of isolated hits on the flux estimate. See docs/references.md.

use fayde_core::Portable;

use crate::{filter, mesh::Mesh, peaks, stats::median_sigma, trail::aimed_box};

const BINS: usize = 36;
const REACH: usize = 12;
const MIN_LINES: usize = 5;
const MAX_CENTERS: usize = 16_384;

pub struct FilteredTrails {
    pub pixels: Vec<f32>,
    /// Direction of the supporting lines, in radians from +x toward +y, modulo π.
    pub angle: f64,
    pub clipped: usize,
}

fn angle(bin: usize) -> f64 {
    bin as f64 * std::f64::consts::PI / BINS as f64
}

fn steps(bin: usize) -> [(isize, isize); 4] {
    let (s, c) = angle(bin).psin_cos();
    [3., 6., 9., 12.].map(|d| ((d * c).round() as isize, (d * s).round() as isize))
}

fn direction(data: &[f32], w: usize, h: usize, high: f32) -> Option<usize> {
    let bright = (REACH..h - REACH).flat_map(|y| {
        let start = y * w;
        (start + REACH..start + w - REACH).filter(|&i| data[i] > high && data[i].is_finite())
    });
    let stride = bright.clone().count().div_ceil(MAX_CENTERS).max(1);
    let centers: Vec<_> = bright.step_by(stride).collect();
    // The margin around each center keeps both samples inside the image.
    let offsets = |bin| steps(bin).map(|(dx, dy)| dy * w as isize + dx);
    let aligned = |i: usize, steps: [isize; 4]| {
        steps.into_iter().all(|d| {
            let a = data[i.wrapping_add_signed(d)];
            let b = data[i.wrapping_add_signed(-d)];
            a.is_finite() && b.is_finite() && a > high && b > high
        })
    };
    let mut votes = [0; BINS];
    for (bin, count) in votes.iter_mut().enumerate() {
        let steps = offsets(bin);
        *count = centers.iter().filter(|&&i| aligned(i, steps)).count();
    }
    let best = (0..BINS).max_by_key(|&i| votes[i])?;
    // Nearby directions share pixels. Reject a competing direction at least 20° away.
    let other = (0..BINS)
        .filter(|&i| (4..=BINS - 4).contains(&i.abs_diff(best)))
        .map(|i| votes[i])
        .max()?;
    if votes[best] < 3 * MIN_LINES || votes[best] * 2 < 3 * other {
        return None;
    }
    // One long streak casts many votes. Count distinct lines across the field.
    let steps = offsets(best);
    let (s, c) = angle(best).psin_cos();
    let mut across: Vec<_> = centers
        .into_iter()
        .filter(|&i| aligned(i, steps))
        .map(|i| c * (i / w) as f64 - s * (i % w) as f64)
        .collect();
    across.sort_unstable_by(f64::total_cmp);
    across.dedup_by(|a, b| (*a - *b).abs() < REACH as f64);
    (across.len() >= MIN_LINES).then_some(best)
}

fn sky_sample(data: &[f32], w: usize, h: usize) -> Option<Vec<f32>> {
    if w.checked_mul(h)? != data.len() || w <= 2 * REACH || h <= 2 * REACH {
        return None;
    }
    let sample = data
        .chunks_exact(w)
        .step_by(h.div_ceil(256))
        .flat_map(|row| row.iter().step_by(w.div_ceil(256)))
        .copied()
        .filter(|v| v.is_finite())
        .collect();
    Some(sample)
}

fn background_noise(data: &[f32], w: usize, h: usize) -> Option<(f32, f32)> {
    let (sky, noise) = median_sigma(&mut sky_sample(data, w, h)?)?;
    (noise.is_finite() && noise > 0.0).then_some((sky, noise))
}

/// Limits bright peaks on a copy of a row-major image for another star detection.
/// At least five separated lines must support one direction, and the filter must reduce
/// at least 0.5% of the pixels. An invalid shape or a flat background gives `None`.
/// Clipping can shorten trails and reduce their flux. Use the original pixels for photometry.
pub fn suppress_trail_clutter(data: &[f32], w: usize, h: usize) -> Option<FilteredTrails> {
    let (sky, noise) = background_noise(data, w, h)?;
    let bin = direction(data, w, h, sky + 4.0 * noise)?;
    let [a, b, c, _] = steps(bin);
    let opposite = |(x, y): (isize, isize)| (-x, -y);
    let samples = [a, opposite(a), b, opposite(b), c, opposite(c)];
    let mut pixels = data.to_vec();
    let mut clipped = 0;
    for y in 0..h {
        for x in 0..w {
            let i = y * w + x;
            if !data[i].is_finite() || data[i] <= sky + 3.0 * noise {
                continue;
            }
            // Use the second lowest of six samples along the line. A single dark pixel
            // cannot erase a trail, and a few nearby hits cannot raise the limit.
            let mut along = samples.map(|(dx, dy)| {
                let xx = x.saturating_add_signed(dx).min(w - 1);
                let yy = y.saturating_add_signed(dy).min(h - 1);
                data[yy * w + xx]
            });
            if along.iter().any(|v| !v.is_finite()) {
                continue;
            }
            along.sort_unstable_by(f32::total_cmp);
            let limit = sky + noise + 1.2 * (along[1] - sky).max(0.0);
            if data[i] > limit {
                pixels[i] = limit;
                clipped += 1;
            }
        }
    }
    // Require at least 0.5% affected pixels. A Gaussian sky alone puts about 0.135%
    // of its pixels above the 3σ threshold.
    (clipped >= data.len().div_ceil(200)).then_some(FilteredTrails {
        pixels,
        angle: angle(bin),
        clipped,
    })
}

/// Candidate centers in decreasing order of response to a supplied trail shape.
pub struct GuidedTrails {
    pub centers: Vec<[f64; 2]>,
    pub background: f32,
    pub noise: f32,
}

/// Finds up to 100 zero-based centers using a supplied length in pixels and an angle in
/// radians from +x toward +y. The threshold is in units of the filtered background noise.
/// Invalid images, a constant sample, an expired deadline or a length outside 16 to 160
/// pixels give `None`. If the median absolute deviation is zero, the filter scales pixels
/// by the median nonzero absolute deviation and reports zero sky noise.
pub fn guided_trails(
    data: &[f32],
    w: usize,
    h: usize,
    length: f64,
    angle: f64,
    threshold: f64,
    deadline: Option<std::time::Instant>,
) -> Option<GuidedTrails> {
    filter_guided_trails(
        data,
        [w, h],
        length,
        angle,
        threshold,
        GuidedFilter::Clip,
        deadline,
    )
    .map(|(peaks, _)| peaks)
}

/// How to limit bright pixels before summing along a supplied trail.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GuidedFilter {
    /// Limit each pixel's contribution as in [`guided_trails`].
    Clip,
    /// Replace pixels more than six noise units above the sky with the sky level.
    /// Skip the search if fewer than 1% of pixels qualify.
    Mask,
}

/// Like [`guided_trails`], with a choice of filter and dimensions given as `[width, height]`.
/// Returns the peaks and the number of pixels masked in the filter. The input stays intact.
pub fn filter_guided_trails(
    data: &[f32],
    [w, h]: [usize; 2],
    length: f64,
    angle: f64,
    threshold: f64,
    filter: GuidedFilter,
    deadline: Option<std::time::Instant>,
) -> Option<(GuidedTrails, usize)> {
    let mask_hits = filter == GuidedFilter::Mask;
    let expired = || deadline.is_some_and(|end| std::time::Instant::now() >= end);
    if !(16. ..=160.).contains(&length)
        || !angle.is_finite()
        || !threshold.is_finite()
        || threshold < crate::MIN_THRESHOLD
    {
        return None;
    }
    if expired() {
        return None;
    }
    let mut sample = sky_sample(data, w, h)?;
    let (background, noise) = median_sigma(&mut sample)?;
    let scale = if noise == 0. {
        // A clipped sky can occupy most of the image. median_sigma leaves absolute
        // deviations in the sample. Use the nonzero ones only for scaling the filter.
        sample.retain(|v| *v > 0.);
        if sample.is_empty() {
            return None;
        }
        let mid = sample.len() / 2;
        *sample.select_nth_unstable_by(mid, f32::total_cmp).1
    } else {
        noise
    };
    if !scale.is_finite() {
        return None;
    }
    let (s, c) = angle.psin_cos();
    let mx = 0.5 * length * c.abs() + 2.;
    let my = 0.5 * length * s.abs() + 2.;
    if 2. * mx >= w as f64 || 2. * my >= h as f64 {
        return None;
    }
    let mut masked = 0;
    // A single hit can outshine a whole trail. Bound each pixel before summing along it.
    let normalized: Vec<_> = data
        .iter()
        .map(|&v| {
            if !v.is_finite() {
                return 0.;
            }
            let value = (v - background) / scale;
            if mask_hits && value > 6. {
                masked += 1;
                return 0.;
            }
            value.clamp(-1., 2.)
        })
        .collect();
    if (mask_hits && masked < data.len().div_ceil(100)) || expired() {
        return None;
    }
    let mut smoothed = Vec::new();
    filter::smooth(
        &normalized,
        w,
        h,
        &filter::Kernel::gaussian(if mask_hits { 1. } else { 0.6 }),
        &mut Vec::new(),
        &mut smoothed,
    );
    drop(normalized);
    if expired() {
        return None;
    }
    let response = aimed_box(&smoothed, w, h, angle, length);
    drop(smoothed);
    if expired() {
        return None;
    }
    let mesh = Mesh::build(&response, w, h, 128, 12, None);
    let mut candidates: Vec<_> = peaks::find(&response, w, h, &mesh, threshold as f32, None)
        .into_iter()
        .filter(|&(x, y)| {
            x as f64 > mx
                && (w - 1 - x) as f64 > mx
                && y as f64 > my
                && (h - 1 - y) as f64 > my
                && data[y * w + x].is_finite()
        })
        .map(|(x, y)| {
            let (bg, n) = mesh.at_px(x, y);
            peaks::measure(&response, w, x, y, bg.into(), n.into())
        })
        .collect();
    if expired() {
        return None;
    }
    let order = |a: &peaks::Peak, b: &peaks::Peak| {
        b.height
            .total_cmp(&a.height)
            .then(a.iy.cmp(&b.iy))
            .then(a.ix.cmp(&b.ix))
    };
    if candidates.len() > 500 {
        candidates.select_nth_unstable_by(500, order);
        candidates.truncate(500);
    }
    candidates.sort_unstable_by(order);
    let mut centers: Vec<[f64; 2]> = Vec::new();
    for p in candidates {
        // Nearby maxima along a single bright line would seed duplicate matches.
        if centers.iter().any(|&[x, y]| {
            let (dx, dy) = (x - p.x, y - p.y);
            (dx * c + dy * s).abs() <= 0.75 * length && (dy * c - dx * s).abs() <= 4.
        }) {
            continue;
        }
        centers.push([p.x, p.y]);
        if centers.len() == 100 {
            break;
        }
    }
    (!expired()).then_some((
        GuidedTrails {
            centers,
            background,
            noise,
        },
        masked,
    ))
}

const WINDOW: usize = 8;
const SPAN: usize = 2 * (REACH + WINDOW);

// Sample outward on either side of the expected end. A step from bright to dark
// marks the boundary halfway between two samples. Average nearby competing steps.
fn edge(mut sample: impl FnMut(f64) -> Option<f64>) -> Option<f64> {
    let mut sums = [0.; SPAN + 1];
    for i in 0..SPAN {
        sums[i + 1] = sums[i] + sample(i as f64 - (SPAN as f64 - 1.) / 2.)?;
    }
    let scores: [f64; 2 * REACH + 1] =
        std::array::from_fn(|i| 2. * sums[i + WINDOW] - sums[i] - sums[i + 2 * WINDOW]);
    let peak = scores.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if peak < 0.5 * WINDOW as f64 {
        return None;
    }
    let mut total = 0.;
    let mut moment = 0.;
    for (i, score) in scores.into_iter().enumerate() {
        let weight = ((score - peak) / 1.5).pexp();
        total += weight;
        moment += weight * (i as f64 - REACH as f64);
    }
    Some(moment / total)
}

impl crate::Detection {
    /// Refines long trail centers after clipping and counts the trails with two usable ends.
    /// Supply the original pixels and image dimensions. The first 2,048 untruncated stellar
    /// sources are eligible. The measured flux and trail length stay unchanged.
    pub fn recenter_clipped_trails(&mut self, data: &[f32], w: usize, h: usize) -> usize {
        let Some(t) = self.trail else { return 0 };
        if self.census.mode != crate::FrameMode::Trails || t.length < 24. {
            return 0;
        }
        let Some((sky, noise)) = background_noise(data, w, h) else {
            return 0;
        };
        let (s, c) = t.angle.psin_cos();
        let spacing = (0.75 * t.width).min(1.);
        // The second-lowest neighbor used for clipping cuts about six pixels off each end.
        let half = 0.5 * t.length + 6.;
        let mut count = 0;
        for star in self
            .sources
            .iter_mut()
            .filter(|d| d.class.is_stellar() && !d.truncated)
            .take(2048)
        {
            let end = |sign: f64| {
                edge(|offset| {
                    let along = sign * (half + offset);
                    let mut sum = 0.;
                    for j in -2..=2 {
                        let across = j as f64 * spacing;
                        let x = (star.x + c * along - s * across).round();
                        let y = (star.y + s * along + c * across).round();
                        if !(0. ..w as f64).contains(&x) || !(0. ..h as f64).contains(&y) {
                            return None;
                        }
                        let v = data[y as usize * w + x as usize];
                        if !v.is_finite() {
                            return None;
                        }
                        sum += ((v - sky) / noise).clamp(-1., 5.) as f64;
                    }
                    Some(sum / 5.)
                })
            };
            let (Some(left), Some(right)) = (end(-1.), end(1.)) else {
                continue;
            };
            // Opposite outward shifts translate the center. Reject inconsistent lengths.
            if (left + right).abs() < WINDOW as f64 {
                let shift = 0.5 * (0.5 * (right - left)).clamp(-6., 6.);
                star.x += c * shift;
                star.y += s * shift;
                count += 1;
            }
        }
        count
    }
}

/// A straight trail measured on the original image after clipping.
#[derive(Debug, Clone, Copy)]
pub struct TrailPhotometry {
    pub length_px: f64,
    /// Estimated total signal above the local background in image units.
    pub flux: f64,
}

impl crate::FrameTrail {
    /// Estimates the length and flux of a nearly uniform trail at a zero-based center.
    /// Supply the original pixels, dimensions and any known saturation level. Incomplete,
    /// faint or uneven profiles can give `None`. Blended stars can bias both measurements.
    pub fn original_photometry(
        &self,
        data: &[f32],
        (w, h): (usize, usize),
        (x, y): (f64, f64),
        saturation: Option<f64>,
    ) -> Option<TrailPhotometry> {
        if w.checked_mul(h)? != data.len()
            || !(16. ..=512.).contains(&self.length)
            || !(0.3..=8.).contains(&self.width)
            || !self.angle.is_finite()
        {
            return None;
        }
        let (s, c) = self.angle.psin_cos();
        let radius = (2.5 * self.width).ceil() as i32;
        let half = (self.length * 0.5).round() as i32;
        let reach = half + 2 * REACH as i32;
        // Interpolate at unit spacing so a diagonal trail has the same aperture area.
        let sample = |u: f64, v: f64| {
            let (xx, yy) = (x + c * u - s * v, y + s * u + c * v);
            if !(xx >= 0. && yy >= 0. && xx + 1. < w as f64 && yy + 1. < h as f64) {
                return None;
            }
            let i = yy as usize * w + xx as usize;
            let a = [i, i + 1, i + w, i + w + 1].map(|j| f64::from(data[j]));
            if a.iter()
                .any(|&v| !v.is_finite() || saturation.is_some_and(|limit| v >= limit))
            {
                return None;
            }
            let (dx, dy) = (xx.fract(), yy.fract());
            Some((1. - dy) * ((1. - dx) * a[0] + dx * a[1]) + dy * ((1. - dx) * a[2] + dx * a[3]))
        };
        let mut slices = vec![Vec::new(); (2 * radius + 1) as usize];
        let mut sky = Vec::new();
        for u in -reach..=reach {
            for v in -radius..=radius {
                slices[(v + radius) as usize].push(sample(u as f64, v as f64)?);
            }
            for sign in [-1., 1.] {
                sky.push(sample(
                    u as f64,
                    sign * (radius as f64 + 2. * self.width + 1.),
                )?);
            }
        }
        let bg = crate::stats::median(&mut sky)?;
        for v in &mut sky {
            *v = (*v - bg).abs();
        }
        // For Gaussian sky noise, 1 / Φ⁻¹(0.75) converts the median absolute deviation to σ.
        let noise = 1.4826 * crate::stats::median(&mut sky)?;
        let core = (reach - half / 2) as usize..=(reach + half / 2) as usize;
        let mut signal = 0.;
        let mut ratios = Vec::new();
        for slice in &slices {
            let level = crate::stats::median(&mut slice[core.clone()].to_vec())? - bg;
            signal += level;
            if level > 3. * noise {
                ratios.push((slice, level));
            }
        }
        if ratios.len() < 3 || signal <= 5. * noise * (slices.len() as f64).sqrt() {
            return None;
        }
        // A hit in one wing can dominate the sum. Give each bright row one vote.
        let mut profile = Vec::new();
        let mut votes = Vec::with_capacity(ratios.len());
        for j in 0..slices[0].len() {
            votes.clear();
            votes.extend(ratios.iter().map(|(row, level)| (row[j] - bg) / level));
            profile.push(crate::stats::median(&mut votes)?);
        }
        let mut deviations: Vec<_> = profile[core].iter().map(|v| (v - 1.).abs()).collect();
        if crate::stats::median(&mut deviations)? > 0.3 {
            return None;
        }
        let end = |sign: i32| {
            let at = |u: i32| {
                let j = (reach + sign * u) as usize;
                let mut three = [profile[j - 1], profile[j], profile[j + 1]];
                three.sort_unstable_by(f64::total_cmp);
                three[1]
            };
            for u in half / 2..reach - 2 {
                if at(u) >= 0.5 && at(u + 1) < 0.5 && at(u + 2) < 0.5 {
                    return Some(u as f64 + (at(u) - 0.5) / (at(u) - at(u + 1)));
                }
            }
            None
        };
        let (a, b) = (end(-1)?, end(1)?);
        let length_px = a + b;
        if (a - b).abs() > 16. || (length_px - self.length).abs() > 32. {
            return None;
        }
        Some(TrailPhotometry {
            length_px,
            flux: signal * length_px,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const SIDE: usize = 160;

    fn background() -> Vec<f32> {
        (0..SIDE * SIDE).map(|i| 100.0 + (i % 7) as f32).collect()
    }

    fn tracks(pixels: &mut [f32], n: usize) {
        for y in (20..SIDE).step_by(22).take(n) {
            for x in 10..SIDE - 10 {
                pixels[y * SIDE + x] = 200.;
            }
        }
    }

    #[test]
    fn guided_filter_requires_usable_motion_and_sky() {
        let data = background();
        let run = |pixels: &[f32], l, a, limit| guided_trails(pixels, SIDE, SIDE, l, a, 4., limit);
        assert!(run(&data, 0., 0., None).is_none());
        assert!(run(&data, 40., f64::NAN, None).is_none());
        assert!(run(&data, 40., 0., Some(std::time::Instant::now())).is_none());
        assert!(run(&data[1..], 40., 0., None).is_none());
        assert!(run(&vec![1.; SIDE * SIDE], 40., 0., None).is_none());
    }

    #[test]
    fn masked_filter_requires_one_percent_bright_pixels() {
        let mut data = background();
        let required = data.len().div_ceil(100);
        data[..required - 1].fill(500.);
        let detect = |pixels: &[f32], deadline| {
            filter_guided_trails(
                pixels,
                [SIDE, SIDE],
                40.,
                0.,
                4.,
                GuidedFilter::Mask,
                deadline,
            )
        };
        assert!(detect(&data, None).is_none());
        data[required - 1] = f32::NAN;
        assert!(detect(&data, None).is_none());
        data[required - 1] = 500.;
        let (_, masked) = detect(&data, None).unwrap();
        assert_eq!(masked, required);
        assert!(detect(&data, Some(std::time::Instant::now())).is_none());
    }

    #[test]
    fn guided_trails_on_a_clipped_sky_preserve_the_measured_noise() {
        let mut data = vec![13.; SIDE * SIDE];
        for y in (20..140).step_by(22) {
            data[y * SIDE + 60..y * SIDE + 101].fill(17.);
        }
        data[0] = f32::NAN;
        let detect = |pixels: &[f32]| guided_trails(pixels, SIDE, SIDE, 41., 0., 4., None).unwrap();
        let peaks = detect(&data);
        assert_eq!((peaks.background, peaks.noise), (13., 0.));
        for y in (20..140).step_by(22) {
            assert!(peaks
                .centers
                .iter()
                .any(|[x, cy]| { (x - 80.).abs() < 1. && (cy - y as f64).abs() < 1. }));
        }
        assert!(suppress_trail_clutter(&data, SIDE, SIDE).is_none());
        for v in &mut data {
            *v = (*v - 13.) * 8.;
        }
        assert_eq!(detect(&data).centers, peaks.centers);
    }

    #[test]
    fn raw_flux_and_length_survive_an_isolated_hit() {
        use crate::synth::{Scene, Star, Trail};
        let mut scene = Scene::new(SIDE, SIDE);
        scene.stars.push(Star {
            x: 80.2,
            y: 80.1,
            flux: 100_000.,
        });
        for angle in [0., 0.7, std::f64::consts::FRAC_PI_2] {
            scene.trail = Some(Trail { length: 50., angle });
            let mut data: Vec<_> = scene.model().iter().map(|&v| v as f32).collect();
            data[80 * SIDE + 80] += 1e6;
            let clipped = crate::FrameTrail {
                length: 38.,
                angle,
                width: 1.5,
                sigma_length: 1.,
                sigma_angle: 0.,
                fitted: 5,
            };
            let measure = |xy, limit| clipped.original_photometry(&data, (SIDE, SIDE), xy, limit);
            let p = measure((80.2, 80.1), None).unwrap();
            assert!((p.length_px - 50.).abs() < 0.5, "{p:?}");
            assert!((p.flux / 100_000. - 1.).abs() < 0.03, "{p:?}");
            assert!(measure((80.2, 80.1), Some(65535.)).is_none());
            assert!(measure((1., 1.), None).is_none());
        }
    }

    #[test]
    fn both_edges_must_support_the_center() {
        let mut data = background();
        let mut d = crate::detect(&data, SIDE, SIDE, &Default::default()).unwrap();
        d.census.mode = crate::FrameMode::Trails;
        d.trail = Some(crate::FrameTrail {
            length: 40.,
            angle: 0.,
            width: 1.5,
            sigma_length: 1.,
            sigma_angle: 0.,
            fitted: 5,
        });
        let star = crate::Detected {
            x: 76.,
            y: 80.,
            sigma_px: 1.,
            sigma_along: 1.,
            sigma_across: 1.,
            flux: 1000.,
            snr: 10.,
            p_star: 1.,
            sigma_major: 12.,
            sigma_minor: 1.5,
            theta: 0.,
            class: crate::Class::Star,
            streak: None,
            truncated: false,
        };
        d.sources = vec![
            star,
            crate::Detected {
                truncated: true,
                ..star
            },
        ];
        for y in 78..=82 {
            data[y * SIDE + 54..y * SIDE + 107].fill(200.);
        }
        data[80 * SIDE + 113] = 1e6;
        assert_eq!(d.recenter_clipped_trails(&data, SIDE, SIDE), 1);
        assert!((d.sources[0].x - 78.).abs() < 0.5);
        assert_eq!(d.sources[0].y, star.y);
        assert_eq!(d.sources[1].x, star.x);
        d.sources[0] = star;
        for y in 78..=82 {
            data[y * SIDE + 107..(y + 1) * SIDE].fill(200.);
        }
        assert_eq!(d.recenter_clipped_trails(&data, SIDE, SIDE), 0);
        assert_eq!(d.sources[0], star);
        assert_eq!(d.recenter_clipped_trails(&data[..100], SIDE, SIDE), 0);
    }

    #[test]
    fn rejects_one_streak_and_competing_directions() {
        let mut data = background();
        tracks(&mut data, 1);
        assert!(suppress_trail_clutter(&data, SIDE, SIDE).is_none());
        tracks(&mut data, 6);
        for x in (20..SIDE).step_by(22).take(6) {
            for y in 10..SIDE - 10 {
                data[y * SIDE + x] = 200.;
            }
        }
        assert!(suppress_trail_clutter(&data, SIDE, SIDE).is_none());
    }

    #[test]
    fn clips_hits_without_filling_gaps_or_brightening_pixels() {
        let mut data = background();
        tracks(&mut data, 6);
        for i in (0..data.len()).step_by(73) {
            data[i] = 9000.;
        }
        data[20 * SIDE + 65] = f32::NAN;
        data[20 * SIDE + 80] = 200.;
        let out = suppress_trail_clutter(&data, SIDE, SIDE).unwrap();
        assert_eq!(out.angle, 0.);
        assert!(out.clipped > 300);
        assert!(out.pixels[20 * SIDE + 65].is_nan());
        assert_eq!(out.pixels[20 * SIDE + 80], 200.);
        assert!(data
            .iter()
            .zip(&out.pixels)
            .all(|(&a, &b)| a.is_nan() || b <= a));
        assert_eq!(data[73], 9000.);
        assert!(out.pixels[73] < 120.);
    }

    #[test]
    fn invalid_or_empty_frames_do_not_trigger_a_retry() {
        assert!(suppress_trail_clutter(&[], usize::MAX, 2).is_none());
        assert!(suppress_trail_clutter(&background(), SIDE, SIDE - 1).is_none());
        assert!(suppress_trail_clutter(&[1.; 1024], 32, 32).is_none());
        assert!(suppress_trail_clutter(&[f32::NAN; 1024], 32, 32).is_none());
    }
}
