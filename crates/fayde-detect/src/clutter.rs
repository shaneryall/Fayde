//! Suppress isolated bright hits before measuring the width and direction of trailed stars.

use fayde_core::Portable;

use crate::stats::median_sigma;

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

/// Limits bright peaks on a copy of a row-major image for another star detection.
/// At least five separated lines must support one direction, and the filter must reduce
/// at least 0.5% of the pixels. An invalid shape or a flat background gives `None`.
/// Clipping can shorten trails and reduce their flux. Use the original pixels for photometry.
pub fn suppress_trail_clutter(data: &[f32], w: usize, h: usize) -> Option<FilteredTrails> {
    if w.checked_mul(h)? != data.len() || w <= 2 * REACH || h <= 2 * REACH {
        return None;
    }
    let mut sample: Vec<_> = data
        .chunks_exact(w)
        .step_by(h.div_ceil(256))
        .flat_map(|row| row.iter().step_by(w.div_ceil(256)))
        .copied()
        .filter(|v| v.is_finite())
        .collect();
    let (sky, noise) = median_sigma(&mut sample)?;
    if !noise.is_finite() || noise <= 0.0 {
        return None;
    }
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
