//! Normal-distribution functions, the density of noise peaks, detection thresholds and the local
//! false discovery rate.
//!
//! At high thresholds, maxima of Gaussian white noise smoothed by a Gaussian of σk px lie above a
//! height `u` (in σ) at a density of about `u·φ(u)/(4π σk²)` per pixel (Bond & Efstathiou 1987,
//! *MNRAS* 226, 655, eq. A1.12; Cheng & Schwartzman 2017, *Ann. Stat.* 45(2), 529). Below u = 1 the
//! pixel tail `Q(u)` is used, and above it caps the approximation: Fayde's own choice; see
//! docs/references.md. `threshold_for` solves for a number of noise peaks per frame. The local
//! false discovery rate is the expected number of noise peaks in a window of ±0.25σ around a height
//! (its lower edge no more than 1σ below the threshold) over the number observed (Efron 2008,
//! *Stat. Sci.* 23(1), 1).

use fayde_core::Portable;

pub(crate) fn normal_tail(z: f64) -> f64 {
    0.5 * (z / std::f64::consts::SQRT_2).perfc()
}

pub(crate) fn normal_density(z: f64) -> f64 {
    (-0.5 * z * z).pexp() / (2.0 * std::f64::consts::PI).sqrt()
}

pub(crate) fn normal_quantile_upper(p: f64) -> f64 {
    let (mut lo, mut hi) = (0.0f64, 40.0f64);
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if normal_tail(mid) > p {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

pub(crate) fn noise_peaks_above(u: f64, sigma_k: f64) -> f64 {
    if u < 1.0 {
        return normal_tail(u);
    }
    let phi = normal_density(u);
    let peaks = u.max(0.0) * phi / (4.0 * std::f64::consts::PI * sigma_k * sigma_k);
    normal_tail(u).min(peaks.max(0.0))
}

pub(crate) fn local_false_discovery_rate(
    height: f64,
    threshold: f64,
    sigma_k: f64,
    pixels: f64,
    sorted_heights: &[f64],
) -> f64 {
    const WINDOW: f64 = 0.25;
    let lo = (height - WINDOW).max(threshold - 1.0);
    let hi = height + WINDOW;
    let seen =
        sorted_heights.partition_point(|&h| h <= hi) - sorted_heights.partition_point(|&h| h < lo);
    let expected = pixels * (noise_peaks_above(lo, sigma_k) - noise_peaks_above(hi, sigma_k));
    expected / seen.max(1) as f64
}

pub(crate) fn threshold_for(count: f64, pixels: f64, sigma_k: f64) -> f64 {
    let (mut lo, mut hi) = (1.0f64, 40.0f64);
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if pixels * noise_peaks_above(mid, sigma_k) > count {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

pub(crate) fn median_sigma(v: &mut [f32]) -> Option<(f32, f32)> {
    if v.is_empty() {
        return None;
    }
    let mid = v.len() / 2;
    let med = *v.select_nth_unstable_by(mid, f32::total_cmp).1;
    for x in v.iter_mut() {
        *x = (*x - med).abs();
    }
    let mad = *v.select_nth_unstable_by(mid, f32::total_cmp).1;
    // 1.4826 ≈ 1/Φ⁻¹(3/4): MAD to σ for a normal distribution.
    Some((med, 1.4826 * mad))
}

pub(crate) fn median(v: &mut [f64]) -> Option<f64> {
    if v.is_empty() {
        return None;
    }
    let m = v.len() / 2;
    Some(*v.select_nth_unstable_by(m, f64::total_cmp).1)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tail_and_quantile_agree_with_tables() {
        assert!((normal_tail(0.0) - 0.5).abs() < 1e-15);
        assert!((normal_tail(1.0) - 0.158_655_253_931_457).abs() < 1e-12);
        assert!((normal_tail(5.0) - 2.866_515_718_791_94e-7).abs() < 1e-18);
        for p in [0.4, 1e-3, 1e-6, 2.5e-7, 1e-12] {
            let z = normal_quantile_upper(p);
            assert!((normal_tail(z) / p - 1.0).abs() < 1e-9, "{p}");
        }
        assert!((normal_quantile_upper(1e-6) - 4.753_424).abs() < 1e-5);
    }

    #[test]
    fn noise_peak_density_and_threshold() {
        assert_eq!(noise_peaks_above(5.0, 0.7), normal_tail(5.0));
        let wide = noise_peaks_above(5.0, 2.0);
        assert!((wide / 1.479e-7 - 1.0).abs() < 1e-3, "{wide}");
        for (count, s) in [(1.0, 0.7), (1.0, 2.0), (10.0, 1.2)] {
            let u = threshold_for(count, 4e6, s);
            assert!((4e6 * noise_peaks_above(u, s) / count - 1.0).abs() < 1e-6);
        }
        assert!((threshold_for(1.0, 4e6, 1.2) - normal_quantile_upper(2.5e-7)).abs() < 1e-6);
        assert!(threshold_for(1.0, 4e6, 2.0) < threshold_for(1.0, 4e6, 1.2));
    }
}
