# Report and profile fields

Use this page to interpret the JSON reports from `fayde solve`, `fayde refit`, `fayde verify`,
and `fayde detect`, or to look up fields in the profile you pass to `--instrument`.
For command examples, see [Use the command line](usage.md).

## Solve report

Use the [solve report JSON Schema](reference/solve-v1.schema.json) to check the structure of
a JSON report from `fayde solve`. Version 1 covers solutions, unsuccessful searches, and
solver errors. It allows extra fields so readers can accept additions to the report.

The `fayde solve` and `fayde refit` commands use the same report fields. The fields present
depend on the outcome:

- With a solution, the report has `solved` set to `true` and includes the fitted WCS, matches,
  and search history. Retry fields appear only for searches that ran. Trail measurements
  depend on the detections and the winning search.
- When a search finishes without a solution, the report has `solved` set to `false`, `reason`,
  `best_log_odds`, `hypotheses_tested`, `search`, `priors`, and `identity`.
- After a solver error, the report has `solved` set to `false`, `error` set to `true`, `reason`,
  `priors`, and `identity`.

Each report also has `warnings` when there are warnings, and `detection` when you give an image
with `--image`. Pixel positions in the report are 1-based, as in FITS.

To state the uncertainty of a solution, quote `worst_sigma_arcsec`. It's the largest predicted
position error at the sampled positions across the frame.

| Field | Meaning |
|---|---|
| `solved` | `true` when Fayde found a solution that passed verification |
| `reason` | Why Fayde found no solution, or the error |
| `error` | `true` when the solver failed |
| `crval_deg` | The right ascension and declination of the image center, in degrees. The WCS has its reference pixel at the image center. |
| `pixel_scale_arcsec` | The pixel scale at the image center, in arcseconds per pixel |
| `roll_deg` | The position angle of the image +y axis, measured east of north, in degrees from −180° to 180°: `atan2(CD1_2, CD2_2)` |
| `parity` | `Negative` for an image that shows the sky as seen, with east to the left when north is up, or `Positive` for a mirrored image |
| `centre_sigma_arcsec` | The predicted radial 1σ position error at the image center, in arcseconds |
| `worst_sigma_arcsec` | The largest predicted radial 1σ position error on a 5 × 5 grid that covers the frame, corners included, in arcseconds |
| `rms_px` | The root mean square (RMS) residual of the matched sources, weighted by their inlier probability, in pixels |
| `loo_rms_px` | The leave-one-out RMS residual of the confident matches, in pixels: each match's residual from a fit without it. The value is `null` when there are too few matches. |
| `error_scale` | The factor that the fit applies to the source position errors. A value greater than 1 means that the errors were too small. |
| `matches` | The number of matched sources |
| `log_odds` | The natural logarithm of the odds of the solution against sources at random positions |
| `best_log_odds` | Without a solution, the highest `log_odds` that a hypothesis reached, or `null` |
| `nfa` | Model-based false-alarm score, `hypotheses_tested × exp(−log_odds)`. The score follows from the verification model, not from measured false-alarm rates; calibrating it needs trials on frames with no true solution. |
| `method` | How Fayde found the solution: `PairSeeds` from star pairs around the pointing, `PatternHash` from a pattern index, `Refit` from the WCS that you gave, or `Sequence` from an earlier frame's WCS. For more information about `Sequence`, see [Solve the next frame of a pass](usage.md#solve-the-next-frame-of-a-pass). |
| `index_hash` | The content hash of the pattern index that found the solution, or `null` |
| `solved_by_stage` | The name of the search stage that found the solution |
| `sip_order` | The order of the SIP distortion polynomial, or 1 when the solution has no distortion terms |
| `priors` | The priors that Fayde used, and in each prior's `origin` field, where the prior came from: the command line, the instrument profile, or a header keyword. It also gives the instrument profile's name, the trail, the number of truncated sources, the default position error, and with `--previous-wcs`, the prediction from the earlier frame (`previous_frame`). |
| `warnings` | Header values that Fayde didn't use, and options that `--no-priors` or `--no-pointing` dropped. When the header has no observation time and you don't set the epoch, a warning starts with `no observation time`, and Fayde uses the catalog positions at epoch J2000.0. |
| `prior_violated`, `violated_priors` | Whether the solution breaks a hard limit of the priors, and which: `pointing`, `scale`, `roll`, or `parity`. This can happen only with `--search-outside-pointing` or `--relax-priors-on-failure`. |
| `relaxed_priors` | `true` when the solution comes from the retry with wider limits that `--relax-priors-on-failure` allows |
| `hypotheses_tested` | The number of hypotheses tested, including any extra fit with new trail centers |
| `search` | The search stages in order. Each stage has `stage`, `hypotheses`, `seconds`, and `outcome`. |
| `seconds` | The wall-clock time of the solve, in seconds |
| `wcs_cards` | The solution as 80-character FITS header cards, including `IMAGEW` and `IMAGEH` |
| `pairs` | The matched sources. Each pair has the source's index in the source list (`source`) and position (`x`, `y`), the catalog star's identifier (`star_id`: the UCAC4 running number; for Tycho-2, TYC1 × 10⁶ + TYC2 × 10 + TYC3; for a table, its identifier column or line number), position at the solve epoch (`ra_deg`, `dec_deg`), and magnitude (`mag`), the star's predicted position (`predicted_x`, `predicted_y`), the source position minus the predicted position in pixels (`residual_px`), and the probability that the match is real (`inlier_prob`). |
| `covariance` | The covariance of the fitted coefficients, the same for each tangent-plane axis. `matrix_rad2` is the matrix row by row, in square radians. `terms` gives the powers of the pixel offsets from `crpix_fits`, divided by `norm_px`, that the coefficients multiply. |
| `detection` | The detection report without its source lists or its separate `identity` field. For more information about its fields, see [Detection report](#detection-report). |
| `identity` | The Fayde version and commit, the catalog and the solve epoch, and the pattern indexes with their content hashes |
| `retried_as_points` | Present only after `fayde solve --image` measures the stars in `trails` or `kernel` mode, finds no solution, and solves again with the stars measured as points. `solved` says whether that retry found a solution, and `trails_census` holds the census from the first detection. If the retry ends in an error, `first_search` and `first_hypotheses_tested` describe the first attempt. |
| `retried_with_wider_filter` | Present when an image solve tries a wider filter after a failed search. `solved` gives the result, `first_census` and `first_fwhm_px` describe the original detection, and `fwhm_px` gives the width requested for the retry. On error, `first_search` and `first_hypotheses_tested` describe the first attempt. |
| `retried_after_clipping` | Present when an image solve repeats the search after limiting bright peaks along parallel tracks. `angle_deg` gives the filter direction from +x toward +y, `clipped_pixels` counts the pixels whose values fell, `first_census` describes the original detection, and `solved` gives the retry result. On error, `first_search` and `first_hypotheses_tested` cover all earlier attempts. |
| `retried_with_trail_prior` | Present when the solver searches with centers found by summing light along the supplied trail. `length_px` and `angle_deg` describe the path in pixels and degrees from +x toward +y. `count` gives the number of candidates, `first_census` describes the original detection and `solved` gives the retry result. |
| `retried_with_masked_trails` | Present when the solver searches along the supplied trail after masking bright hits. It has the same fields as `retried_with_trail_prior`, plus `masked_pixels`, the number of pixels the filter replaced with the sky level. |
| `detection.recentered_trails` | Present when the solution uses centers measured from both ends of trails in the original image. Counts all shifted stars, including those without a catalog match. The reported trail length still comes from the filtered image. |
| `detection.fit_source_limit` | Present when a guided trail search selects a second fit using the strongest detections. It gives the number of leading candidates considered for fitting. Verification still uses the full ranked list, so `pairs` can include sources beyond this limit. |
| `pairs[].original_trail` | After a clipping retry, `length_px` and `flux` estimate the trail length in pixels and the total signal above the background in original image units. Fayde considers up to the first 512 matches while time remains, skipping truncated sources and matches with `inlier_prob` at or below 0.5. It skips this step with charge-transfer correction. |
| `detection.original_trail` | Present with at least three usable measurements on the original image. `length_px` gives their median and `measured` counts them. The filtered length remains in `detection.trail.length_px`. |

`identity.catalog.reference_epoch` gives the epoch of the stored star positions, such as
`J2016.0`, or `per star` if the catalog has no single reference epoch.
`identity.catalog.fingerprint` identifies the source table or `.fcat` file. For a tile set,
it identifies the file that Fayde split into tiles. The value is `null` for UCAC4 and Tycho-2.

When `fayde verify` scores a WCS, `accepted` is `true` when `log_odds` reaches `threshold`.
The report also has `matches`, `confident_matches`, `rms_px`, `references`, `sources`, `pairs`,
`priors`, and `identity`. If you ask for stars near a position, see
[Find catalog stars at a position](usage.md#find-catalog-stars-at-a-position).

## Detection report

The `fayde detect` command prints a detection report. The `detection` field in a
`fayde solve --image` report omits the `sources` and `rejected` lists and the detection
report's separate `identity` field.

When either guided search solves the image, `detection` gives a shorter summary with the
image dimensions and HDU, candidate count, sky background and noise, threshold and elapsed
seconds. The mode is `trails`. The `trail` object gives the supplied length and angle, with
`origin` set to `supplied` and `fitted` set to zero. When the masked search succeeds,
`detection` also includes `masked_pixels`. Look for the first detection's census in the
retry's `first_census` field.

When a guided search finds a linear solution with an RMS residual above 2 pixels, Fayde
can spend one more hypothesis on a fit using the strongest detections. It keeps this fit
only if the verification score increases and both `rms_px` and `loo_rms_px` decrease.
The second fit must also pass the search priors and the verification threshold.

If clipping leaves most sampled pixels at the same value, `detection.noise` can be zero.
The guided filter then uses the median nonzero absolute deviation to scale pixels. It skips
the retry if all sampled pixels have the same value.

The `mode` field is `points`, `trails`, `kernel`, or `refused`. For more information about these
values, see [Detect stars without solving](usage.md#detect-stars-without-solving). The `census`
field holds the evidence for the decision. The table explains reasons you can see in
`census.reason`.

| `reason` | `mode` | Meaning |
|---|---|---|
| `no elongated sources` | `points` | No bright source is elongated. |
| `no common trail direction` | `points` | Too few elongated sources share one direction. |
| `trails shorter than 7 FWHM` | `points` | The trails are shorter than seven times the stars' full width at half maximum (FWHM) across the trail. |
| `one straight trail` | `trails` | Every star is a straight trail of one length and direction. |
| `shared curved star path` | `kernel` | The template learned from the stars has a measurable bend. |
| `star paths vary with field rotation` | `kernel` | The star trails are tangential to a common center and grow longer with distance from it. |
| `point stars as well as trails (...)` | `refused` | The image has round stars as well as trails. The reason gives the number of each. |
| `two trail populations` | `refused` | The trails have two directions. To choose one, use `--trail-angle`. |
| `trails longer than the frame` | `refused` | Most trails touch the frame edge, so Fayde can't measure their length. |
| `too little light for the second estimate` | `refused` | The image has too little light for a second, independent estimate of the trail. |
| `the two estimates disagree` | `refused` | Two independent estimates of the trail disagree. |
| `the trails change across the frame` | `refused` | The trail direction or length differs between regions of the frame. |
| `too few trails to check that they are straight` | `refused` | Fayde fitted too few trails to check that they're straight. |
| `the trails curve, and too few stars show the curve clearly` | `refused` | The stars' shared path bends by at least 1 px, but too few stars stack cleanly to measure it with a template. |

The `trail` field is `null` except in `trails` mode, when it contains the following fields:

| Field | Meaning |
|---|---|
| `length_px` | The full length of the trail, in pixels |
| `angle_deg` | The direction of the trail, in degrees from +x toward +y, from −90° to 90° |
| `width_sigma_px` | The Gaussian σ of the stars across the trail, in pixels |
| `sigma_length_px` | The 1σ error of `length_px`, in pixels |
| `sigma_angle_deg` | The 1σ error of `angle_deg`, in degrees |
| `fitted` | The number of trails that Fayde fitted to measure the trail. When the value is 0, Fayde uses the census values. |

The `kernel` field contains the following measurements in `kernel` mode. Its value is
`null` in the other modes.

| Field | Meaning |
|---|---|
| `width_px`, `height_px` | Bounding dimensions of the correlation taps. For field rotation, these are the maximum dimensions over the regions. |
| `stacked` | Number of stars that contributed to the template or common transverse profile. |
| `path_length_px` | Estimated path length. For field rotation, this is the median over the regions. |
| `bend_px` | RMS deviation of the path from its best straight line. For field rotation, this is the median over the regions. |
| `regions` | Number of regions with distinct templates. |

The `sources` field lists the stars that Fayde passes to the solver, and the `rejected` field
lists the detections that it set aside. Each detection has a 1-based position (`x`, `y`), a
1σ position error (`sigma_px`), and 1σ errors along the trail (`sigma_along_px`) and across it
(`sigma_across_px`). In `trails` mode, a star's `sigma_px` is the larger of `sigma_along_px`
and `sigma_across_px`. In `kernel` mode, the errors are along and across the template's
major axis, and `sigma_px` is the largest 1σ error over all directions. When the stars are
points, the three errors are equal. The `class` field of each detection takes these values:

- In `sources`: `star`, `saturated` for a star with saturated pixels, or `extended` for a
  source that is wider than the stars
- In `rejected`: `sharp` for a hot pixel or cosmic-ray hit, `streak` for a detection on a traced
  streak, or `point` for a point-like source in an image whose stars are trails, such as the
  tracked object

With a profile that has a `charge_transfer` field, the positions in `sources` are corrected.
Each star's `charge_transfer_px` field holds the shift that Fayde removed, in pixels. The
report's `charge_transfer` field holds the term that Fayde used, the shift at the frame's
epoch, the number of stars moved (`moved`), and the largest shift (`max_px`). Without such a
profile, `charge_transfer` is `null`.

## Streak candidates

The detection report's `streaks` array lists straight streak candidates, longest first. Each
candidate has these fields:

| Fields | Meaning |
|---|---|
| `x0`, `y0`, `x1`, `y1` | Estimated visible endpoints in FITS 1-based pixel coordinates |
| `length_px`, `angle_deg` | Visible length in pixels and line orientation from +x toward +y, modulo 180° |
| `width_sigma_px`, `flux` | Cross-streak Gaussian width in pixels and integrated signal above the background |
| `photometry_masked` | A recognized crossing star was masked. Flux estimates the missing samples at the median ridge height. SNR uses the unmasked samples only. |
| `snr`, `coverage` | Integrated signal-to-noise ratio of the unmasked ridge and fraction of the visible length above the tracing threshold |
| `touches_edge`, `cosmic_ray` | An endpoint reaches the image edge, or the candidate is narrow enough to be flagged as a possible detector track, respectively |

## Instrument profile

Pass a JSON profile file to `--instrument`. Each top-level field is optional. If you include
a `roll` rule, supply all five fields listed for it below.

| Field | Meaning |
|---|---|
| `name` | A name for the profile. The report shows it in `priors.instrument`. |
| `scale_arcsec` | The pixel scale of an unbinned frame, in arcseconds per pixel |
| `scale_sigma_arcsec` | The 1σ uncertainty of `scale_arcsec`, in arcseconds per pixel. The default is 0.5% of `scale_arcsec`. |
| `parity` | `negative` for an image that shows the sky as seen, with east to the left when north is up, or `positive` for a mirrored image |
| `roll` | The rule that gives the roll from a header keyword, with these fields: `keyword`, the header keyword that holds the instrument's roll in degrees; `offset_deg` and `sign`, which give the roll as `offset_deg` + `sign` × the keyword's value; `sigma_deg`, the 1σ error of that roll; and `max_dev_deg`, the hard limit on its deviation. `sign` is 1 or -1, and the angles are in degrees. |
| `binning` | The header keywords that hold the binning factors, with these fields: `x_keyword` along x and `y_keyword` along y. Fayde multiplies the scale and its uncertainty by the square root of the product of the two factors. Without `y_keyword`, Fayde uses the x factor for both axes. |
| `pointing_sigma_deg` | The 1σ error of the pointing in the frame headers, for each axis, in degrees |
| `pointing_radius_deg` | The search limit around the pointing, in degrees, in place of the default of 2° |
| `header_wcs` | When `false`, has the same effect as `--no-header-wcs` on every frame |
| `charge_transfer` | The CCD's charge-transfer smear, which Fayde removes from the positions it detects. For more information, see [Correct charge-transfer smear](usage.md#correct-charge-transfer-smear). |
| `periodic_pattern` | Stripes from electronic pickup during readout, which Fayde subtracts before it detects stars. For more information, see [Remove a periodic background pattern](usage.md#remove-a-periodic-background-pattern). |
| `source` | A description of where the values come from. Fayde doesn't read this field. |

The roll is the position angle of the image +y axis, measured east of north:
`atan2(CD1_2, CD2_2)`. The report's `roll_deg` field uses the same convention.
