# Troubleshoot a solve

When `fayde solve` or `fayde refit` reports `solved` as `false`, start with the `reason` field. If the report also has `error` set to `true`, `reason` describes the error. For missing catalog files and other catalog errors, see the [catalog troubleshooting table](https://shaneryall.github.io/Fayde/dev/catalog/#troubleshooting).

For each stage Fayde runs, `search` lists the number of hypotheses it tests and its `outcome`. The `best_log_odds` field gives the highest score Fayde records, or `null` if it records none. The default acceptance threshold is about 20.7 (the natural logarithm of 10⁹). Fayde subtracts the natural logarithm of the number of hypotheses tested from the fit's score before comparing it with the threshold.

## Too few usable sources

The reason `fewer than 4 usable sources` means fewer than 4 sources have finite coordinates inside the frame. If you supply a source list, check the source coordinates and image dimensions. If you use `--image`, check `count` in the report's `detection` object. If the detector misses stars you can see in the image, adjust the detection settings:

- Lower `--detect-threshold` to include fainter peaks. The threshold is in standard deviations of the noise in the filtered image.
- Set `--fwhm` to the full width at half maximum of a star, in pixels, if the stars appear unusually broad or sharp.

For the detection defaults, run `fayde detect --help`.

## Missing search inputs or index coverage

If `fayde solve` has no way to search the field, the reason tells you which input to check:

- If the reason is `nothing to search: without a pointing, a pattern index is needed`, supply the field center with `--ra` and `--dec` if you know it. Otherwise, use `--index` with a pattern index for your field of view.
- If the reason starts with `nothing to search: no pattern index was given`, supply the pixel scale with `--scale`: a star-pair search needs a scale uncertainty of 3% or less. You can also narrow the pointing radius with `--radius`, or use `--index` with a pattern index for your field of view. Fayde has a pointing but builds no patterns for this image during the solve. It builds pattern tiers of 0.125° to 2.83°, which serve image diagonals of 0.125° to 5.7°, and skips a tier when the pointing radius is more than 15 times that tier's field of view.
- If the reason is `no index covers the pointing prior`, check the pointing and its radius in `priors`. If they're correct, use `--index` with an index that covers that part of the sky.

For instructions on building an index for your images, see [Build pattern indexes](https://shaneryall.github.io/Fayde/dev/index-set/index.md).

## No verified match

When the reason starts with `no hypothesis passed verification`, `fayde solve` finds no verified match in the search stages it runs. Check the inputs that determine where and how Fayde searches:

- Check the pointing in `priors`. Set `--ra` and `--dec` to the image center in degrees. If the pointing is approximate, use `--radius` to widen the search. The default radius is 2° unless your instrument profile sets it.
- Check the pixel scale in `priors`. Set `--scale` in arcseconds per pixel and `--scale-sigma` to the fractional uncertainty in that scale. If the pointing or scale comes from an unreliable world coordinate system (WCS) in the image header, use `--no-header-wcs` to ignore that WCS.
- Check the catalog depth with `fayde catalog check CATALOG`. If the command gives a recommended minimum field width and your frame is narrower, use a deeper catalog such as UCAC4 or a Gaia table that includes fainter stars in your field. For more information, see [Download data for narrow images](https://shaneryall.github.io/Fayde/dev/data/#download-data-for-narrow-images).
- If the reason includes `were not built for every field size`, check the field size and the cause that follow it. When the cause is a band of declination that a catalog in tiles lacks, the message gives the `fayde data download` command that fetches the band for tiles from a data pack. For tiles that you split yourself, it says to copy the band's file or to split the catalog again.

## Hard prior limits

If the reason includes `outside the prior hard limits`, the counts tell you how many initial hypotheses Fayde skips and how many refined fits it rejects. Check the pointing, scale, roll, and parity in `priors`, including any values from your instrument profile. Use `--roll` or `--parity` to correct the orientation if needed.

With `fayde solve`, use `--relax-priors-on-failure` to allow one retry if time and hypotheses remain and Fayde can relax a limit. The retry drops the roll and parity constraints, uses a scale uncertainty of at least 1% if a scale prior exists, and allows an indexed search outside the pointing radius. On success, `relaxed_priors` is `true` and `violated_priors` lists any original limits the solution exceeds. If the retry also fails, the text after `relaxed priors:` gives the reason for that attempt.

## Time and hypothesis limits

The reason names the limit and the stage where Fayde stops:

- If the reason starts with `deadline reached during`, increase `--deadline` (in seconds) or omit it to remove the time limit. This applies to both `fayde solve` and `fayde refit`.
- If the reason starts with `hypothesis limit`, increase `--max-hypotheses` for `fayde solve`.
- If the reason contains `relaxed priors: retry budget of`, the retry that `--relax-priors-on-failure` allows used up its own budget. The budget is fixed, so check the priors as described in [Hard prior limits](#hard-prior-limits) instead.

If you know the pointing or scale more precisely, give its uncertainty with `--pointing-sigma` (in degrees) or `--scale-sigma` (as a fraction of the scale). For more ways to narrow the search, see [Limit the search time](https://shaneryall.github.io/Fayde/dev/usage/#limit-the-search-time).

## Refit failure

When you run `fayde refit` with a WCS for the frame, the reason identifies where the fit fails:

- If the reason is `too few matches around the given WCS`, Fayde can't fit a WCS to the nearby catalog matches. Check that the starting WCS belongs to this frame.
- If the reason starts with `the refitted WCS did not pass verification`, Fayde can't verify the final fit. Check the prior limits if the reason mentions them.

In either case, use `fayde solve` to search for a solution from scratch. When you use `fayde verify` to score a supplied WCS, check the `accepted` field for the result.

## Previous-frame prediction failure

With `fayde solve --previous-wcs`, the reason can start with `the previous frame's WCS did not pass verification`. This means the prediction fails and Fayde has no other way to search. The rest of the reason tells you which search input or index coverage you need to solve this frame independently.

If the pointing changes between exposures, supply the earlier frame's header with `--previous-header`. Fayde shifts the earlier WCS when it can read the pointing from both headers. For more information, see [Solve the next frame of a pass](https://shaneryall.github.io/Fayde/dev/usage/#solve-the-next-frame-of-a-pass).

## Trailed stars

If you use `--image` and see star trails in the frame, check `mode` in `detection`. A value of `refused` means Fayde sees evidence of trails but measures the sources as points. Read the `reason` in `census` to find out why. For the census reasons, see [Detection report](https://shaneryall.github.io/Fayde/dev/report-fields/#detection-report).

If the image has trails in two directions, use `--trail-angle` with `fayde detect` to specify the expected direction in degrees from +x toward +y. With `fayde solve` or `fayde refit`, supply both `--trail-angle` and `--trail-length` (in pixels) if you know the trail geometry.
