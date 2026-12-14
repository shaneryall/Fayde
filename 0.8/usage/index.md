# Use the command line

To install the `fayde` command, see [Install Fayde](https://shaneryall.github.io/Fayde/0.8/install/index.md). To download a star catalog and connect it, see [Choose and connect a star catalog](https://shaneryall.github.io/Fayde/0.8/catalog/index.md).

## Solve a frame

To solve an image with the local catalog and check the result, follow these steps:

1. In a terminal, pass the FITS image and the catalog to `fayde solve`:

```
fayde solve --image FRAME --catalog CATALOG -o OUTPUT
```

If you used `fayde data download`, omit `--catalog CATALOG` to use the data folder unless a [catalog environment variable](#set-the-catalog-once) takes precedence.

Replace the following:

- `FRAME`: The path to the FITS image, for example `frame.fits`
- `CATALOG`: The path to the star catalog, for example the UCAC4 directory that contains `u4b`. To check it, run `fayde catalog check CATALOG`.
- `OUTPUT`: The path to the WCS file to write, for example `frame.wcs`

The directory of `OUTPUT` must exist, and `OUTPUT` can't be one of the input files. If a path contains spaces, enclose it in quotation marks.

Fayde finds the stars in the image and reads the pointing, pixel scale, observation time, and image size from its header. Fayde then prints a JSON report to standard output.

1. Check the report's `solved` field:
1. When `solved` is `true`, Fayde writes the solution to `OUTPUT` as FITS WCS header cards.
1. When `solved` is `false`, Fayde writes no solution, and the report's `reason` field says why. To find out what to change before you try again, see [Troubleshoot a solve](https://shaneryall.github.io/Fayde/0.8/troubleshoot/index.md).

Fayde returns an exit status of 0 when the run completes, with or without a solution. If the run fails, Fayde returns an exit status of 1 and prints the error to standard error. If the solver fails after Fayde reads the inputs, for example because a zone file that the solve needs is missing, Fayde also prints a JSON report to standard output. That report has `error` set to `true` and the error in `reason`.

For more information about the report fields, see [Solve report](https://shaneryall.github.io/Fayde/0.8/report-fields/#solve-report).

When a run writes no solution, Fayde removes any file that already exists at `OUTPUT`. Fayde keeps the file if it rejects the command before the run starts, if its initial check finds that it can't write to `OUTPUT`, or if `OUTPUT` is one of the input files.

### Set the catalog once

For `fayde solve` and Python's `fayde.Solver()`, you can set `FAYDE_CATALOG` to the path to the catalog. An explicit catalog takes precedence. Without either, Fayde checks the older `FAYDE_UCAC4` variable, then the data folder. For more information, see [Download data for solving](https://shaneryall.github.io/Fayde/0.8/data/index.md). For `fayde data pack`, always supply `--catalog`.

On Linux or macOS, set the variable for the current terminal session:

```
export FAYDE_CATALOG="CATALOG"
```

On Windows, set the variable for the current PowerShell session:

```
$env:FAYDE_CATALOG = "CATALOG"
```

Replace `CATALOG` with the path to the catalog.

### Use your own source list

If you detect the stars yourself, pass a source list with `--sources` in place of the image. A source list is a FITS binary table with `X` and `Y` columns. For the columns that Fayde reads, see the [source list format](https://shaneryall.github.io/Fayde/0.8/source-list/index.md).

To solve a source list, pass it together with the FITS file that has the frame's header:

```
fayde solve --sources SOURCES --header FRAME --catalog CATALOG -o OUTPUT
```

Replace `SOURCES` with the path to the source list, for example `frame.sources.fits`. Fayde uses only the header from the file at `FRAME`.

### Detect stars without solving

To find the stars in an image and write them as a source list, use `fayde detect`:

```
fayde detect --image FRAME -o SOURCES
```

Fayde prints a JSON report with the background, noise, star width, and sources it keeps for solving. The report also lists straight streak candidates, such as satellite streaks, and rejected detections, such as possible hot pixels or cosmic-ray hits. With `-o`, Fayde also writes the sources it keeps to `SOURCES`, in the format that `--sources` reads. For more information about the report fields, see [Detection report](https://shaneryall.github.io/Fayde/0.8/report-fields/#detection-report).

When Fayde measures stars as points and their full width at half maximum (FWHM) is about 1 pixel or less at full resolution, it keeps sources that are too sharp for the usual shape checks. A star this narrow can put nearly all its light in one pixel, so the source list can also include hot pixels and compact cosmic-ray hits.

If your instrument profile has a `charge_transfer` field, add `--instrument PROFILE` so that the report and `SOURCES` hold corrected positions. For more information, see [Correct charge-transfer smear](#correct-charge-transfer-smear).

To list the detection options and their default values, run `fayde detect --help`. The same options work with `fayde solve --image`. The `--detect-threshold` option sets the peak threshold in σ of the filtered image, and its value must be at least 1.5.

If background subtraction clipped many sky pixels to the same minimum value, such as zero, Fayde accounts for the clipping when estimating the background and setting detection thresholds. The clipped-sky model requires floor pixels mixed with sky noise across most of the image's sky tiles. Frames with a constant border and ordinary sky use the standard background estimate.

Tracking a satellite, slewing, or rolling a camera can smear every star during an exposure. Fayde checks each image for this motion and reports its decision in `mode`, which has one of the following values:

- `points`: The stars are points, or trails too short to measure as trails.
- `trails`: Every star is a straight trail of the same length and direction. The `trail` field gives the length and direction, and each source has a position error along the trail (`sigma_along_px`) and across it (`sigma_across_px`). Point-like sources, such as the tracked object, have the class `point` and aren't used to solve the frame.
- `kernel`: Fayde measures the stars with a template learned from the image. A shared curved path uses one template. Field rotation uses templates that vary with position in the image. Each reported position is the center of the star's light over the exposure.
- `refused`: Fayde finds evidence of trails but can't establish a consistent model, so it measures the stars as points. The `census` field gives the reason.

To measure every star as a point, add `--no-trails` to `fayde detect` or `fayde solve`.

If an image measured in `trails` or `kernel` mode gives no solution before the time and hypothesis limits are reached, `fayde solve` retries with point detections. The `retried_as_points` field records the retry outcome in `solved` and the original census in `trails_census`. If the retry fails to read the catalog, the report carries the error and its reason, plus the first attempt's search trace and hypothesis count.

If the first search in `points` or `refused` mode fails, Fayde can try a wider filter. Short trails can break into several peaks, and sharp spots can make the estimated star width too small. Fayde tries a width of about 5.65 pixels when it measures a trail length or estimates a star width of at most 1.5 pixels and the first pass used unbinned pixels and a narrower width.

If the image remains unsolved, Fayde checks whether bright pixels line up along several parallel tracks. When they do, Fayde can make another attempt on a copy of the image. It limits bright peaks that lack support along the tracks, then measures the star width and trail direction again. The report records this step in `retried_after_clipping`. The filter can shorten the measured trails and reduce their flux. Use the original image for photometry.

For trails at least 24 pixels long on the filtered image, Fayde also looks for both ends in the original image. If they agree with the estimated length, Fayde can shift the center by up to 3 pixels along the trail. After the original positions give a solution, Fayde tries one more fit with the new positions. It keeps the new fit only if it passes verification, increases the log odds, reduces the RMS residual and has at least 90% as many matches. Fayde skips this step when the instrument profile corrects for charge transfer.

After a successful clipping retry, look for `detection.original_trail.length_px` to get the median length measured on the original image. Each usable match has an `original_trail` entry in `pairs` with the length and an estimate of the total flux above the background. The estimate assumes nearly uniform brightness along a straight trail. Nearby stars, background gradients and changes in tracking speed can bias it. Check the original image before using the flux.

Set `--fwhm` or `--no-trails` to skip both the wider filter and the clipping step. All searches share the time and hypothesis limits.

The `fayde solve --image` command passes a measured trail to the solver. With `-o`, `fayde detect` records the measured trail in the source list, and `fayde solve --sources` passes that trail to the solver. For more information about the keywords that hold the trail, see [Trail keywords](https://shaneryall.github.io/Fayde/0.8/source-list/#trail-keywords).

If an image shows star trails in more than one direction, give the expected direction with `--trail-angle`, in degrees from +x toward +y. Fayde uses the angle to choose a direction and measures the trail from the image. The `fayde detect` command accepts `--trail-angle` alone. It reports an error if you give `--trail-length` without `--trail-angle`.

With `fayde solve`, `fayde verify`, or `fayde refit`, give `--trail-length` in pixels and `--trail-angle` together, or neither. With `--image`, the angle also guides detection. The two values replace the measured or recorded trail in the solve.

For faint trails, supplying both values lets `fayde solve --image` search along the trail after the other attempts fail. Fayde sums light along the supplied path on the original image, limiting the contribution from each pixel. If the motion is nearly uniform, multiply the angular speed across the image in arcseconds per second by the exposure in seconds and divide by the scale in arcseconds per pixel. Measure the direction in image coordinates from +x toward +y. A reversal of 180° gives the same path.

If bright hits obscure the trails and the search fails, Fayde can try again with those pixels masked. It replaces pixels more than six noise units above the sky with the sky level in the filter. At least 1% of the image pixels must meet this condition.

Both guided searches cover lengths from 16 to 160 pixels. Each requires at least four candidate centers and uses the remaining time and hypothesis budget. Fayde skips both for profiles with charge-transfer or periodic pattern corrections and images with `--fwhm` or `--no-trails`. The default peak threshold is 4σ. The initial position error defaults to 2 pixels for the first guided search and 1 pixel for the masked search. You can set these values with `--detect-threshold` and `--pixel-error`. The report records each search in `retried_with_trail_prior` or `retried_with_masked_trails`.

### Detect streaks without a catalog

To find streaks in an image and save the detection report to a file, use `fayde detect`:

```
fayde detect --image frame.fits > frame.detections.json
```

Read the JSON report's `streaks` array for straight streak candidates, longest first. This command works without a star catalog or WCS. The optional `-o` FITS output contains the stars used for solving, so read streak measurements from the JSON report.

For the fields of each candidate, see [Streak candidates](https://shaneryall.github.io/Fayde/0.8/report-fields/#streak-candidates).

The tracer starts from a detectable elongated peak, so it can miss a faint streak that becomes visible only when integrated along its length. In trailed-star frames, Fayde uses the shared stellar trails as astrometric sources and reports the remaining streak candidates in `streaks`. Treat `cosmic_ray` as a shape flag and the endpoint order as a geometric convention. Object identity and direction of motion require other evidence.

### Specify the pointing and scale

Command-line values take precedence over the instrument profile, which takes precedence over the frame header. To solve an image whose header lacks the pointing or the pixel scale, specify them:

```
fayde solve --image FRAME --ra RA --dec DEC --scale SCALE --catalog CATALOG -o OUTPUT
```

Replace the following:

- `RA` and `DEC`: The right ascension and declination of the image center in degrees
- `SCALE`: The pixel scale in arcseconds per pixel

When you solve a source list without a frame header, Fayde also needs the image size. Add `--width` and `--height`, in pixels, unless the source list has the `IMAGEW` and `IMAGEH` keywords.

To decide whether you need these options, check the frame header. Fayde reads keywords such as the following:

| Information      | Header keywords                                                                                                                                              |
| ---------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| Pointing         | Image center projected through a supported header WCS, otherwise its reference coordinates (`CRVAL1`, `CRVAL2`), `RA` and `DEC`, or `OBJCTRA` and `OBJCTDEC` |
| Pixel scale      | `XPIXSZ` with `FOCALLEN`, the `CD` matrix, `CDELT1` and `CDELT2`, `PIXSCALE`, or `SECPIX`                                                                    |
| Observation time | `JD-OBS`, `MJD-OBS`, or `DATE-OBS`, with `EXPTIME` or `EXPOSURE`                                                                                             |
| Image size       | `NAXIS1` and `NAXIS2`                                                                                                                                        |

If the header has no observation time and you don't set the epoch, Fayde uses the catalog positions at epoch J2000.0 and adds a warning that starts with `no observation time` to the report. To set the epoch, use `--epoch`.

Fayde searches within 2° of the pointing. To change the limit, use `--radius`. To specify the pointing accuracy, use `--pointing-sigma` with the 1σ error in degrees. When that error is at most a sixth of the limit and the pixel scale is known to within 3%, Fayde first searches within 3σ of the pointing. It widens the search to the limit only when it finds no solution there.

To ignore the pointing and pixel scale from a WCS in the frame header, for example a WCS that another plate solver wrote, add `--no-header-wcs`. Fayde then reads the header pointing only from `RA` and `DEC`, or from `OBJCTRA` and `OBJCTDEC`.

To list every option and its default value, run `fayde solve --help`.

### Use an instrument profile

An instrument profile is a JSON file with settings that frames from one instrument share: the pixel scale, parity, a rule for deriving the roll from a header keyword, and the pointing accuracy in the frame headers. To use a profile, add `--instrument`:

```
fayde solve --image FRAME --instrument PROFILE --catalog CATALOG -o OUTPUT
```

Replace `PROFILE` with the path to the profile file.

You can omit any top-level profile field. For the fields each rule takes, see [Instrument profile](https://shaneryall.github.io/Fayde/0.8/report-fields/#instrument-profile).

The repository contains an example profile, `profiles/example.json`. A release archive has the same file in the extracted archive's `profiles` directory. The example's values are illustrative. To create a profile for your instrument, follow these steps:

1. Copy `profiles/example.json`.
1. Edit the copy with your instrument's values. The `source` field of the example explains the scale and roll values.
1. If your frame headers lack the keywords that `binning` names, delete `binning` from the copy.

Without those keywords, Fayde doesn't use the profile's pixel scale for the frame.

1. If your frame headers lack the keyword that `roll` names, delete `roll` from the copy.

Without that keyword, Fayde doesn't use the profile's roll for the frame.

If you don't know your instrument's values, use Fayde to measure them from its solved frames.

### Calibrate an instrument profile

You don't need another plate solver to calibrate a profile. For the initial solves, you need the pointing in the frame headers and an approximate pixel scale. To create a profile from these solutions, follow these steps:

1. In a terminal, solve at least five frames with an approximate pixel scale:

```
fayde solve --image FRAME --scale SCALE --catalog CATALOG -o WCS
```

Replace the following:

- `SCALE`: The pixel scale in arcseconds per pixel, correct to within 5%
- `WCS`: The path to the WCS file to write, for example `frame.wcs`. Use a different path for each frame.

For each frame whose report has `solved` set to `true`, Fayde writes the solution to `WCS`. More frames give a better profile.

1. In a text file, list only the frames whose report has `solved` set to `true`, with one frame per line. Each line contains the path to the FITS image, a tab character, and the path to its WCS file, in that order.
1. In a terminal, create the profile from the list with `fayde calibrate`:

```
fayde calibrate --solved LIST --roll-keyword ROLL_KEYWORD --binning XBINNING,YBINNING -o PROFILE
```

Replace the following:

- `LIST`: The path to the text file from the previous step
- `ROLL_KEYWORD`: The header keyword that holds the instrument's roll angle in degrees
- `PROFILE`: The path to the profile to write, for example `camera.json`

If the headers have no roll keyword, omit `--roll-keyword`. If the headers don't record the binning in `XBINNING` and `YBINNING`, omit `--binning` or name the keywords that they use.

Fayde prints the profile and writes it to `PROFILE`.

A calibrated profile has the following fields:

| Field                                | Meaning                                                                                                                                            |
| ------------------------------------ | -------------------------------------------------------------------------------------------------------------------------------------------------- |
| `scale_arcsec`, `scale_sigma_arcsec` | The median pixel scale of the solutions and its 1σ uncertainty, in arcseconds per pixel. With `--binning`, this is the scale of an unbinned frame. |
| `parity`                             | The parity of the solutions. Fayde omits this field when the solutions disagree.                                                                   |
| `roll`                               | With `--roll-keyword`, the rule that gives the roll from the roll keyword, with its 1σ error and hard limit in degrees                             |
| `binning`                            | With `--binning`, the binning keywords that you named                                                                                              |
| `pointing_sigma_deg`                 | The 1σ error of the pointing in the headers, in degrees. Fayde omits this field when fewer than five headers have a pointing.                      |
| `charge_transfer`                    | With `--charge-transfer`, the CCD's charge-transfer smear. Fayde omits this field when the frames show no smear.                                   |
| `calibration`                        | The numbers behind these values: frames used, spreads, and largest deviations                                                                      |

You can add the `pointing_radius_deg` and `header_wcs` fields manually. To include `header_wcs` in the profile during calibration, add `--no-header-wcs` to the `fayde calibrate` command.

### Correct charge-transfer smear

A CCD moves each pixel's charge across the chip to its readout. Traps in the silicon hold back part of the charge and release it later, behind the rest. A star's measured position therefore moves away from the readout edge. The shift is larger for stars farther from that edge, and larger for faint stars than for bright ones. The WCS fit can't absorb a shift that depends on brightness, so it remains in the residuals. Radiation damage adds traps over time, so the smear can grow over the years.

To measure the smear, add `--charge-transfer` to the `fayde calibrate` command in [Calibrate an instrument profile](#calibrate-an-instrument-profile):

```
fayde calibrate --solved LIST --charge-transfer --catalog CATALOG -o PROFILE
```

Each line of `LIST` must name the FITS image, not only a header, because Fayde detects the stars again. Fayde matches them to the catalog under each frame's solution, and fits how their residuals depend on brightness and on distance from each edge of the frame. Fayde keeps the result only if the shift is positive and at least five times its uncertainty. If it isn't, Fayde prints a warning and omits the field. Calibration needs at least 200 matched stars.

The `charge_transfer` field has these fields:

| Field               | Meaning                                                                                                                                                                                                                                                  |
| ------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `axis`              | `y` if the charge moves along the columns to a row of the frame, or `x` if it moves along the rows to a column                                                                                                                                           |
| `readout_edge`      | `low` if the charge moves toward row or column 1, or `high` if it moves toward the last row or column                                                                                                                                                    |
| `shift_px`          | The shift in pixels per 1,000 transfers per factor of e (2.718) in flux below `flux_ref`                                                                                                                                                                 |
| `flux_ref`          | The flux, in image units, at and above which Fayde doesn't move a star                                                                                                                                                                                   |
| `per_year`, `epoch` | The change of `shift_px` per year, and the Julian year at which `shift_px` holds. Fayde fits these when at least five dated frames, each with at least six matched stars, span at least 1 year. Frames without an observation time then don't take part. |

For a frame observed in Julian year `t`, the shift is `s` = `shift_px` + `per_year` × (`t` − `epoch`), and never less than 0. Without an observation time, Fayde uses `shift_px`. A star `n` rows or columns from the readout edge, with flux `F`, moves away from that edge by `s` × (`n` / 1000) × ln(`flux_ref` / `F`). A star with a flux of at least `flux_ref` doesn't move. With `readout_edge` set to `high`, Fayde counts `n` from the last row or column, and the star moves toward row or column 1. Fayde removes that shift from every star that it detects: with `fayde solve`, `fayde verify`, or `fayde refit` and `--image`, and with `fayde detect --instrument PROFILE`. Fayde doesn't change the positions in a source list that you give with `--sources`, because it calibrates the term against the flux that its own detection measures.

### Remove a periodic background pattern

Some cameras pick up electronic interference while they read out a frame. The interference adds a wave of fixed frequency to every frame, which appears as fine stripes. Stripes a fraction of the noise high raise the measured noise, so faint stars go undetected. They also line up noise peaks along the stripes, which can make Fayde take a frame of trailed stars for something else.

To find the stripes, add `--periodic-pattern` to the `fayde calibrate` command in [Calibrate an instrument profile](#calibrate-an-instrument-profile):

```
fayde calibrate --solved LIST --periodic-pattern -o PROFILE
```

Each line of `LIST` must name the FITS image. Fayde averages the power spectra of the frames' backgrounds and keeps up to four peaks that stand far above the rest. If it finds none, it prints a warning and omits the field. Otherwise the profile gets a `periodic_pattern` field with a `frequencies` list. Each frequency is a pair of numbers, in cycles per pixel along x and y.

With such a profile, Fayde fits each wave's amplitude and phase in 32 × 32 pixel tiles of every frame, away from the stars, and subtracts the waves before it detects stars. The detection report's `periodic_pattern` field gives the frequencies, the RMS of what Fayde subtracted (`rms`), and each wave's mean amplitude (`amplitude`), in image units. Without such a profile, `periodic_pattern` is `null`. If you give `--periodic-pattern` and `--charge-transfer` together, Fayde subtracts the pattern before it measures the charge-transfer smear.

A frame that is binned differently can have the stripes at another frequency. At a frequency with no stripes, the fitted amplitude is near zero and the frame barely changes.

### Solve without a pointing or scale

With a pointing and a precise pixel scale, Fayde can match pairs of stars against the catalog. Use `--no-index` to skip stored indexes. If pair matching fails, Fayde can still build patterns around the pointing.

When you know the pointing but not a precise scale, Fayde builds patterns from the catalog around the pointing during the solve, for field sizes from 0.125° to 2.83°: frames whose diagonal is 0.125° to 5.7°. It builds only the sizes that no loaded index serves, and only when the pointing radius is at most 15 times the field. A frame with at least one such field size needs no pattern index, and this is how narrow frames solve.

Without a pointing, Fayde needs a pattern index for the frame's size, or the WCS of an earlier frame of the same pass (see [Solve the next frame of a pass](#solve-the-next-frame-of-a-pass)). `fayde data download` fetches a tier set of indexes with its catalog, and `fayde solve` uses it when you give no `--index`. For more information, see [Download data for solving](https://shaneryall.github.io/Fayde/0.8/data/index.md). To build indexes from another catalog, see [Build pattern indexes](https://shaneryall.github.io/Fayde/0.8/index-set/index.md).

To solve with a pattern index and ignore all priors, use `--index` and `--no-priors`:

```
fayde solve --image FRAME --catalog CATALOG --index INDEX --no-priors -o OUTPUT
```

Replace `INDEX` with the path to a pattern index or to the folder of a tier set, for example `allsky`. To use several indexes or sets, add `--index` once for each.

### Solve the next frame of a pass

When you solve the frames of one pass in time order, a solved frame can help solve the next one. Between two frames, a telescope that tracks a target moves the field by about the change in its header pointing, and the roll changes little. Fayde can carry the WCS of a solved frame to the next frame and try it when the search finds nothing. Use this mode when the next frame has too few stars for the search, or when Fayde can't search, for example when the frame has no pointing and no pattern index serves its size.

To solve a frame from an earlier frame of the same pass, follow these steps:

1. Solve the earlier frame and write its WCS:

```
fayde solve --image PREVIOUS --catalog CATALOG -o PREVIOUS_WCS
```

1. Solve the frame with the earlier frame's WCS and header:

```
fayde solve --image FRAME --catalog CATALOG --previous-wcs PREVIOUS_WCS \
  --previous-header PREVIOUS -o OUTPUT
```

Replace the following:

- `PREVIOUS`: The earlier frame's FITS image or header file, for example `frame-041.fits`
- `PREVIOUS_WCS`: The WCS file of the earlier frame's solution, for example `frame-041.wcs`

Fayde predicts the frame's WCS from the earlier one as follows:

- Fayde moves the WCS by the change in pointing between the two frame headers. It reads both pointings the same way, from a header WCS or from the pointing keywords when you add `--no-header-wcs`. An error in the header pointing that both frames share cancels out. The `--ra`, `--dec`, and `--no-pointing` options change the pointing prior, not this shift.
- If the instrument profile has a roll rule, Fayde also turns the WCS by the change in roll between the two headers. Otherwise the WCS keeps its roll.
- Without `--previous-header`, Fayde tries the WCS without moving it. This works only when the two frames point at almost the same place.
- The WCS must be for an image of the same size as the frame. Otherwise Fayde adds a warning to the report and doesn't use the WCS.

If the planned search finds no solution, Fayde tries the predicted WCS as one more hypothesis. It matches stars within 24 pixels, fits the WCS with progressively smaller match radii, and applies the usual verification and hard prior limits. When the prediction succeeds, `method` is `Sequence` and `solved_by_stage` is `previous frame`. The `search` field lists the stages in execution order. The report's `priors` field has a `previous_frame` field with the following values:

| Field                | Meaning                                                                                          |
| -------------------- | ------------------------------------------------------------------------------------------------ |
| `crval_deg`          | The predicted right ascension and declination of the image center, in degrees                    |
| `pointing_shift_deg` | The angle between the two header pointings, in degrees, or `null` when Fayde didn't move the WCS |
| `pointing_origin`    | The header keywords that gave the frame's pointing, or `null`                                    |
| `roll_change_deg`    | The change in roll from the instrument profile's roll rule, in degrees, or `null`                |

### Limit the search time

Search time increases with the area within the pointing radius. The following measurements show exhausted searches of real frames on a 32-core x86_64 Linux computer, with the pixel scale known to 0.1% and the roll unconstrained:

| Pointing radius | Hypotheses until exhausted | Time        |
| --------------- | -------------------------- | ----------- |
| 0.5°            | 250–760                    | 0.01–0.02 s |
| 1°              | 830–2,500                  | 0.02–0.05 s |
| 2°              | 2,900–10,500               | 0.07–0.16 s |
| 4°              | 11,000–40,000              | 0.24–0.62 s |
| 8°              | 47,000–157,000             | 0.9–2.3 s   |

A search with a 1° radius takes about 50 times less work than one with an 8° radius. Frames with hundreds of sources took more than 18 s at an 8° radius. To limit a search, use these options:

- Use `--max-hypotheses` to limit the work independently of the computer's speed.
- Use `--deadline` to limit elapsed search time. For image input the clock starts after the initial source detection. During a retry, Fayde checks the deadline between detection passes and during trail fitting. A step already in progress, such as building a pattern index tier, can take the search past the deadline. An interrupted detection adds a `deadline` stage with zero hypotheses to `search`.

Each `search` stage in the report ends with an `outcome`: `solved`, `exhausted`, `deadline`, `hypothesis limit`, or `retry budget`. When Fayde finds no solution, the report names the stage that a limit stopped.

The retry that `--relax-priors-on-failure` allows has its own budget, so most frames that Fayde can't solve fail in seconds instead of minutes. The retry tests at most 200,000 hypotheses, and fewer on frames with more than 150 sources: 30,000,000 divided by the number of sources. A retry that reaches its budget ends with the outcome `retry budget`. In a very dense star field each hypothesis takes longer to check, so a failing retry can still run for minutes. To bound the time, also use `--deadline`.

## Read the report

When you run `fayde solve` or `fayde refit`, check the `solved` field in the JSON report on standard output:

- When `solved` is `true`, the report gives the solution and how Fayde found it. To state its uncertainty, quote `worst_sigma_arcsec`, the largest predicted radial 1σ position error on a 5 × 5 grid across the frame.
- When `solved` is `false`, the `reason` field says why. To act on it, see [Troubleshoot a solve](https://shaneryall.github.io/Fayde/0.8/troubleshoot/index.md).

Pixel positions in the report are 1-based, as in FITS. For field descriptions, see [Solve report](https://shaneryall.github.io/Fayde/0.8/report-fields/#solve-report).

### Read the detection report

The `fayde detect` command prints the full detection report. In a `fayde solve --image` report, `detection` contains a summary that omits `sources`, `rejected`, and the separate detection `identity`. Check `mode` for the detection method. Its values are `points`, `trails`, `kernel`, and `refused`. In `refused` mode, Fayde measures the stars as points. For more information about these modes, see [Detect stars without solving](#detect-stars-without-solving). For field descriptions and census reasons, see [Detection report](https://shaneryall.github.io/Fayde/0.8/report-fields/#detection-report).

## Check or refit an existing WCS

To check a WCS from any solver against the catalog, use `fayde verify`:

```
fayde verify --image FRAME --catalog CATALOG --wcs WCS
```

To fit the WCS again from the matched stars and write the result, use `fayde refit`:

```
fayde refit --image FRAME --catalog CATALOG --wcs WCS -o OUTPUT
```

Replace the following:

- `WCS`: The path to the WCS file to check, for example `frame.wcs`
- `OUTPUT`: The path to the WCS file to write, which must differ from `WCS`

Both commands also accept a source list: use `--sources SOURCES --header FRAME` in place of `--image FRAME`.

## Find catalog stars at a position

To find catalog stars at positions under a given WCS, use `fayde verify`. Specify pixel positions with `--at`, sky positions with `--at-sky`, or a source list with `--at-sources`.

To check positions from a source list, use `--at-sources`:

```
fayde verify --catalog CATALOG --wcs WCS --header FRAME --at-sources SOURCES
```

To check a pixel position and a sky position at a specified epoch, use `--at` and `--at-sky`:

```
fayde verify --catalog CATALOG --wcs WCS --epoch 2020.89 --at 412.3,88.1 --at-sky 172.5,1.6
```

Pixel positions are 1-based, as in FITS: the center of the first pixel is at (1, 1). Sky positions are the right ascension and declination in degrees.

For each position, the report lists the following:

- The nearest stars at the observation epoch and their separations
- The combined 1σ uncertainty of the position, catalog, and WCS (`--wcs-sigma`)
- The probability of an offset this large or larger if the position is the star (`p_consistent`)
- The probability that some star lies this close to an arbitrary position (`p_chance`)
