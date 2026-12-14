# Use Fayde from Python

To install the package, see [Install the Python package](https://shaneryall.github.io/Fayde/dev/install/#install-the-python-package). For a complete example that you can run in Google Colab or Jupyter, see the tutorial [Solve a star field with Fayde](https://shaneryall.github.io/Fayde/dev/tutorials/solve-a-star-field/index.md).

To open the catalog and the indexes only once, reuse one solver for every frame. To find the stars in an image and solve it, create the solver and call `solve_image`:

```
import fayde

solver = fayde.Solver("/path/to/catalog")
report = solver.solve_image("frame.fits")
if report["solved"]:
    cards = report["wcs_cards"]
```

Replace `/path/to/catalog` with the path to your star catalog, such as a UCAC4 or Tycho-2 directory or a Gaia CSV file, and `frame.fits` with the path to your FITS image. If the `FAYDE_CATALOG` environment variable contains the path to the catalog, you can omit the catalog argument: `fayde.Solver()`. If neither `FAYDE_CATALOG` nor the older `FAYDE_UCAC4` variable is set, `fayde.Solver()` opens the catalog and tier sets that `fayde data download` put in the data folder, which `fayde.data_dir()` returns. For more information, see [Download data for solving](https://shaneryall.github.io/Fayde/dev/data/index.md).

The `image` argument accepts the path to a FITS file, a 2-D NumPy array, or an Astropy HDU. For an array, pass the frame's header with `header`. You can use Fayde without NumPy or Astropy.

If you detect the stars yourself, pass their positions to `solve`. In this example, `x`, `y`, and `flux` are sequences of the source positions and fluxes from your detector, and `hdr` is the image header. The `indexes` and `instrument` arguments are optional. Each entry of `indexes` is the path to a pattern index file or to the folder of a tier set. To solve the frame from these positions, check the WCS, fit the WCS again, and find catalog stars at the source positions, use these methods:

```
solver = fayde.Solver("/path/to/catalog")
report = solver.solve(x, y, flux=flux, header=hdr, deadline=5.0)
if report["solved"]:
    cards = report["wcs_cards"]
    check = solver.verify(x, y, cards, header=hdr)
    refit = solver.refit(x, y, cards, header=hdr)
    stars = solver.stars_at(cards, x, y, header=hdr)
```

The `verify` method checks the WCS against the catalog without changing it. The `refit` method fits the WCS again from the matched stars. It returns the same report fields as `solve`, including `wcs_cards` when it finds a solution.

The `solve`, `verify`, and `refit` methods take `x` and `y` as 0-based positions, as NumPy and Astropy index pixels. If your positions are 1-based, as in FITS, pass `origin=1`. These methods also accept the following optional sequences, with one value for each source:

- `flux`: The integrated flux in any linear unit
- `sigma_px`: The 1σ position error in pixels
- `p_star`: The prior probability that the source is a real star, from 0 to 1
- `truncated`: Whether the frame edge or a mask cuts the source, as booleans or as 0 and 1

Fayde ignores `sigma_px` values that aren't positive and `p_star` values outside that range. In `flux`, `sigma_px`, and `p_star`, NaN means that the source has no value.

To find the stars in an image without solving it, use `fayde.detect`:

```
detection = fayde.detect("frame.fits")
sources = detection["sources"]
```

The `x` and `y` positions in the detection report are 1-based, as in FITS. To solve these sources, pass the report to `solve_detection`:

```
report = solver.solve_detection(detection, header=hdr)
```

The `solve_detection` method passes the image size and each source's position, flux, `sigma_px`, `p_star`, and `truncated` value to the solver. If the report identifies star trails, the method also passes the measured trail unless you give `trail_length` and `trail_angle`. It doesn't read the image header, so pass the header with `header`. If you pass the detection report's positions to `solve` without `origin=1`, Fayde interprets each coordinate as 1 pixel larger than its actual value.

If an image shows star trails in more than one direction, give the expected direction to `fayde.detect` with `trail_angle`, in degrees from +x toward +y. Fayde still measures the trail from the image. With `solve_image`, give `trail_length` and `trail_angle` together. The angle guides detection, and the two values replace the measured trail in the solve. For lengths of 16 to 160 pixels, the solver can also use both values to [search for faint trails](https://shaneryall.github.io/Fayde/dev/usage/#detect-stars-without-solving) after earlier attempts fail. Check `retried_with_trail_prior` and `retried_with_masked_trails` in the report to see which searches ran.

The Python interface follows the command line:

- The `solve`, `solve_detection`, `solve_image`, `verify`, and `refit` methods take the command-line options under the same names with underscores, such as `pointing_sigma` and `relax_priors_on_failure`. In Python, run `help(fayde)` to list them. The `detect` function and the `stars_at` method have their own options. To list those options, run `help(fayde.detect)` and `help(fayde.Solver.stars_at)`.
- The `solve_image` method also takes the options of `detect`, such as `detect_threshold`, which must be at least 1.5.
- Input coordinates `x` and `y` of `solve`, `verify`, `refit`, and `stars_at` are 0-based unless you pass `origin=1`. Pixel fields in the reports, including the source positions from `detect`, are 1-based, as in FITS and in the command-line report.
- The `header` argument accepts a dictionary, a list of header cards, or an `astropy.io.fits.Header`. The WCS argument of `verify`, `refit`, and `stars_at` accepts the same types, as do the `previous_wcs` and `previous_header` options of the solve methods. To solve the next frame of a pass, pass the earlier frame's `wcs_cards` and header with these options. For more information, see [Solve the next frame of a pass](https://shaneryall.github.io/Fayde/dev/usage/#solve-the-next-frame-of-a-pass).
- The `instrument` argument accepts a profile dictionary or the path to a profile file. The `detect` function also takes `instrument` or `instrument_path`. During detection, Fayde applies the profile's `charge_transfer` and `periodic_pattern` corrections. For more information, see [Correct charge-transfer smear](https://shaneryall.github.io/Fayde/dev/usage/#correct-charge-transfer-smear) and [Remove a periodic background pattern](https://shaneryall.github.io/Fayde/dev/usage/#remove-a-periodic-background-pattern).
- The report is a dictionary with the same fields as the command-line JSON report. For more information about these fields, see [Solve report](https://shaneryall.github.io/Fayde/dev/report-fields/#solve-report).
- An invalid option raises `ValueError`. A solver failure raises `fayde.FaydeError`, which stores the report in its `report` attribute.
- Fayde releases the global interpreter lock (GIL) while it solves, so threads can share one `Solver`.
