<div align="center">

# Fayde

**Verified astrometric plate solving for FITS images.**

[![PyPI](https://img.shields.io/pypi/v/fayde)](https://pypi.org/project/fayde/)
[![crates.io](https://img.shields.io/crates/v/fayde-cli)](https://crates.io/crates/fayde-cli)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24379728.svg)](https://doi.org/10.5281/zenodo.24379728)

[Install](docs/install.md) · [Catalog](docs/catalog.md) · [Command line](docs/usage.md) ·
[Python](docs/python.md) · [Tutorial](docs/tutorials/solve-a-star-field.ipynb) ·
[Changelog](CHANGELOG.md)

</div>

Give Fayde a star-field image. It finds the stars, matches them against a star catalog, and
returns a world coordinate system (WCS) solution with its measured accuracy.

<!-- scripts/make_readme_figures.py makes both animations; its docstring gives the commands. -->

Both animations show `fayde detect` on a synthetic frame, with every mark drawn from its report.
On the left the stars are points, among cosmic-ray hits and three satellite streaks. On the right
every star trails.

<p align="center">
  <img src="docs/images/detect-point-stars.gif" width="49%" alt="A synthetic star field. Fayde
    marks the stars it keeps, the hits it sets aside, and three satellite streaks.">
  <img src="docs/images/detect-trailed-stars.gif" width="49%" alt="A synthetic frame in which
    every star is a short parallel trail, with the trails, point sources and streak candidate
    that Fayde reports.">
</p>

Fayde works as follows:

- Fayde detects the stars itself and sets aside hot pixels, cosmic-ray hits, and satellite
  streaks. The stars can be points, as from sidereal tracking, or trails of one length and
  direction, as when the telescope tracks a satellite. If you have your own detector, pass a
  source list instead.
- Fayde accepts a solution only after it tests the match against the catalog. The report gives
  the odds of the match against chance and the residuals of the fit.
- When the header gives the date of the image, Fayde moves the catalog positions to that date by
  their proper motions.
- With a pointing and a precise pixel scale from the header, Fayde needs only the catalog. With
  a pointing alone and the default 2° pointing radius, it builds patterns from the catalog during
  the solve for images whose diagonal is about 0.18° to 5.7°. Without a pointing, it uses pattern
  indexes, which `fayde data download` fetches with the catalog.
- Fayde runs from the command line and from Python, prebuilt for Linux, macOS, and Windows. Its
  numerical results are the same on every platform, so you can repeat a solve anywhere.

## Limits

Fayde has the following limits:

- The `fayde` command reads FITS images only, and not ones compressed with `fpack`. From Python,
  you can also pass a NumPy array.
- Fayde measures stars as points, as straight trails that share one length and direction, or as
  trails that follow one curved path or turn with field rotation. It measures the stars in other
  trailed frames as points.
- Fayde fits lens distortion as a SIP polynomial, up to order 3 by default and order 9 at most.
  It doesn't fit other distortion models, such as TPV or lookup tables.
- A pattern index serves fields near the width it's built for, so blind solving needs indexes
  that cover the range of field widths that you solve.
- Images narrower than about 0.2° can hold too few UCAC4 stars to solve. A deeper catalog helps,
  such as the Gaia DR3 stars to G = 17 that `fayde data download gaia-dr3-g17` fetches.

## Quick start

> [!IMPORTANT]
> Fayde needs a star catalog on your disk and, for images without a pointing, pattern indexes.
> `fayde data download` fetches both: 4.1 GB of Gaia DR3 stars and indexes for square images
> 0.5° to 4° wide. Gaia data are free for non-commercial use. For other catalogs,
> see [Choose and connect a star catalog](docs/catalog.md).

For more information about virtual environment setup, prebuilt binaries without Python,
or installation with Cargo, see [Install Fayde](docs/install.md).

To install Fayde and solve a frame, follow these steps:

1. <a id="install-the-command-line-tool"></a><a id="install-the-python-package"></a>In a Python
   virtual environment, install Fayde:

   ```bash
   python -m pip install fayde
   ```

   This installs both the `fayde` command and the Python module.

2. <a id="get-the-ucac4-catalog"></a>Download the star catalog and pattern indexes:

   ```bash
   fayde data download
   ```

   The command prints the license of the Gaia DR3 data before it downloads the files.
   Commercial use needs ESA's authorization; for the terms, see
   [Download data for solving](docs/data.md). For other
   catalogs, such as Tycho-2 for images wider than about 1.5°, see
   [Choose and connect a star catalog](docs/catalog.md).

3. Solve a frame:

   ```bash
   fayde solve --image frame.fits -o frame.wcs
   ```

   Replace `frame.fits` with your image and `frame.wcs` with the file to write. Fayde uses the
   downloaded catalog and indexes. It prints a JSON report. When its `solved` field is `true`,
   `frame.wcs` holds the solution as FITS WCS header cards.

   <!-- scripts/make_readme_example.py makes the frame, solves it and prints these fields. -->

   In a separate run, a synthetic frame 2° wide, drawn from Tycho-2 stars and solved with
   `--catalog Tycho2`, gave a report that includes the following fields:

   ```json
   {
     "crval_deg": [
       150.00000372664115,
       20.000005819204553
     ],
     "log_odds": 1403.5860371296367,
     "matches": 119,
     "pixel_scale_arcsec": 7.031247415896758,
     "rms_px": 0.0879558500758101,
     "roll_deg": 12.000294130402699,
     "solved": true,
     "worst_sigma_arcsec": 0.14466623560115577
   }
   ```

   `crval_deg` is the right ascension and declination of the image center, `log_odds` the
   natural logarithm of the odds of the match against chance, and `worst_sigma_arcsec` the
   largest predicted 1σ position error on a 5 × 5 grid that covers the frame. For every field,
   see [Report and profile fields](docs/report-fields.md).

If the downloaded indexes don't cover your image's size, give Fayde the pointing, and the pixel
scale if you know it. If the header lacks them,
[give them on the command line](docs/usage.md#specify-the-pointing-and-scale). For the image
sizes that each kind of search serves, see
[Solve without a pointing or scale](docs/usage.md#solve-without-a-pointing-or-scale).

Some images with a diagonal below about 0.7° need more stars than the default catalog holds. To
download Gaia DR3 stars to G = 17 in the bands of declination around a target, run:

```bash
fayde data download gaia-dr3-g17 --around RA,DEC,RADIUS
```

Replace `RA` and `DEC` with the target's right ascension and declination, and `RADIUS` with the
angular radius around the target that your images cover, all in degrees. Fayde then uses these
stars for images with a pointing whose diagonal is at most 1° or unknown, when the downloaded
bands cover the search region, and the default catalog elsewhere. For more information, see
[Download data for narrow images](docs/data.md#download-data-for-narrow-images).

To locate streak candidates without a catalog, run
`fayde detect --image frame.fits > frame.detections.json`. The report gives pixel endpoints
and flags for each candidate. For more information, see
[Detect streaks without a catalog](docs/usage.md#detect-streaks-without-a-catalog).

## Use from Python

```python
import fayde

solver = fayde.Solver("/path/to/catalog")
report = solver.solve_image("frame.fits")
if report["solved"]:
    cards = report["wcs_cards"]
```

`solve_image` accepts a file path, a NumPy array, or an Astropy HDU. For more information, see
[Use Fayde from Python](docs/python.md).

To see each step of a solve and its output, run the tutorial
[Solve a star field with Fayde](docs/tutorials/solve-a-star-field.ipynb) in Google Colab or
Jupyter.

## Documentation

| Page | What it covers |
|---|---|
| [Install Fayde](docs/install.md) | Prerequisites, binaries, checksums, Cargo, and the Python package |
| [Download data for solving](docs/data.md) | The catalog and pattern indexes that `fayde data download` fetches, their license, and the data folder |
| [Choose and connect a star catalog](docs/catalog.md) | Supported catalogs (UCAC4, Tycho-2, Gaia and other tables), downloading, checking, and importing |
| [Use the command line](docs/usage.md) | Solving, detection, source lists, instrument profiles and their calibration, search limits, the report's fields, and checking a WCS |
| [Use Fayde from Python](docs/python.md) | The `Solver` class, `detect`, and how options map from the command line |
| [Solve a star field with Fayde](docs/tutorials/solve-a-star-field.ipynb) | A notebook for Google Colab or Jupyter: download Gaia stars, make a test image, find its stars, and solve it with and without a pointing |
| [Troubleshoot a solve](docs/troubleshoot.md) | Find the reported `reason` and see what to change for the next attempt |
| [Build pattern indexes](docs/index-set.md) | Indexes for blind solving |
| [Report and profile fields](docs/report-fields.md) | The fields of the solve and detection reports, and of the instrument profile |
| [Source list format](docs/source-list.md) | The FITS table that `--sources` reads |
| [Catalog file format](docs/fcat.md) | The `.fcat` file that `fayde catalog import` writes |
| [Versioning](docs/versioning.md) | What counts as a breaking change, and how options are deprecated |
| [Contribute to Fayde](CONTRIBUTING.md) | Reporting bugs, building from source, tests, and the rules for changes |

For the changes in each version, see the [changelog](CHANGELOG.md).

## Cite Fayde

If you use Fayde in work that leads to a publication, cite it as described in
[`CITATION.cff`](CITATION.cff), with the version that you used. A solved `.wcs` file records the
version, and the commit when it's known, in its comment cards.

## License

Fayde uses the GNU General Public License, version 3 or later. For license terms and
attribution, see [`LICENSE`](LICENSE) and [`NOTICE`](NOTICE). Versions 0.3.0 to 0.3.2 were
released under the Apache License 2.0 and stay under it. If you redistribute Fayde, include both
files. For the licenses of the bundled Rust crates, see
[`THIRD-PARTY-LICENSES.md`](THIRD-PARTY-LICENSES.md).

## Author

[Shane Ryall](https://shaneryall.com) is a Canadian AI
researcher and engineer working across artificial
intelligence, defence, space systems and scientific
computing.

- Website: https://shaneryall.com
- GitHub: https://github.com/shaneryall
