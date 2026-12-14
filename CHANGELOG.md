# Changelog

Versioning rules: `docs/versioning.md`.

Versions up to 0.2.1 were development versions and were not published; their notes are kept
because the index files and their hashes date from 0.1.0.

## Unreleased

- The Python source distribution includes the benchmark script and solve report schema
  used by its tests. The `fayde-fits` crate includes its synthetic FITS files.
- Each CLI archive includes a CycloneDX inventory of the binary's Rust dependencies in
  `fayde.cdx.json`.
- Validate JSON reports from `fayde solve` against `docs/reference/solve-v1.schema.json`.
- `solve` and `refit` protect catalog and pattern index files inside input folders when
  writing or removing a WCS file. Charge-transfer calibration also protects the input catalog.
- When an image retry searches but finds no solution, the report gives the reason from the
  last search. The Python report types include the measurements from the original image and
  the fields for guided searches.
- Guided trail searches can refit a solution when weak detections raise the position error.
  The report adds `detection.fit_source_limit` when the second fit wins. Rust users can call
  `fayde_solve::solve_auto_after_with_ranked_refit`.
- For faint trails, give `fayde solve --image` or Python's `Solver.solve_image` the expected
  trail length and angle. If earlier searches fail, Fayde can sum light along that path and
  retry, even when clipping leaves most pixels at the same value. The report adds
  `retried_with_trail_prior`. Rust users can call `fayde_detect::guided_trails`.
- When bright hits obscure faint trails, Fayde can mask the hits and search again along the
  supplied trail. The report adds `retried_with_masked_trails`. Rust users can select
  `GuidedFilter::Mask` with `fayde_detect::filter_guided_trails`.
- Image solves can stop during a retry's trail detection when the search deadline expires.
  The report names the interrupted stage. Rust users can set a deadline with
  `fayde_detect::detect_until`.
- After clipping, image solves estimate trail lengths and fluxes from the original image
  for suitable matches. See `pairs[].original_trail` and `detection.original_trail`. Rust users
  can call `FrameTrail::original_photometry`.
- After solving a filtered image, Fayde can refine long trail centers from both ends in the
  original image. The report counts the shifts in `detection.recentered_trails`. For Rust
  users, see `Detection::recenter_clipped_trails` and `solve_auto_after_with_centers`.
- When many bright spots hide the direction of star trails, `fayde solve --image` and Python's
  `Solver.solve_image` can retry on a filtered copy. The report adds `retried_after_clipping`.
  Rust users can apply the filter with `fayde_detect::suppress_trail_clutter`.
- When short trails or sharp spots interfere with star detection, `fayde solve --image` and
  Python's `Solver.solve_image` can retry with a wider filter after a failed search. The retry
  uses the remaining time and hypothesis budget. The report adds `retried_with_wider_filter`.
- Breaking change. Rebuild indexes made directly from text tables. Fayde now checks the table
  contents as well as the file name to avoid using an index from a different table.
- The table reader keeps columns aligned when a quoted field contains a separator or a line
  break, or when the first field in a tab-separated row is empty. Import affected tables again
  and rebuild their indexes.
- `fayde index build` refuses to overwrite catalog files. When you resume a tier build, it
  checks the catalog fingerprint and reference epoch if available. Fayde rejects tiers whose
  field of view differs from the manifest and skips indexes with no patterns during a solve.
- Solve reports give the catalog's reference epoch and include its fingerprint when available.
  The Rust `Catalog` trait adds default methods `reference_epoch` and `fingerprint`.
- Opening a pattern index takes less than a second and about 66 MB of memory, because Fayde
  maps the pattern table from the file instead of copying it. Processes that use the same index
  share it in the operating system's file cache. On a 20-core 64-bit Arm Linux computer, opening
  `allsky-1.0.fidx` took 0.17 s instead of 84 s and 18.8 GB. Solutions are unchanged, and a
  lookup takes 2 to 3% longer.
- Opening an index no longer recomputes its content hash. `fayde index info FILE --verify`
  reads the whole file and checks it. For Rust users: `Index::open` and `Index::verify` are
  new, `PatternTable::slots` and `probe` yield `Slot` values, and `slot_count` and `slot` are
  new.
- Breaking change. `fayde index build` defaults to format 3, which changes index bytes and hashes.
  Earlier Fayde versions can't read format 3; for them, build with `--format 2`. You can keep
  using format 2 indexes or convert them with `fayde index convert <file> -o <file>`. Format 3
  sorts patterns by shape and preserves the stars, patterns, and matches. `allsky-1.0.fidx` takes
  6.05 GB instead of 17.2 GB, and on one core its mean lookup time is 3.2 ms instead of 18.4 ms
  (about 5.7 times faster). Format 3 stores the k-d tree in the index. Fayde reads the stars
  and the tree directly from the mapped file. Opening `allsky-1.0.fidx` took 0.01 s and used
  3 MB in format 3. In format 2, it took 0.17 s and used 66 MB. For sizes, times, and hashes,
  see `docs/index-set.md`. In Rust, `Index::table` returns an `Option` and gives `None` for
  format 3. `BuildError` adds the `File` variant. `Index::stars` now returns a `StarTable` in
  place of a slice. `Index::star_tree` now returns a `StarTree` in place of a reference to a
  `KdTree`. The new APIs are `Index::sorted`, `Index::sorted_patterns`, `Index::pattern_count`,
  `build_sorted_from_catalog`, and `write_sorted`.
- With a pointing prior, a format 3 lookup skips patterns far from the pointing and returns the
  same matches inside the lookup region. A pointing radius of 2 degrees reduced the mean lookup
  time on one core from 2.7 ms to 0.08 ms in `allsky-1.0.fidx`. In 150 solves using the header
  pointing, no scale prior, and both all-sky indexes, the pattern-hash stages averaged 0.56 s per
  frame, down from 2.58 s. All solutions stayed the same. For Rust users: `Index::lookup_in` and
  `Region` are new.
- A blind solve could accept a wrong field when a few sources with very small position errors,
  such as hot pixels, fixed the fit by themselves. Fayde now scores each match on its
  leave-one-out offset. On 400 real frames, the same frames solved at the same centers, with and
  without hints. Frames with only four stars and no roll prior solve less often.
- Tier sets. `fayde index build --fov LO:HI -o FOLDER` builds one index for each field of view
  from LO to HI degrees that is a whole power of √2 degrees, with a manifest (`index-set.json`).
  Run again, it keeps each tier that the manifest lists with the same options. `fayde solve
  --index FOLDER` and Python's `Solver(indexes=[FOLDER])` load every tier. `docs/index-set.md`
  recommends an all-sky set from 0.707° to 2.828° (3.2 GB) in place of `allsky-1.0.fidx` and
  `allsky-1.3.fidx`. For Rust users, `fayde_index::set` is new.
- Several indexes are searched together. With a pixel scale, the index whose field of view is
  nearest in ratio to the image diagonal divided by √2 goes first, instead of the one nearest the
  diagonal. Without one, each image pattern is looked up in every index before the next, instead
  of one index after another, widest first. On 400 real frames with no pointing or scale and a
  set of five indexes, the median search for a solved frame took 6.1 ms instead of 65 ms, and 389
  frames solved instead of 384.
- Smaller pattern indexes. `fayde index build` defaults to `--oversampling 10` instead of 100,
  and a blind search forms patterns from the 32 best-ranked sources instead of 16. The
  recommended all-sky set takes 3.2 GB and builds in about 3 minutes with 3.4 GB of memory;
  built with `--oversampling 100`, it takes 27.7 GB and 32 minutes with 35 GB. On 171 real
  frames wider than 1°, the default set solved 161, and the set built with `--oversampling 100`
  solved 166. A build without `--oversampling` gives new content hashes; indexes built before
  keep working.
- `fayde data download` fetches a catalog and the pattern tier set built from it in one command,
  into Fayde's data folder: `FAYDE_DATA`, else the platform's folder for user data. With no
  `--catalog` or `FAYDE_CATALOG`, commands use that catalog, and `fayde solve` and Python's
  `fayde.Solver()` add its tier sets unless given `--index`, `--no-index` or `indexes=[]`. The
  default download, 4.1 GB, holds Gaia DR3 to G = 15 and tiers for square images 0.5° to 4°
  wide; on 171 real frames wider than 1° it solved 159, against 161 with UCAC4 and the same
  tiers. Gaia data are CC BY-NC 3.0 IGO: the download prints the license and credit before it
  downloads any file and saves them beside the files. It resumes, and keeps a file only once its
  length and a hash of every byte match the release; `--verify` reads the files already there
  again. `fayde data` shows what the folder holds, and `fayde data pack` writes a release for a
  mirror. For Rust users, `fayde_api::data`, `Solver::open_with_data` and
  `FcatCatalog::verify` are new; in Python, `fayde.data_dir()` is new and `Solver`'s `indexes`
  defaults to `None`.
- Narrow images. A frame with a pointing and a diagonal of 0.125° to 5.7° needs no pattern
  index for its size: after the pair seeds and the loaded indexes, the solve builds patterns from
  the catalog around the pointing for the field sizes from 0.125° to 2.83° that no loaded index
  serves, when the pointing radius is at most 15 times the field. The data release adds
  `gaia-dr3-g17`, Gaia DR3 to G = 17 in 36 tiles of 5° of declination (3.9 GB);
  `fayde data download gaia-dr3-g17 --around RA,DEC,RADIUS` fetches the bands around a target.
  A frame with a pointing whose diagonal is at most 1°, or of unknown size, uses that deeper
  catalog when it holds the region around the pointing, and the default catalog answers any
  search beyond the downloaded bands. On 71 public frames with diagonals of 0.22° to 0.63°,
  Fayde solved 66 with the pointing and scale, against 55 with G = 15 alone, and 63 with the
  pointing only; none of the solutions that had a reference was wrong. For Rust users, `Catalog`
  gains `covers` and `mag_limit`, and `fayde_catalog::Fallback` is new.
- `fayde catalog split FILE.fcat -o FOLDER` writes a catalog as tiles, one `.fcat` file per band
  of declination, with a manifest (`catalog-set.json`), and `--catalog` takes the folder. A
  search reads only the bands it touches. A cone search that needs a missing band fails, naming
  the command that downloads it for tiles from a data pack, and a search of the whole sky needs
  every band. Tiles keep every star's identifier. `fayde data pack` packs such a folder for a
  release. For Rust users, `fayde_catalog::tiles` is new.
- Breaking change for pattern indexes built from `.fcat` files. An `.fcat` file's identity is its
  name and data release, such as Gaia DR3, instead of its fingerprint, so indexes built from one
  file serve the same release at another magnitude limit or in tiles. Rebuild indexes built from
  an `.fcat` file that has a release; a file imported without `--release` still pairs by its
  fingerprint.
- A regional pattern index (`fayde index build --region`) builds about 30 times faster with
  about a fortieth of the memory, and the same patterns: a 1° region of a 0.177° tier from Gaia
  DR3 to G = 15 took 0.04 s and 9 MB instead of 1.38 s and 400 MB.
- `fayde data download` refuses a data release whose pack or file names aren't portable names,
  whose text holds control characters, or that gives two packs one name, before it prints any of
  them.

## 0.7.0 (2026-12-05)

- Catalogs other than UCAC4. `--catalog <path>` (and `FAYDE_CATALOG`) takes a UCAC4
  directory, a Tycho-2 directory (`tyc2.dat.00` … with `suppl_1.dat`), a CSV or other text star
  table such as a Gaia download, or an `.fcat` file; Fayde works out which it is. `--ucac4` and
  `FAYDE_UCAC4` still work as older names, and Python's `fayde.Solver` takes `catalog` (or
  `ucac4`).
- `fayde catalog check <path>` says what catalog is at a path, whether it is complete, which
  image widths it suits and how much of the sky it covers, and prints the commands that fix it,
  such as the `curl` commands for missing UCAC4 zones.
- `fayde catalog import <table> -o <file.fcat>` turns a star table into a file that opens fast and
  reads only the cells a cone needs. Columns are found by their usual names or named with `--ra`,
  `--dec`, `--mag`, `--pmra`, `--pmdec`, `--id`; `--epoch` and `--mag-limit` are optional. The file
  stores each star in 24 bytes, or in 16 bytes with `--no-ids`, which numbers stars by their place
  in the file instead of keeping their identifiers. Positions are stored to 0.302 mas, proper
  motions to 0.025 mas/yr (beyond ±819.175 mas/yr, exactly), magnitudes to 0.001, and errors to
  4.4%. All-sky Gaia DR3 to G = 15 (36.9 million stars) takes 0.89 GB, and to G = 16 (78.0 million
  stars) 1.87 GB. In 1,000 cones of 0.5° to 3° on the G = 15 catalog, the file returned the same
  9,375,620 stars as the catalog without rounding.
- `fayde catalog import` takes `--release`, `--source`, `--credit`, and `--license`, and keeps them
  in the file. `fayde catalog check` shows those given, and whether the file stores identifiers.
  `--source` replaces the table's path in the file, for a file that you give to others.
- `docs/catalog.md` gives ESA's terms for Gaia DR3 data (CC BY-NC 3.0 IGO, with ESA's authorization
  needed for commercial use), the credit line, the acknowledgment, and the papers to cite.
- A pattern index is refused, with the command that builds a matching one, when it was built
  from another catalog than the one given.
- `docs/catalog.md` is now "Choose and connect a star catalog": which catalog suits which
  image width, how to download each, and troubleshooting.
- `fayde catalog download tycho2 DIR` and `fayde catalog download ucac4 DIR` download Tycho-2
  (170 MB; 528 MB once decompressed) or UCAC4 (8.9 GB) from VizieR with `curl`, decompress
  Tycho-2, check every file and print the `--catalog` path to use. Running it again resumes an
  interrupted download and keeps the files that are complete; `--mirror URL` names another
  server with VizieR's layout.
- `fayde catalog import` takes a Tycho-2 directory. The `.fcat` file opens in about 0.1 s, where
  Tycho-2's text files take about 1.5 s at every run.
- `fayde catalog check`: a directory that holds several catalogs is refused with their names,
  instead of one of them being used; the `--catalog` and `FAYDE_CATALOG` lines it prints give
  absolute paths; its fixes for missing files name `fayde catalog download`; the commands for
  missing UCAC4 index files create their directory. Widths are rounded up to half degrees above
  1°, so Tycho-2 suits images wider than about 1.5°, as `docs/catalog.md` says. Sizes are in
  decimal units (UCAC4: 8.9 GB, not 8.3 GB in binary units labeled GB).
- A command run without a catalog says so first, not after warnings about the frame.
- `docs/index-set.md` is now "Build pattern indexes", with a recipe for wide fields from
  Tycho-2.
- `docs/fcat.md` describes the `.fcat` catalog file, and the versioning rules now count a
  change to its format as breaking. An `.fcat` file of another format version is refused with
  what to do: import the catalog again, or use the Fayde that made the file.
- A tutorial notebook, `docs/tutorials/solve-a-star-field.ipynb`, runs in Google Colab or
  Jupyter. It downloads Gaia DR3 stars, makes a test image with cosmic-ray hits, hot pixels and
  a satellite streak, finds the stars, solves the image with and without the header's pointing,
  and compares each solution with the true WCS.
- The retry that `--relax-priors-on-failure` allows has a budget: at most 200,000 hypotheses,
  and 30,000,000 divided by the number of sources on frames with more than 150. Without one, a
  frame that couldn't be solved could search for minutes. A retry that reaches its budget ends
  with the new stage outcome `retry budget`. On an archive of real frames, every frame the retry
  solved before still solves with the same solution, and the time spent in failing retries fell
  by 74%.
- When hot pixels or radiation hits hide too many stars to learn a curved path, a frame whose
  stars visibly curve is refused rather than measured as straight trails.

## 0.6.0 (2026-12-01)

- Sequence mode: solve a frame from a solved frame of the same pass. With
  `fayde solve --previous-wcs PREV.wcs --previous-header PREV.fits` (Python `previous_wcs` and
  `previous_header`), Fayde moves the earlier frame's WCS by the change in header pointing
  between the two frames, as a rotation of the sphere so that it holds near the poles, and turns
  it by the change in roll when the instrument profile has a roll rule. When the usual search finds
  nothing, Fayde tries the result, matching the stars within 24, then 12, 6 and 3 px, as one
  hypothesis that must pass verification and the prior limits like any solution, and fit its
  matches with an error-scale factor of at most 3. The prediction is also tried when there is
  nothing else to search (no pointing and no index). Frames the search solves are unchanged. On
  a real archive of 46,215 trailed frames, it solved 45 frames the search could not.
  The report's `method` is `Sequence`, the stage `previous frame`, and `priors.previous_frame`
  describes the prediction. A WCS of another image size is not used, with a warning. On an
  archive of real frames tracking satellites, 1,639 of 3,103 frames
  without a solution had a solved frame of the same pass within 2 minutes, and refitting the
  neighbor's WCS moved by the pointing change solved 211 of 927 such frames in a test. Without
  the new options, solves are unchanged. For Rust users, `SolveRequest` gains `previous`,
  `SolveMethod` gains `Sequence`, `RequestOptions` gains `previous` (a `PreviousFrame`), and
  `fayde_wcs::carry_wcs` makes the prediction.

## 0.5.0 (2026-11-25)

- Periodic background patterns. An instrument profile's `periodic_pattern` field lists the
  frequencies of stripes from readout pickup; Fayde fits their amplitude and phase in 32 × 32
  pixel tiles and subtracts them before detection. `fayde calibrate --periodic-pattern` finds
  the frequencies from the frames' power spectra. The detection report gains
  `periodic_pattern`. On 193 real frames from one camera, whose stripes hold
  about 18% of the background variance, frames tracking satellites solved 77 of 84 (66 without)
  and frames whose stars are points 109 of 109, as before.
- Charge-transfer smear. An instrument profile's `charge_transfer` field takes the CCD's
  smear out of the positions Fayde detects: traps displace faint stars away from the readout,
  more the farther they are from it. `fayde calibrate --charge-transfer --ucac4 DIR` fits it
  from solved frames (the readout axis and edge too), with its growth per year when five or
  more dated frames span a year. It applies to `--image`, `fayde detect --instrument` and
  Python `detect`/`solve_image`; source lists given with `--sources` are left as they are. The
  detection report gains `charge_transfer` (`null` without a term) and, per star,
  `charge_transfer_px`. On 175 solved real frames from one camera (not in the
  repository), the offset between faint and bright stars at the top rows fell from 0.29
  to 0.04 px, the error scale of frames whose stars are points from 1.52 to 1.32, and no
  frame stopped solving.

## 0.4.0 (2026-11-21)

### Added

- Trailed stars from an image. When every star is a straight trail of one length and direction
  (the telescope tracked a satellite or slewed), `fayde detect`, `--image` and
  `fayde.detect`/`solve_image` measure the stars as trails. A trail census decides `points`,
  `trails` or `refused` from two independent estimates and a regional check, an aimed filter
  finds the trails, and one fit per trail gives its position with errors along and across it.
  Trails shorter than 7 FWHM are left to the point detector. On 109 real frames whose stars are
  points the star lists are unchanged; on 84 real frames tracking satellites, 66 solve (9
  before). Design and measurements: `docs/design/streak-detection.md`.
- The detection report gives `mode`, `census`, `trail`, `sigma_along_px` and `sigma_across_px`.
  The tracked object comes out as class `point`, and `fayde solve --image` passes the measured
  trail to the solver.
- `--trail-angle` (Python `detect(trail_angle=)`) chooses among trail directions.
  `fayde detect -o` writes the trail into the source list (`TRAILLEN`, `TRAILANG`), and
  `fayde solve --sources` reads it back.
- Stars smeared along a curved path are detected with an empirical template, and field rotation
  with templates that vary across the image. The detection report adds `kernel` mode and a
  `kernel` field with the template's dimensions, star count, path length, bend and region count.
- A frame measured in `trails` or `kernel` mode that gives no solution before reaching the time and
  hypothesis limits is solved again with its stars measured as points (`fayde solve --image`, Python
  `solve_image`). The report's `retried_as_points` says so, and describes the first attempt if the
  retry ends in an error.
- `--no-trails` (`fayde detect`, `fayde solve`; Python `no_trails`) measures every star as a
  point, skipping the trail census.
- The trail census holds up against cosmic rays and background structure. On frames crowded with
  radiation hits, it masks sharp charge deposits and keeps narrow tracks out of the direction vote.
  On those frames, and when the first census finds no trail among bright elongated sources, a second
  census takes anchors from bright sources after a finer local background and any strong periodic
  pattern are removed. On 30 simulated trailed frames with 80–1,000 hits per cm² per second, or a
  smooth background field of 5–20 ADU on 5 ADU noise, the census finds trails on all 30, with the
  direction within 0.09°.
- On frames whose stars all trail, radiation hits don't set the stars' width. When the round
  peaks are as narrow as hits, and the elongated peaks along the frame's trail direction are
  more than twice as wide, detection takes the trails' width across the trail. Hits are flagged
  by comparing their sharpness with that width: on simulated track-rate frames, 120 of 120.
  A hit isn't reported as a tracked object, the tracked object is reported at its position with
  its flux, and roughly collinear trails aren't traced as a satellite streak, whose light is
  even along its length.
- `Solver.solve_detection(report)` in Python solves a `fayde.detect` report directly. Its
  positions are FITS 1-based, which `Solver.solve` takes only with `origin=1`; passing them
  without it moved the solution by a pixel.
- `FAYDE_UCAC4` names the catalog directory when `--ucac4` is left out, and for
  `fayde.Solver()` with no directory.

### Changed

- For Rust users of `fayde-detect`, `fayde-api` and `fayde-fits`, these changes are breaking:
  `DetectOptions`, `Detected`, `Detection` and `SourceList` gain fields, `Class` gains `Point`,
  and `FrameMode` gains `Kernel`.
- Catalog errors say to download the zone again.

## 0.3.3 (2026-11-21)

### Added

- The README and `CITATION.cff` give the DOI of the archived releases,
  [10.5281/zenodo.24379728](https://doi.org/10.5281/zenodo.24379728).
- Each release file has a build attestation from GitHub. To check that a download was built
  from the tagged source by Fayde's release workflow, run `gh attestation verify` (see
  `docs/install.md`).

### Changed

- Fayde 0.3.3 and later are licensed under the GNU General Public License, version 3 or later
  (`GPL-3.0-or-later`). Versions 0.3.0 to 0.3.2 stay under the Apache License 2.0. Using Fayde
  is unchanged; distributing a modified Fayde, or software that includes it, now requires the
  GPL's terms. Contributions are accepted under the terms in `CONTRIBUTING.md`.

### Fixed

- `fayde calibrate` takes each frame's header pointing at the centre of the image it solved,
  using the image's size when the header does not give it, as image and source-list solves
  have done since 0.3.2.

## 0.3.2 (2026-11-19)

- Header coordinates whose last field reads exactly 60, such as `RA = '20:29:60.0'` (59.96 s
  rounded up by the writer), are read as the next minute instead of being rejected; an RA of
  exactly 24 hours is 0. Before, such a frame lost its header pointing and, without an index, was
  not searched at all: 80 of 46,219 frames in a real archive. A decimal RA or DEC written with
  padding, such as `RA = ' 12.5'`, is read as degrees; before, the padding made it read as
  hours.
- Distortion is fitted only where the stars support it. A SIP order is kept only if no lower
  order predicts held-out cells of the frame as well. When the hint has a scale or roll, a
  solution with distortion is fitted again as TAN with its scale and roll free; a TAN outside
  the hint's limits that fits the sources at least as well means no solution, and one inside
  them is kept if its posterior odds are higher. Before, a hint whose scale was wrong by more
  than its limits, or matches with errors in one region, could give a solution bent by up to
  146 px in the corners.
- Image and source-list solves use the WCS position of the delivered frame centre, including
  for cropped images. `--header` and `fayde calibrate` read the metadata of image extensions.
  North-pole TAN headers use the FITS default orientation. Eighth- and ninth-order SIP
  solutions write inverse polynomials that Fayde can read back.
- Streak photometry masks bright stars that cross a streak. The report marks affected streaks
  with `photometry_masked`; their flux includes an estimate for the covered ridge, and their SNR
  uses only unmasked samples. For Rust users, `fayde_detect::Streak` gains the field
  `photometry_masked`.
- Distortion tune-ups honour the hypothesis cap, an expired pair-seed search stops before
  reading the catalogue, and relaxed-prior timings include both attempts. Legacy indexes keep
  their verified file hash in the solution provenance. `fayde verify` ignores the request's
  priors, as documented.
- `-o` may not name any input: `fayde detect` refuses its `--image`, and `fayde calibrate`
  its `--solved` list and every frame and WCS the list names. `fayde calibrate -o` writes the
  profile atomically.
- A detection threshold below 1.5σ is refused: it kept noise peaks with no light, reported as
  stars with negative flux.
- When the stars' FWHM is at most one pixel at full resolution, Fayde keeps bright sources
  that are too sharp for the usual shape checks; hot pixels and compact cosmic-ray hits can then
  reach the source list. On simulated frames of FWHM 0.45 and 0.6 px, completeness rose from
  0.23–0.84 to 0.98–1.00 with purity 0.98–1.00. Source lists for 2 px FWHM frames are
  unchanged.
- Detection estimates the sky background of frames that background subtraction clipped at a
  floor, such as zero, by fitting each tile as a left-censored normal. On a simulated frame with
  90% of the sky at the floor, 95 of 579 detections were stars before and 100 of 100 after.
  On 35 real frames with 25–36% of their pixels at zero, all still solve; the fit residual
  fell on 31 (median 0.40 to 0.35 px) and solutions moved by at most 0.14″. Constant padding
  alone leaves the standard background estimate in use.
- The stars' width is no longer taken from a crowd of cosmic-ray hits: in the histogram of
  sizes, a mode at least three quarters as tall as the tallest counts as the stars' when it is
  the widest, dip or not.
- A warning when no observation time is found (catalogue positions at J2000.0). The
  `IMAGEW`/`IMAGEH` cards of `wcs_cards` are whole 80-character cards, so the cards join into a
  header.
- Python: an image passed with `header=None` uses the header of its HDU, and arrays are
  converted to 32-bit floats once instead of through a 64-bit copy.
- Comments that restated the code are removed from the source, scripts and workflows.
- All 109 real point-source frames of the test set solve with 0.3.1 and with 0.3.2.

## 0.3.1 (2026-11-17)

- `pip install fayde` also installs the `fayde` command. It runs the same code as the release
  binary (`fayde-cli` is now a library as well, with `fayde_cli::run`), so a solve finds the same
  solution either way; only the timings in the report differ.
- Solving is faster, with the same results to the last bit. Measured on 109 real frames, one
  thread: a solve with a pointing and a scale takes 6.0 ms on average, from 22.5 ms; with a
  pattern index and a pointing, 2.3 ms from 18.8 ms; with no priors, 1.9 ms from 3.7 ms.
  - The catalogue stars of a pointing prior are read as hypotheses need them. Only the brightest
    stars of the prior's cone are read for seeding; the fainter ones are read around each
    hypothesis that passes the pre-filter. A 2° prior around a 0.6° frame is 46 frame areas, and
    reading all of it was most of a solve. A consequence: a missing zone file is an error when a
    seed or a hypothesis needs it, no longer whenever it lies inside the prior.
  - The UCAC4 cone search works out each star's direction once, not three times, and decides
    the cone from it; the exact separation is computed only for a star at the cone's edge.
  - The pair-seed table is sorted only where a lookup reaches it; sources are matched to
    reference stars on a grid of cells; a fit projects each star from its unit vector.
- A pointing known better than its hard limit is searched close in first. When the pointing's
  1σ (`--pointing-sigma`, or the instrument profile) is at most a sixth of the limit, pair seeds
  look within 3σ of the pointing and widen to the limit only when that finds nothing. Measured
  on 146 real source lists: 8.7 ms per list at a 2° limit, 1.1 ms at 0.25°. With the default σ
  (a quarter of the limit) nothing changes.
- `fayde calibrate` writes an instrument profile from frames Fayde has solved: scale, parity,
  the roll rule for a header keyword, and the pointing's 1σ. A profile needs no other solver:
  solve some frames with their header pointing and a nominal `--scale`, then calibrate.
- Instrument profiles can carry `pointing_sigma_deg`, `pointing_radius_deg` (the hard limit, in
  place of `--radius`) and `header_wcs` (`false`: do not read the pointing or scale from a WCS
  in the header).
- `--no-header-wcs` (Python: `no_header_wcs=True`) reads the pointing from `RA`/`DEC` or
  `OBJCTRA`/`OBJCTDEC` only, for headers whose WCS may be another solver's solution.
- `fayde compare` builds its requests as `fayde solve` does and takes `--instrument`,
  `--no-header-wcs` and `--hinted-only`. It reports how far apart Fayde's solutions with priors
  and blind are; another solver's WCS in the frame file is a second opinion.
- A UCAC4 copy without `u4i/u4index.unf` is searched by RA in each zone file, which is in RA
  order, instead of read whole: a solve that took 350 ms takes 6 ms, as with the index. Keep
  `u4hpm.dat`, which holds the proper motions of the fastest stars.
- New in the library: `Catalog::cone_brightest` (the n brightest stars of a cone; a catalogue
  can override it to rank by magnitude before working out positions), `brightest_first`,
  `Ucac4Catalog::cone_hits_ra_search`, `TanWcs::vector_to_pixel`, `Wcs::vector_to_pixel`,
  `TangentPlane`, `KdTree::any_within`, `Header::without_wcs`, `calibrate_profile` and
  `RequestOptions::no_header_wcs`.

## 0.3.0 (2026-11-16)

The first public release: on GitHub, PyPI and crates.io.

- Giving neither `--sources` nor `--image` (or both) is reported before anything else runs, so
  like every command-line mistake it leaves an existing `-o` file in place. `--help` now says
  which errors come with a JSON report (from the moment the inputs are read) and which are on
  stderr only.

- Source lists are Fayde's own format, named for what they are: `--sources` (and
  `--at-sources`) replace `--xyls` (and `--at-xyls`), which are still accepted. The file is
  unchanged in substance, a FITS binary table with `X`, `Y` and optional columns, so earlier
  files still read; by convention it is named after its frame, `frame.sources.fits`. Lists that
  Fayde writes are labelled `EXTNAME = 'SOURCES'`, and giving an image where a source list is
  expected (or the reverse) is reported as such. In the library, `read_xylist`/`write_xylist`/
  `Xylist` are `read_sources`/`write_sources`/`SourceList`.

- Fayde finds the stars itself when given a FITS image instead of a source list:
  `fayde solve|verify|refit --image frame.fits` (the image's header is used for the priors
  unless `--header` is given), `fayde detect --image frame.fits [-o frame.sources.fits]`, and
  `fayde.detect(...)` / `Solver.solve_image(...)` in Python (a path, a 2-D array or an Astropy
  HDU). For point sources (sidereal tracking or stare). FITS images of every `BITPIX` are read
  (not fpack-compressed ones). Detection options: `--fwhm`, `--detect-threshold`,
  `--saturation`, `--gain`, `--max-sources`; `SATURATE` and `GAIN`/`EGAIN` are read from the
  header.

- The detector (crate `fayde-detect`) is Fayde's own design, `docs/design/detection.md`. It
  needs no settings: it measures the stars' width and matches its filter to it (wide stars are
  binned), and sets its threshold from one noise peak per frame. Each star gets a position, a
  1σ position error and a star probability from one closed-form fit at its peak. Hot pixels
  and cosmic-ray hits are set aside, saturated stars are centred from their clipped region, and
  streaks are traced and reported with their ends, angle, width and flux; nothing on a streak
  is handed to the solver. It is built for difficult frames: the star width is the widest
  distinct size among compact sources (radiation hits can outnumber stars), each peak is tested
  against a ring around it (stray light), and narrowness is judged against the stars' own
  narrow axis (frames smeared by a drift). 2 to 7 ms per megapixel on one core, the same bits
  on every machine. Its work is bounded on hostile input (a width far larger than the frame,
  a saturation level in the background, a frame saturated all over). The detection report gains `classes`, `streaks`, `rejected` (what was set
  aside) and, per source, `p_star` and `class`; `sources` is the list handed to the solver.

- `fayde verify` no longer touches the path given with `-o`. It names the option as unused, as
  before; 0.2.0 and 0.2.1 then went on to delete a file at that path when the check failed or
  produced no solution.
- Solved `.wcs` files name the commit as well as the version in their comment cards.
- Releases are built by GitHub Actions: the `fayde` command and Python wheels for Linux, macOS
  and Windows, every file run on its platform before it is published, with `SHA256SUMS`.
- `THIRD-PARTY-LICENSES.md` holds the licences of the Rust crates compiled into binaries and
  wheels; both carry it.
- Metadata for crates.io and PyPI. The Fayde crates require exactly their own version of each
  other, and each carries `LICENSE`, `NOTICE` and a README.

## 0.2.1 (2026-11-16)

- `-o`: any failed run (an unreadable input, a wrong catalogue directory, a solver error, no
  solution, a failed write) leaves no file at the output path. An error before the solve used to
  leave an earlier run's WCS there, where it would pass for this frame's.
- `-o` naming one of the run's inputs (`--wcs`, `--xyls`, `--header`, `--instrument`,
  `--ucac4`, an `--index`) is refused before anything runs. `fayde refit --wcs a.wcs -o a.wcs`
  with no solution used to delete the WCS it was given.
- `fayde_core::fsutil` is internal (hidden from the documentation, not covered by the
  versioning rules).

## 0.2.0 (2026-11-16)

Fixes from a review with hostile inputs. Several change what Fayde does with input it used to
accept, so this is a minor release (see the versioning rules). Index bytes and content hashes are
unchanged from 0.1.0. On a real 146-frame comparison set the header-prior solve rate and
agreement are identical to 0.1.1.

- No panic on extreme or non-finite WCS and pixel values (`fayde verify --at 1e308,1e308`, a
  `NaN` SIP coefficient): `pixel_to_sky` is defined for every input, and a non-finite header
  number is an error naming the keyword.
- A damaged `u4i/u4index.unf` is reported as such instead of crashing a cone search.
- `fayde index build` checks its parameters and its output path before the catalogue scan.
  Rejected now: a lattice of more than 1e9 fields (`--oversampling 1e12`), a non-finite
  `--mag-limit`, an epoch outside 1800 to 2200.
- A closed stdout pipe (`fayde solve ... | head -1`) ends quietly instead of panicking.
- `CROTA2` (with `CDELT`, no CD or PC matrix) is applied; such a WCS was read unrotated.
- Epochs outside 1800 to 2200 are clock errors: from a header (`MJD-OBS` holding a Julian Date,
  an unset `DATE-OBS`) they are skipped with a warning; from `--epoch` they are an error.
- `-o`: the output path is checked before solving, the report is printed before the file is
  written, a failed write leaves no temporary file, and a run that finds no solution removes a
  file already at that path instead of leaving an earlier WCS there.
- Header pointing: coordinates the header declares as FK4 or of another equinox are not used
  (with a warning); a right ascension out of range is rejected instead of wrapped; the first
  card of a repeated keyword is used, as in cfitsio and Astropy (it was the last).
- Options dropped by `--no-priors` or `--no-pointing`, and options `fayde verify` and
  `fayde refit` do not use, are named in `warnings` or on stderr instead of ignored in silence.
- `--max-sip-order` above 9 is an error (the SIP convention's limit).
- Error messages name the file they are about.
- Temporary files (the `-o` write check, `.wcs` and index writes) are created with
  `O_CREAT|O_EXCL` under unpredictable names: an existing file or symlink at that name is never
  followed or truncated, and a failed write removes only the file Fayde created.
- The example instrument profile is `profiles/example.json`; the catalogue cross-check reads
  `ucac4_oracle.json`.

## 0.1.1 (2026-11-16)

- Licence: Apache-2.0 (was `MIT OR Apache-2.0`, provisional). `LICENSE`, `NOTICE` and
  `CITATION.cff` added; wheels and binary archives carry them.
- Index set built and its content hashes published (`docs/index-set.md`):
  1.0° `1ddf14fa50ad59dd`, 1.3° `4ad74722223054e1`. Index bytes unchanged from 0.1.0: the
  builder identity stored in an index (`fayde_index::BUILDER`) now changes only when the
  index-building code does, not with every crate version, so a patch release keeps every hash.
- Python: `py.typed`, typed reports (`fayde.Report`, `fayde.AtReport`), checked with
  `mypy --strict` in CI.
- `fayde solve|verify|refit --help` and `fayde index build --help` list options with defaults.
- The commit id is recorded in builds from `git archive` source archives (`.git_archival.txt`).
- `fayde compare` reads headers as `fayde solve --header` does.
- Solved `.wcs` files ask for a citation in their comment cards.

## 0.1.0 (2026-11-16)

First release: solve, verify (including `--at`), refit; Python bindings; identical index bytes
on macOS, Linux and Windows; Linux binaries and wheels.
