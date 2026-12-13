//! The `fayde` command line. The `fayde` binary is the entry point: it passes its arguments to
//! [`run`], which returns the exit status, 0 on success and 1 on an error printed to stderr.
//!
//! [`run`] prints help for `--help` and the version for `--version`, and dispatches `solve`,
//! `verify`, `refit`, `detect`, `calibrate`, `catalog`, `data`, `index build`, `index convert`,
//! `index info`, `bench`, and `compare` to `fayde-api` and the other Fayde crates. The Python
//! package uses the same entry point for its `fayde` command.

use std::{collections::HashMap, time::Instant};

use fayde_index::{
    build_from_catalog_with_progress, build_sorted_from_catalog,
    set::{self, SetManifest},
    BuildParams, Index,
};

mod bench;
mod calibrate_cmd;
mod catalog_cmd;
mod compare;
mod data_cmd;
#[cfg(feature = "fuzzing")]
#[doc(hidden)]
pub use data_cmd::check_data_index;
mod detect_cmd;
mod download;
mod solve_cmd;

pub fn run(args: &[String]) -> u8 {
    if args.iter().any(|a| a == "--help" || a == "-h") || args.is_empty() {
        let help = match args.first().map(String::as_str) {
            Some("solve" | "verify" | "refit") => REQUEST_HELP,
            Some("index") if args.get(1).is_some_and(|a| a == "build") => INDEX_BUILD_HELP,
            Some("index") if args.get(1).is_some_and(|a| a == "convert") => INDEX_CONVERT_HELP,
            Some("detect") => DETECT_HELP,
            Some("calibrate") => CALIBRATE_HELP,
            Some("catalog") => catalog_cmd::HELP,
            Some("data") => data_cmd::HELP,
            _ => USAGE,
        };
        return finish(out(help));
    }
    if args.iter().any(|a| a == "--version" || a == "-V") {
        return finish(out(&format!(
            "fayde {} ({})",
            env!("CARGO_PKG_VERSION"),
            fayde_api::commit()
        )));
    }
    let result = match args
        .iter()
        .map(String::as_str)
        .collect::<Vec<_>>()
        .as_slice()
    {
        ["index", "build", rest @ ..] => index_build(rest),
        ["index", "convert", rest @ ..] => index_convert(rest),
        ["index", "info", file] => index_info(file, false),
        ["index", "info", file, "--verify"] | ["index", "info", "--verify", file] => {
            index_info(file, true)
        }
        ["catalog", rest @ ..] => catalog_cmd::run(rest),
        ["data", rest @ ..] => data_cmd::run(rest),
        ["bench", rest @ ..] => bench::run(rest),
        ["compare", rest @ ..] => compare::run(rest),
        ["detect", rest @ ..] => detect_cmd::run(rest),
        ["calibrate", rest @ ..] => calibrate_cmd::run(rest),
        ["solve", rest @ ..] => solve_cmd::run(rest, solve_cmd::Mode::Solve),
        ["verify", rest @ ..] => solve_cmd::run(rest, solve_cmd::Mode::Verify),
        ["refit", rest @ ..] => solve_cmd::run(rest, solve_cmd::Mode::Refit),
        _ => Err(USAGE.to_string()),
    };
    finish(result)
}

fn finish(result: Result<(), String>) -> u8 {
    match result {
        Ok(()) => 0,
        Err(e) => {
            eprintln!("fayde: {e}");
            1
        }
    }
}

pub(crate) fn out(text: &str) -> Result<(), String> {
    use std::io::Write;
    let mut stdout = std::io::stdout().lock();
    match writeln!(stdout, "{text}").and_then(|()| stdout.flush()) {
        Ok(()) => Ok(()),
        Err(e) if e.kind() == std::io::ErrorKind::BrokenPipe => Ok(()),
        Err(e) => Err(format!("stdout: {e}")),
    }
}

pub(crate) fn check_output_path(path: &str) -> Result<(), String> {
    let p = std::path::Path::new(path);
    if p.is_dir() {
        return Err(format!("{path}: is a directory"));
    }
    let dir = match p.parent() {
        Some(d) if !d.as_os_str().is_empty() => d,
        _ => std::path::Path::new("."),
    };
    let (_, probe) = fayde_core::fsutil::create_temp_beside(p)
        .map_err(|e| format!("{path}: cannot write in {}: {e}", dir.display()))?;
    let _ = std::fs::remove_file(&probe);
    Ok(())
}

pub(crate) fn check_output_against_input(
    path: &str,
    input: &str,
    name: &str,
) -> Result<(), String> {
    if let (Ok(output), Ok(input)) = (std::fs::canonicalize(path), std::fs::canonicalize(input)) {
        if output == input {
            return Err(format!("-o {path} is {name}: write elsewhere"));
        }
    }
    Ok(())
}

const USAGE: &str = "usage:
  fayde index build --catalog <path> --fov <deg> -o <file> [--epoch <year>] [--mag-limit <m>]
                    [--stars-per-fov <n>] [--oversampling <x>] [--patterns-per-field <n>]
                    [--stars-per-field <n>] [--pattern-stars-per-fov <n>] [--min-edge <deg>]
                    [--region <ra,dec,r>] [--format <2|3>]
  fayde index convert <file> -o <file>
  fayde index info (<file> | <folder>) [--verify]
  fayde detect --image <frame.fits> [-o <frame.sources.fits>] [detection options]
  fayde solve  (--sources <frame.sources.fits> | --image <frame.fits>) [--catalog <path>] [request options]
               [--index <a.fidx | set>]... [--previous-wcs <prev.wcs> [--previous-header <prev.fits>]]
               [-o <out.wcs>]
  fayde verify (--sources <frame.sources.fits> | --image <frame.fits>) [--catalog <path>] --wcs <in.wcs> [request options]
  fayde verify --catalog <path> --wcs <in.wcs> (--at <x,y>... | --at-sky <ra,dec>... | --at-sources <file>)
               [--header <frame.fits>] [--epoch <year>] [--pixel-error <px>] [--wcs-sigma <arcsec>]
               [--search-radius <arcsec>] [--max-stars <n>]
  fayde refit  (--sources <frame.sources.fits> | --image <frame.fits>) [--catalog <path>] --wcs <in.wcs> [request options]
               [-o <out.wcs>]
     detection options (with --image): --fwhm <px> --detect-threshold <sigma> --saturation <adu>
       --gain <e/adu> --max-sources <n> (--trail-angle also guides detection)
     request options: --header <frame.fits> --instrument <profile.json> --width <px> --height <px>
       --ra <deg> --dec <deg> --radius <deg> --pointing-sigma <deg>
       --scale <arcsec/px> --scale-sigma <fraction>
       --roll <deg> --roll-sigma <deg> --roll-max <deg> --parity negative|positive
       --trail-length <px> --trail-angle <deg> --epoch <year> --deadline <s> --max-sip-order <n>
       --pixel-error <px> --accept-log-odds <x> --max-hypotheses <n>
       --no-priors --no-pointing --no-header-wcs --search-outside-pointing
       --relax-priors-on-failure
  fayde calibrate --solved <list> [--roll-keyword <KEY>] [--binning <XKEY>[,<YKEY>]]
                  [--name <text>] [--no-header-wcs] [-o <profile.json>]
                  [--charge-transfer --catalog <path>] [--periodic-pattern]
  fayde compare --catalog <path> --index <a.fidx>[,<b.fidx>] --frames <frames.json> [--limit <n>]
                [--instrument <profile.json>] [--no-header-wcs] [--hinted-only] [--deadline <s>]
  fayde bench --catalog <path> --index <file> [--frames <n>] [--seed <n>] [--size <px>] [--scale <arcsec/px>]
              [--image-mag <m>] [--deadline <s>] [--pattern-sources <n>]
  fayde data [--dir <folder>]
  fayde data download [<pack>] [--fov <lo>:<hi>] [--around <ra,dec,r>] [--dir <folder>] [--mirror <url>] [--verify]
  fayde data pack --catalog <file.fcat> --index <set folder> -o <folder> [--name <name>] [--default]
  fayde data pack --catalog <tile folder> -o <folder> [--name <name>]
  fayde catalog download (tycho2 | ucac4) <directory> [--mirror <url>]
  fayde catalog check <path>
  fayde catalog import (<table.csv> | <Tycho-2 directory>) -o <stars.fcat> [--ra <col>] [--dec <col>] [--mag <col>] [--epoch <year>]
  fayde catalog split <stars.fcat> -o <folder> [--band <deg>]
  --catalog <path> is a UCAC4 or Tycho-2 directory, an .fcat file, or a CSV star table (see
  docs/catalog.md); `fayde catalog download tycho2 Tycho2` gets one, and
  `fayde catalog check <path>` says whether a catalogue is ready. It may be left out
  when the environment variable FAYDE_CATALOG names it. --ucac4 and FAYDE_UCAC4 are older names.
  Each command lists its options and defaults with --help.";

const REQUEST_HELP: &str =
    "fayde solve  (--sources <frame.sources.fits> | --image <frame.fits>) [--catalog <path>] [options] [--index <a.fidx | set>]...
             [--previous-wcs <prev.wcs> [--previous-header <prev.fits>]] [-o <out.wcs>]
fayde verify (--sources <frame.sources.fits> | --image <frame.fits>) [--catalog <path>] --wcs <in.wcs> [options]
fayde verify --catalog <path> --wcs <in.wcs> (--at <x,y> | --at-sky <ra,dec> | --at-sources <file>)...
fayde refit  (--sources <frame.sources.fits> | --image <frame.fits>) [--catalog <path>] --wcs <in.wcs> [options]
             [-o <out.wcs>]

Once the inputs are read, the report (JSON) goes to stdout for every outcome: a solution, an
abstention, or a solver error (with \"error\": true). A mistake on the command line or an
unreadable input is reported on stderr only. The exit status is 1 for any error, 0 otherwise.
Priors come from, in order: these options, the instrument profile, the frame header.

Inputs
  --image <frame.fits>     a FITS image: Fayde finds the stars (see fayde detect --help for the
                           detection options); its header is used unless --header is given
  --sources <frame.sources.fits>
                           a source list from your own detector: a FITS binary table with
                           X, Y (FITS pixels, first pixel centre at 1, 1); optional FLUX,
                           SIGMA or SIGMA_PX, P_STAR, TRUNCATED; --xyls is an older name
  --catalog <path>         star catalogue: UCAC4 or Tycho-2 directory, .fcat file, or CSV
                           table (docs/catalog.md); --ucac4 is an older name. Default:
                           FAYDE_CATALOG, else the data folder's catalogue (fayde data)
  --index <a.fidx | set>   pattern index, or a tier set's folder; repeat for several (solve
                           only; needed without a pointing or a previous frame's WCS, or
                           when patterns built at solve time don't serve the image: see
                           docs/usage.md). Default: the tier sets in the data folder built
                           from the catalogue
  --no-index               solve with the catalogue alone, without the data folder's sets
  --header <frame.fits>    frame header: pointing, scale, epoch, size, binning
  --instrument <json>      instrument profile (scale, parity, roll rule, binning rule,
                           pointing uncertainty); fayde calibrate writes one
  --width, --height <px>   image size              default: source list IMAGEW/IMAGEH, else header
Pointing
  --ra, --dec <deg>        pointing centre         default: header
  --radius <deg>           hard limit              default: profile, else 2
  --pointing-sigma <deg>   1-sigma                 default: profile, else radius/4
                           (a 1-sigma of a sixth of the limit or less: the search starts
                           within 3 sigma and widens to the limit if that finds nothing)
  --no-pointing            drop the pointing only (keep scale, roll, parity)
  --no-header-wcs          do not read the pointing or scale from a WCS in the header (it
                           may be another solver's solution): RA/DEC or OBJCTRA/OBJCTDEC only
  --search-outside-pointing  search beyond the limit if nothing is found inside
Scale, roll, parity
  --scale <arcsec/px>      pixel scale             default: profile, else header
  --scale-sigma <fraction> 1-sigma                 default 0.02 (profile: its own)
  --roll <deg>             roll                    default: profile rule (1-sigma 0.5, limit 3)
  --roll-sigma, --roll-max <deg>  override either source's 1-sigma and hard limit
  --parity negative|positive                       default: profile
  --no-priors              drop every prior
  --relax-priors-on-failure  retry once with wider hard limits, within a budget of hypotheses
Frame
  --trail-length <px> --trail-angle <deg>
                           shared trail, measured from +x toward +y. Sets the uncertainty
                           along truncated trails. With solve --image, lengths from 16 to
                           160 pixels can guide a retry after other searches fail.
                           --no-trails or --fwhm disables this retry.
  --epoch <year>           Julian year, 1800-2200  default: header (mid-exposure), else 2000
Search and fit
  --pixel-error <px>       centroid 1-sigma of sources without SIGMA     default 1.0
  --accept-log-odds <x>    acceptance threshold    default ln(1e9) = 20.7
  --max-hypotheses <n>     hypothesis budget       default 5000000
  --deadline <s>           search time including retries, after initial image detection
                           default: no limit
  --max-sip-order <n>      highest SIP order tried (BIC chooses), up to 9   default 3
Sequence (solve only)
  --previous-wcs <prev.wcs>  solved WCS of an earlier frame of the same pass and image size:
                           tried as one hypothesis if the planned search finds no solution
                           (method Sequence, stage \"previous frame\")
  --previous-header <prev.fits>  that frame's header (a FITS image or header file): the
                           WCS moves by the change in header pointing between the two
                           frames, and turns by the change in roll when the profile has a
                           roll rule                    default: none (the WCS is not moved)
Output
  -o <out.wcs>             solved WCS with provenance comments (solve, refit). A run that
                           writes none (no solution, or an error once the options are
                           accepted) removes a file already at that path. It may not name
                           an input of the run.
verify --at
  --wcs-sigma <arcsec>     radial 1-sigma of the WCS (a solve's worst_sigma_arcsec) default 0
  --search-radius <arcsec> stars reported within   default 30
  --max-stars <n>          stars per position      default 3";

const CALIBRATE_HELP: &str = "fayde calibrate --solved <list> [options] [-o <profile.json>]

Writes an instrument profile (for --instrument) from frames Fayde has solved: the pixel scale,
the parity, the rule that gives the roll from a header keyword, and how far the header's
pointing is from the solved frame centre. Values are medians of the solutions, so a few poor
solutions do not move them; at least 5 solved frames are needed, and more are better.

A profile needs no other solver. Solve some frames with the pointing from their headers and a
nominal scale (fayde solve --scale <arcsec/px> ... -o frame.wcs), then calibrate from those.

  --solved <list>          text file, one solved frame per line: the frame's FITS file (for
                           its header), a tab, the WCS file of its solution; # starts a comment
  --roll-keyword <KEY>     header keyword with the instrument's own roll, degrees: the profile
                           gets the rule roll = offset + sign x KEY       default: no roll rule
  --binning <XKEY>[,<YKEY>]  header keywords of the binning factors: the profile's scale is
                           then the unbinned one                           default: none
  --name <text>            the profile's name
  --no-header-wcs          measure the header pointing from RA/DEC or OBJCTRA/OBJCTDEC, not a
                           WCS in the header, and make the profile tell the solver the same
  --charge-transfer        also fit the CCD's charge-transfer smear (faint stars displaced
                           away from the readout edge): the listed FITS files must be the
                           images; needs --catalog. Detection options (--fwhm ...) apply
  --periodic-pattern       also find stripes from readout pickup (a wave of fixed frequency in
                           every frame's background), to subtract before detection; the listed
                           FITS files must be the images
  --catalog <path>         star catalogue, for --charge-transfer; --ucac4 is an older name
  -o <profile.json>        also write the profile to a file

The profile goes to stdout. Its \"calibration\" member holds the numbers behind it: frames
used, spreads, worst deviations.";

const DETECT_HELP: &str = "fayde detect --image <frame.fits> [-o <frame.sources.fits>] [options]

Finds stars in a FITS image as points, straight trails, or stars smeared along curved
paths. Prints a JSON report with the settings, mode (points, trails, kernel, refused),
census, trail or kernel measurements, stars' width, background, noise, and sources with
position (FITS 1-based), error (along and across the trail too), flux, star probability and
class, the streaks traced (ends, angle, width, flux), and what was set aside (hot pixels,
cosmic-ray hits, anything on a streak, point-like objects in a trailed frame). -o also writes
the sources as a source list for --sources, with the trail.
The same detection runs inside `fayde solve|verify|refit --image <frame.fits>`, which also
reads the frame's header from the image unless --header is given.

  --image <frame.fits>        FITS image: BITPIX 8/16/32/64/-32/-64 with BSCALE/BZERO/BLANK,
                              primary HDU or first IMAGE extension (not fpack-compressed)
  --fwhm <px>                 stellar FWHM                     default: measured from the image
  --detect-threshold <sigma>  peak threshold, filtered image   default: one noise peak per
                              frame (about 5 for 4 megapixels)
  --saturation <adu>          saturation level                 default: SATURATE, else the
                              level of flat-topped stars
  --gain <e/adu>              gain, for the stars' own noise   default: GAIN or EGAIN, else none
  --max-sources <n>           brightest sources kept           default 2000
  --trail-angle <deg>         expected direction of star       default: none; the trail used
                              trails, from +x towards +y       is measured from the image
  --no-trails                 measure every star as a point, even when the stars are
                              trails (skips the trail census)
  --instrument <profile.json> subtract the profile's periodic pattern and take its
                              charge-transfer smear out of the positions (its other fields
                              are for the solve)                          default: none
  --epoch <year>              observation year, for a smear    default: the header's
                              that changes with time
  -o <frame.sources.fits>     also write the sources as a source list (Fayde's FITS table:
                              X, Y, FLUX, SIGMA, P_STAR, TRUNCATED); name it after the frame";

const INDEX_BUILD_HELP: &str = "fayde index build --catalog <path> --fov <deg> -o <file> [options]
       fayde index build --catalog <path> --fov <lo>:<hi> -o <folder> [options]

  --fov <deg>                     field of view the index serves (required)
  --fov <lo>:<hi>                 a tier set: one index for each field 2^(k/2) degrees from lo
                                  to hi, in <folder> with a manifest; give the folder as --index.
                                  A tier serves frames whose diagonal is 1 to 2 times its field.
                                  Each tier's shortest edge is 4% of its field. Tiers already
                                  built from the same catalog with the same options are kept
  --epoch <year>                  star positions propagated to       default 2025
  --mag-limit <m>                 faintest magnitude                 default none
  --stars-per-fov <n>             stars kept per field of view       default 20
  --pattern-stars-per-fov <n>     brightest of those used in patterns default 20
  --stars-per-field <n>           stars per lattice field            default 12
  --patterns-per-field <n>        patterns per lattice field         default 50
  --oversampling <x>              lattice fields covering each sky point  default 10
  --min-edge <deg>                shortest pattern edge              default 0.05
  --region <ra,dec,r>             regional index (degrees)           default all sky
  --format <2|3>                  pattern index file format          default 3
                                  use 2 for older Fayde versions

An index works only with the catalogue it was built from: give the same --catalog when solving.
Recommended set, sizes and memory: docs/index-set.md. `fayde index info <file>` prints the
content hash that the file states, and for a folder, the set's manifest; with --verify, it
reads every file and checks it.";

const INDEX_CONVERT_HELP: &str = "fayde index convert <file> -o <file>

Writes the pattern index <file> again in format 3, with its patterns sorted by shape: the same
stars, patterns and lookup results in a smaller file. <file> is left as it is. The conversion
sorts about 33.5 million patterns in memory at a time and writes the sorted runs to a folder
beside the output, which it removes at the end.";

/// Patterns sorted in memory at a time by `fayde index convert`: 2²⁵, about 1.3 GB of entries.
const CONVERT_RUN_PATTERNS: usize = 1 << 25;

/// The catalogue path: `--catalog` (or its older name `--ucac4`), else the `FAYDE_CATALOG`
/// environment variable (or the older `FAYDE_UCAC4`), else the catalogue in the data folder that
/// `fayde data download` fills ([`fayde_api::data`]).
pub(crate) fn catalog_path(o: &HashMap<String, String>) -> Result<String, String> {
    match (o.get("catalog"), o.get("ucac4")) {
        (Some(_), Some(_)) => {
            return Err("--catalog and --ucac4 are the same option: give one".into())
        }
        (Some(d), None) | (None, Some(d)) => return Ok(d.clone()),
        (None, None) => {}
    }
    for var in ["FAYDE_CATALOG", "FAYDE_UCAC4"] {
        if let Ok(d) = std::env::var(var) {
            if !d.trim().is_empty() {
                return Ok(d);
            }
        }
    }
    if let Some(dir) = fayde_api::data::data_dir() {
        if let Some(p) = fayde_api::data::default_catalog(&dir.path)? {
            return Ok(p.to_string_lossy().into_owned());
        }
    }
    Err(
        "no star catalogue given: run `fayde data download` once to get one, or add \
         --catalog <path>, or set FAYDE_CATALOG to it. Fayde reads UCAC4, Tycho-2, and star \
         tables such as a Gaia download (docs/catalog.md). To check a catalogue, run: \
         fayde catalog check <path>"
            .into(),
    )
}

pub(crate) fn options(
    args: &[&str],
    known: &[&str],
    flags: &[&str],
) -> Result<HashMap<String, String>, String> {
    let mut out = HashMap::new();
    let mut it = args.iter();
    while let Some(k) = it.next() {
        let key = k
            .strip_prefix("--")
            .or_else(|| k.strip_prefix('-'))
            .ok_or_else(|| format!("unexpected argument '{k}' (see fayde --help)"))?;
        let value = if flags.contains(&key) {
            "1".to_string()
        } else if known.contains(&key) {
            it.next()
                .ok_or_else(|| format!("missing value for {k}"))?
                .to_string()
        } else {
            return Err(format!("unknown option {k} (see fayde --help)"));
        };
        if REPEATABLE.contains(&key) {
            out.entry(key.to_string())
                .and_modify(|v: &mut String| {
                    v.push(LIST_SEP);
                    v.push_str(&value);
                })
                .or_insert(value);
        } else if out.insert(key.to_string(), value).is_some() {
            return Err(format!("{k} given more than once"));
        }
    }
    Ok(out)
}

const REPEATABLE: &[&str] = &["index", "at", "at-sky", "at-sources", "at-xyls"];
pub(crate) const LIST_SEP: char = '\u{1f}';

pub(crate) fn index_paths(o: &HashMap<String, String>) -> Vec<String> {
    o.get("index")
        .map(|v| {
            v.split(LIST_SEP)
                .flat_map(|p| {
                    if std::path::Path::new(p).exists() {
                        vec![p.to_string()]
                    } else {
                        p.split(',').map(|q| q.trim().to_string()).collect()
                    }
                })
                .filter(|p| !p.is_empty())
                .collect()
        })
        .unwrap_or_default()
}

pub(crate) fn num<T: std::str::FromStr>(
    o: &HashMap<String, String>,
    k: &str,
) -> Result<Option<T>, String> {
    o.get(k)
        .map(|v| v.parse().map_err(|_| format!("--{k}: cannot parse '{v}'")))
        .transpose()
}

pub(crate) fn seconds(
    o: &HashMap<String, String>,
    k: &str,
) -> Result<Option<std::time::Duration>, String> {
    num::<f64>(o, k)?
        .map(|v| {
            std::time::Duration::try_from_secs_f64(v)
                .map_err(|_| format!("--{k}: '{v}' is not a valid number of seconds"))
        })
        .transpose()
}

fn check_tile_output(
    out: &str,
    dir: &std::path::Path,
    set: &fayde_catalog::tiles::TileManifest,
) -> Result<(), String> {
    for file in std::iter::once(fayde_catalog::tiles::MANIFEST)
        .chain(set.tiles.iter().map(|t| t.file.as_str()))
    {
        check_output_against_input(
            out,
            &dir.join(file).to_string_lossy(),
            "part of the catalogue",
        )?;
    }
    Ok(())
}

fn check_catalog_output(out: &str, catalog: &str) -> Result<(), String> {
    use fayde_catalog::{open::detect, tiles, tycho2, ucac4, Format};
    use std::path::Path;
    check_output_against_input(out, catalog, "the catalogue")?;
    let Ok(output) = std::fs::canonicalize(out) else {
        return Ok(());
    };
    let Ok((format, path)) = detect(Path::new(catalog)) else {
        return Ok(());
    };
    let same = |p: &Path| std::fs::canonicalize(p).is_ok_and(|p| p == output);
    let collision = match format {
        Format::Fcat | Format::Table => same(&path),
        Format::Tiles => {
            let set = tiles::TileManifest::read(&path).map_err(|e| e.to_string())?;
            return check_tile_output(out, &path, &set);
        }
        Format::Tycho2 => {
            let files = tycho2::Files::find(&path);
            files.main.iter().chain(&files.suppl_1).any(|p| same(p))
        }
        Format::Ucac4 => {
            let zones = if path.join("u4b").is_dir() {
                path.join("u4b")
            } else {
                path
            };
            let aux = zones.parent().unwrap_or(&zones).join("u4i");
            same(&aux.join("u4index.unf"))
                || same(&aux.join("u4hpm.dat"))
                || (1..=ucac4::N_ZONES).any(|z| same(&zones.join(format!("z{z:03}"))))
        }
    };
    if collision {
        return Err(format!(
            "-o {out} is part of the catalogue: write elsewhere"
        ));
    }
    Ok(())
}

fn index_build(args: &[&str]) -> Result<(), String> {
    let o = options(
        args,
        &[
            "catalog",
            "ucac4",
            "o",
            "output",
            "fov",
            "epoch",
            "mag-limit",
            "stars-per-fov",
            "oversampling",
            "patterns-per-field",
            "stars-per-field",
            "pattern-stars-per-fov",
            "min-edge",
            "region",
            "format",
        ],
        &[],
    )?;
    let dir = &crate::catalog_path(&o)?;
    if o.contains_key("o") && o.contains_key("output") {
        return Err("-o and --output are the same option: give one".into());
    }
    let out = o
        .get("o")
        .or_else(|| o.get("output"))
        .ok_or("-o is required")?;
    let fov = o.get("fov").ok_or("--fov is required")?;
    let range = match fov.split_once(':') {
        Some((lo, hi)) => {
            let parse = |v: &str| {
                v.trim()
                    .parse::<f64>()
                    .map_err(|_| format!("--fov: cannot parse '{fov}'"))
            };
            Some((parse(lo)?, parse(hi)?))
        }
        None => None,
    };
    let mut p = BuildParams {
        fov_deg: match range {
            Some((lo, _)) => lo,
            None => num(&o, "fov")?.ok_or("--fov is required")?,
        },
        ..BuildParams::default()
    };
    if let Some(v) = num(&o, "epoch")? {
        p.epoch_year = v;
    }
    p.mag_limit = num(&o, "mag-limit")?;
    if let Some(v) = num(&o, "stars-per-fov")? {
        p.stars_per_fov = v;
    }
    if let Some(v) = num(&o, "oversampling")? {
        p.field_oversampling = v;
    }
    if let Some(v) = num(&o, "patterns-per-field")? {
        p.patterns_per_field = v;
    }
    if let Some(v) = num(&o, "stars-per-field")? {
        p.stars_per_field = v;
    }
    if let Some(v) = num(&o, "pattern-stars-per-fov")? {
        p.pattern_stars_per_fov = v;
    }
    if let Some(v) = num(&o, "min-edge")? {
        p.min_edge_deg = v;
    }
    if let Some(r) = o.get("region") {
        let v: Vec<f64> = r
            .split(',')
            .map(|s| s.trim().parse().map_err(|_| format!("--region: '{r}'")))
            .collect::<Result<_, _>>()?;
        let [ra, dec, rad] = v[..] else {
            return Err("--region needs ra,dec,radius".into());
        };
        p.region = Some([ra, dec, rad]);
    }
    let format = match o.get("format").map(String::as_str) {
        None | Some("3") => 3,
        Some("2") => 2,
        Some(f) => return Err(format!("--format {f}: give 2 or 3")),
    };
    if let Some((lo, hi)) = range {
        if o.contains_key("min-edge") {
            return Err(
                "--min-edge takes one field of view; each tier of a set uses 4% of its field"
                    .into(),
            );
        }
        if format == 2 {
            return Err("a tier set is built in format 3: leave out --format 2".into());
        }
        let tiers = tier_params(&p, lo, hi)?;
        let folder = std::path::Path::new(out);
        for file in tiers
            .iter()
            .map(|t| set::tier_file_name(t.fov_deg))
            .chain([set::MANIFEST.to_string()])
        {
            check_catalog_output(&folder.join(file).to_string_lossy(), dir)?;
        }
        let cat = fayde_catalog::open(dir).map_err(|e| e.to_string())?;
        return build_tier_set(&*cat, &tiers, folder);
    }
    p.validate().map_err(|e| e.to_string())?;
    check_catalog_output(out, dir)?;
    check_output_path(out)?;
    let cat = fayde_catalog::open(dir).map_err(|e| e.to_string())?;
    let t0 = Instant::now();
    let mut progress = |m: &str| eprintln!("[{:>7.1}s] {m}", t0.elapsed().as_secs_f64());
    if format == 3 {
        let index = build_sorted_from_catalog(
            &*cat,
            &p,
            std::path::Path::new(out),
            CONVERT_RUN_PATTERNS,
            &mut progress,
        )
        .map_err(|e| e.to_string())?;
        return print_info(&index, Some(t0.elapsed().as_secs_f64()), false);
    }
    let index =
        build_from_catalog_with_progress(&*cat, &p, &mut progress).map_err(|e| e.to_string())?;
    progress(&format!("writing {out}"));
    index.write(out).map_err(|e| e.to_string())?;
    print_info(&index, Some(t0.elapsed().as_secs_f64()), false)
}

/// The shortest pattern edge of each tier in a set, as a share of its field of view.
const TIER_MIN_EDGE: f64 = 0.04;

/// Build parameters for each tier field from `lo` to `hi` degrees: `template` with the tier's
/// field and shortest edge.
fn tier_params(template: &BuildParams, lo: f64, hi: f64) -> Result<Vec<BuildParams>, String> {
    let fovs = set::tier_fovs(lo, hi);
    if fovs.is_empty() {
        return Err(format!(
            "--fov {lo}:{hi}: no tier field (2^(k/2) degrees: ... 0.5, 0.707, 1, 1.414, 2 ...) \
             lies in the range; widen it"
        ));
    }
    fovs.into_iter()
        .map(|f| {
            let p = BuildParams {
                fov_deg: f,
                min_edge_deg: TIER_MIN_EDGE * f,
                ..template.clone()
            };
            p.validate()
                .map(|()| p)
                .map_err(|e| format!("tier {f:.3}°: {e}"))
        })
        .collect()
}

/// Builds each tier of `tiers` into `dir` that isn't there already with the same parameters,
/// and rewrites the manifest after each one, so an interrupted build resumes.
fn build_tier_set(
    cat: &dyn fayde_catalog::Catalog,
    tiers: &[BuildParams],
    dir: &std::path::Path,
) -> Result<(), String> {
    if dir.exists() && !dir.is_dir() {
        return Err(format!(
            "{}: a tier set is a folder; give a folder name with -o",
            dir.display()
        ));
    }
    std::fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    let id = cat.id();
    let mut manifest = if set::is_set(dir) {
        let m = SetManifest::read(dir).map_err(|e| e.to_string())?;
        if (m.catalog_name.as_str(), m.catalog_release.as_str())
            != (id.name.as_str(), id.release.as_str())
        {
            return Err(format!(
                "{}: the set holds tiers from catalog {} {}, not {} {}: use another folder",
                dir.display(),
                m.catalog_name,
                m.catalog_release,
                id.name,
                id.release
            ));
        }
        m
    } else {
        SetManifest::new(&id.name, &id.release)
    };
    let t0 = Instant::now();
    let mut progress = |m: &str| eprintln!("[{:>7.1}s] {m}", t0.elapsed().as_secs_f64());
    for p in tiers {
        let file = set::tier_file_name(p.fov_deg);
        let path = dir.join(&file);
        let built = manifest
            .tiers
            .iter()
            .find(|t| t.file == file)
            .filter(|t| {
                t.catalog_fingerprint.as_deref() == cat.fingerprint()
                    && (cat.fingerprint().is_none() || t.catalog_epoch == cat.reference_epoch())
            })
            .and_then(|t| manifest.open_tier(dir, t).ok())
            .is_some_and(|index| index.meta().params == *p);
        if built {
            progress(&format!("{file}: already built with these options"));
            continue;
        }
        progress(&format!("building {file}"));
        let index = build_sorted_from_catalog(cat, p, &path, CONVERT_RUN_PATTERNS, &mut progress)
            .map_err(|e| e.to_string())?;
        let bytes = std::fs::metadata(&path)
            .map_err(|e| format!("{}: {e}", path.display()))?
            .len();
        manifest.put_from(&file, &index, bytes, Some(cat));
        manifest.write(dir).map_err(|e| e.to_string())?;
    }
    out(&serde_json::to_string_pretty(&manifest).expect("json"))
}

fn index_convert(args: &[&str]) -> Result<(), String> {
    let usage = "usage: fayde index convert <file> -o <file>";
    let (input, rest) = args.split_first().ok_or(usage)?;
    if input.starts_with('-') {
        return Err(usage.into());
    }
    let o = options(rest, &["o", "output"], &[])?;
    let out = o
        .get("o")
        .or_else(|| o.get("output"))
        .ok_or("-o <file> is required")?;
    check_output_path(out)?;
    check_output_against_input(out, input, "the index being converted")?;
    let index = Index::open(input).map_err(|e| e.to_string())?;
    let t0 = Instant::now();
    fayde_index::write_sorted(&index, out, CONVERT_RUN_PATTERNS, &mut |m| {
        eprintln!("[{:>7.1}s] {m}", t0.elapsed().as_secs_f64());
    })
    .map_err(|e| e.to_string())?;
    let converted = Index::open(out).map_err(|e| e.to_string())?;
    print_info(&converted, None, false)
}

fn index_info(file: &str, verify: bool) -> Result<(), String> {
    let path = std::path::Path::new(file);
    if set::is_set(path) {
        let manifest = SetManifest::read(path).map_err(|e| e.to_string())?;
        for (tier, index) in manifest.open(path).map_err(|e| e.to_string())? {
            if verify {
                index
                    .verify()
                    .map_err(|e| format!("{}: {e}", tier.display()))?;
            }
        }
        let mut info = serde_json::json!({ "set": manifest });
        if verify {
            info["verified"] = true.into();
        }
        return out(&serde_json::to_string_pretty(&info).expect("json"));
    }
    let index = Index::open(file).map_err(|e| e.to_string())?;
    if verify {
        index.verify().map_err(|e| format!("{file}: {e}"))?;
    }
    print_info(&index, None, verify)
}

fn print_info(index: &Index, build_seconds: Option<f64>, verified: bool) -> Result<(), String> {
    let m = index.meta();
    let mut info = serde_json::json!({
        "meta": m,
        "content_hash": format!("{:016x}", index.content_hash()),
        "file_bytes_estimate": match index.sorted_patterns() {
            Some(sorted) => {
                128 + m.star_count * (37 + 4) + m.pattern_count * 27 + sorted.key_count() * 16
            }
            None => 32 + m.star_count * 36 + m.table_size * 22,
        },
        "build_seconds": build_seconds,
    });
    if verified {
        info["verified"] = true.into();
    }
    out(&serde_json::to_string_pretty(&info).expect("json"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn index_may_be_repeated_and_paths_may_contain_commas() {
        let dir = std::env::temp_dir().join(format!("fayde-cli-test-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let comma = dir.join("a,b.fidx");
        std::fs::write(&comma, b"").unwrap();
        let comma = comma.to_str().unwrap();
        let o = options(
            &["--index", comma, "--index", "x.fidx,y.fidx"],
            &["index"],
            &[],
        )
        .unwrap();
        assert_eq!(index_paths(&o), vec![comma, "x.fidx", "y.fidx"]);
        let _ = std::fs::remove_dir_all(&dir);
        assert!(options(&["--ucac4", "a", "--ucac4", "b"], &["ucac4"], &[]).is_err());
    }

    #[test]
    fn catalog_and_its_older_name() {
        let o = |args: &[&str]| options(args, &["catalog", "ucac4"], &[]).unwrap();
        assert_eq!(
            catalog_path(&o(&["--catalog", "tycho2"])).unwrap(),
            "tycho2"
        );
        assert_eq!(catalog_path(&o(&["--ucac4", "UCAC4"])).unwrap(), "UCAC4");
        let e = catalog_path(&o(&["--catalog", "a", "--ucac4", "b"])).unwrap_err();
        assert!(e.contains("same option"), "{e}");
    }

    #[test]
    fn output_paths_are_checked_before_the_work() {
        let dir = std::env::temp_dir().join(format!("fayde-cli-out-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let s = |p: std::path::PathBuf| p.to_str().unwrap().to_string();
        assert!(check_output_path(&s(dir.join("a.wcs"))).is_ok());
        assert_eq!(std::fs::read_dir(&dir).unwrap().count(), 0);
        let e = check_output_path(&s(dir.clone())).unwrap_err();
        assert!(e.contains("is a directory"), "{e}");
        let e = check_output_path(&s(dir.join("missing").join("a.wcs"))).unwrap_err();
        assert!(e.contains("cannot write in"), "{e}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn deadlines_must_be_valid_durations() {
        let o = |v: &str| HashMap::from([("deadline".to_string(), v.to_string())]);
        for bad in ["-1", "NaN", "inf", "1e300"] {
            assert!(seconds(&o(bad), "deadline").is_err(), "{bad}");
        }
        assert_eq!(
            seconds(&o("2.5"), "deadline").unwrap(),
            Some(std::time::Duration::from_millis(2500))
        );
        assert_eq!(seconds(&HashMap::new(), "deadline").unwrap(), None);
    }
}
