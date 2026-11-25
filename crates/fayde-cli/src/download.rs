//! `fayde catalog download`: fetch Tycho-2 or UCAC4 from a VizieR mirror.
//!
//! The transfers use the system `curl` (part of macOS, Windows 10 and later, and nearly every
//! Linux), so Fayde carries no network code. Each file goes to `<name>.part` first and is resumed
//! from there after an interruption; a file becomes final only once it is known to be whole:
//! Tycho-2 parts when their gzip stream decodes with a matching checksum and length, UCAC4 zone
//! files when their size matches the star count in `u4index.unf`. A second run skips what is
//! already whole, so it also repairs a partial download.

use std::{
    fs::File,
    io::{self, BufWriter},
    path::{Path, PathBuf},
    process::Command,
    time::Instant,
};

use fayde_catalog::{tycho2, ucac4};

pub(crate) const DEFAULT_MIRROR: &str = "https://vizier.cfa.harvard.edu/ftp/cats";

pub(crate) const USAGE: &str =
    "usage: fayde catalog download (tycho2 | ucac4) <directory> [--mirror <url>]";

/// Bytes of `u4index.unf`: two 900 × 1440 arrays of 32-bit integers.
const U4INDEX_BYTES: u64 = 900 * 1440 * 4 * 2;

pub(crate) fn curl_available() -> bool {
    Command::new("curl")
        .arg("--version")
        .output()
        .is_ok_and(|o| o.status.success())
}

/// One transfer of `url` into `part`, resuming what `part` already holds.
fn curl(url: &str, part: &Path) -> Result<(), String> {
    let out = Command::new("curl")
        .args([
            "--fail",
            "--silent",
            "--show-error",
            "--location",
            "--retry",
            "5",
            "--retry-delay",
            "2",
            "--continue-at",
            "-",
            "--output",
        ])
        .arg(part)
        .arg(url)
        .output()
        .map_err(|e| format!("could not run curl: {e}"))?;
    if out.status.success() {
        Ok(())
    } else {
        Err(format!(
            "{url}: {}",
            String::from_utf8_lossy(&out.stderr).trim()
        ))
    }
}

/// Download `url` to `part` and turn it into the final file with `finish`, which returns an
/// error when the file is not whole.
///
/// - A `part` that `finish` accepts is done, even when curl failed (a server answers a resume
///   of a complete file with "range not satisfiable").
/// - A transfer that failed is resumed once more; if that fails too, `part` stays for the next
///   run to resume, unless the server refused the range, in which case it starts over.
/// - A transfer that curl completed but `finish` refuses (a damaged file) starts over once.
pub(crate) fn fetch(
    url: &str,
    part: &Path,
    finish: &dyn Fn(&Path) -> Result<(), String>,
) -> Result<(), String> {
    let first = curl(url, part);
    if part.is_file() && finish(part).is_ok() {
        return Ok(());
    }
    let again = match first {
        Ok(()) => {
            eprintln!("fayde: {url} arrived damaged; downloading it again");
            let _ = std::fs::remove_file(part);
            curl(url, part)
        }
        Err(e) if e.contains("416") || e.contains("(33)") => {
            let _ = std::fs::remove_file(part);
            curl(url, part)
        }
        Err(_) => curl(url, part),
    };
    again.map_err(|e| {
        format!("{e}\nRun the same command again to resume; files already whole are kept.")
    })?;
    finish(part)
}

pub(crate) fn size(path: &Path) -> Option<u64> {
    std::fs::metadata(path)
        .ok()
        .filter(|m| m.is_file())
        .map(|m| m.len())
}

pub(crate) fn with_suffix(path: &Path, suffix: &str) -> PathBuf {
    let mut s = path.as_os_str().to_owned();
    s.push(suffix);
    PathBuf::from(s)
}

pub(crate) fn mb(bytes: u64) -> String {
    match bytes {
        b if b >= 1_000_000_000 => format!("{:.1} GB", b as f64 / 1e9),
        b if b >= 1_000_000 => format!("{:.0} MB", b as f64 / 1e6),
        b => format!("{} KB", b.div_ceil(1000)),
    }
}

/// Decode the gzip file `gz` into `out`, through a temporary file renamed at the end. Fails
/// when the stream is cut short or its checksum or length does not match, or when the result
/// is not a whole number of `line_bytes` lines.
fn gunzip(gz: &Path, out: &Path, line_bytes: u64) -> Result<(), String> {
    let tmp = with_suffix(out, ".tmp");
    let result = (|| {
        let input = File::open(gz).map_err(|e| format!("{}: {e}", gz.display()))?;
        let mut decoder = flate2::read::MultiGzDecoder::new(io::BufReader::new(input));
        let mut writer =
            BufWriter::new(File::create(&tmp).map_err(|e| format!("{}: {e}", tmp.display()))?);
        let n = io::copy(&mut decoder, &mut writer)
            .map_err(|e| format!("{} is not a whole gzip file ({e})", gz.display()))?;
        writer
            .into_inner()
            .map_err(|e| format!("{}: {e}", tmp.display()))?;
        if n == 0 || n % line_bytes != 0 {
            return Err(format!(
                "{} decodes to {n} bytes, not whole {line_bytes}-byte lines",
                gz.display()
            ));
        }
        std::fs::rename(&tmp, out).map_err(|e| format!("{}: {e}", out.display()))
    })();
    if result.is_err() {
        let _ = std::fs::remove_file(&tmp);
    }
    result
}

fn tycho2(dir: &Path, mirror: &str) -> Result<(), String> {
    let mut names: Vec<(String, u64)> = (0..tycho2::MAIN_PIECES)
        .map(|k| (format!("tyc2.dat.{k:02}"), tycho2::MAIN_LINE_BYTES))
        .collect();
    names.push(("suppl_1.dat".into(), tycho2::SUPPL_LINE_BYTES));
    eprintln!(
        "Tycho-2: {} files, about 170 MB to download, 528 MB once decompressed, from {mirror}/I/259",
        names.len()
    );
    let t0 = Instant::now();
    for (k, (name, line)) in names.iter().enumerate() {
        let target = dir.join(name);
        let label = format!("[{:>2}/{}] {name}", k + 1, names.len());
        if size(&target).is_some_and(|n| n > 0 && n % line == 0) {
            eprintln!("{label}: already here");
            continue;
        }
        let gz = with_suffix(&target, ".gz");
        let part = with_suffix(&gz, ".part");
        if gz.is_file() && !part.exists() {
            // A by-hand download: use it if it is whole, resume it otherwise.
            if gunzip(&gz, &target, *line).is_ok() {
                let _ = std::fs::remove_file(&gz);
                eprintln!("{label}: decompressed the .gz already here");
                continue;
            }
            std::fs::rename(&gz, &part).map_err(|e| format!("{}: {e}", gz.display()))?;
        }
        let t = Instant::now();
        let url = format!("{mirror}/I/259/{name}.gz");
        fetch(&url, &part, &|p| gunzip(p, &target, *line))?;
        let _ = std::fs::remove_file(&part);
        eprintln!(
            "{label}: {} in {:.1} s",
            mb(size(&target).unwrap_or(0)),
            t.elapsed().as_secs_f64()
        );
    }
    eprintln!("Done in {:.0} s.", t0.elapsed().as_secs_f64());
    Ok(())
}

fn ucac4(dir: &Path, mirror: &str) -> Result<(), String> {
    let (zones, aux) = (dir.join("u4b"), dir.join("u4i"));
    for d in [&zones, &aux] {
        std::fs::create_dir_all(d).map_err(|e| format!("{}: {e}", d.display()))?;
    }
    let base = format!("{mirror}/I/322A/UCAC4");
    let t0 = Instant::now();
    let index = aux.join("u4index.unf");
    if size(&index) != Some(U4INDEX_BYTES) {
        eprintln!("u4index.unf: downloading");
        let part = with_suffix(&index, ".part");
        fetch(
            &format!("{base}/u4i/u4index.unf"),
            &part,
            &|p| match size(p) {
                Some(U4INDEX_BYTES) => std::fs::rename(p, &index).map_err(|e| e.to_string()),
                n => Err(format!(
                    "u4index.unf is {} bytes, not {U4INDEX_BYTES}",
                    n.unwrap_or(0)
                )),
            },
        )?;
    }
    let hpm = aux.join("u4hpm.dat");
    if size(&hpm).is_none_or(|n| n == 0) {
        eprintln!("u4hpm.dat: downloading");
        let part = with_suffix(&hpm, ".part");
        fetch(&format!("{base}/u4i/u4hpm.dat"), &part, &|p| {
            std::fs::rename(p, &hpm).map_err(|e| e.to_string())
        })?;
    }
    let counts = ucac4::zone_counts(&index).map_err(|e| e.to_string())?;
    let expected: Vec<u64> = counts
        .iter()
        .map(|&n| n * ucac4::RECORD_BYTES as u64)
        .collect();
    let total: u64 = expected.iter().sum();
    let todo: Vec<usize> = (0..expected.len())
        .filter(|&k| size(&zones.join(format!("z{:03}", k + 1))) != Some(expected[k]))
        .collect();
    let left: u64 = todo.iter().map(|&k| expected[k]).sum();
    eprintln!(
        "UCAC4: 900 zone files, {} in all; {} to download ({}), from {base}",
        mb(total),
        todo.len(),
        mb(left)
    );
    let (mut done_bytes, mut last) = (0u64, Instant::now());
    for (n, &k) in todo.iter().enumerate() {
        let name = format!("z{:03}", k + 1);
        let target = zones.join(&name);
        let part = with_suffix(&target, ".part");
        let want = expected[k];
        fetch(&format!("{base}/u4b/{name}"), &part, &|p| match size(p) {
            Some(n) if n == want => std::fs::rename(p, &target).map_err(|e| e.to_string()),
            n => Err(format!("{name} is {} bytes, not {want}", n.unwrap_or(0))),
        })?;
        done_bytes += want;
        if last.elapsed().as_secs_f64() >= 5.0 || n + 1 == todo.len() {
            let s = t0.elapsed().as_secs_f64();
            eprintln!(
                "[{:>3}/{}] {name}: {} of {} in {s:.0} s",
                n + 1,
                todo.len(),
                mb(done_bytes),
                mb(left)
            );
            last = Instant::now();
        }
    }
    eprintln!("Done in {:.0} s.", t0.elapsed().as_secs_f64());
    Ok(())
}

pub(crate) fn run(args: &[&str]) -> Result<(), String> {
    let (which, dir, rest) = match args {
        [w, d, rest @ ..] if !w.starts_with('-') && !d.starts_with('-') => (*w, *d, rest),
        _ => return Err(USAGE.into()),
    };
    let o = crate::options(rest, &["mirror"], &[])?;
    let mirror = o
        .get("mirror")
        .map_or(DEFAULT_MIRROR, String::as_str)
        .trim_end_matches('/')
        .to_string();
    let which = match which.to_ascii_lowercase().as_str() {
        "tycho2" | "tycho-2" => "tycho2",
        "ucac4" => "ucac4",
        other => {
            return Err(format!(
                "fayde catalog download takes tycho2 or ucac4, not {other}. For Gaia DR3 or \
                 another star table, see docs/catalog.md\n{USAGE}"
            ))
        }
    };
    if !curl_available() {
        return Err(
            "fayde catalog download runs curl, which was not found. curl is part of \
                    macOS, Windows 10 and later, and most Linux systems; install it, or download \
                    the files by hand as docs/catalog.md describes"
                .into(),
        );
    }
    let dir = Path::new(dir);
    std::fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    if which == "tycho2" {
        tycho2(dir, &mirror)?;
    } else {
        ucac4(dir, &mirror)?;
    }
    crate::catalog_cmd::check_after_download(dir, which)
}
