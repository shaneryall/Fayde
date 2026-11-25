//! `fayde catalog download` against a small HTTP server on this machine: a full download, a
//! resumed one, a second run that fetches nothing, a server error, and UCAC4 zones sized by
//! `u4index.unf`. Needs `curl` on the PATH; the tests say so and pass without it.

use std::{
    collections::HashMap,
    io::{BufRead, BufReader, Write},
    net::{TcpListener, TcpStream},
    path::{Path, PathBuf},
    process::{Command, Output},
    sync::{Arc, Mutex},
};

use flate2::{write::GzEncoder, Compression};

/// Real Tycho-2 lines (TYC 1-8-1 from tyc2.dat.00; a supplement line laid out as I/259 says).
const MAIN: &str = "0001 00008 1| |  2.31750494|  2.23184345|  -16.3|   -9.0| 68| 73| 1.7| 1.8|1958.89|1951.94| 4|1.0|1.0|0.9|1.0|12.146|0.158|12.146|0.223|999| |         |  2.31754222|  2.23186444|1.67|1.54| 88.0|100.8| |-0.2";
const SUPPL: &str = "0001 00039 1|T|  0.89155075|  0.73052883|       |       | 33.5| 35.7|     |     | | 9.934|0.025|10.031|0.037|999| |       ";

fn curl_missing() -> bool {
    let missing = !Command::new("curl")
        .arg("--version")
        .output()
        .is_ok_and(|o| o.status.success());
    if missing {
        eprintln!("curl not found: skipping the download test");
    }
    missing
}

fn scratch(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("fayde-download-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn fayde(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_fayde"))
        .args(args)
        .output()
        .unwrap()
}

fn gz(bytes: &[u8]) -> Vec<u8> {
    let mut e = GzEncoder::new(Vec::new(), Compression::default());
    e.write_all(bytes).unwrap();
    e.finish().unwrap()
}

/// Requests seen: path and the `Range` start, if any.
type Log = Arc<Mutex<Vec<(String, Option<u64>)>>>;

/// Files served at their paths, honouring `Range: bytes=N-`; logs each request.
struct Server {
    url: String,
    log: Log,
}

fn serve(files: HashMap<String, Vec<u8>>) -> Server {
    let listener = TcpListener::bind("127.0.0.1:0").unwrap();
    let url = format!("http://{}", listener.local_addr().unwrap());
    let log: Log = Arc::new(Mutex::new(Vec::new()));
    let (files, seen) = (Arc::new(files), log.clone());
    std::thread::spawn(move || {
        for stream in listener.incoming().flatten() {
            let (files, seen) = (files.clone(), seen.clone());
            std::thread::spawn(move || answer(stream, &files, &seen));
        }
    });
    Server { url, log }
}

fn answer(
    mut stream: TcpStream,
    files: &HashMap<String, Vec<u8>>,
    seen: &Mutex<Vec<(String, Option<u64>)>>,
) {
    let mut reader = BufReader::new(stream.try_clone().unwrap());
    let mut first = String::new();
    reader.read_line(&mut first).unwrap();
    let path = first.split_whitespace().nth(1).unwrap_or("/").to_string();
    let mut from = None;
    loop {
        let mut line = String::new();
        if reader.read_line(&mut line).unwrap() == 0 || line == "\r\n" {
            break;
        }
        let lower = line.to_ascii_lowercase();
        if let Some(r) = lower.strip_prefix("range: bytes=") {
            from = r.trim().trim_end_matches('-').parse::<u64>().ok();
        }
    }
    seen.lock().unwrap().push((path.clone(), from));
    let reply = match files.get(&path) {
        None => {
            b"HTTP/1.1 404 Not Found\r\nContent-Length: 0\r\nConnection: close\r\n\r\n".to_vec()
        }
        Some(body) => match from {
            Some(n) if n >= body.len() as u64 => format!(
                "HTTP/1.1 416 Range Not Satisfiable\r\nContent-Range: bytes */{}\r\n\
                 Content-Length: 0\r\nConnection: close\r\n\r\n",
                body.len()
            )
            .into_bytes(),
            Some(n) => {
                let part = &body[n as usize..];
                let mut r = format!(
                    "HTTP/1.1 206 Partial Content\r\nContent-Range: bytes {n}-{}/{}\r\n\
                     Content-Length: {}\r\nConnection: close\r\n\r\n",
                    body.len() - 1,
                    body.len(),
                    part.len()
                )
                .into_bytes();
                r.extend_from_slice(part);
                r
            }
            None => {
                let mut r = format!(
                    "HTTP/1.1 200 OK\r\nContent-Length: {}\r\nConnection: close\r\n\r\n",
                    body.len()
                )
                .into_bytes();
                r.extend_from_slice(body);
                r
            }
        },
    };
    let _ = stream.write_all(&reply);
}

/// A Tycho-2 laid out as on VizieR: 20 compressed parts and supplement 1, one star each.
fn tycho2_files() -> (HashMap<String, Vec<u8>>, HashMap<String, Vec<u8>>) {
    assert_eq!(MAIN.len() + 1, 207);
    assert_eq!(SUPPL.len() + 1, 123);
    let (mut served, mut plain) = (HashMap::new(), HashMap::new());
    let mut names: Vec<(String, &str)> = (0..20)
        .map(|k| (format!("tyc2.dat.{k:02}"), MAIN))
        .collect();
    names.push(("suppl_1.dat".into(), SUPPL));
    for (name, line) in names {
        let text = format!("{line}\n").into_bytes();
        served.insert(format!("/I/259/{name}.gz"), gz(&text));
        plain.insert(name, text);
    }
    (served, plain)
}

fn requests(s: &Server) -> Vec<(String, Option<u64>)> {
    std::mem::take(&mut *s.log.lock().unwrap())
}

fn assert_tycho2(dir: &Path, plain: &HashMap<String, Vec<u8>>) {
    for (name, text) in plain {
        assert_eq!(&std::fs::read(dir.join(name)).unwrap(), text, "{name}");
        assert!(!dir.join(format!("{name}.gz.part")).exists());
    }
}

#[test]
fn downloads_resumes_and_skips_tycho2() {
    if curl_missing() {
        return;
    }
    let (served, plain) = tycho2_files();
    let half = served["/I/259/tyc2.dat.05.gz"].len() / 2;
    let head = served["/I/259/tyc2.dat.05.gz"][..half].to_vec();
    let s = serve(served);
    let d = scratch("tycho2");
    let dir = d.join("Tycho2");
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("tyc2.dat.05.gz.part"), &head).unwrap();

    let dir_s = dir.to_str().unwrap();
    let r = fayde(&["catalog", "download", "tycho2", dir_s, "--mirror", &s.url]);
    let (out, err) = (
        String::from_utf8_lossy(&r.stdout),
        String::from_utf8_lossy(&r.stderr),
    );
    assert!(r.status.success(), "{out}\n{err}");
    assert!(out.contains("Ready"), "{out}");
    assert!(out.contains("fayde catalog import"), "{out}");
    assert_tycho2(&dir, &plain);
    let log = requests(&s);
    assert_eq!(log.len(), 21, "{log:?}");
    assert!(
        log.contains(&("/I/259/tyc2.dat.05.gz".into(), Some(half as u64))),
        "the partial file is resumed: {log:?}"
    );

    let r = fayde(&["catalog", "download", "tycho2", dir_s, "--mirror", &s.url]);
    assert!(r.status.success());
    assert!(requests(&s).is_empty(), "a second run fetches nothing");
    assert!(String::from_utf8_lossy(&r.stderr).contains("already here"));

    // A by-hand download left compressed is decompressed, not fetched again.
    std::fs::remove_file(dir.join("suppl_1.dat")).unwrap();
    std::fs::write(dir.join("suppl_1.dat.gz"), gz(&plain["suppl_1.dat"])).unwrap();
    let r = fayde(&["catalog", "download", "tycho2", dir_s, "--mirror", &s.url]);
    assert!(r.status.success());
    assert!(requests(&s).is_empty());
    assert_tycho2(&dir, &plain);
    assert!(!dir.join("suppl_1.dat.gz").exists());

    // The catalogue imports into an .fcat that solves the same way.
    let fcat = d.join("tycho2.fcat");
    let r = fayde(&["catalog", "import", dir_s, "-o", fcat.to_str().unwrap()]);
    let out = String::from_utf8_lossy(&r.stdout);
    assert!(
        r.status.success(),
        "{out}{}",
        String::from_utf8_lossy(&r.stderr)
    );
    assert!(out.contains("Imported 21 Tycho-2 stars"), "{out}");
    let r = fayde(&["catalog", "check", fcat.to_str().unwrap()]);
    assert!(r.status.success());
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn a_missing_file_fails_with_the_url_and_keeps_what_arrived() {
    if curl_missing() {
        return;
    }
    let (mut served, _) = tycho2_files();
    served.remove("/I/259/tyc2.dat.07.gz");
    let s = serve(served);
    let d = scratch("missing");
    let dir = d.join("Tycho2");
    let r = fayde(&[
        "catalog",
        "download",
        "tycho2",
        dir.to_str().unwrap(),
        "--mirror",
        &s.url,
    ]);
    let err = String::from_utf8_lossy(&r.stderr);
    assert!(!r.status.success());
    assert!(
        err.contains("tyc2.dat.07.gz") && err.contains("again to resume"),
        "{err}"
    );
    assert!(dir.join("tyc2.dat.06").is_file(), "earlier files stay");
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn ucac4_zones_are_sized_by_the_index() {
    if curl_missing() {
        return;
    }
    // u4index.unf: start (n0) and count (nn) per zone and 0.25° RA bin, bin-major. Zone 1 has
    // two stars in its first bin, zone 2 one; every other zone is empty.
    let (zones, bins) = (900usize, 1440usize);
    let (mut n0, mut nn) = (vec![0i32; zones * bins], vec![0i32; zones * bins]);
    for (zone, stars) in [(0usize, 2i32), (1, 1)] {
        nn[zone] = stars;
        for b in 1..bins {
            n0[zone + zones * b] = stars;
        }
    }
    let index: Vec<u8> = n0.iter().chain(&nn).flat_map(|v| v.to_le_bytes()).collect();
    let z001: Vec<u8> = (0..156u8).collect();
    let z002: Vec<u8> = (100..178u8).collect();
    let mut served = HashMap::new();
    served.insert("/I/322A/UCAC4/u4i/u4index.unf".to_string(), index);
    served.insert("/I/322A/UCAC4/u4i/u4hpm.dat".to_string(), Vec::new());
    served.insert("/I/322A/UCAC4/u4b/z001".to_string(), z001.clone());
    served.insert("/I/322A/UCAC4/u4b/z002".to_string(), z002.clone());
    let s = serve(served);
    let d = scratch("ucac4");
    let dir = d.join("UCAC4");
    std::fs::create_dir_all(dir.join("u4b")).unwrap();
    for z in 3..=900 {
        std::fs::write(dir.join(format!("u4b/z{z:03}")), b"").unwrap();
    }
    // A cut-off zone file is completed, not taken as whole.
    std::fs::write(dir.join("u4b/z001"), &z001[..40]).unwrap();
    let r = fayde(&[
        "catalog",
        "download",
        "ucac4",
        dir.to_str().unwrap(),
        "--mirror",
        &s.url,
    ]);
    let (out, err) = (
        String::from_utf8_lossy(&r.stdout),
        String::from_utf8_lossy(&r.stderr),
    );
    assert!(r.status.success(), "{out}\n{err}");
    assert_eq!(std::fs::read(dir.join("u4b/z001")).unwrap(), z001);
    assert_eq!(std::fs::read(dir.join("u4b/z002")).unwrap(), z002);
    assert!(err.contains("2 to download"), "{err}");
    let paths: Vec<String> = requests(&s).into_iter().map(|(p, _)| p).collect();
    assert!(!paths.iter().any(|p| p.ends_with("z003")), "{paths:?}");
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn unknown_catalogues_and_missing_arguments_are_refused() {
    let r = fayde(&["catalog", "download", "gaia", "x"]);
    let err = String::from_utf8_lossy(&r.stderr);
    assert!(
        !r.status.success() && err.contains("tycho2 or ucac4"),
        "{err}"
    );
    let r = fayde(&["catalog", "download", "tycho2"]);
    assert!(String::from_utf8_lossy(&r.stderr).contains("usage: fayde catalog download"));
}

#[test]
fn import_explains_what_it_does_not_take() {
    let d = scratch("import");
    std::fs::create_dir_all(d.join("UCAC4/u4b")).unwrap();
    std::fs::write(d.join("UCAC4/u4b/z001"), b"").unwrap();
    let out = d.join("x.fcat");
    let r = fayde(&[
        "catalog",
        "import",
        d.join("UCAC4").to_str().unwrap(),
        "-o",
        out.to_str().unwrap(),
    ]);
    let err = String::from_utf8_lossy(&r.stderr);
    assert!(
        !r.status.success() && err.contains("opens fast as it is"),
        "{err}"
    );
    let r = fayde(&[
        "catalog",
        "import",
        d.to_str().unwrap(),
        "-o",
        out.to_str().unwrap(),
    ]);
    let err = String::from_utf8_lossy(&r.stderr);
    assert!(
        !r.status.success() && err.contains("holds a catalogue: UCAC4/ (UCAC4)"),
        "{err}"
    );
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn a_missing_catalogue_is_the_first_and_only_message() {
    let empty = scratch("no-data");
    let r = Command::new(env!("CARGO_BIN_EXE_fayde"))
        .args(["solve", "--image", "no-such-frame.fits"])
        .env_remove("FAYDE_CATALOG")
        .env_remove("FAYDE_UCAC4")
        .env("FAYDE_DATA", &empty)
        .output()
        .unwrap();
    let _ = std::fs::remove_dir_all(&empty);
    let err = String::from_utf8_lossy(&r.stderr);
    assert!(!r.status.success());
    assert!(err.starts_with("fayde: no star catalogue given"), "{err}");
}

/// A Gaia-like table imports to a version-2 file that keeps its release, credit, license and
/// source as given, and without its identifiers when asked: 8 bytes less per star.
#[test]
fn import_keeps_the_description_and_drops_identifiers_when_asked() {
    let d = scratch("import-meta");
    std::fs::create_dir_all(&d).unwrap();
    let mut csv = String::from("source_id,ra,dec,pmra,pmdec,phot_g_mean_mag\n");
    for k in 0..200u64 {
        csv += &format!(
            "{},{},{},{},{},{}\n",
            4_000_000_000_000 + k,
            150.0 + 0.01 * k as f64,
            2.0 - 0.005 * k as f64,
            if k == 7 { 5000.0 } else { 1.5 },
            -2.25,
            9.0 + 0.03 * k as f64
        );
    }
    let table = d.join("gaia.csv");
    std::fs::write(&table, csv).unwrap();
    let (with, without) = (d.join("with.fcat"), d.join("without.fcat"));
    let import = |out: &std::path::Path, extra: &[&str]| {
        let mut args = vec![
            "catalog",
            "import",
            table.to_str().unwrap(),
            "-o",
            out.to_str().unwrap(),
            "--release",
            "DR3",
            "--source",
            "a test table",
            "--credit",
            "Credit: the test",
            "--license",
            "CC0",
        ];
        args.extend_from_slice(extra);
        let r = fayde(&args);
        let out = String::from_utf8_lossy(&r.stdout).into_owned();
        assert!(
            r.status.success(),
            "{out}{}",
            String::from_utf8_lossy(&r.stderr)
        );
        out
    };
    let out = import(&with, &[]);
    assert!(out.contains("identifiers   stored"), "{out}");
    assert!(out.contains("credit        Credit: the test"), "{out}");
    let out = import(&without, &["--no-ids"]);
    assert!(out.contains("identifiers   not stored"), "{out}");
    let size = |p: &std::path::Path| std::fs::metadata(p).unwrap().len();
    assert!(size(&with) - size(&without) >= 8 * 200 - 16);
    let r = fayde(&["catalog", "check", with.to_str().unwrap()]);
    let out = String::from_utf8_lossy(&r.stdout);
    assert!(r.status.success(), "{out}");
    for (key, value) in [
        ("release", "DR3"),
        ("imported from", "a test table"),
        ("credit", "Credit: the test"),
        ("license", "CC0"),
    ] {
        assert!(
            out.lines()
                .map(str::trim)
                .any(|l| l.starts_with(key) && l[key.len()..].trim() == value),
            "{key}: {out}"
        );
    }
    let manifest = std::fs::read(&with).unwrap();
    let text = String::from_utf8_lossy(&manifest[..2000]);
    assert!(text.contains("pm_escapes = 1\n"), "{text}");
    assert!(!text.contains(d.to_str().unwrap()), "{text}");
    let _ = std::fs::remove_dir_all(&d);
}
