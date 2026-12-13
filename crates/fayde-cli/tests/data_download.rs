//! `fayde data pack`, `fayde data download` and `fayde data` against a release folder on this
//! machine, read through `file://` URLs, then solves that find the downloaded catalogue and tier
//! set by themselves. Needs `curl` on the PATH; the test says so and passes without it.

use std::{
    path::{Path, PathBuf},
    process::{Command, Output},
};

use fayde_core::Portable;
use fayde_solve::Source;

fn curl_missing() -> bool {
    let missing = !Command::new("curl")
        .arg("--version")
        .output()
        .is_ok_and(|o| o.status.success());
    if missing {
        eprintln!("curl not found: skipping the data download test");
    }
    missing
}

fn scratch() -> PathBuf {
    let d = std::env::temp_dir().join(format!("fayde-data-download-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// `fayde` with `FAYDE_DATA` set to `data` and no catalogue in the environment.
fn fayde(data: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_fayde"))
        .args(args)
        .env("FAYDE_DATA", data)
        .env_remove("FAYDE_CATALOG")
        .env_remove("FAYDE_UCAC4")
        .output()
        .unwrap()
}

fn text(b: &[u8]) -> String {
    String::from_utf8_lossy(b).into_owned()
}

fn file_url(dir: &Path) -> String {
    let p = dir.to_string_lossy().replace('\\', "/");
    format!("file:///{}", p.trim_start_matches('/'))
}

/// 4000 stars over 3° around RA 150°, Dec 2°: (ra, dec, mag).
fn stars() -> Vec<(f64, f64, f64)> {
    let mut s = 0x2545_f491_4f6c_dd1du64;
    let mut uniform = move || {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        (s >> 11) as f64 / (1u64 << 53) as f64
    };
    (0..4000)
        .map(|_| {
            let r = 3.0 * uniform().sqrt();
            let a = std::f64::consts::TAU * uniform();
            let dec = 2.0 + r * a.psin();
            let ra = 150.0 + r * a.pcos() / dec.to_radians().pcos();
            (ra, dec, 8.0 + 8.0 * uniform())
        })
        .collect()
}

/// The stars of a `size` × `size` frame at 3″ per pixel centred on RA 150°, Dec 2° (gnomonic
/// projection, north up), brightest first.
fn frame(stars: &[(f64, f64, f64)], size: u32) -> Vec<Source> {
    let half = f64::from(size) / 2.0 + 0.5;
    let edge = f64::from(size);
    let (a0, d0) = (150f64.to_radians(), 2f64.to_radians());
    let scale = (3.0f64 / 3600.0).to_radians();
    let mut out: Vec<(f64, Source)> = stars
        .iter()
        .filter_map(|&(ra, dec, mag)| {
            let (a, d) = (ra.to_radians(), dec.to_radians());
            let cosc = d0.psin() * d.psin() + d0.pcos() * d.pcos() * (a - a0).pcos();
            let xi = d.pcos() * (a - a0).psin() / cosc;
            let eta = (d0.pcos() * d.psin() - d0.psin() * d.pcos() * (a - a0).pcos()) / cosc;
            let (x, y) = (half - xi / scale, half + eta / scale);
            let inside = (1.0..=edge).contains(&x) && (1.0..=edge).contains(&y);
            inside.then(|| {
                let mut s = Source::at(x - 1.0, y - 1.0);
                s.flux = Some(10f64.ppowf(-0.4 * (mag - 8.0)) * 1e5);
                (mag, s)
            })
        })
        .collect();
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    out.into_iter().map(|(_, s)| s).collect()
}

#[test]
fn a_pack_downloads_resumes_and_serves_solves_without_options() {
    if curl_missing() {
        return;
    }
    let d = scratch();
    let (data, mirror) = (d.join("data"), d.join("release"));
    let stars = stars();
    let mut csv = String::from("ra,dec,mag\n");
    for (ra, dec, mag) in &stars {
        csv.push_str(&format!("{ra:.6},{dec:.6},{mag:.2}\n"));
    }
    std::fs::write(d.join("stars.csv"), csv).unwrap();
    let p = |x: &Path| x.to_str().unwrap().to_string();
    let (csv, fcat, set) = (
        p(&d.join("stars.csv")),
        p(&d.join("stars.fcat")),
        p(&d.join("set")),
    );
    let none = d.join("no-data");

    let o = fayde(
        &none,
        &[
            "catalog",
            "import",
            &csv,
            "-o",
            &fcat,
            "--release",
            "T1",
            "--mag-limit",
            "15",
            "--license",
            "Test licence, no commercial use",
            "--credit",
            "Test credit",
        ],
    );
    assert!(o.status.success(), "{}", text(&o.stderr));
    let o = fayde(
        &none,
        &[
            "index",
            "build",
            "--catalog",
            &fcat,
            "--fov",
            "0.5:1",
            "--region",
            "150,2,1.5",
            "--oversampling",
            "5",
            "-o",
            &set,
        ],
    );
    assert!(o.status.success(), "{}", text(&o.stderr));
    let o = fayde(
        &none,
        &[
            "data",
            "pack",
            "--catalog",
            &fcat,
            "--index",
            &set,
            "-o",
            &p(&mirror),
            "--name",
            "test-pack",
            "--default",
        ],
    );
    assert!(o.status.success(), "{}", text(&o.stderr));
    for f in [
        "fayde-data.json",
        "test-pack.fcat",
        "test-pack-tiers.tier-0.707.fidx",
    ] {
        assert!(mirror.join(f).is_file(), "{f}");
    }

    let url = file_url(&mirror);
    let release = mirror.join("fayde-data.json");
    let original = std::fs::read(&release).unwrap();
    let mut wrong: serde_json::Value = serde_json::from_slice(&original).unwrap();
    wrong["packs"][0]["tiers"]["set"]["tiers"][0]["fov_deg"] = 0.4.into();
    std::fs::write(&release, wrong.to_string()).unwrap();
    let o = fayde(
        &d.join("incorrect"),
        &["data", "download", "--mirror", &url],
    );
    assert!(
        !o.status.success() && text(&o.stderr).contains("field of view"),
        "{}",
        text(&o.stderr)
    );
    std::fs::write(&release, original).unwrap();
    let o = fayde(&data, &["data", "download", "--mirror", &url]);
    let err = text(&o.stderr);
    assert!(o.status.success(), "{err}");
    let licence = err
        .find("Test licence, no commercial use")
        .expect("licence printed");
    assert!(licence < err.find("downloading").unwrap(), "{err}");
    let notice = std::fs::read_to_string(data.join("test-pack-NOTICE.txt")).unwrap();
    assert!(
        notice.contains("Test licence") && notice.contains("Test credit"),
        "{notice}"
    );
    assert!(data.join("test-pack-tiers/index-set.json").is_file());
    assert!(
        text(&o.stdout).contains("3 tiers from 0.500° to 1.000°"),
        "{}",
        text(&o.stdout)
    );

    let o = fayde(&data, &["data", "download", "--mirror", &url]);
    assert!(
        text(&o.stderr).contains("Everything is already here"),
        "{}",
        text(&o.stderr)
    );

    let tier = data.join("test-pack-tiers/tier-0.707.fidx");
    let whole = std::fs::read(&tier).unwrap();
    std::fs::remove_file(&tier).unwrap();
    let part = data.join("test-pack-tiers/tier-0.707.fidx.part");
    std::fs::write(&part, &whole[..whole.len() / 2]).unwrap();
    let o = fayde(&data, &["data", "download", "--mirror", &url]);
    assert!(o.status.success(), "{}", text(&o.stderr));
    assert!(
        text(&o.stderr).contains("1 of 3 tiers"),
        "{}",
        text(&o.stderr)
    );
    assert_eq!(std::fs::read(&tier).unwrap(), whole);
    assert!(!part.exists());

    let mut changed = whole.clone();
    let mid = changed.len() / 2;
    changed[mid] ^= 0x10;
    std::fs::write(&tier, &changed).unwrap();
    let o = fayde(&data, &["data", "download", "--mirror", &url]);
    assert!(
        text(&o.stderr).contains("Everything is already here"),
        "{}",
        text(&o.stderr)
    );
    let o = fayde(&data, &["data", "download", "--mirror", &url, "--verify"]);
    assert!(o.status.success(), "{}", text(&o.stderr));
    assert!(
        text(&o.stderr).contains("1 of 3 tiers"),
        "{}",
        text(&o.stderr)
    );
    assert_eq!(std::fs::read(&tier).unwrap(), whole);

    let o = fayde(&data, &["data"]);
    let out = text(&o.stdout);
    assert!(
        out.contains("Catalogue test-pack.fcat  (used when no --catalog is given)"),
        "{out}"
    );
    assert!(out.contains("tier set test-pack-tiers"), "{out}");

    let sources = d.join("frame.sources.fits");
    fayde_fits::write_sources(&sources, &frame(&stars, 1200), 1200, 1200).unwrap();
    let o = fayde(&data, &["solve", "--sources", &p(&sources)]);
    let report = text(&o.stdout);
    assert!(o.status.success(), "{}\n{report}", text(&o.stderr));
    let r: serde_json::Value = serde_json::from_str(&report).unwrap();
    assert_eq!(r["solved"], true, "{report}");
    assert!(
        report.contains("test-pack.fcat") && report.contains("test-pack-tiers"),
        "{report}"
    );

    let o = fayde(&data, &["solve", "--sources", &p(&sources), "--no-index"]);
    assert!(o.status.success(), "{}", text(&o.stderr));
    let r: serde_json::Value = serde_json::from_str(&text(&o.stdout)).unwrap();
    assert_eq!(r["identity"]["indexes"], serde_json::json!([]), "{r}");
    assert!(r["identity"]["catalog"]["location"]
        .as_str()
        .unwrap()
        .ends_with("test-pack.fcat"));

    let o = fayde(
        &none,
        &[
            "data",
            "pack",
            "--catalog",
            &fcat,
            "--index",
            &set,
            "-o",
            &p(&d),
            "--name",
            "stars",
        ],
    );
    assert!(o.status.success(), "{}", text(&o.stderr));
    assert!(d.join("stars.fcat").is_file());
    let o = fayde(
        &none,
        &[
            "data",
            "pack",
            "--catalog",
            &fcat,
            "--index",
            &set,
            "-o",
            &p(&d.join("other")),
            "--name",
            "my stars",
        ],
    );
    assert!(!o.status.success());
    assert!(
        text(&o.stderr).contains("letters, digits"),
        "{}",
        text(&o.stderr)
    );

    let deep = p(&d.join("deep.fcat"));
    let o = fayde(
        &none,
        &[
            "catalog",
            "import",
            &csv,
            "-o",
            &deep,
            "--release",
            "T1",
            "--name",
            "stars",
            "--mag-limit",
            "16",
            "--license",
            "Test licence, no commercial use",
            "--credit",
            "Test credit",
        ],
    );
    assert!(o.status.success(), "{}", text(&o.stderr));
    let tiles = p(&d.join("stars-deep"));
    let o = fayde(
        &none,
        &["catalog", "split", &deep, "-o", &tiles, "--band", "1"],
    );
    assert!(o.status.success(), "{}", text(&o.stderr));
    let o = fayde(
        &none,
        &["data", "pack", "--catalog", &tiles, "-o", &p(&mirror)],
    );
    assert!(o.status.success(), "{}", text(&o.stderr));
    let o = fayde(
        &data,
        &[
            "data",
            "download",
            "stars-deep",
            "--around",
            "150,2,1.5",
            "--mirror",
            &url,
        ],
    );
    let err = text(&o.stderr);
    assert!(o.status.success(), "{err}");
    assert!(
        err.contains("Test licence") && err.contains("tiles"),
        "{err}"
    );
    let o = fayde(&data, &["data"]);
    assert!(
        text(&o.stdout).contains("stars-deep/ in tiles"),
        "{}",
        text(&o.stdout)
    );

    let narrow = d.join("narrow.sources.fits");
    fayde_fits::write_sources(&narrow, &frame(&stars, 400), 400, 400).unwrap();
    let hint = ["--ra", "150", "--dec", "2", "--radius", "0.3"];
    let mut args = vec![
        "solve",
        "--sources",
        narrow.to_str().unwrap(),
        "--scale",
        "3",
    ];
    args.extend(hint);
    let o = fayde(&data, &args);
    let r: serde_json::Value = serde_json::from_str(&text(&o.stdout)).unwrap();
    assert_eq!(r["solved"], true, "{r}");
    let location = r["identity"]["catalog"]["location"].as_str().unwrap();
    assert!(location.ends_with("stars-deep"), "{location}");
    let mut args = vec!["solve", "--sources", narrow.to_str().unwrap(), "--no-index"];
    args.extend(hint);
    let o = fayde(&data, &args);
    let r: serde_json::Value = serde_json::from_str(&text(&o.stdout)).unwrap();
    let stages: Vec<&str> = r["search"]
        .as_array()
        .unwrap()
        .iter()
        .map(|s| s["stage"].as_str().unwrap())
        .collect();
    assert!(
        stages.last().unwrap().starts_with("catalog patterns"),
        "{stages:?}"
    );
    assert_eq!(r["solved"], true, "{stages:?}");
    let location = r["identity"]["catalog"]["location"].as_str().unwrap();
    assert!(location.ends_with("stars-deep"), "{location}");

    let o = fayde(&d.join("empty"), &["solve", "--sources", &p(&sources)]);
    assert!(!o.status.success());
    assert!(
        text(&o.stderr).contains("fayde data download"),
        "{}",
        text(&o.stderr)
    );
    let _ = std::fs::remove_dir_all(&d);
}
