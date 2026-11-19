use std::path::{Path, PathBuf};
use std::process::Command;

use fayde_catalog::{ucac4::Ucac4Catalog, Catalog, StarQuery};
use fayde_core::{Epoch, PixelPos, Portable, SkyPos};
use fayde_wcs::TanWcs;
use serde_json::Value;

const W: usize = 512;
const SCALE: f64 = 3.0;
const ROLL: f64 = 23.0;
const CENTRE: (f64, f64) = (150.05, 1.98);

fn ucac4_dir() -> PathBuf {
    let dir = std::env::var_os("FAYDE_UCAC4_DIR")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data/ucac4"));
    assert!(
        (458..=463).all(|z| dir.join(format!("u4b/z{z}")).is_file()),
        "UCAC4 zones z458–z463 not at {}",
        dir.display()
    );
    dir
}

fn truth() -> TanWcs {
    truth_at(CENTRE)
}

fn truth_at(centre: (f64, f64)) -> TanWcs {
    let s = SCALE / 3600.0;
    let (sr, cr) = ROLL.to_radians().psin_cos();
    TanWcs::new(
        SkyPos::from_degrees(centre.0, centre.1).unwrap(),
        PixelPos::new((W as f64 - 1.0) / 2.0, (W as f64 - 1.0) / 2.0),
        [[-s * cr, s * sr], [s * sr, s * cr]],
    )
    .unwrap()
}

fn render(path: &Path, header: &[String]) {
    render_with(path, header, &truth());
}

fn render_with(path: &Path, header: &[String], wcs: &TanWcs) {
    let cat = Ucac4Catalog::open(ucac4_dir()).unwrap();
    let wcs = *wcs;
    let q = StarQuery {
        epoch: Epoch::julian_year(2025.0),
        mag_max: Some(15.5),
        ..StarQuery::default()
    };
    let stars = cat.cone(wcs.crval(), 0.45f64.to_radians(), &q).unwrap();
    let mut seed = 7u64;
    let mut rnd = || {
        seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((seed >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    };
    let mut img = vec![0f64; W * W];
    for v in img.iter_mut() {
        let (u, t) = (rnd(), rnd());
        *v = 500.0 + 5.0 * (-2.0 * u.pln()).sqrt() * (2.0 * std::f64::consts::PI * t).pcos();
    }
    let sig = 3.0 / 2.354_820_045;
    for st in &stars {
        let Some(p) = wcs.sky_to_pixel(st.pos) else {
            continue;
        };
        let flux = 5.0 * 10f64.ppowf(-0.4 * (f64::from(st.mag.unwrap_or(15.0)) - 20.0));
        let (cx, cy) = (p.x.round() as i64, p.y.round() as i64);
        for y in cy - 8..=cy + 8 {
            for x in cx - 8..=cx + 8 {
                if x < 0 || y < 0 || x >= W as i64 || y >= W as i64 {
                    continue;
                }
                let (dx, dy) = (x as f64 - p.x, y as f64 - p.y);
                img[y as usize * W + x as usize] += flux / (2.0 * std::f64::consts::PI * sig * sig)
                    * (-(dx * dx + dy * dy) / (2.0 * sig * sig)).pexp();
            }
        }
    }
    for _ in 0..30 {
        let i = (rnd() * (W * W) as f64) as usize;
        img[i] += 4000.0;
    }
    let mut cards = vec![
        "SIMPLE  =                    T".to_string(),
        "BITPIX  =                  -32".into(),
        "NAXIS   =                    2".into(),
        format!("NAXIS1  = {W:>20}"),
        format!("NAXIS2  = {W:>20}"),
        "DATE-OBS= '2025-01-01T00:00:00'".into(),
    ];
    cards.extend(header.iter().cloned());
    cards.push("END".into());
    let mut out = Vec::new();
    for c in &cards {
        out.extend(format!("{c:<80}").bytes());
    }
    out.resize(out.len().div_ceil(2880) * 2880, b' ');
    for v in &img {
        out.extend((*v as f32).to_be_bytes());
    }
    out.resize(out.len().div_ceil(2880) * 2880, 0);
    std::fs::write(path, out).unwrap();
}

fn fayde(args: &[&str]) -> (Value, std::process::ExitStatus, String) {
    let o = Command::new(env!("CARGO_BIN_EXE_fayde"))
        .args(args)
        .output()
        .unwrap();
    let report = serde_json::from_slice(&o.stdout).unwrap_or(Value::Null);
    (report, o.status, String::from_utf8_lossy(&o.stderr).into())
}

fn check_solution(r: &Value) {
    check_solution_against(r, &truth());
}

fn check_solution_against(r: &Value, truth: &TanWcs) {
    assert_eq!(r["solved"], true, "{r}");
    let (ra, dec) = (
        r["crval_deg"][0].as_f64().unwrap(),
        r["crval_deg"][1].as_f64().unwrap(),
    );
    let sep = SkyPos::from_degrees(ra, dec)
        .unwrap()
        .separation(truth.crval())
        .to_degrees()
        * 3600.0;
    assert!(sep < 0.5, "centre off by {sep:.2}″");
    let scale = r["pixel_scale_arcsec"].as_f64().unwrap();
    assert!((scale / SCALE - 1.0).abs() < 1e-3, "scale {scale}");
    let roll = r["roll_deg"].as_f64().unwrap();
    assert!((roll.abs() - ROLL).abs() < 0.05, "roll {roll}");
}

fn scratch(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("fayde-image-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

#[test]
#[ignore = "needs UCAC4 data: set FAYDE_UCAC4_DIR, run with --include-ignored"]
fn solves_a_raw_image_with_command_line_priors() {
    let d = scratch("cli");
    let img = d.join("frame.fits");
    render(&img, &[]);
    let u = ucac4_dir();
    let (r, status, err) = fayde(&[
        "solve",
        "--image",
        img.to_str().unwrap(),
        "--ucac4",
        u.to_str().unwrap(),
        "--ra",
        "150.0",
        "--dec",
        "2.0",
        "--radius",
        "0.2",
        "--scale",
        "3.0",
        "--epoch",
        "2025.0",
    ]);
    assert!(status.success(), "{err}");
    check_solution(&r);
    let det = &r["detection"];
    assert!(det["count"].as_u64().unwrap() >= 30, "{det}");
    assert!(det["classes"]["sharp"].as_u64().unwrap() >= 25, "{det}");
    assert_eq!(det["rejected_narrow"], det["classes"]["sharp"]);
    assert!(
        (det["fwhm_px"].as_f64().unwrap() - 3.0).abs() < 0.4,
        "{det}"
    );
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
#[ignore = "needs UCAC4 data: set FAYDE_UCAC4_DIR, run with --include-ignored"]
fn solves_a_raw_image_from_its_own_header_and_detect_writes_a_usable_list() {
    let d = scratch("hdr");
    let img = d.join("frame.fits");
    let s = SCALE * 1.005 / 3600.0;
    render(
        &img,
        &[
            "CTYPE1  = 'RA---TAN'".into(),
            "CTYPE2  = 'DEC--TAN'".into(),
            format!("CRVAL1  = {:>20}", CENTRE.0 + 0.4),
            format!("CRVAL2  = {:>20}", CENTRE.1 + 0.03),
            format!("CRPIX1  = {:>20}", 256.5 - 0.4 / s),
            format!("CRPIX2  = {:>20}", 256.5),
            format!("CDELT1  = {:>20}", -s),
            format!("CDELT2  = {:>20}", s),
        ],
    );
    let original = std::fs::read(&img).unwrap();
    let block = |cards: &[&str]| {
        let mut bytes: Vec<u8> = cards
            .iter()
            .flat_map(|card| format!("{card:<80}").into_bytes())
            .collect();
        bytes.resize(2880, b' ');
        bytes
    };
    let mut file = block(&[
        "SIMPLE  = T",
        "BITPIX  = 8",
        "NAXIS   = 0",
        "EXTEND  = T",
        "DATE-OBS= '2025-01-01T00:00:00'",
        "CRVAL1  = 12.",
        "END",
    ]);
    let mut cards: Vec<_> = original[..2880]
        .chunks_exact(80)
        .map(|c| std::str::from_utf8(c).unwrap().trim_end())
        .take_while(|&c| c != "END")
        .filter(|c| !c.starts_with("DATE-OBS"))
        .collect();
    cards[0] = "XTENSION= 'IMAGE   '";
    cards.splice(5..5, ["PCOUNT  = 0", "GCOUNT  = 1"]);
    cards.push("END");
    file.extend(block(&cards));
    file.extend_from_slice(&original[2880..]);
    std::fs::write(&img, file).unwrap();
    let u = ucac4_dir();
    let (r, status, err) = fayde(&[
        "solve",
        "--image",
        img.to_str().unwrap(),
        "--ucac4",
        u.to_str().unwrap(),
        "--radius",
        "0.1",
        "--epoch",
        "2025.0",
    ]);
    assert!(status.success(), "{err}");
    check_solution(&r);
    assert_eq!(r["priors"]["pointing"]["origin"], "WCS image centre");
    assert_eq!(r["detection"]["image"]["hdu"], 1);

    let xy = d.join("frame.sources.fits");
    let (det, status, err) = fayde(&[
        "detect",
        "--image",
        img.to_str().unwrap(),
        "-o",
        xy.to_str().unwrap(),
    ]);
    assert!(status.success(), "{err}");
    let n = det["count"].as_u64().unwrap();
    assert_eq!(det["sources"].as_array().unwrap().len() as u64, n);
    let (r2, status, err) = fayde(&[
        "solve",
        "--sources",
        xy.to_str().unwrap(),
        "--ucac4",
        u.to_str().unwrap(),
        "--header",
        img.to_str().unwrap(),
        "--radius",
        "0.1",
        "--epoch",
        "2025.0",
    ]);
    assert!(status.success(), "{err}");
    check_solution(&r2);
    assert_eq!(r2["crval_deg"], r["crval_deg"]);
    let solution = d.join("reference.wcs");
    fayde_fits::write_wcs_file(&solution, &truth().to_cards()).unwrap();
    let frames = d.join("frames.tsv");
    std::fs::write(
        &frames,
        format!("{}\t{}\n", img.display(), solution.display()).repeat(5),
    )
    .unwrap();
    let (profile, status, err) = fayde(&["calibrate", "--solved", frames.to_str().unwrap()]);
    assert!(status.success(), "{err}");
    assert_eq!(profile["calibration"]["frames"], 5);
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
#[ignore = "needs UCAC4 data: set FAYDE_UCAC4_DIR, run with --include-ignored"]
fn solves_the_next_frame_of_a_pass_from_the_previous_one() {
    let d = scratch("seq");
    let pointing = |c: (f64, f64)| {
        vec![
            format!("RA      = {:>20}", c.0 + 0.01),
            format!("DEC     = {:>20}", c.1 + 0.02),
        ]
    };
    let centre_b = (CENTRE.0 + 0.17, CENTRE.1 + 0.03);
    let (a, b) = (d.join("a.fits"), d.join("b.fits"));
    render(&a, &pointing(CENTRE));
    render_with(&b, &pointing(centre_b), &truth_at(centre_b));
    let u = ucac4_dir();
    let u = u.to_str().unwrap();
    let a_wcs = d.join("a.wcs");
    let (r, status, err) = fayde(&[
        "solve",
        "--image",
        a.to_str().unwrap(),
        "--ucac4",
        u,
        "--scale",
        "3.0",
        "--radius",
        "0.2",
        "--epoch",
        "2025.0",
        "-o",
        a_wcs.to_str().unwrap(),
    ]);
    assert!(status.success(), "{err}");
    check_solution(&r);

    let b_args = [
        "solve",
        "--image",
        b.to_str().unwrap(),
        "--ucac4",
        u,
        "--epoch",
        "2025.0",
    ];
    let (r, status, err) = fayde(&b_args);
    assert!(status.success(), "{err}");
    assert_eq!(r["solved"], false);
    assert!(
        r["reason"]
            .as_str()
            .unwrap()
            .starts_with("nothing to search"),
        "{r}"
    );

    let previous = ["--previous-wcs", a_wcs.to_str().unwrap()];
    let (r, status, err) = fayde(&[&b_args[..], &previous].concat());
    assert!(status.success(), "{err}");
    assert_eq!(r["solved"], false, "{r}");
    assert_eq!(r["search"][0]["stage"], "previous frame");
    assert_eq!(r["search"][0]["outcome"], "exhausted");

    let header = ["--previous-header", a.to_str().unwrap()];
    let (r, status, err) = fayde(&[&b_args[..], &previous, &header].concat());
    assert!(status.success(), "{err}");
    check_solution_against(&r, &truth_at(centre_b));
    assert_eq!(r["method"], "Sequence");
    assert_eq!(r["solved_by_stage"], "previous frame");
    assert_eq!(r["hypotheses_tested"], 1);
    let used = &r["priors"]["previous_frame"];
    assert_eq!(used["pointing_origin"], "RA/DEC");
    let slew = SkyPos::from_degrees(CENTRE.0, CENTRE.1)
        .unwrap()
        .separation(SkyPos::from_degrees(centre_b.0, centre_b.1).unwrap())
        .to_degrees();
    let shift = used["pointing_shift_deg"].as_f64().unwrap();
    assert!((shift - slew).abs() < 1e-3, "{used}");
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
#[ignore = "needs UCAC4 data: set FAYDE_UCAC4_DIR, run with --include-ignored"]
fn solves_with_a_star_table_and_an_imported_catalogue() {
    let d = scratch("table");
    let img = d.join("frame.fits");
    render(&img, &[]);
    let cat = Ucac4Catalog::open(ucac4_dir()).unwrap();
    let q = StarQuery {
        mag_max: Some(16.0),
        ..StarQuery::default()
    };
    let stars = cat.cone(truth().crval(), 0.55f64.to_radians(), &q).unwrap();
    let opt = |v: Option<f32>| v.map_or(String::new(), |v| v.to_string());
    let mut csv = String::from("id,ra,dec,pmra,pmdec,mag\n");
    for s in &stars {
        let (ra, dec) = s.pos.to_degrees();
        csv += &format!(
            "{},{ra:.9},{dec:.9},{},{},{}\n",
            s.id,
            opt(s.pm_mas_yr[0]),
            opt(s.pm_mas_yr[1]),
            opt(s.mag)
        );
    }
    let table = d.join("stars.csv");
    std::fs::write(&table, csv).unwrap();
    let fcat = d.join("stars.fcat");
    let run = |args: &[&str]| {
        let o = Command::new(env!("CARGO_BIN_EXE_fayde"))
            .args(args)
            .output()
            .unwrap();
        (o.status, String::from_utf8_lossy(&o.stdout).into_owned())
    };
    let (ok, text) = run(&["catalog", "check", table.to_str().unwrap()]);
    assert!(ok.success() && text.contains("Ready"), "{text}");
    let (ok, text) = run(&[
        "catalog",
        "import",
        table.to_str().unwrap(),
        "-o",
        fcat.to_str().unwrap(),
    ]);
    assert!(ok.success(), "{text}");
    assert!(
        text.contains(&format!("Imported {} stars", stars.len())),
        "{text}"
    );
    let (ok, text) = run(&["catalog", "check", fcat.to_str().unwrap()]);
    assert!(ok.success() && text.contains("Ready"), "{text}");
    for catalogue in [&table, &fcat] {
        let (r, status, err) = fayde(&[
            "solve",
            "--image",
            img.to_str().unwrap(),
            "--catalog",
            catalogue.to_str().unwrap(),
            "--ra",
            "150.0",
            "--dec",
            "2.0",
            "--radius",
            "0.2",
            "--scale",
            "3.0",
            "--epoch",
            "2025.0",
        ]);
        assert!(status.success(), "{err}");
        check_solution(&r);
        assert_eq!(r["identity"]["catalog"]["name"], "stars", "{r}");
    }
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn image_option_errors() {
    let d = scratch("err");
    let (_, status, err) = fayde(&[
        "solve",
        "--sources",
        "a.sources.fits",
        "--image",
        "b.fits",
        "--ucac4",
        ".",
    ]);
    assert!(!status.success() && err.contains("not both"), "{err}");
    let (_, status, err) = fayde(&[
        "detect",
        "--image",
        d.join("missing.fits").to_str().unwrap(),
    ]);
    assert!(!status.success() && err.contains("missing.fits"), "{err}");
    let _ = std::fs::remove_dir_all(&d);
}
