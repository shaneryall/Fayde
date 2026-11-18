use std::path::PathBuf;
use std::process::Command;

use fayde_core::{PixelPos, SkyPos};
use fayde_solve::Source;
use fayde_wcs::TanWcs;

fn fayde(args: &[&str]) -> (std::process::ExitStatus, String) {
    let o = Command::new(env!("CARGO_BIN_EXE_fayde"))
        .args(args)
        .output()
        .unwrap();
    (o.status, String::from_utf8_lossy(&o.stderr).into())
}

fn scratch(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("fayde-seq-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

#[test]
fn previous_frame_options() {
    let d = scratch("opts");
    let p = |name: &str| d.join(name).to_str().unwrap().to_string();
    let sources: Vec<Source> = (0..10)
        .map(|i| Source::at(100.0 + 80.0 * f64::from(i), 300.0 + 50.0 * f64::from(i)))
        .collect();
    fayde_fits::write_sources(p("b.sources.fits"), &sources, 1024, 1024).unwrap();
    let tan = TanWcs::new(
        SkyPos::from_degrees(150.0, 2.0).unwrap(),
        PixelPos::new(255.5, 255.5),
        [[-3.0 / 3600.0, 0.0], [0.0, 3.0 / 3600.0]],
    )
    .unwrap();
    let mut cards = tan.to_cards();
    cards.push(format!("IMAGEW  = {:>20}", 512));
    cards.push(format!("IMAGEH  = {:>20}", 512));
    fayde_fits::write_wcs_file(p("a.wcs"), &cards).unwrap();
    let (list, wcs, missing) = (p("b.sources.fits"), p("a.wcs"), p("no-ucac4"));

    let (ok, err) = fayde(&[
        "solve",
        "--sources",
        &list,
        "--ucac4",
        &missing,
        "--previous-header",
        &wcs,
    ]);
    assert!(
        !ok.success() && err.contains("--previous-header goes with --previous-wcs"),
        "{err}"
    );

    let (ok, err) = fayde(&[
        "solve",
        "--sources",
        &list,
        "--ucac4",
        &missing,
        "--previous-wcs",
        &wcs,
    ]);
    assert!(!ok.success());
    assert!(
        err.contains(
            "warning: previous WCS is for a 512 x 512 image and this frame is 1024 x 1024: \
             not used"
        ),
        "{err}"
    );

    let (_, err) = fayde(&[
        "verify",
        "--sources",
        &list,
        "--ucac4",
        &missing,
        "--wcs",
        &wcs,
        "--previous-wcs",
        &wcs,
    ]);
    assert!(
        err.contains("--previous-wcs is not used by fayde verify: ignored"),
        "{err}"
    );

    let (ok, err) = fayde(&[
        "solve",
        "--sources",
        &list,
        "--ucac4",
        &missing,
        "--previous-wcs",
        &wcs,
        "-o",
        &wcs,
    ]);
    assert!(
        !ok.success() && err.contains("is the --previous-wcs input"),
        "{err}"
    );
    assert!(std::path::Path::new(&wcs).exists());
    let _ = std::fs::remove_dir_all(&d);
}
