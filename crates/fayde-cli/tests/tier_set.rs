use std::{path::PathBuf, process::Command};

use fayde_core::Portable;

fn fayde(args: &[&str]) -> (bool, String, String) {
    let o = Command::new(env!("CARGO_BIN_EXE_fayde"))
        .args(args)
        .output()
        .unwrap();
    (
        o.status.success(),
        String::from_utf8_lossy(&o.stdout).into(),
        String::from_utf8_lossy(&o.stderr).into(),
    )
}

fn scratch(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("fayde-tier-set-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// A star table of 4000 stars spread over 3° around RA 150°, Dec 2°.
fn star_table(path: &std::path::Path) {
    let mut s = 0x2545_f491_4f6c_dd1du64;
    let mut uniform = move || {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        (s >> 11) as f64 / (1u64 << 53) as f64
    };
    let mut text = String::from("ra,dec,mag\n");
    for _ in 0..4000 {
        let r = 3.0 * uniform().sqrt();
        let a = std::f64::consts::TAU * uniform();
        let dec = 2.0 + r * a.psin();
        let ra = 150.0 + r * a.pcos() / dec.to_radians().pcos();
        text.push_str(&format!("{ra:.6},{dec:.6},{:.2}\n", 8.0 + 8.0 * uniform()));
    }
    std::fs::write(path, text).unwrap();
}

#[test]
fn a_field_range_builds_one_index_per_tier_and_resumes() {
    let d = scratch("range");
    let table = d.join("stars.csv");
    star_table(&table);
    let set = d.join("set");
    let (t, s) = (table.to_str().unwrap(), set.to_str().unwrap());
    let build = [
        "index",
        "build",
        "--catalog",
        t,
        "--fov",
        "0.5:1",
        "--region",
        "150,2,1.5",
        "--oversampling",
        "5",
        "-o",
        s,
    ];
    let (ok, out, err) = fayde(&build);
    assert!(ok, "{err}");
    let manifest: serde_json::Value = serde_json::from_str(&out).unwrap();
    let files: Vec<&str> = manifest["tiers"]
        .as_array()
        .unwrap()
        .iter()
        .map(|t| t["file"].as_str().unwrap())
        .collect();
    assert_eq!(
        files,
        ["tier-0.500.fidx", "tier-0.707.fidx", "tier-1.000.fidx"]
    );
    assert!(set.join("index-set.json").is_file());

    let (ok, _, err) = fayde(&build);
    assert!(ok, "{err}");
    assert_eq!(err.matches("already built").count(), 3, "{err}");

    let (ok, out, err) = fayde(&["index", "info", s, "--verify"]);
    assert!(ok, "{err}");
    assert!(out.contains("\"verified\": true"), "{out}");

    let path = set.join("index-set.json");
    let mut wrong = manifest.clone();
    wrong["tiers"][0]["fov_deg"] = 4.0.into();
    std::fs::write(&path, wrong.to_string()).unwrap();
    let (ok, _, err) = fayde(&["index", "info", s, "--verify"]);
    assert!(!ok && err.contains("field of view"), "{err}");
    std::fs::write(&path, manifest.to_string()).unwrap();

    let tier = set.join("tier-0.707.fidx");
    let bytes = std::fs::read(&tier).unwrap();
    std::fs::write(&tier, &bytes[..bytes.len() - 8]).unwrap();
    let (ok, _, err) = fayde(&["index", "info", s]);
    assert!(!ok);
    assert!(err.contains("incomplete"), "{err}");

    let (ok, _, err) = fayde(&build);
    assert!(ok, "{err}");
    assert_eq!(err.matches("already built").count(), 2, "{err}");

    let mut edge = build.to_vec();
    edge.extend(["--min-edge", "0.1"]);
    let (ok, _, err) = fayde(&edge);
    assert!(!ok);
    assert!(err.contains("--min-edge"), "{err}");

    let mut narrow = build.to_vec();
    narrow[5] = "0.8:0.9";
    let (ok, _, err) = fayde(&narrow);
    assert!(!ok);
    assert!(err.contains("no tier field"), "{err}");
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn resuming_a_tier_uses_the_fingerprint_even_with_a_named_release() {
    let d = scratch("depth");
    let table = d.join("stars.csv");
    star_table(&table);
    let t = table.to_str().unwrap();
    let source = d.join("sky.fcat");
    let source = source.to_str().unwrap();
    let target = d.join("depth");
    let by_depth = [
        "index",
        "build",
        "--catalog",
        source,
        "--fov",
        "1:1",
        "--region",
        "150,2,1.5",
        "-o",
        target.to_str().unwrap(),
    ];
    let mut hashes = Vec::new();
    for limit in ["10", "15"] {
        let (ok, _, err) = fayde(&[
            "catalog",
            "import",
            t,
            "--release",
            "R1",
            "--mag-limit",
            limit,
            "-o",
            source,
        ]);
        assert!(ok, "{err}");
        let (ok, out, err) = fayde(&by_depth);
        assert!(ok && !err.contains("already built"), "{err}");
        let m: serde_json::Value = serde_json::from_str(&out).unwrap();
        hashes.push(m["tiers"][0]["content_hash"].clone());
        let (ok, _, err) = fayde(&by_depth);
        assert!(ok && err.contains("already built"), "{err}");
    }
    assert_ne!(hashes[0], hashes[1]);
    let _ = std::fs::remove_dir_all(&d);
}
