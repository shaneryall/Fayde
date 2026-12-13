use super::*;
use crate::fcat::Record;

fn temp(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("fayde-tiles-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// About 5,000 stars over the whole sky, some fast, with magnitudes that cycle.
fn sky() -> Vec<Record> {
    let mut out = Vec::new();
    let mut id = 0u64;
    let mut dec = -89.9;
    while dec < 90.0 {
        let mut ra = 0.3;
        while ra < 360.0 {
            id += 1;
            out.push(Record {
                id,
                ra_deg: ra,
                dec_deg: dec,
                pm_mas_yr: if id % 7 == 0 {
                    [900.0, -40.0]
                } else {
                    [(id % 30) as f32 - 15.0, 5.0]
                },
                mag: 6.0 + (id % 97) as f32 / 10.0,
                pos_err_mas: [0.1, 0.1],
                pm_err_mas_yr: 0.1,
            });
            ra += 3.1;
        }
        dec += 1.7;
    }
    out
}

fn meta() -> WriteMeta {
    WriteMeta {
        name: "Sky".into(),
        release: "R1".into(),
        source: "test".into(),
        columns: String::new(),
        band: crate::Band::GaiaG,
        epoch: 2016.0,
        mag_limit: Some(16.0),
        store_ids: true,
        created_by: "test".into(),
        credit: "Test credit".into(),
        license: "Test licence".into(),
    }
}

fn ids(mut stars: Vec<Star>) -> Vec<u64> {
    stars.sort_by_key(|s| s.id);
    stars.into_iter().map(|s| s.id).collect()
}

fn query() -> StarQuery {
    StarQuery {
        epoch: Some(Epoch::julian_year(2026.0).unwrap()),
        ..StarQuery::default()
    }
}

#[test]
fn tiles_answer_cones_as_the_whole_file_does() {
    let d = temp("whole");
    let file = d.join("sky.fcat");
    let written = fcat::write(&file, sky(), &meta()).unwrap();
    let m = split(&file, 10.0, &d.join("tiles")).unwrap();
    assert_eq!(m.bands(), 18);
    assert_eq!(m.tiles.iter().map(|t| t.stars).sum::<u64>(), written.stars);
    assert_eq!(
        (m.credit.as_str(), m.license.as_str()),
        ("Test credit", "Test licence")
    );
    let whole = FcatCatalog::open(&file).unwrap();
    let tiles = TileCatalog::open(d.join("tiles")).unwrap();
    assert_eq!(tiles.id().name, "Sky");
    assert_eq!(tiles.id().release, whole.id().release);
    for (ra, dec, r) in [
        (10.0, 0.0, 3.0),
        (200.0, 9.9, 0.7),
        (359.0, -45.0, 12.0),
        (80.0, 89.5, 2.0),
        (300.0, -89.0, 5.0),
        (123.0, 30.05, 0.2),
    ] {
        let c = SkyPos::from_degrees(ra, dec).unwrap();
        let r = f64::to_radians(r);
        assert_eq!(
            ids(tiles.cone(c, r, &query()).unwrap()),
            ids(whole.cone(c, r, &query()).unwrap()),
            "{ra} {dec}"
        );
        assert_eq!(
            ids(tiles.cone_brightest(c, r, &query(), 7).unwrap()),
            ids(whole.cone_brightest(c, r, &query(), 7).unwrap()),
            "{ra} {dec}"
        );
    }
    let mut n = 0;
    tiles.scan(&query(), &mut |_| n += 1).unwrap();
    assert_eq!(n as u64, written.stars);
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn a_missing_band_names_the_download_and_a_loose_query_skips_it() {
    let d = temp("missing");
    let file = d.join("sky.fcat");
    fcat::write(&file, sky(), &meta()).unwrap();
    let dir = d.join("tiles");
    let mut m = split(&file, 10.0, &dir).unwrap();
    m.pack = "sky-deep".into();
    let gone = m.band_of(25.0);
    let tile = m.tiles.iter().position(|t| t.band == gone).unwrap();
    std::fs::remove_file(dir.join(&m.tiles[tile].file)).unwrap();
    m.tiles.remove(tile);
    m.write(&dir).unwrap();
    let tiles = TileCatalog::open(&dir).unwrap();
    let near = SkyPos::from_degrees(40.0, 24.0).unwrap();
    let far = SkyPos::from_degrees(40.0, -24.0).unwrap();
    let r = 2f64.to_radians();
    let epoch = Epoch::julian_year(2026.0).unwrap();
    assert!(!tiles.covers(near, r, epoch) && tiles.covers(far, r, epoch));
    let e = tiles.cone(near, r, &query()).unwrap_err().to_string();
    assert!(
        e.contains("fayde data download sky-deep --around 40.000,25.000,5.000"),
        "{e}"
    );
    let loose = StarQuery {
        strict: false,
        ..query()
    };
    let some = tiles.cone(near, r, &loose).unwrap();
    assert!(some.iter().all(|s| s.pos.to_degrees().1 < 20.0 + 1e-6));
    assert!(!tiles.cone(far, r, &query()).unwrap().is_empty());
    assert!(tiles.scan(&query(), &mut |_| {}).is_err());
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn a_manifest_with_an_odd_band_height_or_a_bad_file_name_is_refused() {
    let d = temp("bad");
    let file = d.join("sky.fcat");
    fcat::write(&file, sky(), &meta()).unwrap();
    assert!(split(&file, 0.3, &d.join("t1")).is_err());
    assert!(split(&file, 1e-12, &d.join("t1")).is_err());
    let dir = d.join("t2");
    let mut m = split(&file, 30.0, &dir).unwrap();
    m.tiles[0].file = "../sky.fcat".into();
    m.write(&dir).unwrap();
    assert!(TileManifest::read(&dir).is_err());
    let mut m = split(&file, 30.0, &dir).unwrap();
    for bad in ["x; rm -rf ~", "--mirror=https://example.org", ".hidden"] {
        m.pack = bad.into();
        m.write(&dir).unwrap();
        assert!(TileManifest::read(&dir).is_err(), "{bad}");
    }
    m.pack = "sky-deep".into();
    m.license = "ok\u{1b}[2J".into();
    m.write(&dir).unwrap();
    assert!(TileManifest::read(&dir).is_err());
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn a_split_keeps_star_numbers_identity_and_empty_bands() {
    let d = temp("numbers");
    let file = d.join("sky.fcat");
    let north: Vec<Record> = sky().into_iter().filter(|r| r.dec_deg > 0.0).collect();
    let meta = WriteMeta {
        release: String::new(),
        store_ids: false,
        ..meta()
    };
    fcat::write(&file, north, &meta).unwrap();
    let dir = d.join("tiles");
    let m = split(&file, 10.0, &dir).unwrap();
    assert_eq!(m.empty, (0..9).collect::<Vec<u32>>());
    let whole = FcatCatalog::open(&file).unwrap();
    let tiles = TileCatalog::open(&dir).unwrap();
    assert_eq!(tiles.id().release, whole.id().release);
    let across = SkyPos::from_degrees(50.0, 30.0).unwrap();
    let r = 4f64.to_radians();
    let found = ids(tiles.cone(across, r, &query()).unwrap());
    assert_eq!(found, ids(whole.cone(across, r, &query()).unwrap()));
    assert!(found.windows(2).all(|w| w[0] < w[1]));
    let south = SkyPos::from_degrees(50.0, -40.0).unwrap();
    assert!(tiles.cone(south, r, &query()).unwrap().is_empty());
    let mut n = 0;
    tiles.scan(&query(), &mut |_| n += 1).unwrap();
    assert_eq!(n as u64, whole.manifest().stars);
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn a_split_never_writes_over_its_input() {
    let d = temp("alias");
    let file = d.join(tile_file(0));
    fcat::write(&file, sky(), &meta()).unwrap();
    let before = std::fs::read(&file).unwrap();
    assert!(split(&file, 10.0, &d).is_err());
    assert_eq!(std::fs::read(&file).unwrap(), before);
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn a_fallback_answers_a_cone_beyond_the_tiles_from_the_main_catalog() {
    let d = temp("fallback");
    let file = d.join("sky.fcat");
    fcat::write(&file, sky(), &meta()).unwrap();
    let dir = d.join("tiles");
    let mut m = split(&file, 10.0, &dir).unwrap();
    let keep = m.band_of(25.0);
    m.tiles.retain(|t| t.band == keep);
    m.write(&dir).unwrap();
    let whole = FcatCatalog::open(&file).unwrap();
    let tiles = TileCatalog::open(&dir).unwrap();
    let both = crate::Fallback {
        deep: &tiles,
        main: &whole,
    };
    assert_eq!(both.id().location, tiles.id().location);
    assert_eq!(both.fingerprint(), Some(m.source_fingerprint.as_str()));
    assert_eq!(both.fingerprint(), whole.fingerprint());
    assert_eq!(both.reference_epoch(), Some(2016.0));
    let r = 1f64.to_radians();
    for dec in [25.0, -40.0, 21.0] {
        let c = SkyPos::from_degrees(40.0, dec).unwrap();
        assert_eq!(
            ids(both.cone(c, r, &query()).unwrap()),
            ids(whole.cone(c, r, &query()).unwrap()),
            "{dec}"
        );
    }
    assert!(tiles
        .cone(SkyPos::from_degrees(40.0, -40.0).unwrap(), r, &query())
        .is_err());
    let _ = std::fs::remove_dir_all(&d);
}
