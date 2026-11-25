use super::*;
use crate::dense::DenseCatalog;

fn rec(id: u64, ra: f64, dec: f64) -> Record {
    Record {
        id,
        ra_deg: ra,
        dec_deg: dec,
        pm_mas_yr: [f32::NAN; 2],
        mag: 10.0 + (id % 7) as f32,
        pos_err_mas: [0.1; 2],
        pm_err_mas_yr: 0.1,
    }
}

fn meta() -> WriteMeta {
    WriteMeta {
        name: "grid".into(),
        release: String::new(),
        source: "test".into(),
        columns: "ra dec mag".into(),
        band: Band::GaiaG,
        epoch: 2016.0,
        mag_limit: None,
        store_ids: true,
        created_by: "test".into(),
        credit: String::new(),
        license: String::new(),
    }
}

fn temp(tag: &str) -> PathBuf {
    std::env::temp_dir().join(format!("fayde-fcat-{tag}-{}.fcat", std::process::id()))
}

/// A sky grid of stars, about 2,800 of them, with some proper motions.
fn grid() -> Vec<Record> {
    let mut recs = Vec::new();
    let mut id = 0;
    let mut dec = -89.95;
    while dec < 90.0 {
        let mut ra = 0.0;
        while ra < 360.0 {
            id += 1;
            let mut r = rec(id, ra, dec);
            if id % 3 == 0 {
                r.pm_mas_yr = [(id % 50) as f32 - 25.3, 13.7 - (id % 40) as f32];
            }
            recs.push(r);
            ra += 2.7;
        }
        dec += 1.3;
    }
    recs
}

fn ids(stars: &[Star]) -> Vec<u64> {
    let mut v: Vec<u64> = stars.iter().map(|s| s.id).collect();
    v.sort_unstable();
    v
}

/// The cones that the tests search: centre RA and Dec, radius, all in degrees.
const CONES: [(f64, f64, f64); 5] = [
    (0.2, 0.0, 3.0),
    (359.5, 40.0, 2.0),
    (120.0, 88.0, 5.0),
    (300.0, -89.5, 1.0),
    (45.0, 10.0, 30.0),
];

#[test]
fn round_trip_and_cones_match_brute_force() {
    let recs = grid();
    let path = temp("grid");
    let m = write(&path, recs.clone(), &meta()).unwrap();
    assert_eq!(m.stars, recs.len() as u64);
    assert!(is_fcat(&path));
    let cat = FcatCatalog::open(&path).unwrap();
    assert_eq!(cat.manifest(), &m);
    assert_eq!(cat.id().release, m.fingerprint);
    let named = temp("grid-named");
    let with_release = WriteMeta {
        release: "DR3".into(),
        ..meta()
    };
    write(&named, recs[..100].to_vec(), &with_release).unwrap();
    assert_eq!(FcatCatalog::open(&named).unwrap().id().release, "DR3");
    std::fs::remove_file(&named).unwrap();
    let mut n = 0;
    cat.scan(&StarQuery::default(), &mut |_| n += 1).unwrap();
    assert_eq!(n, recs.len());
    let stored: Vec<Record> = recs.iter().map(Record::quantized).collect();
    let at_2016 = StarQuery {
        epoch: Epoch::julian_year(2016.0),
        ..StarQuery::default()
    };
    for (ra, dec, r) in CONES {
        let c = SkyPos::from_degrees(ra, dec).unwrap();
        let r = f64::to_radians(r);
        let got = ids(&cat.cone(c, r, &at_2016).unwrap());
        let want: Vec<u64> = stored
            .iter()
            .filter(|w| c.separation(SkyPos::from_degrees(w.ra_deg, w.dec_deg).unwrap()) <= r)
            .map(|w| w.id)
            .collect();
        assert_eq!(got, want, "cone at {ra},{dec}");
    }
    std::fs::remove_file(&path).unwrap();
}

/// A deterministic sequence in [0, 1).
struct Lcg(u64);

impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

#[test]
fn quantization_stays_within_the_stated_bounds() {
    let mut rng = Lcg(7);
    for id in 0..20_000 {
        let r = Record {
            id,
            ra_deg: 360.0 * rng.next(),
            dec_deg: 180.0 * rng.next() - 90.0,
            pm_mas_yr: [
                (1600.0 * rng.next() - 800.0) as f32,
                (1600.0 * rng.next() - 800.0) as f32,
            ],
            mag: (25.0 * rng.next() - 2.0) as f32,
            pos_err_mas: [((5.0 * rng.next() - 2.0) * std::f64::consts::LN_10).pexp() as f32; 2],
            pm_err_mas_yr: ((4.0 * rng.next() - 2.0) * std::f64::consts::LN_10).pexp() as f32,
        };
        let q = r.quantized();
        let mas = |deg: f64| deg * 3.6e6;
        let dra = (q.ra_deg - r.ra_deg + 180.0).rem_euclid(360.0) - 180.0;
        assert!(mas(dra).abs() <= 0.151, "RA {r:?} -> {q:?}");
        assert!(mas(q.dec_deg - r.dec_deg).abs() <= 0.151, "Dec {r:?}");
        for k in 0..2 {
            assert!(
                (q.pm_mas_yr[k] - r.pm_mas_yr[k]).abs() <= 0.025 + 1e-4,
                "pm {r:?}"
            );
        }
        assert!((q.mag - r.mag).abs() <= 0.0005 + 1e-5, "mag {r:?}");
        let ratio = q.pos_err_mas[0] / r.pos_err_mas[0];
        assert!(
            (1.0 / 1.045..=1.045).contains(&ratio),
            "error {r:?} -> {q:?}"
        );
        let ratio = q.pm_err_mas_yr / r.pm_err_mas_yr;
        assert!((1.0 / 1.045..=1.045).contains(&ratio), "pm error {r:?}");
        assert_eq!(q.quantized(), q, "a decoded record encodes to itself");
    }
}

#[test]
fn missing_and_zero_values_survive() {
    let mut r = rec(1, 10.0, 10.0);
    r.mag = f32::NAN;
    r.pos_err_mas = [f32::NAN; 2];
    r.pm_err_mas_yr = 0.0;
    let q = r.quantized();
    assert!(q.mag.is_nan() && q.pm_mas_yr.iter().all(|v| v.is_nan()));
    assert!(q.pos_err_mas.iter().all(|v| v.is_nan()));
    assert_eq!(q.pm_err_mas_yr, 0.0);
    r.pos_err_mas = [3.0, f32::NAN];
    assert!((r.quantized().pos_err_mas[1] - 3.0).abs() < 0.14);
}

#[test]
fn fast_stars_keep_their_proper_motion_in_the_escape_table() {
    let mut barnard = rec(7, 269.452, 4.6934);
    barnard.pm_mas_yr = [-801.551, 10362.394];
    let mut slow = rec(8, 269.5, 4.7);
    slow.pm_mas_yr = [819.175, -819.175];
    let path = temp("escape");
    let m = write(&path, vec![slow, barnard, rec(9, 30.0, 0.0)], &meta()).unwrap();
    assert_eq!(m.pm_escapes, 1);
    assert!(
        (m.max_pm_mas_yr - 10393.3).abs() < 0.1,
        "{}",
        m.max_pm_mas_yr
    );
    let cat = FcatCatalog::open(&path).unwrap();
    let mut seen = Vec::new();
    let at_2016 = StarQuery {
        epoch: Epoch::julian_year(2016.0),
        ..StarQuery::default()
    };
    cat.scan(&at_2016, &mut |s| seen.push(s)).unwrap();
    let b = seen.iter().find(|s| s.id == 7).unwrap();
    assert_eq!(b.pm_mas_yr, [Some(-801.551), Some(10362.394)]);
    let s = seen.iter().find(|s| s.id == 8).unwrap();
    assert_eq!(s.pm_mas_yr, [Some(819.175), Some(-819.175)]);
    let later = StarQuery {
        epoch: Epoch::julian_year(2116.0),
        ..StarQuery::default()
    };
    let moved = SkyPos::from_degrees(269.452, 4.6934 + 1036.2394 / 3600.0).unwrap();
    let near = cat.cone(moved, 2f64.to_radians() / 60.0, &later).unwrap();
    assert_eq!(ids(&near), [7], "the cone reaches the star a century later");
    std::fs::remove_file(&path).unwrap();
}

#[test]
fn without_stored_ids_stars_are_numbered_by_record() {
    let recs = grid();
    let (with, without) = (temp("ids"), temp("noids"));
    write(&with, recs.clone(), &meta()).unwrap();
    let m = write(
        &without,
        recs.clone(),
        &WriteMeta {
            store_ids: false,
            ..meta()
        },
    )
    .unwrap();
    assert!(!m.ids_stored);
    let size = |p: &Path| std::fs::metadata(p).unwrap().len();
    let saved = size(&with) - size(&without);
    assert!(saved.abs_diff(8 * recs.len() as u64) < 16, "{saved}");
    let (a, b) = (
        FcatCatalog::open(&with).unwrap(),
        FcatCatalog::open(&without).unwrap(),
    );
    let mut numbers = Vec::new();
    b.scan(&StarQuery::default(), &mut |s| numbers.push(s.id))
        .unwrap();
    assert_eq!(numbers, (0..recs.len() as u64).collect::<Vec<_>>());
    let c = SkyPos::from_degrees(45.0, 10.0).unwrap();
    let (x, y) = (
        a.cone(c, 0.3, &StarQuery::default()).unwrap(),
        b.cone(c, 0.3, &StarQuery::default()).unwrap(),
    );
    assert_eq!(x.len(), y.len());
    assert!(x
        .iter()
        .zip(&y)
        .all(|(s, t)| s.pos == t.pos && s.mag == t.mag));
    std::fs::remove_file(&with).unwrap();
    std::fs::remove_file(&without).unwrap();
}

/// A file gives the same stars as an in-memory catalogue of the rows it decodes to: for cones,
/// and for the brightest stars of a cone, whose magnitudes tie in whole magnitudes here, at the
/// catalogue epoch and ten years later.
#[test]
fn cones_match_an_in_memory_catalogue_of_the_same_stars() {
    let stored: Vec<Record> = grid().iter().map(Record::quantized).collect();
    let path = temp("dense");
    write(&path, stored.clone(), &meta()).unwrap();
    let file = FcatCatalog::open(&path).unwrap();
    let memory = DenseCatalog::new(
        file.id(),
        [Band::GaiaG, Band::Default, Band::Default],
        stored.iter().map(|r| r.row(2016.0)).collect(),
    );
    for epoch in [2016.0, 2026.0] {
        let q = StarQuery {
            epoch: Epoch::julian_year(epoch),
            mag_max: Some(15.5),
            ..StarQuery::default()
        };
        for (ra, dec, r) in CONES {
            let c = SkyPos::from_degrees(ra, dec).unwrap();
            let r = f64::to_radians(r);
            let (mut a, mut b) = (file.cone(c, r, &q).unwrap(), memory.cone(c, r, &q).unwrap());
            a.sort_by_key(|s| s.id);
            b.sort_by_key(|s| s.id);
            assert_eq!(a, b, "cone at {ra},{dec} in {epoch}");
            assert_eq!(
                file.cone_brightest(c, r, &q, 40).unwrap(),
                memory.cone_brightest(c, r, &q, 40).unwrap()
            );
        }
    }
    std::fs::remove_file(&path).unwrap();
}

/// The bytes of a file are fixed: the records (two of them with no proper motion in
/// the record, one of those in the escape table), the identifiers and the escape table, after
/// the cell table. An independent encoder written from docs/fcat.md gave the same bytes.
#[test]
fn golden_fingerprint() {
    let mut recs = vec![
        rec(11, 0.0, -90.0),
        rec(12, 359.999_999_99, 90.0),
        rec(13, 180.25, -0.000_1),
        rec(14, 83.822_083, -5.391_111),
    ];
    recs[0].pm_mas_yr = [12.25, -3.5];
    recs[1].mag = f32::NAN;
    recs[2].pm_mas_yr = [-801.551, 10362.394];
    recs[3].pos_err_mas = [0.02, 0.03];
    recs[3].pm_err_mas_yr = 0.031;
    let path = temp("golden");
    let m = write(&path, recs, &meta()).unwrap();
    assert_eq!(m.fingerprint, "173ff67779d6eff7");
    let bytes = std::fs::read(&path).unwrap();
    assert_eq!(bytes.len(), 2_592_392);
    let len = u32::from_le_bytes(bytes[12..16].try_into().unwrap()) as usize;
    let data = (16 + len).next_multiple_of(8) + (CELLS + 1) * 8;
    let hex: String = bytes[data..].iter().map(|b| format!("{b:02x}")).collect();
    assert_eq!(
        hex,
        "00000000000000c0ea0174ffb036373733589b3b04942afc008000801027272ad8822d8057fbffff\
         00800080803e3737000000000000004000800080008037370b000000000000000e00000000000000\
         0d000000000000000c000000000000000200000000000000446348c493e92146"
    );
    std::fs::remove_file(&path).unwrap();
}

/// Development builds wrote format version 1, with 48-byte records: such a file, like one from a
/// newer Fayde, is refused with what to do.
#[test]
fn refuses_another_format_version_and_says_what_to_do() {
    let path = temp("v3");
    write(&path, vec![rec(1, 10.0, 10.0)], &meta()).unwrap();
    let mut bytes = std::fs::read(&path).unwrap();
    for (version, made_by) in [(1u32, "an older Fayde"), (VERSION + 1, "a newer Fayde")] {
        bytes[8..12].copy_from_slice(&version.to_le_bytes());
        std::fs::write(&path, &bytes).unwrap();
        let e = FcatCatalog::open(&path).err().unwrap().to_string();
        assert!(e.contains(&format!("made by {made_by}")), "{e}");
        assert!(e.contains("fayde catalog import"), "{e}");
    }
    std::fs::remove_file(&path).unwrap();
}

#[test]
fn a_header_claiming_a_huge_manifest_is_refused_before_reading_it() {
    let path = temp("huge");
    let mut bytes = MAGIC.to_vec();
    bytes.extend_from_slice(&VERSION.to_le_bytes());
    bytes.extend_from_slice(&0xff00_0000u32.to_le_bytes());
    bytes.extend_from_slice(&[0xff; 16]);
    std::fs::write(&path, bytes).unwrap();
    let e = FcatCatalog::open(&path).err().unwrap().to_string();
    assert!(e.contains("truncated or damaged"), "{e}");
    std::fs::remove_file(&path).unwrap();
}

/// With wrapping arithmetic, `huge` × 16 and `huge` × 8 would come to 16 and 8, the size of a
/// one-star file, so this file passes only a size check that wraps.
#[test]
fn a_star_count_whose_size_wraps_around_is_refused() {
    let path = temp("wrap");
    write(&path, vec![rec(1, 10.0, 10.0)], &meta()).unwrap();
    let bytes = std::fs::read(&path).unwrap();
    let len = u32::from_le_bytes(bytes[12..16].try_into().unwrap()) as usize;
    let table_start = (16 + len).next_multiple_of(8);
    let table_end = table_start + (CELLS + 1) * 8;
    let huge: u64 = 1 + (1 << 60);
    let text = std::str::from_utf8(&bytes[16..16 + len])
        .unwrap()
        .replace("stars = 1\n", &format!("stars = {huge}\n"));
    let mut out = MAGIC.to_vec();
    out.extend_from_slice(&VERSION.to_le_bytes());
    out.extend_from_slice(&(text.len() as u32).to_le_bytes());
    out.extend_from_slice(text.as_bytes());
    out.resize((16 + text.len()).next_multiple_of(8), 0);
    for c in bytes[table_start..table_end].chunks_exact(8) {
        let o = u64::from_le_bytes(c.try_into().unwrap());
        out.extend_from_slice(&if o == 1 { huge } else { o }.to_le_bytes());
    }
    out.extend_from_slice(&bytes[table_end..]);
    std::fs::write(&path, out).unwrap();
    let e = FcatCatalog::open(&path).err().unwrap().to_string();
    assert!(e.contains("truncated or damaged"), "{e}");
    std::fs::remove_file(&path).unwrap();
}

#[test]
fn verify_finds_a_changed_byte_that_opening_does_not() {
    let path = temp("verify");
    write(&path, grid(), &meta()).unwrap();
    FcatCatalog::open(&path).unwrap().verify().unwrap();
    let mut bytes = std::fs::read(&path).unwrap();
    let last = bytes.len() - 1;
    bytes[last] ^= 0x40;
    std::fs::write(&path, &bytes).unwrap();
    let cat = FcatCatalog::open(&path).unwrap();
    let e = cat.verify().unwrap_err().to_string();
    assert!(e.contains("fingerprint") && e.contains("again"), "{e}");
    std::fs::remove_file(&path).unwrap();
}

#[test]
fn rejects_a_truncated_file() {
    let path = temp("cut");
    write(&path, vec![rec(1, 10.0, 10.0), rec(2, 11.0, 10.0)], &meta()).unwrap();
    let len = std::fs::metadata(&path).unwrap().len();
    let f = std::fs::OpenOptions::new().write(true).open(&path).unwrap();
    f.set_len(len - 10).unwrap();
    let e = FcatCatalog::open(&path).err().unwrap().to_string();
    assert!(e.contains("truncated"), "{e}");
    std::fs::remove_file(&path).unwrap();
}

#[test]
fn an_escape_table_out_of_order_is_refused() {
    let mut a = rec(1, 10.0, 10.0);
    a.pm_mas_yr = [5000.0, 0.0];
    let mut b = rec(2, 11.0, 10.0);
    b.pm_mas_yr = [0.0, 5000.0];
    let path = temp("escapes");
    write(&path, vec![a, b], &meta()).unwrap();
    let mut bytes = std::fs::read(&path).unwrap();
    let n = bytes.len();
    let (first, second) = (n - 2 * ESCAPE_BYTES, n - ESCAPE_BYTES);
    let (x, y) = (
        bytes[first..first + 8].to_vec(),
        bytes[second..second + 8].to_vec(),
    );
    bytes[first..first + 8].copy_from_slice(&y);
    bytes[second..second + 8].copy_from_slice(&x);
    std::fs::write(&path, bytes).unwrap();
    let e = FcatCatalog::open(&path).err().unwrap().to_string();
    assert!(e.contains("truncated or damaged"), "{e}");
    std::fs::remove_file(&path).unwrap();
}

#[test]
fn moves_rows_to_the_file_epoch() {
    let row = Row {
        id: 1,
        ra_deg: 10.0,
        dec_deg: 0.0,
        epoch: 2000.0,
        pm_mas_yr: [0.0, 3600.0],
        pos_err_mas: [1.0; 2],
        central_epoch: [2000.0; 2],
        pm_err_mas_yr: [1.0; 2],
        mags: [9.0, f32::NAN, f32::NAN],
    };
    let r = Record::from_row(&row, 2010.0);
    assert!((r.dec_deg * 3600.0 - 36.0).abs() < 1e-6, "{}", r.dec_deg);
}
