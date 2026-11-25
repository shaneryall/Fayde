//! Index format 3: sorted patterns return the same matches as the pattern table, survive the
//! file round trip, come out byte for byte the same from the external sort, the stored star tree
//! finds what a tree built from the stars finds, lookups limited to a region return the matches
//! inside it in both formats, and damaged files are refused or caught by `verify`.

use fayde_core::Portable;

use fayde_catalog::{memory::MemoryCatalog, CatalogId, Star};
use fayde_core::SkyPos;
use fayde_index::{
    build, build_from_catalog, build_sorted_from_catalog,
    kdtree::{chord, KdTree},
    pattern::{angle, shape_of, Shape},
    write_sorted, BuildParams, Index, Region, SORTED_FORMAT_VERSION,
};

fn uniform(seed: u64) -> impl FnMut() -> f64 {
    let mut s = seed;
    move || {
        s = s
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (s >> 11) as f64 / (1u64 << 53) as f64
    }
}

fn synthetic_stars() -> Vec<Star> {
    let mut rnd = uniform(0x5DEE_CE66_D1CE_4E5B);
    let (ra0, dec0, radius) = (45.0, 10.0, 2.2);
    (0..4000u64)
        .map(|i| {
            let r = radius * rnd().sqrt();
            let phi = 2.0 * std::f64::consts::PI * rnd();
            let dec = dec0 + r * phi.psin();
            let ra = ra0 + r * phi.pcos() / dec.to_radians().pcos();
            Star {
                id: i + 1,
                pos: SkyPos::from_degrees(ra, dec).unwrap(),
                mag: Some(6.0 + 9.0 * rnd() as f32),
                pos_err_mas: [20.0, 20.0],
                pm_mas_yr: [Some(0.0), Some(0.0)],
            }
        })
        .collect()
}

fn synthetic_params(max_error: f64) -> BuildParams {
    BuildParams {
        fov_deg: 1.0,
        min_edge_deg: 0.04,
        stars_per_fov: 40.0,
        pattern_max_error: max_error,
        field_oversampling: 100.0,
        region: Some([45.0, 10.0, 2.0]),
        ..BuildParams::default()
    }
}

fn synthetic_index(max_error: f64) -> Index {
    let id = CatalogId {
        name: "synthetic".into(),
        release: "0".into(),
        location: String::new(),
    };
    build(&synthetic_stars(), id, &synthetic_params(max_error)).unwrap()
}

/// A lookup: image shape, tolerance and range of the largest edge.
type Query = (Shape, f64, Option<(f64, f64)>);

/// Lookups near the index's own patterns, at several tolerances and scale ranges, and some at
/// random shapes.
fn queries(index: &Index) -> Vec<Query> {
    let mut rnd = uniform(0x9E37_79B9_7F4A_7C15);
    let table = index.table().unwrap();
    let filled: Vec<_> = table.slots().filter(|s| !s.is_empty()).collect();
    let mut out = Vec::new();
    for slot in filled.iter().step_by(filled.len() / 300 + 1) {
        let pts = slot.stars.map(|s| index.stars().vec(s as usize).unwrap());
        let (sky, _) = shape_of(&pts, angle);
        for tol in [0.002, 0.006, 0.02] {
            let mut ratios = sky
                .ratios
                .map(|r| (r + tol * (2.0 * rnd() - 1.0)).clamp(0.0, 1.0));
            ratios.sort_by(f64::total_cmp);
            let shape = Shape {
                ratios,
                largest: 100.0,
            };
            let l = sky.largest / shape.largest;
            for range in [None, Some((0.97 * l, 1.03 * l)), Some((2.0 * l, 3.0 * l))] {
                out.push((shape, tol, range));
            }
        }
    }
    for _ in 0..200 {
        let mut ratios = [0.0; 5].map(|_| rnd());
        ratios.sort_by(f64::total_cmp);
        out.push((
            Shape {
                ratios,
                largest: 100.0,
            },
            0.02,
            None,
        ));
    }
    out
}

fn assert_same_lookups(a: &Index, b: &Index, queries: &[Query]) {
    let mut found = 0;
    for (shape, tol, range) in queries {
        let expected = a.lookup(shape, *tol, *range);
        assert_eq!(
            b.lookup(shape, *tol, *range),
            expected,
            "{shape:?} {tol} {range:?}"
        );
        found += expected.len();
    }
    assert!(
        found > queries.len() / 2,
        "only {found} matches in {} lookups",
        queries.len()
    );
}

/// The star trees of `a` and `b` find the same stars as a tree built from `a`'s stars.
fn assert_same_tree(a: &Index, b: &Index) {
    let built = KdTree::build(a.stars().iter().map(|s| s.vec).collect());
    let mut rnd = uniform(0x7EE5);
    let mut found = 0;
    for _ in 0..2_000 {
        let i = (rnd() * a.stars().len() as f64) as usize;
        let v = a.stars().vec(i).unwrap();
        let q = v.map(|c| c + 0.01 * (rnd() - 0.5));
        let r = chord((0.5 * rnd()).to_radians());
        let expected = built.within(q, r);
        found += expected.len();
        for tree in [a.star_tree(), b.star_tree()] {
            assert_eq!(tree.within(q, r), expected);
            assert_eq!(tree.any_within(q, r), !expected.is_empty());
        }
    }
    assert!(found > 2_000, "{found}");
}

fn temp(tag: &str) -> std::path::PathBuf {
    std::env::temp_dir().join(format!("fayde-sorted-{tag}-{}.fidx", std::process::id()))
}

fn fnv(bytes: &[u8]) -> u64 {
    bytes.iter().fold(0xcbf2_9ce4_8422_2325, |h, &b| {
        (h ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3)
    })
}

/// The byte range of the section tagged `tag` in a format 3 file.
fn section(bytes: &[u8], tag: &[u8; 4]) -> std::ops::Range<usize> {
    let u64_at = |at: usize| u64::from_le_bytes(bytes[at..at + 8].try_into().unwrap()) as usize;
    let table = u64_at(bytes.len() - 16);
    let count = u32::from_le_bytes(bytes[table..table + 4].try_into().unwrap()) as usize;
    (0..count)
        .map(|i| table + 8 + 24 * i)
        .find(|&at| &bytes[at..at + 4] == tag)
        .map(|at| u64_at(at + 8)..u64_at(at + 8) + u64_at(at + 16))
        .unwrap()
}

/// `bytes` with a fresh hash, so that only the damage inside is left to find.
fn rehash(mut bytes: Vec<u8>) -> Vec<u8> {
    let n = bytes.len() - 8;
    let h = fnv(&bytes[..n]);
    bytes[n..].copy_from_slice(&h.to_le_bytes());
    bytes
}

#[test]
fn sorted_patterns_give_the_same_matches_as_the_table() {
    // 50 bins, and 1,000 bins, where wide windows walk the directory instead of listing keys.
    for max_error in [0.005, 0.00025] {
        let table = synthetic_index(max_error);
        let sorted = table.sorted().unwrap();
        assert_eq!(sorted.meta().format_version, SORTED_FORMAT_VERSION);
        assert_eq!(sorted.pattern_count(), table.pattern_count());
        assert_eq!(sorted.stars(), table.stars());
        assert!(table.pattern_count() > 20_000, "{:?}", table.meta());
        assert_same_lookups(&table, &sorted, &queries(&table));
    }
}

#[test]
fn region_lookups_return_the_matches_inside_the_region_in_both_formats() {
    let table = synthetic_index(0.005);
    let sorted = table.sorted().unwrap();
    let path = temp("region");
    sorted.write(&path).unwrap();
    let opened = Index::open(&path).unwrap();
    let queries = queries(&table);
    let at = |ra: f64, dec: f64| SkyPos::from_degrees(ra, dec).unwrap().to_unit_vector();
    // The synthetic stars fill 2.2 degrees around (45, 10).
    let regions = [
        Region::new(at(45.0, 10.0), 0.3f64.to_radians()),
        Region::new(at(45.5, 9.4), 0.8f64.to_radians()),
        Region::new(at(44.2, 10.9), 1.5f64.to_radians()),
        Region::new(at(45.0, 10.0), 3.0f64.to_radians()),
        Region::new(at(200.0, -40.0), 2.0f64.to_radians()),
    ];
    let mut inside = [0usize; 5];
    for (n, region) in regions.iter().enumerate() {
        for (shape, tol, range) in &queries {
            let expected: Vec<_> = table
                .lookup(shape, *tol, *range)
                .into_iter()
                .filter(|m| {
                    m.stars
                        .iter()
                        .all(|&s| region.contains(&table.stars().vec(s as usize).unwrap()))
                })
                .collect();
            inside[n] += expected.len();
            for index in [&table, &sorted, &opened] {
                let got = index.lookup_in(shape, *tol, *range, Some(region), || false);
                assert_eq!(
                    got.as_ref(),
                    Some(&expected),
                    "{shape:?} {tol} {range:?} {n}"
                );
            }
        }
    }
    // No whole pattern fits in 0.3 degrees; more fit as the regions grow.
    assert!(
        inside[1] > 0 && inside[2] > inside[1] && inside[3] > inside[2],
        "{inside:?}"
    );
    assert_eq!(inside[4], 0);
    let all: usize = queries
        .iter()
        .map(|(s, t, r)| table.lookup(s, *t, *r).len())
        .sum();
    assert!(inside[3] <= all && inside[2] < all, "{inside:?} of {all}");
    drop(opened);
    std::fs::remove_file(&path).unwrap();
}

#[test]
fn a_sorted_index_survives_the_file_round_trip() {
    let table = synthetic_index(0.005);
    let sorted = table.sorted().unwrap();
    let path = temp("round-trip");
    sorted.write(&path).unwrap();
    let bytes = std::fs::read(&path).unwrap();
    assert_eq!(&bytes[..8], b"FAYDEIDX");
    assert_eq!(u32::from_le_bytes(bytes[8..12].try_into().unwrap()), 3);
    assert_eq!(fnv(&bytes[..bytes.len() - 8]), sorted.content_hash());
    assert_eq!(Index::read(&path).unwrap(), sorted);
    assert_eq!(Index::from_bytes(&bytes).unwrap(), sorted);
    let opened = Index::open(&path).unwrap();
    assert_eq!(opened, sorted);
    opened.verify().unwrap();
    assert!(opened.table().is_none() && opened.sorted_patterns().is_some());
    assert_same_lookups(&table, &opened, &queries(&table));
    assert_same_tree(&table, &opened);
    // Windows refuses to delete a file that is still mapped.
    drop(opened);
    std::fs::remove_file(&path).unwrap();
}

#[test]
fn the_external_sort_writes_the_same_bytes() {
    let table = synthetic_index(0.005);
    let in_memory = temp("in-memory");
    table.sorted().unwrap().write(&in_memory).unwrap();
    let expected = std::fs::read(&in_memory).unwrap();
    std::fs::remove_file(&in_memory).unwrap();
    for run_entries in [97, 5_000, usize::MAX / 2] {
        let path = temp(&format!("runs-{run_entries}"));
        let mut messages = 0;
        write_sorted(&table, &path, run_entries, &mut |_| messages += 1).unwrap();
        assert_eq!(
            std::fs::read(&path).unwrap(),
            expected,
            "runs of {run_entries}"
        );
        assert!(messages >= 2);
        std::fs::remove_file(&path).unwrap();
    }
    let leftovers: Vec<_> = std::fs::read_dir(std::env::temp_dir())
        .unwrap()
        .filter_map(Result::ok)
        .filter(|e| {
            let name = e.file_name().to_string_lossy().into_owned();
            name.contains("fayde-sorted-runs") && name.contains(".runs-")
        })
        .collect();
    assert!(leftovers.is_empty(), "run folders left behind");
}

#[test]
fn damaged_sorted_files_are_refused_or_caught() {
    let table = synthetic_index(0.005);
    let sorted = table.sorted().unwrap();
    let path = temp("damaged");
    sorted.write(&path).unwrap();
    let good = std::fs::read(&path).unwrap();
    let entries = section(&good, b"PENT");
    let directory = section(&good, b"PKEY");
    let tree = section(&good, b"TREE");

    // Any changed byte fails the hash.
    let mut flipped = good.clone();
    flipped[entries.start + 5] ^= 0x10;
    assert!(Index::from_bytes(&flipped).unwrap_err().contains("hash"));

    // With the hash made good again, the checks find what is wrong.
    let mut star_out = good.clone();
    star_out[entries.start + 3] = 0xff; // the first star number's top byte
    let mut keys_out_of_order = good.clone();
    let first_key = directory.start + 16;
    keys_out_of_order[first_key..first_key + 8].copy_from_slice(&u64::MAX.to_le_bytes());
    // Swap the first two entries of the first key that has two.
    let u64_at = |at: usize| u64::from_le_bytes(good[at..at + 8].try_into().unwrap()) as usize;
    let keys = u64_at(directory.start);
    let starts = directory.start + 16 + 8 * keys;
    let first_pair = (0..keys)
        .map(|i| u64_at(starts + 8 * i))
        .zip((1..=keys).map(|i| u64_at(starts + 8 * i)))
        .find(|(a, b)| b - a >= 2)
        .unwrap()
        .0;
    let mut order = good.clone();
    let (a, b) = (
        entries.start + 27 * first_pair,
        entries.start + 27 * (first_pair + 1),
    );
    let first: Vec<u8> = order[a..b].to_vec();
    order.copy_within(b..b + 27, a);
    order[b..b + 27].copy_from_slice(&first);
    // Swap the tree's first two positions, and point its middle one outside the star table.
    let mut tree_swapped = good.clone();
    let first_two: Vec<u8> = tree_swapped[tree.start..tree.start + 8].to_vec();
    tree_swapped[tree.start..tree.start + 4].copy_from_slice(&first_two[4..]);
    tree_swapped[tree.start + 4..tree.start + 8].copy_from_slice(&first_two[..4]);
    let mut tree_out = good.clone();
    let middle = tree.start + 4 * (tree.len() / 8);
    tree_out[middle..middle + 4].copy_from_slice(&u32::MAX.to_le_bytes());
    for (damaged, expected) in [
        (star_out, "outside the star table"),
        (keys_out_of_order, "increasing order"),
        (order, "store order"),
        (tree_swapped, "star tree"),
        (tree_out, "star tree"),
    ] {
        let damaged = rehash(damaged);
        let Err(err) = Index::from_bytes(&damaged) else {
            panic!("a file whose damage should read \"{expected}\" loaded");
        };
        assert!(err.contains(expected), "{err}");
        std::fs::write(&path, &damaged).unwrap();
        let opened = Index::open(&path).unwrap();
        for (shape, tol, range) in queries(&table).iter().take(300) {
            let _ = opened.lookup(shape, *tol, *range);
        }
        for i in (0..opened.stars().len()).step_by(7) {
            let q = opened.stars().vec(i).unwrap();
            let _ = opened.star_tree().within(q, chord(0.3f64.to_radians()));
        }
        assert!(opened.verify().unwrap_err().contains(expected));
        drop(opened);
    }

    // Lengths that don't add up.
    for cut in [1, 9, 17, good.len() / 2] {
        std::fs::write(&path, &good[..good.len() - cut]).unwrap();
        assert!(Index::open(&path).is_err(), "cut {cut}");
        assert!(Index::from_bytes(&good[..good.len() - cut]).is_err());
    }
    std::fs::remove_file(&path).unwrap();
}

#[test]
fn a_build_written_straight_to_format_3_matches_a_converted_build() {
    let catalog = MemoryCatalog::new(synthetic_stars());
    let params = synthetic_params(0.005);
    let converted = temp("build-converted");
    let table = build_from_catalog(&catalog, &params).unwrap();
    assert!(table.pattern_count() > 20_000);
    write_sorted(&table, &converted, 1 << 25, &mut |_| {}).unwrap();
    for run_entries in [1 << 20, 1 << 25] {
        let straight = temp(&format!("build-straight-{run_entries}"));
        let opened =
            build_sorted_from_catalog(&catalog, &params, &straight, run_entries, &mut |_| {})
                .unwrap();
        assert_eq!(opened.meta().format_version, SORTED_FORMAT_VERSION);
        opened.verify().unwrap();
        drop(opened);
        assert_eq!(
            std::fs::read(&straight).unwrap(),
            std::fs::read(&converted).unwrap()
        );
        std::fs::remove_file(&straight).unwrap();
    }
    std::fs::remove_file(&converted).unwrap();
}
