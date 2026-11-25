//! Any bytes given as an `.fcat` catalog file: opening it returns a catalog or an error, and a
//! catalog that opens answers cones, brightest-first cones, a scan and its full check without
//! panicking. The reader takes a path, so each input is written to a file of this process first.
#![no_main]

use fayde_catalog::{Catalog, StarQuery};
use fayde_core::SkyPos;
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let path = std::env::temp_dir().join(format!("fayde-fuzz-{}.fcat", std::process::id()));
    if std::fs::write(&path, data).is_err() {
        return;
    }
    let Ok(cat) = fayde_catalog::fcat::FcatCatalog::open(&path) else {
        return;
    };
    let _ = cat.verify();
    let query = StarQuery::default();
    for (ra, dec, r) in [(0.0, 0.0, 1.0), (180.0, 89.9, 3.0), (300.0, -45.0, 0.2)] {
        let centre = SkyPos::from_degrees(ra, dec).expect("valid position");
        let r = f64::to_radians(r);
        let _ = cat.cone(centre, r, &query);
        let _ = cat.cone_brightest(centre, r, &query, 10);
    }
    let mut n = 0usize;
    let _ = cat.scan(&query, &mut |_| n += 1);
});
