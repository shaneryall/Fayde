//! Any bytes given as the manifest of a catalog in tiles (`catalog-set.json`): reading it returns
//! a manifest or an error, and opening the folder does too. The reader takes a folder, so each
//! input is written to a folder of this process first.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let dir = std::env::temp_dir().join(format!("fayde-fuzz-tiles-{}", std::process::id()));
    if std::fs::create_dir_all(&dir).is_err()
        || std::fs::write(dir.join(fayde_catalog::tiles::MANIFEST), data).is_err()
    {
        return;
    }
    if let Ok(m) = fayde_catalog::tiles::TileManifest::read(&dir) {
        let _ = (m.bands(), m.band_of(0.0), m.band_of(90.0), m.band_of(-90.0));
        let _ = fayde_catalog::tiles::TileCatalog::open(&dir);
    }
});
