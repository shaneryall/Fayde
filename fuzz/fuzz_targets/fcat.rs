//! Any bytes given as an `.fcat` catalog file: opening it returns a catalog or an error. The
//! reader takes a path, so each input is written to a file of this process first.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let path = std::env::temp_dir().join(format!("fayde-fuzz-{}.fcat", std::process::id()));
    if std::fs::write(&path, data).is_ok() {
        let _ = fayde_catalog::fcat::FcatCatalog::open(&path);
    }
});
