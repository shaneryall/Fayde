#![no_main]

use fayde_index::set::{SetManifest, MANIFEST};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let dir = std::env::temp_dir().join(format!("fayde-fuzz-set-{}", std::process::id()));
    if std::fs::create_dir_all(&dir).is_ok() && std::fs::write(dir.join(MANIFEST), data).is_ok() {
        // Only parse the manifest. Its paths do not identify real tier files.
        let _ = SetManifest::read(&dir);
    }
});
