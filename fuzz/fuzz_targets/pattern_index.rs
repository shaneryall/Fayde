//! Any bytes given as a pattern index file: the reader returns an index or an error, and an index
//! that opens answers lookups, star reads and its full check without panicking. Format 3 reads
//! its sections in place, so damage that opening lets through shows only when they are read.
#![no_main]

use fayde_core::UnitVector;
use fayde_index::{pattern::Shape, Region};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let Ok(index) = fayde_index::Index::from_bytes(data) else {
        return;
    };
    let _ = index.verify();
    let region = Region::new(UnitVector([0.0, 0.0, 1.0]), 0.2);
    for shape in [
        Shape {
            ratios: [0.3, 0.45, 0.6, 0.8, 0.9],
            largest: 0.01,
        },
        Shape {
            ratios: [0.9; 5],
            largest: 0.5,
        },
    ] {
        let _ = index.lookup(&shape, 0.02, None);
        let _ = index.lookup(&shape, 0.005, Some((0.001, 0.1)));
        let _ = index.lookup_in(&shape, 0.02, None, Some(&region), || false);
    }
    let stars = index.stars();
    for i in 0..stars.len().min(64) {
        let _ = stars.get(i);
    }
    let _ = index.star_tree().within([1.0, 0.0, 0.0], 0.1);
});
