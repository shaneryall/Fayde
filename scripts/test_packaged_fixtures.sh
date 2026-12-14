#!/bin/sh
set -eu
id=$(cargo pkgid -p fayde-wcs)
version=${id##*#}
package_dir="${CARGO_TARGET_DIR:-target}/package"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
printf '[workspace]\nresolver = "2"\nmembers = ["fayde-*"]\n\n[patch.crates-io]\n' > "$work/Cargo.toml"
for crate in fayde-core fayde-wcs fayde-catalog fayde-index fayde-solve fayde-fits; do
    tar -xzf "$package_dir/$crate-$version.crate" -C "$work"
    printf '%s = { path = "%s-%s" }\n' "$crate" "$crate" "$version" >> "$work/Cargo.toml"
done
cargo test --manifest-path "$work/Cargo.toml" -p fayde-wcs -p fayde-fits
