# fayde-cli

The `fayde-cli` crate provides the `fayde` command for the
[Fayde](https://github.com/shaneryall/Fayde) astrometric plate solver. You provide a FITS image of
a star field. The command finds the stars, matches them against a star catalog, and returns a
verified world coordinate system (WCS) solution with its measured accuracy.

You need a local copy of a star catalog, which isn't included with this crate.
`fayde data download` fetches Gaia DR3 stars and the pattern indexes built from them, 4.1 GB for
square images 0.5° to 4° wide, into a folder where `fayde solve` finds them without options. Gaia data
are free for non-commercial use; for the license and other catalogs, see
[Download data for solving](https://github.com/shaneryall/Fayde/blob/main/docs/data.md) and
[Choose and connect a star catalog](https://github.com/shaneryall/Fayde/blob/main/docs/catalog.md).

## Install the command

You need Rust 1.85 or later to build the command. In a terminal, build and install it with Cargo:

```bash
cargo install --locked fayde-cli
```

To install a prebuilt binary for Linux, macOS, or Windows without Rust, see
[Install the command-line tool](https://github.com/shaneryall/Fayde/blob/main/docs/install.md#install-the-command-line-tool).

## Use the command

To solve a frame, pass the FITS image and the catalog to `fayde solve`:

```bash
fayde solve --image FRAME --catalog CATALOG -o OUTPUT
```

Replace the following:

- `FRAME`: The path to the FITS image, for example `frame.fits`
- `CATALOG`: The path to the catalog directory or file, for example `Tycho2`, or leave out
  `--catalog CATALOG` to use the catalog and indexes that `fayde data download` fetched
- `OUTPUT`: The path to the WCS file to write, for example `frame.wcs`

The command prints a JSON report to standard output.

To list the commands, run `fayde --help`. To list a command's options and default values, run
the command with `--help`, for example `fayde solve --help`.

For more information, see the following pages:

- Priors and the report:
  [Use the command line](https://github.com/shaneryall/Fayde/blob/main/docs/usage.md)
- Source lists:
  [Source list format](https://github.com/shaneryall/Fayde/blob/main/docs/source-list.md)
- Pattern indexes:
  [Build pattern indexes](https://github.com/shaneryall/Fayde/blob/main/docs/index-set.md)
- Versioning:
  [Versioning](https://github.com/shaneryall/Fayde/blob/main/docs/versioning.md)

## License

Fayde uses the GNU General Public License, version 3 or later. For license terms and
attribution, see the `LICENSE` and `NOTICE` files in this crate. If you use Fayde in a
publication, cite it as described in
[`CITATION.cff`](https://github.com/shaneryall/Fayde/blob/main/CITATION.cff).
