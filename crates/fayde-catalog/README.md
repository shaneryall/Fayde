# fayde-catalog

The `fayde-catalog` crate provides star catalog access for the
[Fayde](https://github.com/shaneryall/Fayde) astrometric plate solver. It contains the `Catalog`
trait, readers for the original UCAC4 and Tycho-2 files, a reader for star tables such as Gaia
downloads, Fayde's own `.fcat` format for imported tables, detection of which of these is at a
path, and proper-motion propagation with error growth.

For more information about Fayde and how to install the `fayde` command or Python package, see
the [Fayde README](https://github.com/shaneryall/Fayde#readme).

All Fayde crates share one release version. Each crate requires exactly that version of the
other Fayde crates.

For more information about the algorithms, see the
[references](https://github.com/shaneryall/Fayde/blob/main/docs/references.md).

## License

Fayde uses the GNU General Public License, version 3 or later. For license terms and
attribution, see the `LICENSE` and `NOTICE` files in this crate. If you use Fayde in a
publication, cite it as described in
[`CITATION.cff`](https://github.com/shaneryall/Fayde/blob/main/CITATION.cff).
