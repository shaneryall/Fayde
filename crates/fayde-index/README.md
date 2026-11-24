# fayde-index

The `fayde-index` crate builds and reads pattern indexes for the
[Fayde](https://github.com/shaneryall/Fayde) astrometric plate solver. It selects stars uniformly
on a HEALPix grid and provides a k-d tree. Its versioned index files hold the stars, the four-star
patterns, and a content hash. Format 2 keeps the patterns in a hash table. Format 3 sorts them by
shape.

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
