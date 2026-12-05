# Catalog file format

An `.fcat` file is Fayde's own catalog format. It holds the stars of one catalog sorted by position on the sky, so Fayde reads only the part of the sky near a frame. A Tycho-2 solve from the command line takes about 0.1 s with an `.fcat` file and about 1.8 s with the Tycho-2 text files.

The `fayde catalog import` command writes `.fcat` files from a star table or a Tycho-2 directory. To solve with one, pass its path to `--catalog`. Only Fayde reads `.fcat` files, so keep the catalog that you imported: you can always import it again. For more information, see [Import a large table](https://shaneryall.github.io/Fayde/0.7/catalog/#import-a-large-table).

Allow 24 bytes per star, or 16 bytes per star when you import with `--no-ids`. The cell table adds about 2.6 MB, and the manifest and the escape table usually add less than 20 KB.

## File structure

Binary numbers are little-endian. An `.fcat` file contains these parts, in order:

| Part            | Size                      | Content                                                                                                                                            |
| --------------- | ------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------- |
| Magic bytes     | 8 bytes                   | The ASCII text `FAYDECAT`                                                                                                                          |
| Format version  | 4 bytes                   | An unsigned integer with the value 2                                                                                                               |
| Manifest length | 4 bytes                   | An unsigned integer: the length of the manifest in bytes, without the padding                                                                      |
| Manifest        | Manifest length           | UTF-8 text, one `key = value` pair per line                                                                                                        |
| Padding         | 0 to 7 bytes              | Zero bytes, so that the cell table starts at a multiple of 8 bytes                                                                                 |
| Cell table      | 2,592,008 bytes           | 324,001 unsigned 64-bit integers. Entry `k` is the number of stars in the cells before cell `k`. The last entry is the number of stars in the file |
| Star records    | 16 bytes per star         | One record per star, sorted by cell                                                                                                                |
| Identifiers     | 8 bytes per star, or none | When the manifest says `ids = stored`, an unsigned 64-bit catalog identifier per star, in record order                                             |
| Escape table    | 16 bytes per entry        | One entry per star whose proper motion doesn't fit in its record                                                                                   |

## Manifest

The manifest describes the catalog. Fayde ignores keys that it doesn't know, and needs the keys that the table marks as required:

| Key             | Required | Content                                                                                           |
| --------------- | -------- | ------------------------------------------------------------------------------------------------- |
| `name`          | Yes      | The catalog name that solve reports show, for example `Tycho-2`                                   |
| `release`       | No       | The catalog's data release, for example `DR3`                                                     |
| `source`        | No       | The path of the file or directory you imported, or the text you pass to `--source`                |
| `columns`       | No       | The columns or files that the import used                                                         |
| `band`          | No       | The magnitude band, for example `Gaia G` or `Tycho VT`, or `unspecified`                          |
| `epoch`         | Yes      | The epoch of the star positions, as a Julian year                                                 |
| `stars`         | Yes      | The number of stars                                                                               |
| `magnitudes`    | No       | The smallest and largest magnitudes, separated by a space, or `none` when no star has a magnitude |
| `mag_limit`     | No       | The magnitude limit that the import applied                                                       |
| `sky_fraction`  | Yes      | The fraction of the sky's area that cells with stars cover, from 0 to 1                           |
| `max_pm_mas_yr` | Yes      | The largest total proper motion of a star, in milliarcseconds per year (mas/yr), or 0             |
| `ids`           | Yes      | `stored` when the file holds the identifiers, or `record numbers` when it doesn't                 |
| `pm_escapes`    | Yes      | The number of entries in the escape table                                                         |
| `fingerprint`   | Yes      | The 64-bit FNV-1a hash of every byte after the cell table, as 16 lowercase hexadecimal digits     |
| `created_by`    | No       | The Fayde version that wrote the file                                                             |
| `credit`        | No       | The credit line that the catalog's providers ask for                                              |
| `license`       | No       | The license of the catalog's data                                                                 |

Fayde computes `magnitudes`, `max_pm_mas_yr`, and `sky_fraction` from the rounded values, as it reads them back from the file.

## Star records

Each 16-byte star record contains the fields in the following table.

| Offset in the record | Type                    | Content                                                                                       |
| -------------------- | ----------------------- | --------------------------------------------------------------------------------------------- |
| 0                    | 32-bit unsigned integer | Right ascension at the manifest epoch, in units of 2⁻³² of a turn                             |
| 4                    | 32-bit signed integer   | Declination at the manifest epoch, in units of 2⁻³² of a turn, from −2³⁰ (−90°) to 2³⁰ (+90°) |
| 8                    | 16-bit signed integer   | Proper motion in right ascension, multiplied by cos(declination), in units of 0.025 mas/yr    |
| 10                   | 16-bit signed integer   | Proper motion in declination, in units of 0.025 mas/yr                                        |
| 12                   | 16-bit signed integer   | Magnitude in the manifest's band, in steps of 0.001                                           |
| 14                   | 8-bit unsigned integer  | Position error code                                                                           |
| 15                   | 8-bit unsigned integer  | Proper-motion error code                                                                      |

Each position step is 360° / 2³², or about 0.302 mas. To convert a position integer to degrees, multiply it by 360 / 2³².

Fayde writes −32,768 to both proper-motion fields when either component isn't finite or the proper motion goes in the escape table. When Fayde reads that sentinel in the right-ascension component, it looks up the record number in the escape table. A missing entry means the proper motion is missing. The magnitude field uses the same sentinel for a missing magnitude.

Fayde encodes the root mean square of the right-ascension and declination errors in mas and of the two proper-motion errors in mas/yr. If only one component has a finite error, Fayde uses that value. Fayde assigns the decoded error to both axes. The following table shows what each code represents.

| Code              | Error                                                      |
| ----------------- | ---------------------------------------------------------- |
| 0                 | Missing or negative error                                  |
| 1                 | 0                                                          |
| `k` from 2 to 255 | 0.001 × 2^((`k` − 2) / 8), from 0.001 to about 3.3 million |

For a positive error, Fayde selects the nearest code on a logarithmic scale and uses the nearest endpoint if the error falls outside the code range.

### Rounding

Fayde rounds each value to the nearest step of its field. Within each field's range, rounding changes a value by at most the amounts in the following table. The root mean square values assume values spread evenly within each step. Fayde stores a magnitude beyond ±32.767 as ±32.767.

| Value                         | Largest change | Root mean square change |
| ----------------------------- | -------------- | ----------------------- |
| Position, on each axis        | 0.151 mas      | 0.087 mas               |
| Proper motion, each component | 0.0125 mas/yr  | 0.0072 mas/yr           |
| Magnitude                     | 0.0005         | 0.0003                  |
| Positive error                | 4.4%           |                         |

The right-ascension step is 0.302 mas × cos(declination) on the sky, so it shrinks toward the poles. Proper-motion rounding changes the propagated position by up to about 0.125 mas per component over 10 years. For the rationale, see [Fayde's format design choices](https://shaneryall.github.io/Fayde/0.7/references/#faydes-own-choices-no-published-source).

## Identifiers

When the manifest says `ids = stored`, the identifiers follow the star records in the same order. Solve reports use those catalog identifiers, such as Gaia `source_id` values. When the manifest says `ids = record numbers`, solve reports use each star's record number, counting from 0 in file order.

## Escape table

Fayde uses the escape table when both proper-motion components are finite and either rounds outside ±819.175 mas/yr. This happens when the absolute value of either component is at least 819.1875 mas/yr before rounding. Each 16-byte entry contains the following fields.

| Offset in the entry | Type                    | Content                                                                     |
| ------------------- | ----------------------- | --------------------------------------------------------------------------- |
| 0                   | 64-bit unsigned integer | The record number of the star, counting from 0                              |
| 8                   | 32-bit float            | Proper motion in right ascension, multiplied by cos(declination), in mas/yr |
| 12                  | 32-bit float            | Proper motion in declination, in mas/yr                                     |

Fayde writes the entries in increasing record-number order.

## Sky cells

The cell table divides the sky into 324,000 cells: 900 zones of 0.2° in declination, from −90°, and 360 bins of 1° in right ascension, from 0°. A star at declination δ and right ascension α is in zone ⌊(δ + 90) / 0.2⌋ and bin ⌊α / 1⌋. Fayde uses the rounded coordinates and wraps α modulo 360°. Zones run from 0 to 899 and bins from 0 to 359, so Fayde assigns a star at declination +90° to zone 899. The cell number is zone × 360 + bin. Within each cell, Fayde sorts stars by right ascension, then by catalog identifier.

The stars of cell `k` are the records from `table[k]` up to, but not including, `table[k + 1]`. Equal entries mean an empty cell. To find the stars near a position, Fayde reads the cells near it, with a margin for proper motion.

## Compatibility

Fayde reads format version 2, the format that this page describes. It refuses a file of another version, says whether an older or a newer Fayde made it, and tells you to import the catalog again with your current release or to use the release that wrote the file. If the file's sizes or cell table don't add up, Fayde reports that the file is truncated or damaged and tells you to import the table again.

The format version changes when files of the earlier version need to be read differently. A release that changes the format version is a breaking release.

A pattern index records the fingerprint of the `.fcat` catalog you build it from. Fayde rejects the catalog if its fingerprint and the one recorded in the index differ. If you import a catalog again and its fingerprint changes, [rebuild its pattern indexes](https://shaneryall.github.io/Fayde/0.7/index-set/index.md).

For release and compatibility rules, see [Versioning](https://shaneryall.github.io/Fayde/0.7/versioning/index.md).
