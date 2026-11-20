# Catalog file format

An `.fcat` file is Fayde's own catalog format. It holds the stars of one catalog sorted by
position on the sky, so Fayde reads only the part of the sky near a frame. A Tycho-2 solve from
the command line takes about 0.1 s with an `.fcat` file and about 1.8 s with the Tycho-2 text
files.

The `fayde catalog import` command writes `.fcat` files from a star table or a Tycho-2
directory. To solve with one, pass its path to `--catalog`. Only Fayde reads `.fcat` files, so
keep the catalog that you imported: you can always import it again. For more information, see
[Import a large table](catalog.md#import-a-large-table).

## File structure

Binary numbers are little-endian. An `.fcat` file contains these parts, in order:

| Part | Size | Content |
|---|---|---|
| Magic bytes | 8 bytes | The ASCII text `FAYDECAT` |
| Format version | 4 bytes | An unsigned integer: 1 for the format that this page describes |
| Manifest length | 4 bytes | An unsigned integer: the length of the manifest in bytes, without the padding |
| Manifest | Manifest length | UTF-8 text, one `key = value` pair per line |
| Padding | 0 to 7 bytes | Zero bytes, so that the cell table starts at a multiple of 8 bytes |
| Cell table | 2,592,008 bytes | 324,001 unsigned 64-bit integers. Entry `k` is the number of stars in the cells before cell `k`. The last entry is the number of stars in the file |
| Stars | 48 bytes per star | One record per star, sorted by cell |

## Manifest

The manifest describes the catalog. Fayde ignores keys that it doesn't know, and needs the keys
that the table marks as required:

| Key | Required | Content |
|---|---|---|
| `name` | Yes | The catalog name that solve reports show, for example `Tycho-2` |
| `source` | No | The path of the file or directory that was imported |
| `columns` | No | The columns or files that the import used |
| `band` | No | The magnitude band, for example `Gaia G` or `Tycho VT`, or `unspecified` |
| `epoch` | Yes | The epoch of the star positions, as a Julian year |
| `stars` | Yes | The number of stars |
| `magnitudes` | No | The smallest and largest magnitudes, separated by a space, or `none` when no star has a magnitude |
| `sky_fraction` | Yes | The fraction of the sky's area that cells with stars cover, from 0 to 1 |
| `max_pm_mas_yr` | Yes | The largest total proper motion of a star, in milliarcseconds per year (mas/yr), or 0 |
| `fingerprint` | Yes | The 64-bit FNV-1a hash of the star records, in file order, as 16 lowercase hexadecimal digits |
| `created_by` | No | The Fayde version that wrote the file |

## Star records

Each star record is 48 bytes. Missing proper motions, magnitudes, and errors are NaN. Errors
are in milliarcseconds (mas).

| Offset in the record | Type | Content |
|---|---|---|
| 0 | 64-bit unsigned integer | The star's identifier in its catalog |
| 8 | 64-bit float | Right ascension at the manifest epoch, in degrees |
| 16 | 64-bit float | Declination at the manifest epoch, in degrees |
| 24 | 32-bit float | Proper motion in right ascension, multiplied by cos(declination), in mas/yr |
| 28 | 32-bit float | Proper motion in declination, in mas/yr |
| 32 | 32-bit float | Magnitude, in the manifest's band |
| 36 | 32-bit float | Right-ascension error, in mas |
| 40 | 32-bit float | Declination error, in mas |
| 44 | 32-bit float | The larger of the two proper-motion errors, in mas/yr |

## Sky cells

The cell table divides the sky into 324,000 cells: 900 zones of 0.2° in declination, from −90°,
and 360 bins of 1° in right ascension, from 0°. A star at declination δ and right ascension α
is in zone ⌊(δ + 90) / 0.2⌋ and bin ⌊α / 1⌋, with α taken modulo 360°. Zones run from 0 to 899
and bins from 0 to 359, so a star at declination +90° is in zone 899. The cell number is
zone × 360 + bin. Within a cell, stars are sorted by right ascension, then by identifier.

The stars of cell `k` are the records from `table[k]` up to, but not including, `table[k + 1]`.
Equal entries mean an empty cell. To find the stars near a position, Fayde reads the cells near
it, with a margin for proper motion.

## Compatibility

Fayde reads format version 1. It refuses a file of another version, says whether an older or a
newer Fayde made it, and says to import the catalog again with this Fayde or to use the Fayde
that made the file. It also refuses a file that is truncated or damaged, and says to import the
catalog again.

The format version changes when files of the earlier version need to be read differently. A
release that changes the format version is a breaking release, and its release notes say to
import your catalogs again. For more information, see
[Versioning](versioning.md).
