# Build pattern indexes

A pattern index lets Fayde solve a frame when the pointing or pixel scale is uncertain or
unknown. If you know the pointing and have a precise pixel scale from a frame header or
instrument profile, you need only the catalog.

An index works only with the catalog that it was built from. Build it with the same `--catalog`
that you solve with. If you switch catalogs, for example from UCAC4 to Tycho-2, build new
indexes.

An index covers fields near its target field of view. Fayde chooses among the indexes you
provide. To cover a wider range of scales, follow these steps:

1. Build an index for each field of view.
2. Pass each index to `fayde solve` with a separate `--index` option.

## Build an index for wide fields

Tycho-2 suits images wider than about 1.5°, such as those from a camera lens. To build an index
for 12° fields from the `Tycho2` directory with the default pattern settings, run:

```bash
fayde index build --catalog Tycho2 --fov 12 -o tycho2-12.fidx
```

For other images, set `--fov` to their width in degrees. `--catalog` also takes an imported
Tycho-2 `.fcat` file. To download or import Tycho-2, see
[Choose and connect a star catalog](catalog.md#tycho-2).

On an Apple M4 Max computer, this build takes 2.7 s and 0.5 GB of memory, and writes a 101 MB
file with 6,144 stars and 1.5 million patterns. With it, Fayde solved a simulated 12.8° × 8.5°
frame at 30 arcseconds per pixel on the first hypothesis, with no pointing, pixel scale, or WCS
from the header.

<a id="build-the-recommended-indexes-for-fields-of-about-1"></a>
## Build the recommended all-sky indexes

The two recommended indexes cover the whole sky at epoch 2025.0, for fields of about 1° and somewhat
wider. You need the full UCAC4 catalog, with all 900 zone files, and at least 32 GB of free memory.

Replace `UCAC4_DIR` with the path to the UCAC4 directory, which contains `u4b`. To cover both field
sizes, build both indexes:

1. Build the index for fields of about 1°:

   ```bash
   fayde index build --catalog UCAC4_DIR --fov 1.0 --stars-per-fov 23.7 --pattern-stars-per-fov 23.7 --mag-limit 15.5 --min-edge 0.04 --epoch 2025 -o allsky-1.0.fidx
   ```

2. Build the index for fields somewhat wider than 1°:

   ```bash
   fayde index build --catalog UCAC4_DIR --fov 1.3 --stars-per-fov 40 --pattern-stars-per-fov 20 --stars-per-field 12 --mag-limit 15.5 --min-edge 0.05 --epoch 2025 -o allsky-1.3.fidx
   ```

The builds used the version 0.1.0 binary on a 32-core x86_64 Linux computer. The table lists
the build results:

| Index | Stars | Patterns | File size | Build time | Peak memory |
|---|---:|---:|---:|---:|---:|
| `allsky-1.0.fidx` | 1,572,824 | 259,900,180 | 17.2 GB | 30 min 26 s | 22.7 GB |
| `allsky-1.3.fidx` | 1,572,824 | 153,951,343 | 10.2 GB | 21 min 50 s | 13.6 GB |

## Plan for memory

Opening an index reads its metadata and star table and maps its pattern table into memory
without reading it. Solves read the parts of the table that their lookups reach, and the
operating system keeps those parts in its file cache, where every process that opens the same
file shares them.

On an otherwise idle 20-core 64-bit Arm Linux computer with 128 GB of memory, `fayde index info`
opened each recommended index, not yet in the file cache, with these results:

| Index | Open time | Memory after opening |
|---|---:|---:|
| `allsky-1.0.fidx` | 0.17 s | 66 MB |
| `allsky-1.3.fidx` | 0.18 s | 66 MB |

The file cache grows as solves read the table. In the first minute of a run of real frames with
pointing from the frame header and both indexes, the process read 14.1 GB of the 27.4 GB in the
two files. Two such runs at the same time shared those pages, and each process held 0.25 GB of
memory of its own.

For the fastest solves, leave enough free memory to cache every index that you use. If memory is
short, the operating system drops cached pages, and a later lookup that needs them reads them
from disk again.

To replace an index that a running process uses, write the new file under another name and
rename it over the old one, as `fayde index build -o` does. If another program truncates the
file in place, for example `cp` over it, a running process that reads the lost part stops with
a bus error.

## Check a content hash

Each index has a content hash, a 64-bit checksum that covers its stars, patterns, and build
options. Fayde uses the hash to identify the index that produced a solution. The hash isn't a
cryptographic signature. Fayde records each index's hash in the
`identity.indexes[].content_hash` field of the solve report.

Opening an index doesn't check the hash, because that reads the whole file. To check that a file
isn't damaged and compare it with the expected hash, follow these steps:

1. Read the whole file and check its hash:

   ```bash
   fayde index info allsky-1.0.fidx --verify
   ```

   The check took 43 s for `allsky-1.0.fidx` and 26 s for `allsky-1.3.fidx` on the computer
   described in [Plan for memory](#plan-for-memory). If the file is damaged, the command prints
   an error. Otherwise the output includes `"verified": true`.

2. Compare the `content_hash` field in the output with the following table.

An index's bytes and hash don't depend on the platform or build profile. Fayde uses
`fayde_core::Portable` for all its math. Builds from the full UCAC4 catalog with the commands
on this page produce these hashes:

| Index | `content_hash` |
|---|---|
| `allsky-1.0.fidx` | `1ddf14fa50ad59dd` |
| `allsky-1.3.fidx` | `4ad74722223054e1` |

Version 0.1.0 and every later version build the same bytes. If a release changes the bytes,
the release notes describe the change, and this page lists the new hashes.

Continuous integration doesn't build the recommended indexes, because each one takes tens of
gigabytes of memory and about half an hour.

## Index build options

To list every option and its default value, run `fayde index build --help`. The table describes
the options used in the recommended commands, and `--region`:

| Option | Meaning |
|---|---|
| `--fov` | The field of view that the index is built for, in degrees |
| `--stars-per-fov` | The number of stars kept per field of view, selected uniformly over HEALPix cells |
| `--pattern-stars-per-fov` | The number of those stars, taken brightest first, that form patterns |
| `--stars-per-field` | The number of stars per lattice field from which patterns are formed |
| `--mag-limit` | The faintest magnitude considered |
| `--min-edge` | The shortest pattern edge, in degrees. Below it, centroid errors dominate |
| `--epoch` | The epoch that the star positions are propagated to, as a Julian year |
| `--region RA,DEC,RADIUS` | Builds a regional index instead of an all-sky index, with `RA`, `DEC`, and `RADIUS` in degrees. A regional build takes minutes, which makes it useful for tests |

For more information about the algorithms, see [References](references.md).
