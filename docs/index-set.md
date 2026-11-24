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

On an Apple M4 Max computer, this build with `--format 2` took 2.7 s and 0.5 GB of memory, and
wrote a 101 MB file with 6,144 stars and 1.5 million patterns. Format 3, the default, holds the
same patterns in a smaller file. With that index, Fayde solved a simulated 12.8° × 8.5° frame
at 30 arcseconds per pixel on the first hypothesis, with no pointing, pixel scale, or WCS from
the header.

<a id="build-the-recommended-indexes-for-fields-of-about-1"></a>
## Build the recommended all-sky indexes

The two recommended indexes cover the whole sky at epoch 2025.0, for fields of about 1° and somewhat
wider. You need the full UCAC4 catalog with all 900 zone files. For the default format, allow
18 GB of free memory and 15 GB of free disk space, and build the indexes one at a time, in the
order shown. With `--format 2`, allow 23 GB of free memory.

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

By default, the build writes format 3. Like [index conversion](#convert-an-index-to-format-3),
it sorts batches of patterns in memory, writes each sorted batch (a run) beside the output, and
merges the runs into the index. It then removes the runs. The table shows the results on the
20-core 64-bit Arm Linux computer described in [Plan for memory](#plan-for-memory).

| Index | Stars | Patterns | File size | Build time | Peak memory |
|---|---:|---:|---:|---:|---:|
| `allsky-1.0.fidx` | 1,572,824 | 259,900,180 | 6.05 GB | 11 min 15 s | 17.5 GB |
| `allsky-1.3.fidx` | 1,572,824 | 153,951,343 | 3.62 GB | 6 min 29 s | 8.8 GB |

On a 32-core x86_64 Linux computer, version 0.1.0 built `allsky-1.0.fidx` in format 2 in
30 min 26 s. The file occupied 17.2 GB and peak memory use was 22.7 GB. On the same computer,
`allsky-1.3.fidx` took 21 min 50 s to build, occupied 10.2 GB, and used 13.6 GB of memory at peak.

## Convert an index to format 3

You can keep using a format 2 index. For a smaller file and faster lookups, convert it to
format 3. Format 3 sorts patterns by shape and preserves the stars, patterns, and lookup
results. The recommended indexes take about a third as much disk space in format 3. To build an
index for a version of Fayde that can only read the older format, use `--format 2`.

To convert `allsky-1.0.fidx`, write the format 3 index to a separate file:

```bash
fayde index convert allsky-1.0.fidx -o allsky-1.0-format3.fidx
```

Conversion leaves the input file intact. It sorts about 33.5 million patterns at a time, a run
of about 1.3 GB of entries in memory, and writes each sorted run beside the output. Converting
`allsky-1.0.fidx` took 1.45 GB of memory of its own. Fayde also maps the input, so the operating
system caches as much of it as free memory allows.

For `allsky-1.0.fidx`, allow 15 GB of free space on the output disk. The 8.1 GB of run files
stay beside the 6.05 GB output until the merge finishes. Fayde then removes the run directory.

The table shows conversion and lookup times on the 20-core 64-bit Arm Linux computer described in
[Plan for memory](#plan-for-memory).

| Index | Format 2 file | Format 3 file | Conversion time | Lookup, format 2 | Lookup, format 3 |
|---|---:|---:|---:|---:|---:|
| `allsky-1.0.fidx` | 17.2 GB | 6.05 GB | 2 min 20 s | 18.4 ms | 3.2 ms |
| `allsky-1.3.fidx` | 10.2 GB | 3.62 GB | 1 min 18 s | 11.7 ms | 1.7 ms |

Each lookup time is the mean of 3,000 pattern lookups from 146 source lists of real frames. The
benchmark used one core and no pixel scale. The first run read both files into the file cache.
The table shows the second run. Both formats returned identical matches for 54,936 lookups from
the same source lists.

When the solver searches around a pointing prior, each lookup covers the pointing radius plus the
index's field of view, which is as far from the pointing as a star of any match the solver accepts
can lie. A format 3 lookup tests only the patterns whose first star lies in a sky cell that can
reach that radius, found by a binary search on the cell order within each shape key. A format 2
lookup tests its usual candidates. Both keep the patterns whose four stars lie within the radius,
so they return the same matches.

In a separate timing run, a radius of 2 degrees around each frame's header pointing reduced the
mean time for 3,000 format 3 lookups from 2.7 ms to 0.083 ms in `allsky-1.0.fidx` and from 1.7 ms
to 0.073 ms in `allsky-1.3.fidx`. For all 54,936 lookups, filtering the unrestricted matches to
the region gave the same results as a lookup with that region. In 150 solves of real frames using
the header pointing, no scale prior, and both all-sky indexes, the mean time spent in the
pattern-hash stages fell from 2.58 s to 0.56 s per frame. Every frame gave the same result as
before.

## Plan for memory

Fayde maps the index file into memory. For format 3, opening reads the metadata and a few small
fields that locate the file's parts; the star records, the k-d tree and the patterns stay in the
mapped file. For format 2, opening also reads the star table into memory, and Fayde builds the
k-d tree on first use. During a solve, Fayde reads the parts of the mapped file that it needs,
and the operating system keeps those parts in its file cache, where every process that opens the
same file shares them.

The table shows how long `fayde index info` took to open each index and how much memory it used
on a 20-core 64-bit Arm Linux computer with 128 GB of memory. The file cache contained no pages
from the index when the command started.

| Index | Format | Open time | Memory after opening |
|---|---:|---:|---:|
| `allsky-1.0.fidx` | 3 | 0.01 s | 3 MB |
| `allsky-1.3.fidx` | 3 | 0.01 s | 3 MB |
| `allsky-1.0.fidx` | 2 | 0.17 s | 66 MB |
| `allsky-1.3.fidx` | 2 | 0.18 s | 66 MB |

The file cache grows as solves read the table. In the first minute of a run of real frames with
pointing from the frame header and both indexes, the process read 14.1 GB of the 27.4 GB in the
two files. Two such runs at the same time shared those pages, and each process held 0.25 GB of
memory of its own.

The cache measurements above used format 2. The two format 3 files occupy 9.67 GB together.
For individual file sizes, see [Convert an index to format 3](#convert-an-index-to-format-3).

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

   On the computer described in [Plan for memory](#plan-for-memory), checking `allsky-1.0.fidx`
   took 19 s in format 3 and 43 s in format 2. Checking `allsky-1.3.fidx` took 10 s in format 3
   and 26 s in format 2.
   If the file is damaged, the command prints an error. Otherwise the output includes
   `"verified": true`.

2. Compare the `content_hash` field in the output with the following table.

An index's bytes and hash don't depend on the platform or build profile. Fayde uses
`fayde_core::Portable` for all its math. Builds from the full UCAC4 catalog with the commands
on this page produce the hashes in the format 3 column. Use the format 2 column if you built the
indexes with `--format 2`.

| Index | `content_hash`, format 2 | `content_hash`, format 3 |
|---|---|---|
| `allsky-1.0.fidx` | `1ddf14fa50ad59dd` | `3a1a198423ddba7e` |
| `allsky-1.3.fidx` | `4ad74722223054e1` | `a36feeb37d7d19b7` |

Converting either format 2 index with `fayde index convert` produces the same bytes as building it
directly in format 3.

The format 2 hashes match those from version 0.1.0. If a release changes the bytes, the release
notes describe the change and this page lists the corresponding hashes.

Continuous integration skips the recommended all-sky builds because of their memory and time
requirements.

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
