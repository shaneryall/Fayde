# Build pattern indexes

A pattern index lets Fayde solve a frame when the pointing or pixel scale is uncertain or unknown. If you know the pointing and have a precise pixel scale from a frame header or instrument profile, you need only the catalog.

`fayde data download` fetches a tier set already built from Gaia DR3, for square images 0.5° to 4° wide, so you don't need to build one for those images. For more information, see [Download data for solving](https://shaneryall.github.io/Fayde/dev/data/index.md). Build indexes yourself for another catalog, such as UCAC4 or Tycho-2, or for other image sizes.

An index works only with a catalog of the same name and data release as the one it was built from, such as Gaia DR3 at any magnitude limit, or the same UCAC4. If you switch catalogs, for example from UCAC4 to Tycho-2, build new indexes. A catalog imported without `--release` pairs only with the indexes built from that file. If you build directly from a text table, Fayde checks the file name without its extension and a fingerprint of the text.

When upgrading from 0.7, rebuild indexes made directly from text tables or from `.fcat` files with a named release. For a tier set, use a fresh output folder. Converting an index preserves the old catalog identifier, so conversion alone can't fix an identity mismatch.

An index finds patterns best in images whose diagonal is about 1 to 2 times the field of view that it was built for. To cover a range of image sizes, build a tier set: one index, or tier, for each field of view in the range that is a whole power of √2 degrees, such as 0.707°, 1°, 1.414°, and 2°. The tiers are files in one folder, with a manifest named `index-set.json`. To solve with a tier set, pass the folder to `fayde solve` with `--index`. To use several indexes or tier sets, add `--index` once for each.

When the pixel scale is known, Fayde first searches the index whose field of view is closest in ratio to the image diagonal divided by √2. Without a scale, it looks up each pattern of the image in every index, widest first, before it tries the next pattern.

## Build the recommended all-sky tier set

The recommended tier set covers the whole sky at epoch 2025.0 for images whose diagonal is 0.71° to 5.7°, such as square images from 0.5° to 4° wide. It holds five tiers, from 0.707° to 2.828°, and takes 3.2 GB. You need the full UCAC4 catalog with all 900 zone files. Allow 4 GB of free memory and 4 GB of free disk space.

To build the set in a folder named `allsky`, run:

```
fayde index build --catalog UCAC4_DIR --fov 0.7:3 --stars-per-fov 23.7 --pattern-stars-per-fov 23.7 --mag-limit 15.5 --epoch 2025 -o allsky
```

Replace `UCAC4_DIR` with the path to the UCAC4 directory, which contains `u4b`.

`--fov 0.7:3` selects the tiers whose field of view lies from 0.7° to 3°. No pattern in a tier has an edge shorter than 4% of the tier's field of view. The build writes each tier in format 3: it sorts batches of patterns in memory, writes each sorted batch (a run) beside the tier's file, and merges the runs into the file. It then removes the runs and adds the tier to the manifest. If the build stops, run the same command again. Fayde keeps tiers built from the same catalog with the same options. For a text table, an `.fcat` file, or a tile set, Fayde also checks the source fingerprint and reference epoch. If an older manifest lacks the fingerprint, Fayde rebuilds those tiers.

The table shows the results on a 32-core x86_64 Linux computer with 128 GB of memory. Peak memory use was 3.4 GB. While it builds the 0.707° tier, the folder also holds 1.8 GB of sorted runs beside the tier's file.

| Tier              | Stars     | Patterns    | File size | Build time |
| ----------------- | --------- | ----------- | --------- | ---------- |
| `tier-0.707.fidx` | 6,100,907 | 52,525,100  | 1.68 GB   | 1 min 25 s |
| `tier-1.000.fidx` | 1,572,824 | 26,262,650  | 785 MB    | 40 s       |
| `tier-1.414.fidx` | 1,572,824 | 13,131,400  | 430 MB    | 30 s       |
| `tier-2.000.fidx` | 393,216   | 6,565,800   | 204 MB    | 20 s       |
| `tier-2.828.fidx` | 393,216   | 3,283,000   | 114 MB    | 17 s       |
| All five          |           | 101,767,950 | 3.21 GB   | 3 min 12 s |

For narrower images, lower the first `--fov` value, for example to `--fov 0.5:3`. Each tier takes about twice the disk space of the next wider tier.

In a test of 171 real frames wider than 1° from public archives, with no pointing or scale, Fayde solved 161 with the recommended set. If you build the same tiers with `--oversampling 100`, they take 27.7 GB, and Fayde solved 166. If you keep the default oversampling and build with `--patterns-per-field 25`, they take 1.8 GB, and Fayde solved 157. In each run, one more answer differs from the reference solution by 49 arcseconds, on a frame whose reference solution itself fits poorly.

## Build an index for wide fields

Tycho-2 suits images wider than about 1.5°, such as those from a camera lens. To build an index for 12° fields from the `Tycho2` directory with the default pattern settings, run:

```
fayde index build --catalog Tycho2 --fov 12 -o tycho2-12.fidx
```

For other images, set `--fov` to their width in degrees. `--catalog` also takes an imported Tycho-2 `.fcat` file. To download or import Tycho-2, see [Choose and connect a star catalog](https://shaneryall.github.io/Fayde/dev/catalog/#tycho-2).

On an Apple M4 Max computer, this build took 2.7 s and 0.32 GB of memory, and wrote a 7.5 MB file with 6,144 stars and 181,948 patterns. With that index, Fayde solved all 30 simulated 12.8° × 12.8° frames, at 30 arcseconds per pixel, with no pointing or scale and after at most 6 hypotheses. It found no solution in 30 frames of random stars. To run the same test, which alternates frames simulated from the catalog with frames of random stars:

```
fayde bench --catalog Tycho2 --index tycho2-12.fidx --frames 60 --seed 7 --size 1536 --scale 30
```

In the report, `solved_correct` counts the simulated frames solved at their true position, and `random_solved` counts the frames of random stars that Fayde solved.

## Convert an index to format 3

You can keep using a format 2 index if its catalog identifier still matches. For a smaller file and faster lookups, convert it to format 3. Format 3 sorts patterns by shape and preserves the stars, patterns, and lookup results. The all-sky indexes `allsky-1.0.fidx` and `allsky-1.3.fidx` take about 40% as much disk space in format 3. To build an index for a version of Fayde that can only read the older format, build it with one `--fov` value and `--format 2`. A tier set is always format 3.

To convert `allsky-1.0.fidx`, write the format 3 index to a separate file:

```
fayde index convert allsky-1.0.fidx -o allsky-1.0-format3.fidx
```

Conversion leaves the input file intact. It sorts about 33.5 million patterns at a time, a run of about 1.3 GB of entries in memory, and writes each sorted run beside the output. Converting `allsky-1.0.fidx` took 1.45 GB of memory of its own. Fayde also maps the input, so the operating system caches as much of it as free memory allows.

For `allsky-1.0.fidx`, allow 17 GB of free space on the output disk. The 9.1 GB of run files stay beside the 7.09 GB output until the merge finishes. Fayde then removes the run directory.

The table shows conversion and lookup times on the 20-core 64-bit Arm Linux computer described in [Plan for memory](#plan-for-memory).

| Index             | Format 2 file | Format 3 file | Conversion time | Lookup, format 2 | Lookup, format 3 |
| ----------------- | ------------- | ------------- | --------------- | ---------------- | ---------------- |
| `allsky-1.0.fidx` | 17.2 GB       | 7.09 GB       | 2 min 22 s      | 17.9 ms          | 3.0 ms           |
| `allsky-1.3.fidx` | 10.2 GB       | 4.23 GB       | 1 min 19 s      | 10.6 ms          | 1.8 ms           |

Each lookup time is the mean of 3,000 pattern lookups from 146 source lists of real frames. The benchmark used one core and no pixel scale. The first run read both files into the file cache. The table shows the second run. Both formats returned identical matches for 54,936 lookups from the same source lists.

When the solver searches around a pointing prior, each lookup covers the pointing radius plus the index's field of view, which is as far from the pointing as a star of any match the solver accepts can lie. A format 3 lookup tests only the patterns whose first star lies in a sky cell that can reach that radius, found by a binary search on the cell order within each shape key. A format 2 lookup tests its usual candidates. Both keep the patterns whose four stars lie within the radius, so they return the same matches.

In a separate timing run of 3,000 format 3 lookups, a radius of 2 degrees around each frame's header pointing reduced the mean time per lookup from 2.7 ms to 0.084 ms in `allsky-1.0.fidx` and from 1.9 ms to 0.075 ms in `allsky-1.3.fidx`. For all 54,936 lookups, filtering the unrestricted matches to the region gave the same results as a lookup with that region.

## Plan for memory

Fayde maps the index file into memory. For format 3, opening reads the metadata and a few small fields that locate the file's parts; the star records, the k-d tree and the patterns stay in the mapped file. For format 2, opening also reads the star table into memory, and Fayde builds the k-d tree on first use. During a solve, Fayde reads the parts of the mapped file that it needs, and the operating system keeps those parts in its file cache, where every process that opens the same file shares them.

The table shows how long `fayde index info` took to open each index and how much memory it used on a 20-core 64-bit Arm Linux computer with 128 GB of memory. The file cache contained no pages from the index when the command started.

| Index             | Format | Open time | Memory after opening |
| ----------------- | ------ | --------- | -------------------- |
| `allsky-1.0.fidx` | 3      | 0.01 s    | 3 MB                 |
| `allsky-1.3.fidx` | 3      | 0.02 s    | 3 MB                 |
| `allsky-1.0.fidx` | 2      | 0.17 s    | 66 MB                |
| `allsky-1.3.fidx` | 2      | 0.18 s    | 66 MB                |

On the 32-core x86_64 computer, opening the recommended tier set took 0.01 s and 4.5 MB of memory. When you open a set, Fayde checks each tier's file length, field of view, and stored content hash against the manifest.

The file cache grows as solves read the table. In the first minute of a run of real frames with pointing from the frame header and both format 2 indexes, the process read 14.1 GB of the 27.4 GB in the two files. Two such runs at the same time shared those pages, and each process held 0.25 GB of memory of its own.

A solve without a pixel scale looks up patterns in every tier of a set. For the fastest solves, leave enough free memory to cache every index that you use: 3.2 GB for the recommended tier set. If memory is short, the operating system drops cached pages, and a later lookup that needs them reads them from disk again.

To replace an index that a running process uses, write the new file under another name and rename it over the old one, as `fayde index build -o` does. If another program truncates the file in place, for example `cp` over it, a running process that reads the lost part stops with a bus error.

## Check a content hash

Each index has a content hash, a 64-bit checksum that covers its stars, patterns, and build options. Fayde uses the hash to identify the index that produced a solution. The hash isn't a cryptographic signature. Fayde records each index's hash in the `identity.indexes[].content_hash` field of the solve report, and a tier set's manifest lists the hash of each tier.

Opening an index doesn't compute the hash, because that reads the whole file. To check that the files aren't damaged and compare them with the expected hashes, follow these steps:

1. Read every tier of the set and check its hash:

```
fayde index info allsky --verify
```

On the 32-core x86_64 computer, checking the recommended set took 6 s. If a file is damaged, the command prints an error. Otherwise the output includes `"verified": true`.

1. Check that the output lists the five tiers in the following table, each with the same `content_hash`.

An index's bytes and hash don't depend on the platform or build profile. Fayde computes elementary functions with `fayde_core::Portable`, not the platform's math library. Building the recommended set with the command on this page produces these hashes:

| Tier              | `content_hash`     |
| ----------------- | ------------------ |
| `tier-0.707.fidx` | `7d1eef539752f764` |
| `tier-1.000.fidx` | `cd6815fb5ab6cc5b` |
| `tier-1.414.fidx` | `f82d24f02123ad7a` |
| `tier-2.000.fidx` | `b3dd83a69cde1b12` |
| `tier-2.828.fidx` | `189dd0772527fd26` |

To check a single index, give its file to `fayde index info --verify`. On the Arm computer, checking `allsky-1.0.fidx` took 19 s in format 3 and 43 s in format 2. Checking `allsky-1.3.fidx` took 11 s in format 3 and 26 s in format 2. The format 2 indexes from version 0.1.0 have these hashes, and converting them with `fayde index convert` gives the format 3 hashes:

| Index             | `content_hash`, format 2 | `content_hash`, format 3 |
| ----------------- | ------------------------ | ------------------------ |
| `allsky-1.0.fidx` | `1ddf14fa50ad59dd`       | `7d108dc8019d7456`       |
| `allsky-1.3.fidx` | `4ad74722223054e1`       | `3edd0db38254c3c1`       |

If a release changes the bytes, the release notes describe the change and this page lists the corresponding hashes.

Continuous integration skips the recommended all-sky builds because of their memory and time requirements.

## Index build options

To list every option and its default value, run `fayde index build --help`. The table describes the pattern options used on this page, and `--region`:

| Option                    | Meaning                                                                                                                                   |
| ------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------- |
| `--fov`                   | The field of view that the index is built for, in degrees. `--fov LO:HI` builds a tier set with the tiers from `LO` to `HI` degrees       |
| `-o`                      | The index file to write, or for a tier set, its folder                                                                                    |
| `--stars-per-fov`         | The number of stars kept per field of view, selected uniformly over HEALPix cells                                                         |
| `--pattern-stars-per-fov` | The number of those stars, taken brightest first, that form patterns                                                                      |
| `--mag-limit`             | The faintest magnitude considered                                                                                                         |
| `--epoch`                 | The epoch that the star positions are propagated to, as a Julian year                                                                     |
| `--oversampling`          | The mean number of lattice fields that cover each point of the sky                                                                        |
| `--patterns-per-field`    | The largest number of patterns formed in each lattice field                                                                               |
| `--region RA,DEC,RADIUS`  | Builds a regional index instead of an all-sky index, with `RA`, `DEC`, and `RADIUS` in degrees. Use a regional build to test a small area |

For more information about the algorithms, see [References](https://shaneryall.github.io/Fayde/dev/references/index.md).
