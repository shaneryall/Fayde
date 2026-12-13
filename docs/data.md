# Download data for solving

Fayde matches the stars in your image against a star catalog. Without a pointing,
Fayde also needs pattern indexes. With a pointing it can build patterns during the solve
for [some image sizes](usage.md#solve-without-a-pointing-or-scale).
`fayde data download` puts a catalog and its pattern indexes in Fayde's data folder.
`fayde solve` and the Python `fayde.Solver` use that folder when you don't name a catalog or index.

## Download the default data

The default download holds Gaia DR3 stars to magnitude G = 15 and a tier set of pattern indexes
for images whose diagonal is 0.71° to 5.7°, such as square images from 0.5° to 4° wide. It takes
4.1 GB. Before you download it, read [The Gaia DR3 license](#the-gaia-dr3-license).

To download the default data, run:

```bash
fayde data download
```

The command names the release and the data folder, and prints the license and credit of the
catalog before it downloads any file. It then downloads each file and checks the file's length
and a hash of every byte against the list that the release publishes. It keeps a file only when
both match. When it finishes, it lists what the data folder holds. If the download stops, run
the same command again. It resumes the file that was cut short and keeps the files that are
already here.

A later run checks the files already in the data folder by their length and the hash that each
file states, which is quick. To read them again in full and download any damaged file
again, add `--verify`.

The download holds the following files:

| File | Size | Use |
|---|---:|---|
| `gaia-dr3-g15.fcat` | 0.89 GB | 36,909,365 Gaia DR3 stars to G = 15, with their Gaia `source_id` |
| `gaia-dr3-g15-tiers/tier-0.707.fidx` | 1.67 GB | Images whose diagonal is 0.71° to 1.4° |
| `gaia-dr3-g15-tiers/tier-1.000.fidx` | 785 MB | Images whose diagonal is 1° to 2° |
| `gaia-dr3-g15-tiers/tier-1.414.fidx` | 430 MB | Images whose diagonal is 1.4° to 2.8° |
| `gaia-dr3-g15-tiers/tier-2.000.fidx` | 204 MB | Images whose diagonal is 2° to 4° |
| `gaia-dr3-g15-tiers/tier-2.828.fidx` | 114 MB | Images whose diagonal is 2.8° to 5.7° |

`fayde data download` runs `curl`, which macOS, Windows 10 and later, and most Linux systems
include.

### Download fewer tiers

If all your images have about the same size, you need only the tiers that serve them. Each tier
serves images whose diagonal is 1 to 2 times its field of view. To download the catalog and only
the tiers whose field of view lies in a range, run the following command. Tiers that are already
in the data folder stay there.

```bash
fayde data download --fov LOW:HIGH
```

Replace `LOW` and `HIGH` with the smallest and largest tier field of view to download, in
degrees.
For example, for 1° square images, whose diagonal is 1.4°, `--fov 0.7:1.5` keeps the 0.707°,
1°, and 1.414° tiers.

## Download data for narrow images

Some images narrower than about 0.7° in diagonal hold too few stars to magnitude G = 15 to
solve. The
`gaia-dr3-g17` pack holds Gaia DR3 stars to G = 17 in 36 tiles, one for each band of 5° in
declination, 3.9 GB in all. You can download the bands around your targets, or all of
them. The same license applies, and the download prints it.

To download the bands around a target, run:

```bash
fayde data download gaia-dr3-g17 --around RA,DEC,RADIUS
```

Replace `RA` and `DEC` with the target's right ascension and declination, and `RADIUS` with the
angular radius of the search region, all in degrees. Start with the pointing radius (2° by
default) plus the image diagonal at the pixel scale increased by 3σ. If the scale is unknown,
add 1° instead. Fayde also allows for proper motion when it checks coverage. If the report
still lists the main catalog for a narrow field, try a larger radius. The command downloads
the bands of declination that the region touches, with 0.5° to spare at each edge. To add the
bands around another target, run the command again with that target. To download every band,
leave out `--around`.

When the data folder holds these tiles and `gaia-dr3-g15.fcat`, a frame with a pointing whose
diagonal is at most 1°, or whose scale isn't known, uses the tiles if they hold the region
around the pointing. Other frames use `gaia-dr3-g15.fcat`, and so does any search that reaches
beyond the bands you downloaded. The solve report's `identity.catalog.location` names the
catalog chosen for the frame: the tiles, even when a search beyond their bands read
`gaia-dr3-g15.fcat`. When the tiles are the only catalog in the data folder, a search that
needs a band you haven't downloaded fails with the `fayde data download` command that fetches
it.

Frames with a pointing don't need pattern indexes of their own when their diagonal, at the
scale you give, is 0.125° to 5.7°. During the solve, Fayde builds patterns from the catalog
around the pointing for the field sizes from 0.125° to 2.83° that no loaded index serves, when
the pointing radius is at most 15 times the field. A frame for which no such field size remains
needs a pattern index. Frames without a pointing need pattern indexes for their size, which you
build from the deep catalog, or the WCS of an earlier frame of the same pass. For more
information, see [Build pattern indexes](index-set.md) and
[Solve the next frame of a pass](usage.md#solve-the-next-frame-of-a-pass).

A test used 71 real frames from public archives with diagonals of 0.22° to 0.63°, and a data
folder that held both packs. The table shows how many of the frames Fayde solved with each set
of inputs. Of the solutions that had a reference solution to check against, none was wrong; 3
or 4 solutions in each of the first two rows had none.

| Given on the command line | Solved |
|---|---:|
| The pointing and pixel scale | 66 |
| The pointing only | 63 |
| Nothing | 3 |

With the pointing only, 12 of the 63 frames solved from the patterns built during the solve,
in 2.5 to 3.4 s each; 10 of them had a reference solution, and all 10 were right. With the
pointing only and `gaia-dr3-g15.fcat` alone, 51 frames solved.

## The Gaia DR3 license

ESA distributes Gaia data under the
[CC BY-NC 3.0 IGO](https://creativecommons.org/licenses/by-nc/3.0/igo/) license. You can use the
data free of charge for non-commercial work if you credit ESA/Gaia/DPAC. Before any commercial
use, including use that brings a financial gain indirectly, ask ESA for authorization at
`data.licences@esa.int`. For ESA's terms, see the
[Gaia data license](https://www.cosmos.esa.int/web/gaia-users/license).

`fayde data download` prints these terms and saves them in the data folder as
`gaia-dr3-g15-NOTICE.txt`. `fayde catalog check PATH` also shows them, where you replace `PATH`
with the path to `gaia-dr3-g15.fcat`. For the acknowledgment and the papers to cite when you
publish, see [Credit Gaia DR3](catalog.md#credit-gaia-dr3).

If you can't use Gaia data, use UCAC4 or Tycho-2, and build pattern indexes from it. For more
information, see [Choose and connect a star catalog](catalog.md) and
[Build pattern indexes](index-set.md).

## Find the data folder

Fayde uses the folder that the `FAYDE_DATA` environment variable names. When `FAYDE_DATA` isn't
set, Fayde uses the following folder:

| System | Data folder |
|---|---|
| macOS | `~/Library/Application Support/fayde` |
| Windows | `%LOCALAPPDATA%\fayde` |
| Linux and other systems | `$XDG_DATA_HOME/fayde`, or `~/.local/share/fayde` when `XDG_DATA_HOME` isn't set |

To see which folder Fayde uses and what it holds, run:

```bash
fayde data
```

From Python, `fayde.data_dir()` returns the folder.

To keep the data somewhere else, such as on a larger disk, set `FAYDE_DATA` before you download,
and keep it set when you solve:

```bash
export FAYDE_DATA=/data/fayde
```

In PowerShell, set it as follows:

```powershell
$env:FAYDE_DATA = "D:\fayde"
```

To download into another folder for this run only, add `--dir FOLDER` to `fayde data download`,
and replace `FOLDER` with the folder. Solves still look in the data folder, so before you solve,
set `FAYDE_DATA` to `FOLDER`. The command prints the line that sets it.

## Solve with the downloaded data

Fayde chooses the catalog and the pattern indexes separately:

- Fayde checks `--catalog`, then `FAYDE_CATALOG`, then the older `FAYDE_UCAC4` variable,
  then the data folder. When the folder holds several catalogs, Fayde uses the
  catalog of the pack with tier sets that `fayde data download` installed last, and a narrow
  frame can use a deeper one, as
  [Download data for narrow images](#download-data-for-narrow-images) describes.
- The pattern indexes are the ones that `--index` names. Without `--index`, `fayde solve` uses
  every tier set in the data folder that was built from a catalog of the same name and data
  release, such as Gaia DR3.

To solve an image with the downloaded data, run:

```bash
fayde solve --image FRAME -o OUTPUT
```

Replace `FRAME` with the FITS image and `OUTPUT` with the WCS file to write.

To skip stored pattern indexes, add `--no-index`. With a pointing, Fayde can still build
local patterns from the catalog if it finds no solution by matching pairs of stars.

In Python, `fayde.Solver()` opens the data folder's catalog and tier sets:

```python
import fayde

solver = fayde.Solver()
```

To open the catalog without the tier sets, use `fayde.Solver(indexes=[])`.

## Build the default data yourself

The default catalog holds every star to G = 15 from the GAVO Data Center's `gaia.dr3lite` table,
a copy of the Gaia DR3 `gaia_source` table with fewer columns. To import such a table, run:

```bash
fayde catalog import GAIA_TABLE -o gaia-dr3-g15.fcat --mag-limit 15 --epoch 2016.0 --name "Gaia DR3" --release DR3 --credit "ESA/Gaia/DPAC" --license "CC BY-NC 3.0 IGO"
```

Replace `GAIA_TABLE` with a CSV file of the Gaia DR3 columns `source_id`, `ra`, `dec`, `pmra`,
`pmdec`, and `phot_g_mean_mag`. The downloaded file's credit also holds the acknowledgment from
[Credit Gaia DR3](catalog.md#credit-gaia-dr3), and its license names ESA's terms for commercial
use.

To build the tier set with the options of the
[recommended all-sky tier set](index-set.md#build-the-recommended-all-sky-tier-set), run:

```bash
fayde index build --catalog gaia-dr3-g15.fcat --fov 0.7:3 --stars-per-fov 23.7 --pattern-stars-per-fov 23.7 --mag-limit 15.5 --epoch 2025 -o gaia-dr3-g15-tiers
```

On a 32-core x86_64 Linux computer, the tier set took 2 min 46 s to build and used 3.0 GB of
memory at its peak. A tier set serves every catalog with the name and release it records, so
import with the same `--name` and `--release` to pair your own catalog with downloaded tiers.

## Serve the data from your own computer

A computer without internet access can download from a release that another computer on your
network serves. On the computer that holds the catalog file and its tier set, write the release
with the following command:

```bash
fayde data pack --catalog CATALOG.fcat --index TIER_SET -o RELEASE --name NAME --default
```

Replace the following:

- `CATALOG.fcat`: the catalog file.
- `TIER_SET`: the folder of the tier set built from that catalog, which holds `index-set.json`.
- `RELEASE`: the folder to write. It receives `fayde-data.json` and every file of the pack.
- `NAME`: a name for the pack, such as `gaia-dr3-g15`, of at most 58 ASCII letters, digits,
  `.`, `_`, and `-`, starting with a letter or digit. The `-tiers` suffix brings the folder
  name to at most 64 characters.

The command checks every file in full first. Serve the `RELEASE` folder from a web server, or
share it as a folder. On each computer that needs the data, run:

```bash
fayde data download --mirror RELEASE_URL
```

Replace `RELEASE_URL` with the URL of the folder, such as `https://example.org/fayde-data` or
`file:///srv/fayde-data`.
