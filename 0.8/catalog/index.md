# Choose and connect a star catalog

Fayde matches the stars in your image against a star catalog on your own disk. Fayde doesn't include a catalog, so you download one and tell Fayde where it is with `--catalog`.

Use `fayde data download` to fetch Gaia DR3 stars and pattern indexes. With no catalog option or catalog environment variable, `fayde solve` looks in the data folder. See [Download data for solving](https://shaneryall.github.io/Fayde/0.8/data/index.md). This page covers the other catalogs, and Gaia tables that you download yourself.

To connect a catalog, follow these steps:

1. [Pick a catalog](#pick-a-catalog) that suits your images.
1. Download the catalog that you chose. For Tycho-2, run:

```
fayde catalog download tycho2 Tycho2
```

For UCAC4, run `fayde catalog download ucac4 UCAC4`. Each command downloads the catalog and checks it. For Gaia DR3 or another star table, see [Gaia DR3 or another star table](#gaia-dr3-or-another-star-table).

1. If you downloaded the catalog another way, check it:

```
fayde catalog check PATH
```

Replace `PATH` with the catalog directory or file. Fayde says what it found, whether it's complete, which image sizes it suits, and the commands that fix anything missing.

1. Solve with it:

```
fayde solve --image frame.fits --catalog PATH -o frame.wcs
```

To leave out `--catalog`, set the `FAYDE_CATALOG` environment variable to the path. For more information, see [Set the catalog once](https://shaneryall.github.io/Fayde/0.8/usage/#set-the-catalog-once).

`fayde catalog download` runs `curl`, which macOS, Windows 10 and later, and most Linux systems include. It downloads from the VizieR mirror at `https://vizier.cfa.harvard.edu/ftp/cats`. To use another server with the same layout, add `--mirror MIRROR_URL`, and replace `MIRROR_URL` with the URL that holds the `I/259/` and `I/322A/` directories. If a download stops, run the same command again: Fayde keeps the files that are complete and resumes the rest.

## Pick a catalog

| Catalog                                           | Download   | Stars       | Faintest       | Suits images                   | What to give `--catalog`                              |
| ------------------------------------------------- | ---------- | ----------- | -------------- | ------------------------------ | ----------------------------------------------------- |
| [UCAC4](#ucac4)                                   | 8.9 GB     | 113 million | magnitude 16   | 0.2° wide and up               | The `UCAC4` directory                                 |
| [Tycho-2](#tycho-2)                               | 170 MB     | 2.5 million | magnitude 11.5 | about 1.5° wide and up         | The `Tycho2` directory                                |
| [Gaia DR3](#gaia-dr3-or-another-star-table)       | You choose | You choose  | You choose     | Depends on the magnitude limit | The `.csv` file, or the `.fcat` file you import it to |
| [Any star table](#gaia-dr3-or-another-star-table) | —          | —           | —              | Depends on its depth           | The `.csv` file, or the `.fcat` file you import it to |

Choose by the width of your images:

- For images narrower than about 1.5°, such as from a long focal length or a small sensor, use UCAC4, or a Gaia download limited to magnitude 15 or fainter.
- For images wider than about 1.5°, such as from a camera lens or a wide-field telescope, Tycho-2 is enough, and it's 50 times smaller than UCAC4.
- For the best accuracy, or for only part of the sky, download Gaia DR3 for the region and depth that you need.

A catalog suits an image when it has about 100 stars in the image's area. `fayde catalog check` prints the narrowest image width that a catalog suits.

Note

A [pattern index](https://shaneryall.github.io/Fayde/0.8/index-set/index.md) works only with the catalog that it was built from: the same catalog name and data release, at any magnitude limit or in tiles. An `.fcat` file imported without `--release` pairs only with indexes built from that file or from tiles split from it. If you change to another catalog or release, build new indexes with `--catalog` set to it. Fayde reports an error when an index and the catalog don't match.

## UCAC4

UCAC4 (Zacharias et al. 2013) covers the whole sky to magnitude 16. The Strasbourg astronomical Data Center (CDS) publishes it as [catalog I/322A](https://vizier.cfa.harvard.edu/ftp/cats/I/322A/).

To download UCAC4 into a directory named `UCAC4`, run:

```
fayde catalog download ucac4 UCAC4
```

Fayde downloads the two index files and the 900 zone files, 8.9 GB in all. It checks the size of each zone file against the index, then checks the catalog and prints the `--catalog` path to use.

### Download UCAC4 by hand

Use a terminal on Linux or macOS, or PowerShell on Windows. On Windows, use `curl.exe` in place of `curl` in the download commands.

To download UCAC4 without `fayde catalog download`, follow these steps:

1. On Linux or macOS, create the catalog directories:

```
mkdir -p UCAC4/u4b UCAC4/u4i
```

On Windows, create the directories:

```
mkdir UCAC4\u4b, UCAC4\u4i
```

1. Go to the `u4b` directory:

```
cd UCAC4/u4b
```

1. Download the 900 zone files, `z001` to `z900`:

```
curl -fO "https://vizier.cfa.harvard.edu/ftp/cats/I/322A/UCAC4/u4b/z[001-900]"
```

If the download stops, run `fayde catalog check UCAC4` after step 6. It lists the missing files and the `curl` commands that download them.

1. Go to the `u4i` directory:

```
cd ../u4i
```

1. Download the two index files:

```
curl -fO "https://vizier.cfa.harvard.edu/ftp/cats/I/322A/UCAC4/u4i/{u4index.unf,u4hpm.dat}"
```

Fayde uses `u4index.unf` to seek directly to the stars that it needs and `u4hpm.dat` for the proper motions of fast-moving stars. Without `u4index.unf`, Fayde finds the same stars more slowly.

1. Return to the directory where you started, and check the catalog:

```
cd ../..
fayde catalog check UCAC4
```

The output says `Ready` when all 900 zone files are present.

The catalog directory has this layout:

```
UCAC4/
├── u4b/
│   ├── z001
│   ├── ...
│   └── z900
└── u4i/
    ├── u4hpm.dat
    └── u4index.unf
```

Give `--catalog` the `UCAC4` directory, which is the directory that contains `u4b`.

## Tycho-2

Tycho-2 (Høg et al. 2000) covers the whole sky to about magnitude 11.5. CDS publishes it as [catalog I/259](https://vizier.cfa.harvard.edu/ftp/cats/I/259/).

To download Tycho-2 into a directory named `Tycho2`, run:

```
fayde catalog download tycho2 Tycho2
```

Fayde downloads the 21 compressed files, 170 MB, and decompresses them, which needs 528 MB of disk space. It checks each file, then checks the catalog and prints the `--catalog` path to use.

Fayde reads the whole Tycho-2 catalog into memory, about 200 MB, each time that it starts, which takes about 1.5 seconds. To solve many frames with the `fayde` command, import the catalog once into an `.fcat` file, which opens in about 0.1 seconds:

```
fayde catalog import Tycho2 -o tycho2.fcat
```

Then give `--catalog tycho2.fcat`. In Python, one `fayde.Solver` reads the catalog once for all the frames that it solves.

### Download Tycho-2 by hand

To download Tycho-2 without `fayde catalog download`, follow these steps in a terminal on Linux or macOS:

1. Create the catalog directory and go to it:

```
mkdir Tycho2 && cd Tycho2
```

1. Download the 20 parts of the main catalog and supplement 1:

```
curl -fO "https://vizier.cfa.harvard.edu/ftp/cats/I/259/tyc2.dat.[00-19].gz"
curl -fO "https://vizier.cfa.harvard.edu/ftp/cats/I/259/suppl_1.dat.gz"
```

Supplement 1 adds about 17,600 of the brightest stars, which the main catalog leaves out. Wide-field images need them.

1. Decompress the files:

```
gunzip *.gz
```

1. Return to the directory where you started, and check the catalog:

```
cd ..
fayde catalog check Tycho2
```

On Windows, download the same files with `curl.exe`, and decompress them with a tool such as 7-Zip.

Give `--catalog` the `Tycho2` directory, which contains `tyc2.dat.00` to `tyc2.dat.19`.

## Gaia DR3 or another star table

Fayde reads any star table saved as text: CSV, tab-separated, semicolon-separated, or bar-separated. This covers downloads from the Gaia archive, VizieR, Astropy, TOPCAT, or a spreadsheet. The table needs right ascension and declination, in degrees or as sexagesimal text. Include a magnitude column too: Fayde uses it to pick the brightest stars.

If a field contains a separator or a line break, enclose the field in double quotes. Write a double quote inside that field as two double quotes.

Fayde also uses proper motions, position errors, an epoch column, and a numeric star identifier when the table has them.

Fayde finds the columns by their usual names, such as `ra`, `RA_ICRS`, `RAJ2000`, `dec`, `phot_g_mean_mag`, `Gmag`, `Vmag`, `pmra`, and `ref_epoch`. For a table with other column names, see [Import a large table](#import-a-large-table).

### Download Gaia DR3 for a region

To download the Gaia DR3 stars around your target with Python and [astroquery](https://astroquery.readthedocs.io/), follow these steps:

1. Install astroquery:

```
python -m pip install astroquery
```

1. Run this script:

```
from astroquery.gaia import Gaia

Gaia.ROW_LIMIT = -1
job = Gaia.launch_job_async("""
    SELECT source_id, ra, dec, ra_error, dec_error, pmra, pmdec,
           pmra_error, pmdec_error, ref_epoch, phot_g_mean_mag
    FROM gaiadr3.gaia_source
    WHERE phot_g_mean_mag < 16
      AND 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', 150.0, 2.0, 5.0))
""")
job.get_results().write("gaia.csv", format="csv")
```

In the `CIRCLE`, replace `150.0, 2.0` with the right ascension and declination of your target, and `5.0` with a radius in degrees that covers your images. To reach fainter stars for narrow images, raise the magnitude limit `16`.

1. Check the table:

```
fayde catalog check gaia.csv
```

Fayde reports the columns that it found and how much of the sky the table covers. Fayde can't solve images outside that area.

You can also download the same columns as CSV from the [Gaia archive](https://gea.esac.esa.int/archive/) website.

### Import a large table

Fayde reads a `.csv` file in full each time it starts. For a table with more than about a million stars, import it once into an `.fcat` file, which Fayde opens without reading it in full and from which it reads only the part of the sky that it needs:

```
fayde catalog import gaia.csv -o gaia.fcat
```

When you solve, pass `--catalog gaia.fcat`. Allow about 70 bytes of memory per star for the import. The file uses 24 bytes per star, or 16 bytes per star with `--no-ids`, plus the overhead described in the [catalog file format](https://shaneryall.github.io/Fayde/0.8/fcat/index.md).

`fayde catalog import` takes these options:

| Option                            | Use it to                                                                         |
| --------------------------------- | --------------------------------------------------------------------------------- |
| `--ra COLUMN`, `--dec COLUMN`     | Name the position columns, when Fayde doesn't find them                           |
| `--mag COLUMN`                    | Name the magnitude column                                                         |
| `--pmra COLUMN`, `--pmdec COLUMN` | Name the proper-motion columns, in mas/yr                                         |
| `--id COLUMN`                     | Name an integer star-identifier column                                            |
| `--epoch YEAR`                    | Give the epoch of the positions, when the table has no epoch column               |
| `--mag-limit M`                   | Leave out stars fainter than magnitude `M`                                        |
| `--name TEXT`                     | Name the catalog in solve reports                                                 |
| `--release TEXT`                  | Record the catalog's data release, such as `DR3`                                  |
| `--source TEXT`                   | Replace the input path in the file with a source description you can share        |
| `--credit TEXT`                   | Save the credit line requested by the data providers                              |
| `--license TEXT`                  | Save the license for the catalog data                                             |
| `--no-ids`                        | Use record numbers as star identifiers in solve reports and save 8 bytes per star |

`fayde catalog check` shows the source under `imported from` and lists the release, credit, and license when the file has values for them.

Without an epoch column, Fayde assumes epoch 2016.0 for a Gaia table and J2000 for any other table. For Gaia DR2, give `--epoch 2015.5`.

### Split a large catalog into tiles

To share a large `.fcat` file in parts, or to keep only the parts of the sky you need, split it into tiles, one file for each band of declination:

```
fayde catalog split gaia.fcat -o gaia-tiles
```

Pass the folder to `--catalog`. A search reads only the bands it touches. For the format of the folder and its manifest, see [Catalogs in tiles](https://shaneryall.github.io/Fayde/0.8/fcat/#catalogs-in-tiles).

### Credit Gaia DR3

ESA distributes Gaia data under the [CC BY-NC 3.0 IGO](https://creativecommons.org/licenses/by-nc/3.0/igo/) license. You can use the data if you credit ESA/Gaia/DPAC. Before any commercial use, ask ESA for authorization at `data.licences@esa.int`. For the terms, see the [Gaia data license](https://www.cosmos.esa.int/web/gaia-users/license) and ESA's [terms and conditions for archive data](https://www.cosmos.esa.int/web/esdc/terms-and-conditions).

If you publish work that uses Gaia DR3 data, include the acknowledgment that ESA asks for:

> This work has made use of data from the European Space Agency (ESA) mission Gaia (https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC, https://www.cosmos.esa.int/web/gaia/dpac/consortium). Funding for the DPAC has been provided by national institutions, in particular the institutions participating in the Gaia Multilateral Agreement.

ESA also asks you to cite these papers:

- Gaia Collaboration, Prusti et al. 2016, *A&A* 595, A1. [Gaia mission paper, DOI 10.1051/0004-6361/201629272](https://doi.org/10.1051/0004-6361/201629272).
- Gaia Collaboration, Vallenari et al. 2023, *A&A* 674, A1. [Gaia DR3 summary paper, DOI 10.1051/0004-6361/202243940](https://doi.org/10.1051/0004-6361/202243940).

To store the credit and license in a Gaia catalog you share, include them when you import it:

```
fayde catalog import gaia.csv -o gaia.fcat --release DR3 --credit "ESA/Gaia/DPAC" --license "CC BY-NC 3.0 IGO" --source "Gaia DR3 gaia_source"
```

## Troubleshooting

Run `fayde catalog check PATH` first. It names the problem and prints the fix. These are the most common problems:

| Message                            | Fix                                                                                                                                                       |
| ---------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `no star catalogue given`          | Add `--catalog PATH`, or set `FAYDE_CATALOG`.                                                                                                             |
| `zone files are missing`           | Run the `fayde catalog download ucac4` command that `fayde catalog check` prints. It downloads the missing zone files and replaces any of the wrong size. |
| `curl, which was not found`        | Install `curl`, or download the catalog by hand as described in its section.                                                                              |
| `holds several catalogues`         | Choose one catalog from the list in the message, and give the path to that directory or file.                                                             |
| `still compressed`                 | Decompress the files with `gunzip`.                                                                                                                       |
| `cannot tell which column is ...`  | Name the column with `--ra`, `--dec`, or `--mag`, and import the table.                                                                                   |
| `was built from the ... catalogue` | Use the catalog that the index was built from, or build a new index.                                                                                      |
| `save the table as CSV`            | Fayde doesn't read FITS tables or VOTables. Save the table as CSV with Astropy or TOPCAT.                                                                 |

The `--ucac4` option and the `FAYDE_UCAC4` environment variable from earlier versions still work. They're older names for `--catalog` and `FAYDE_CATALOG`.
