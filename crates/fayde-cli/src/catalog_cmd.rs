use std::path::Path;

use fayde_catalog::{
    fcat::{self, Record, WriteMeta},
    open::{detect, inspect, min_field_deg, Inspection},
    table::{self, Columns},
    tycho2, Band, Format,
};

use crate::{num, options, out};

pub(crate) const HELP: &str = "fayde catalog download (tycho2 | ucac4) <directory> [--mirror <url>]
fayde catalog check <path>
fayde catalog import (<table.csv> | <Tycho-2 directory>) -o <stars.fcat> [options]
fayde catalog split <stars.fcat> -o <folder> [--band <deg>]

download  Downloads Tycho-2 (170 MB; 528 MB on disk) or UCAC4 (8.9 GB) into <directory> with
          curl, checks every file, and reports as check does. Run it again to resume an
          interrupted download: files already whole are kept.
  --mirror <url>         a server laid out like VizieR's FTP area, holding I/259/ and I/322A/
                         default: https://vizier.cfa.harvard.edu/ftp/cats

check     Says what catalogue is at <path>, whether it is complete, what field sizes it suits,
          and the commands that fix anything missing. Exit status 1 when it is not ready.

import    Turns a star table (CSV, TSV, or semicolon- or bar-separated text, as the Gaia
          archive, VizieR, Astropy or TOPCAT write it), or a Tycho-2 directory, into one .fcat
          file that opens fast. Table columns are found by their usual names; name them when
          they are not found:

  --ra <column>          right ascension (degrees, or sexagesimal hours)
  --dec <column>         declination (degrees, or sexagesimal)
  --mag <column>         magnitude used to rank stars by brightness
  --pmra <column>        proper motion in RA·cos(Dec), mas/yr
  --pmdec <column>       proper motion in Dec, mas/yr
  --id <column>          integer star identifier       default: the line number
  --epoch <year>         epoch of the positions        default: the table's epoch column,
                                                       2016.0 for a Gaia table, else 2000.0
  --mag-limit <m>        leave out stars fainter than this
  --name <text>          catalogue name                default: the table's file name
                                                       (Tycho-2 for a Tycho-2 directory)
  --release <text>       the catalogue's data release, such as DR3, kept in the file
  --source <text>        where the stars came from, kept in the file in place of the
                         input's path (for a file you give to others)
  --credit <text>        the credit line its providers ask for, kept in the file and shown
                         by fayde catalog check
  --license <text>       the license of its data, kept in the file and shown by check
  --no-ids               number stars by their place in the file instead of keeping their
                         identifiers: 8 bytes less per star, but solve reports then give
                         those numbers, not the catalogue's identifiers

split     Writes the .fcat file as tiles, one .fcat file per band of declination, in <folder>
          with a manifest (catalog-set.json). --catalog takes the folder; it reads only the
          bands that a search touches, and a folder that lacks a band names the command that
          fetches it. Each tile keeps every star's identifier, even from a file imported with
          --no-ids, and a band without stars is listed as empty instead of written. For a
          large catalogue given out in parts.
  --band <deg>           height of each band, a multiple of 0.2   default 5
                         from 0.2 to 180

Supported catalogues and how to get them: docs/catalog.md.";

fn print(path: &str, i: &Inspection) -> Result<(), String> {
    let mut lines = vec![format!("Catalogue check: {path}")];
    let width = i.facts.iter().map(|(k, _)| k.len()).max().unwrap_or(0);
    for (k, v) in &i.facts {
        lines.push(format!("  {k:<width$}  {v}"));
    }
    lines.push(String::new());
    if i.ready {
        lines.push("Ready: Fayde can use this catalogue.".into());
        if let Some(w) = i.min_field_deg {
            lines.push(format!(
                "Suits images wider than about {}°; narrower images need a deeper catalogue.",
                round_width(w)
            ));
        }
    } else {
        lines.push("Not ready.".into());
        for p in &i.problems {
            lines.push(format!("  - {p}"));
        }
    }
    if !i.fixes.is_empty() {
        lines.push(String::new());
        lines.push("To fix it, run:".into());
        lines.extend(i.fixes.iter().map(|f| format!("    {f}")));
    }
    if !i.notes.is_empty() {
        lines.push(String::new());
        lines.push("Notes:".into());
        lines.extend(i.notes.iter().map(|n| format!("  {n}")));
    }
    if i.ready {
        let given = i
            .facts
            .iter()
            .find(|(k, _)| k == "path")
            .map_or(path, |(_, v)| v.as_str());
        let at = absolute(given);
        lines.push(String::new());
        lines.push("Use it:".into());
        lines.push(format!(
            "    fayde solve --image frame.fits --catalog \"{at}\" -o frame.wcs"
        ));
        lines.push("Or set it once for every command:".into());
        lines.push(format!("    export FAYDE_CATALOG=\"{at}\""));
    }
    out(&lines.join("\n"))
}

/// `path` made absolute, so a printed `--catalog` or `FAYDE_CATALOG` line works from any
/// directory; `path` as given when it cannot be resolved.
fn absolute(path: &str) -> String {
    std::fs::canonicalize(path).map_or(path.to_string(), |p| {
        let s = p.display().to_string();
        // Windows: drop the verbatim prefix canonicalize adds.
        s.strip_prefix(r"\\?\").map_or(s.clone(), str::to_string)
    })
}

/// A field width to print: tenths below 1°, half degrees above, rounded up.
fn round_width(w: f64) -> String {
    if w < 1.0 {
        format!("{:.1}", (w * 10.0).ceil() / 10.0)
    } else {
        let h = (w * 2.0).ceil() / 2.0;
        if h.fract() == 0.0 {
            format!("{h:.0}")
        } else {
            format!("{h:.1}")
        }
    }
}

/// The report after `fayde catalog download`, with the import tip for Tycho-2.
pub(crate) fn check_after_download(dir: &Path, which: &str) -> Result<(), String> {
    let path = dir.display().to_string();
    let i = inspect(dir);
    print(&path, &i)?;
    if !i.ready {
        return Err(
            "the download is not complete (see above); run the same command again to resume".into(),
        );
    }
    if which == "tycho2" {
        let at = absolute(&path);
        out(&format!(
            "\nTycho-2 is read in full at every run (about 1.5 s). For faster command-line runs, \
             import it once:\n    fayde catalog import \"{at}\" -o \"{at}.fcat\"\nand give \
             --catalog \"{at}.fcat\"."
        ))?;
    }
    Ok(())
}

fn check(path: &str) -> Result<(), String> {
    let i = inspect(Path::new(path));
    print(path, &i)?;
    if i.ready {
        Ok(())
    } else {
        Err("the catalogue is not ready (see above)".into())
    }
}

/// The parts of the file's description that come from the import options alone.
fn write_meta(o: &std::collections::HashMap<String, String>) -> WriteMeta {
    let text = |k: &str| o.get(k).cloned().unwrap_or_default();
    WriteMeta {
        name: text("name"),
        release: text("release"),
        source: String::new(),
        columns: String::new(),
        band: Band::Table,
        epoch: 2000.0,
        mag_limit: None,
        store_ids: !o.contains_key("no-ids"),
        created_by: format!("fayde {}", env!("CARGO_PKG_VERSION")),
        credit: text("credit"),
        license: text("license"),
    }
}

/// Lines of the import summary that describe the stored identifiers and the escape table.
fn stored_lines(m: &fcat::Manifest) -> Vec<String> {
    let mut lines = vec![format!(
        "  identifiers   {}",
        if m.ids_stored {
            "stored"
        } else {
            "not stored: stars are numbered by their place in the file"
        }
    )];
    if !m.credit.is_empty() {
        lines.push(format!("  credit        {}", m.credit));
    }
    if !m.license.is_empty() {
        lines.push(format!("  license       {}", m.license));
    }
    lines
}

fn import(args: &[&str]) -> Result<(), String> {
    let (input, rest) = match args.split_first() {
        Some((first, rest)) if !first.starts_with('-') => (*first, rest),
        _ => return Err(format!("give the table to import\n\n{HELP}")),
    };
    let o = options(
        rest,
        &[
            "o",
            "output",
            "ra",
            "dec",
            "mag",
            "pmra",
            "pmdec",
            "id",
            "epoch",
            "mag-limit",
            "name",
            "release",
            "source",
            "credit",
            "license",
        ],
        &["no-ids"],
    )?;
    if o.contains_key("o") && o.contains_key("output") {
        return Err("-o and --output are the same option: give one".into());
    }
    let output = o
        .get("o")
        .or_else(|| o.get("output"))
        .ok_or("-o <stars.fcat> is required")?;
    crate::check_output_path(output)?;
    crate::check_output_against_input(output, input, "the table")?;
    let columns = Columns {
        ra: o.get("ra").cloned(),
        dec: o.get("dec").cloned(),
        mag: o.get("mag").cloned(),
        pmra: o.get("pmra").cloned(),
        pmdec: o.get("pmdec").cloned(),
        id: o.get("id").cloned(),
        epoch: num(&o, "epoch")?,
    };
    if let Some(e) = columns.epoch {
        if !(1800.0..=2200.0).contains(&e) {
            return Err(format!("--epoch {e}: give a year such as 2016.0"));
        }
    }
    let mag_limit: Option<f32> = num(&o, "mag-limit")?;
    let path = Path::new(input);
    match detect(path) {
        Ok((Format::Tycho2, at)) => {
            if let Some(k) = ["ra", "dec", "mag", "pmra", "pmdec", "id", "epoch"]
                .iter()
                .find(|k| o.contains_key(**k))
            {
                return Err(format!(
                    "--{k} is for star tables; a Tycho-2 directory has its own columns"
                ));
            }
            return import_tycho2(&at, output, &o, mag_limit);
        }
        Ok((Format::Ucac4, _)) => {
            return Err(format!(
                "{input} is UCAC4, which opens fast as it is (Fayde reads only the zones a field \
                 needs): give it to --catalog"
            ))
        }
        Ok((Format::Fcat, _)) => {
            return Err(format!(
                "{input} is already an .fcat file: give it to --catalog"
            ))
        }
        Ok((Format::Tiles, _)) => {
            return Err(format!(
                "{input} is already a catalogue in tiles: give the folder to --catalog"
            ))
        }
        Ok((Format::Table, _)) => {}
        Err(e) if path.is_dir() => return Err(e.to_string()),
        Err(_) => {}
    }
    let mut records = Vec::new();
    let mut epoch = None;
    let mut fainter = 0u64;
    let t0 = std::time::Instant::now();
    let (layout, summary) = table::read(path, &columns, &mut |row| {
        if let Some(limit) = mag_limit {
            if row.mags[0].is_nan() || row.mags[0] > limit {
                fainter += 1;
                return;
            }
        }
        let e = *epoch.get_or_insert(f64::from(row.epoch));
        records.push(Record::from_row(&row, e));
        if records.len() % 5_000_000 == 0 {
            eprintln!(
                "[{:>7.1}s] {} stars read",
                t0.elapsed().as_secs_f64(),
                records.len()
            );
        }
    })
    .map_err(|e| e.to_string())?;
    if records.is_empty() {
        return Err(format!(
            "{input}: no stars to import ({} rows, {} skipped, {fainter} fainter than the limit)",
            summary.rows, summary.skipped
        ));
    }
    let col = |k: Option<usize>| k.map_or("none".to_string(), |k| layout.name(k).to_string());
    let columns_text = format!(
        "ra={} dec={} mag={} pm={} id={} epoch={}",
        layout.name(layout.ra),
        layout.name(layout.dec),
        col(layout.mag),
        layout.pm.map_or("none".into(), |[a, b]| format!(
            "{},{}",
            layout.name(a),
            layout.name(b)
        )),
        col(layout.id),
        layout
            .epoch_column
            .map_or(format!("{}", layout.epoch), |k| layout.name(k).to_string()),
    );
    let name = o.get("name").cloned().unwrap_or_else(|| {
        path.file_stem()
            .map_or("table".into(), |s| s.to_string_lossy().into_owned())
    });
    let source = o.get("source").cloned().unwrap_or_else(|| {
        std::fs::canonicalize(path).map_or(input.to_string(), |p| p.display().to_string())
    });
    let meta = WriteMeta {
        name,
        source,
        columns: columns_text,
        band: layout.band,
        epoch: epoch.unwrap_or(layout.epoch),
        mag_limit,
        ..write_meta(&o)
    };
    eprintln!("[{:>7.1}s] writing {output}", t0.elapsed().as_secs_f64());
    let m = fcat::write(output, records, &meta).map_err(|e| e.to_string())?;
    let mut lines = vec![
        format!("Imported {} stars into {output}", m.stars),
        format!("  columns       {}", meta.columns),
        format!(
            "  magnitude     {}{}",
            fcat::band_name(m.band),
            m.mag_range
                .map_or(String::new(), |[a, b]| format!(", {a:.1} to {b:.1}"))
        ),
        format!("  epoch         {} ({})", m.epoch, layout.epoch_note),
        format!("  sky covered   {:.1}%", 100.0 * m.sky_fraction),
        format!(
            "  skipped       {} unreadable rows, {fainter} fainter than the limit",
            summary.skipped
        ),
    ];
    lines.extend(stored_lines(&m));
    if layout.mag.is_none() {
        lines.push(
            "Warning: no magnitude column was found, so stars cannot be ranked by brightness. \
             Import again with --mag <column>."
                .into(),
        );
    }
    if m.sky_fraction < 0.98 {
        lines.push(format!(
            "Note: the table covers {:.1}% of the sky; images outside it cannot be solved.",
            100.0 * m.sky_fraction
        ));
    }
    if let Some(w) = min_field_deg(m.stars as f64, m.sky_fraction.max(1e-6)) {
        lines.push(format!(
            "Suits images wider than about {}°.",
            round_width(w)
        ));
    }
    lines.push(format!(
        "Use it: fayde solve --image frame.fits --catalog \"{}\" -o frame.wcs",
        absolute(output)
    ));
    out(&lines.join("\n"))
}

fn import_tycho2(
    dir: &Path,
    output: &str,
    o: &std::collections::HashMap<String, String>,
    mag_limit: Option<f32>,
) -> Result<(), String> {
    let t0 = std::time::Instant::now();
    eprintln!("[{:>7.1}s] reading Tycho-2", t0.elapsed().as_secs_f64());
    let (files, rows) = tycho2::read_rows(dir).map_err(|e| e.to_string())?;
    let total = rows.len();
    let records: Vec<Record> = rows
        .iter()
        .filter(|r| mag_limit.is_none_or(|m| r.mags[0] <= m))
        .map(|r| Record::from_row(r, 2000.0))
        .collect();
    if records.is_empty() {
        return Err(format!("{}: no stars to import", dir.display()));
    }
    let fainter = total - records.len();
    let source = o.get("source").cloned().unwrap_or_else(|| {
        std::fs::canonicalize(&files.dir)
            .map_or(files.dir.display().to_string(), |p| p.display().to_string())
    });
    let meta = WriteMeta {
        name: o.get("name").cloned().unwrap_or_else(|| "Tycho-2".into()),
        mag_limit,
        source,
        columns: format!(
            "Tycho-2 (VizieR I/259): {} main-catalogue file(s){}",
            files.main.len(),
            if files.suppl_1.is_some() {
                " and supplement 1"
            } else {
                ""
            }
        ),
        band: Band::TychoVT,
        epoch: 2000.0,
        ..write_meta(o)
    };
    eprintln!("[{:>7.1}s] writing {output}", t0.elapsed().as_secs_f64());
    let m = fcat::write(output, records, &meta).map_err(|e| e.to_string())?;
    let mut lines = vec![
        format!("Imported {} Tycho-2 stars into {output}", m.stars),
        format!("  from          {}", meta.columns),
        format!(
            "  magnitude     {}{}",
            fcat::band_name(m.band),
            m.mag_range
                .map_or(String::new(), |[a, b]| format!(", {a:.1} to {b:.1}"))
        ),
        "  epoch         2000 (positions and proper motions as Tycho-2 gives them)".into(),
        format!("  left out      {fainter} fainter than the limit"),
    ];
    lines.extend(stored_lines(&m));
    if let Some(w) = min_field_deg(m.stars as f64, m.sky_fraction.max(1e-6)) {
        lines.push(format!(
            "Suits images wider than about {}°.",
            round_width(w)
        ));
    }
    lines.push(format!(
        "Use it: fayde solve --image frame.fits --catalog \"{}\" -o frame.wcs",
        absolute(output)
    ));
    out(&lines.join("\n"))
}

/// The default height of a tile's band, in degrees: Gaia DR3 to G = 17 then gives 36 files of
/// about 100 MB, each far below a release host's 2 GB limit. Fayde choice.
const DEFAULT_BAND_DEG: f64 = 5.0;

fn split(args: &[&str]) -> Result<(), String> {
    let usage = "usage: fayde catalog split <stars.fcat> -o <folder> [--band <deg>]";
    let (input, rest) = match args.split_first() {
        Some((first, rest)) if !first.starts_with('-') => (*first, rest),
        _ => return Err(usage.into()),
    };
    let o = options(rest, &["o", "output", "band"], &[])?;
    let output = o.get("o").or_else(|| o.get("output")).ok_or(usage)?;
    let band: f64 = num(&o, "band")?.unwrap_or(DEFAULT_BAND_DEG);
    let m = fayde_catalog::tiles::split(Path::new(input), band, Path::new(output))
        .map_err(|e| e.to_string())?;
    let stars: u64 = m.tiles.iter().map(|t| t.stars).sum();
    let bytes: u64 = m.tiles.iter().map(|t| t.bytes).sum();
    let empty = match m.empty.len() {
        0 => String::new(),
        n => format!(" ({n} bands hold no stars)"),
    };
    out(&format!(
        "Wrote {} tiles of {}° in {output}{empty}: {stars} stars, {} bytes. Give the folder as \
         --catalog.",
        m.tiles.len(),
        m.band_deg,
        bytes
    ))
}

pub(crate) fn run(args: &[&str]) -> Result<(), String> {
    match args {
        ["download", rest @ ..] => crate::download::run(rest),
        ["check", path] => check(path),
        ["check", ..] => Err("usage: fayde catalog check <path>".into()),
        ["import", rest @ ..] => import(rest),
        ["split", rest @ ..] => split(rest),
        _ => Err(HELP.into()),
    }
}

#[cfg(test)]
mod tests {
    use super::round_width;

    #[test]
    fn widths_round_up_to_tenths_then_half_degrees() {
        assert_eq!(round_width(0.17), "0.2");
        assert_eq!(round_width(1.27), "1.5");
        assert_eq!(round_width(1.5), "1.5");
        assert_eq!(round_width(1.6), "2");
        assert_eq!(round_width(3.2), "3.5");
    }
}
