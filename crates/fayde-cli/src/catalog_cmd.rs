use std::path::Path;

use fayde_catalog::{
    fcat::{self, Record, WriteMeta},
    open::{inspect, min_field_deg, Inspection},
    table::{self, Columns},
};

use crate::{num, options, out};

pub(crate) const HELP: &str = "fayde catalog check <path>
fayde catalog import <table.csv> -o <stars.fcat> [options]

check   Says what catalogue is at <path>, whether it is complete, what field sizes it suits,
        and the commands that fix anything missing. Exit status 1 when it is not ready.

import  Turns a star table (CSV, TSV, or semicolon- or bar-separated text, as the Gaia
        archive, VizieR, Astropy or TOPCAT write it) into one .fcat file that opens fast.
        Columns are found by their usual names; name them when they are not found:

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
        let at = i
            .facts
            .iter()
            .find(|(k, _)| k == "path")
            .map_or(path, |(_, v)| v.as_str());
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

fn round_width(w: f64) -> String {
    if w < 1.0 {
        format!("{:.1}", (w * 10.0).ceil() / 10.0)
    } else {
        format!("{:.0}", w.ceil())
    }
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
        ],
        &[],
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
    let source = std::fs::canonicalize(path).map_or(input.to_string(), |p| p.display().to_string());
    let meta = WriteMeta {
        name,
        source,
        columns: columns_text,
        band: layout.band,
        epoch: epoch.unwrap_or(layout.epoch),
        created_by: format!("fayde {}", env!("CARGO_PKG_VERSION")),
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
        "Use it: fayde solve --image frame.fits --catalog \"{output}\" -o frame.wcs"
    ));
    out(&lines.join("\n"))
}

pub(crate) fn run(args: &[&str]) -> Result<(), String> {
    match args {
        ["check", path] => check(path),
        ["check", ..] => Err("usage: fayde catalog check <path>".into()),
        ["import", rest @ ..] => import(rest),
        _ => Err(HELP.into()),
    }
}
