# Fayde

Fayde finds the stars in a FITS image, matches them against a star catalog, and returns a world
coordinate system (WCS) solution with its measured accuracy. It runs from the command line and
from Python on Linux, macOS, and Windows.

Fayde is developed and maintained by [Shane Ryall](https://shaneryall.com/).

To solve your first image, follow these pages in order:

1. [Install Fayde](install.md).
2. [Download data for solving](data.md).
3. [Solve a frame](usage.md#solve-a-frame).

## Tutorials

Learn Fayde by working through a complete solve:

- [Solve a star field with Fayde](tutorials/solve-a-star-field.ipynb): a notebook for Google
  Colab or Jupyter that makes a test image, finds its stars, and solves it

## How-to guides

Follow the steps for a task:

- [Install Fayde](install.md)
- [Download data for solving](data.md)
- [Choose and connect a star catalog](catalog.md)
- [Use the command line](usage.md)
- [Use Fayde from Python](python.md)
- [Build pattern indexes](index-set.md)
- [Troubleshoot a solve](troubleshoot.md)

## Reference

Look up fields, formats, and rules. For the options of each command, run the command with
`--help`.

- [Report and profile fields](report-fields.md)
- [Python API](reference/python-api.md)
- [Source list format](source-list.md)
- [Catalog file format](fcat.md)
- [Versioning](versioning.md)
- [Algorithm sources](references.md)

## Explanation

Read how the solver and the detector work, and why they work that way:

- [Plate solver design](design/plate-solver.md)
- [Star detection](design/detection.md)
- [Trail and streak detection](design/streak-detection.md)
- [Literature review](research/literature-review.md)
