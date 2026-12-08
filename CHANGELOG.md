# Changelog
All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/).
## 0.2.0
### Changed
 - Annotations are stored in BPAF files (https://github.com/Dfam-consortium/bpaf-format)
   in place of bgzipped BED files and the `_idx.dat` tile index. The commands,
   their options and their output are unchanged. An assembly prepared by an
   earlier version must be prepared again from its exports.
 - Family files are `<type>/<accession>.bpaf`; the file that answers region
   queries across families is `<type>_idx.bpaf`. Masks have one file per
   sequence and no merged file.
 - `idx-query` lists rows in order of position.
 - `idx-query` prints `[]` for a sequence with no rows; it used to fail.
 - Errors are reported on standard error with exit status 1, without a panic.
 - `meta-data --summary` counts files only; the directory itself was counted.
### Removed
 - The CAF column. `bgzf-filter --position 18` is an error. Each family file
   keeps the model letters that the CAF strings showed.
### Fixed
 - `idx-query` no longer misses rows. Minus-strand hits that crossed a
   16,384-base boundary were never indexed, and the old index also left other
   rows (plus-strand hits and tandem repeats) out of some queries.
 - Benchmark rows are printed with their own columns; the family name and
   sequence length were read from the wrong ones.

## 0.1.3
### Fixed
 - Only `prepare_assembly()` requires an export directory to run

## 0.1.2
### Fixed
 - Added trimming whitespace characters when reading from TSVs
