# TE_Idx
The annotation index behind the Dfam website: an assembly's family hits and
tandem repeats, searchable by region and by family.

Annotations are stored in [BPAF](https://github.com/Dfam-consortium/bpaf-format)
files, the binary pairwise alignment format. A prepared assembly looks like this:

```
<data dir>/<assembly>/
  assembly_alignments/<family accession>.bpaf    one family's hits
  assembly_alignments_idx.bpaf                   every family's hits, merged
  benchmark_alignments/<family accession>.bpaf
  benchmark_alignments_idx.bpaf
  masks/<sequence>.bpaf                          one sequence's tandem repeats
  model_lengths/<assembly>-model_lengths.json
  sequences/<assembly>-sequences.json
```

Every `.bpaf` file is sorted by sequence and position, so each answers region
queries from its own block index. A query for one family reads that family's
file; a query across families reads the `_idx` file.

## Usage
- --data-dir : (Optional, usually for testing) path to prepared data
- --exp-dir : (Optional, usually for testing) path to source data files
- --assembly : Name of assembly/assembly folder
- command : see below
## Commands
### bgzf-filter
Prints the rows of one family (for masks, of one sequence), optionally only those matching the filter. Output is BGZF-compressed. Used by `read-family-assembly-annotations`.
- --data-type : Type of data to be searched \(Assembly -> assembly_alignments, Benchmarks -> benchmark_alignments, Simple Repeats -> masks)
- --fam : Family accession. For Simple Repeats, use the sequence ID
- --position : number corresponding to the search field (column), 1-indexed, in the stored column order below
- --term : (Optional) Term to be searched for. If absent, all rows will be returned
- --outfile : (Optional) Path to file to save filtered data, appended to if it exists. Defaults to `stdout`
- --web-fmt : (Optional) Flag to reformat the field order to match Dfam.org download file format

### build-idx
Merges the family files of a data type into `<data type>_idx.bpaf`, the file that answers region queries across families. Used by `prepare-assembly`. Masks need no merged file.
- --data-type : Type of data to index \(Assembly -> assembly_alignments, Benchmarks -> benchmark_alignments, Simple Repeats -> masks)

### prep-beds
Splits a TSV export into one BPAF file per family (per sequence for masks). Every row is checked to come back from its record exactly as it was read. Used by `prepare-assembly`. The name dates from when the files were BED files.
- --in-tsv : Path to input TSV file. Rows of one family (one sequence, for masks) must be together.
- --data-type : The type of data being indexed \(Assembly -> assembly_alignments, Benchmarks -> benchmark_alignments, Simple Repeats -> masks)

### prepare-assembly
Checks for export files and prepared data files of the given assembly, and prepares each data type whose export exists and whose prepared files do not. TSV exports go through `prep-beds` and then `build-idx`; JSON files are copied into place.

### idx-query
Used directly by the API. Returns a JSON array of the rows that overlap a region, in order of position. A row overlaps when its span starts before `--end` and ends after `--start`; the span of a family hit is its envelope.
- --data-type : The type of data being searched \(Assembly -> assembly_alignments, Benchmarks -> benchmark_alignments, Simple Repeats -> masks)
- --chrom : Sequence ID
- --start : Start position
- --end  : End position
- --family : (Optional): Only return hits matching accession
- --nrph : Only return NRPH hits

### json-query
Used by `bgzf-filter` to find model lengths, and directly by the API to test whether a sequence belongs to an assembly. If a `key`:`target` pair is provided, it returns the `target` value of the `key` entity. If only `key` is supplied, it returns **1** if `key` is found, and **-1** if not.
- --data-type : The type of data being queried \(Sequences -> sequences, Model Lengths -> model_lengths)
- --key : Key value to search by, such as a sequence ID or family accession
- --target : (Optional) Target attribute to return, such as sequence length or family model length

### read-family-assembly-annotations
Used directly by the API. Prints the hits of one family on the assembly in the Dfam.org download format, BGZF-compressed.
- --id : Family Accession
- --nrph : (Optional) Only Return NRPH hits
- --outfile : (Optional) Output file, used for testing

### all-annotations
Prints every family's hits on the assembly in the filter format, one compressed stream (with its header line) per family.
- --outfile : (Optional) Output file

### meta-data
Prints what the assembly holds: file counts, file names, sequence names.

# Export Sources
* hg38-byacc-bench_region.tsv -> buildFullRegion.py
* hg38-byacc-full_region.tsv -> buildFullRegion.py
* hg38-mask.tsv -> importNewAssembly.py
* hg38-model_lengths.json -> importNewAssembly.py
* hg38-sequence.json -> importNewAssembly.py

## How a row is stored
### Family hits
| Row | BPAF record |
| --- | --- |
| sequence, alignment start and end | query, `q_start`, `q_len` |
| strand | `ORIENT_C` |
| family accession, model start and end | target, `t_start`, `t_len` |
| bit score, E-value | `bit_score`, `evalue` |
| Kimura divergence | `divergence` (hundredths of a percent) |
| CIGAR | gap list |
| envelope start and end | tags `env_l`, `env_r`: how far the envelope reaches past the alignment at each end |
| bias, NRPH | tags `bias`, `nrph` |
| sequence length | query table |
| family name | file metadata `family_name` |

Numbers are printed back in the form the export used. A value whose text is
not in that form is also kept as a text tag (`bits_txt`, `evalue_txt`, ...), so
a row always comes back as it was loaded. A hit whose CIGAR is missing or does
not fit its coordinates is stored with a placeholder gap list and the tag
`no_aln`.

The sequence letters are not stored: an alignment is rebuilt from the record,
the assembly's own sequence file and the model. Each family file keeps the
model letters that its hits' CAF strings showed, as stretches of the target.
The CAF strings themselves are not kept.

### Tandem repeats
A repeat follows BPAF's tandem convention: the query is the sequence, the
target is the repeat unit, a circular sequence one period long. The export
gives no alignment for a repeat, so the gap list is a placeholder (file
metadata `te_idx.alignment = placeholder`) and says only where the repeat is.
The export's interval `start`, `end` is stored as bases `start + 1` to `end`.

## Stored column order
`bgzf-filter --position` counts in this order. The filter format prints these
columns without the CIGAR.

| Assembly | Benchmark | Download format |
| --- | --- | --- |
| 1. seq_id | 1. seq_id | 1. sequence name |
| 2. seq_start | 2. seq_start | 2. model accession |
| 3. seq_end | 3. seq_end | 3. model name |
| 4. family_accession | 4. family_accession | 4. bit score |
| 5. hit_bit_score | 5. hit_bit_score | 5. e-value |
| 6. strand | 6. strand | 6. hmm start |
| 7. bias | 7. bias | 7. hmm end |
| 8. ali_start | 8. ali_start | 8. hmm length |
| 9. ali_end | 9. ali_end | 9. strand |
| 10. model_start | 10. model_start | 10. alignment start |
| 11. model_end | 11. model_end | 11. alignment end |
| 12. hit_evalue_score | 12. hit_evalue_score | 12. envelope start |
| 13. nrph_hit | 13. family_name | 13. envelope end |
| 14. divergence | 14. seq_len | 14. sequence length |
| 15. family_name | 15. cigar | |
| 16. seq_len | | |
| 17. cigar | | |

## Mask Column Order
1. seq_acc
2. seq_start
3. seq_end
4. repeat_str
5. repeat_length

## Testing
`cargo test`

The tests build an index from the exports in `tests/test_exports` and check
every command against the exports themselves.
