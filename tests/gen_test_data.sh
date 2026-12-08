#!/bin/bash
# Cut the test exports from a full hg38_df38 export in ./exports.
# The tests build their own index from these files; nothing else is generated.
set -euo pipefail
src=$PWD/exports/hg38_df38
dst=$PWD/tests/test_exports/test_ex
cp "$src/hg38_df38-sequences.json" "$dst/test_ex-sequences.json"
cp "$src/hg38_df38-model_lengths.json" "$dst/test_ex-model_lengths.json"
head -n 40000 "$src/hg38_df38-mask.tsv" > "$dst/test_ex-mask.tsv"
head -n 195260 "$src/hg38_df38-byacc-full_region.tsv" > "$dst/test_ex-byacc-full_region.tsv"
head -n 717 "$src/hg38_df38-byacc-bench_region.tsv" > "$dst/test_ex-byacc-bench_region.tsv"
