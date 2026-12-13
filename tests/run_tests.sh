#!/usr/bin/env bash
# Tests for EVEREST_meta. Run from anywhere:
#   bash tests/run_tests.sh
# Needs snakemake (7.x), python with pandas, and Rscript on the PATH.
#
#   1. Summary steps on mock data: the final EVEREST_{nt,aa}_summary.txt must
#      match tests/expected (rows compared in sorted order).
#   2. Dry run of the whole workflow (paired-end and single-end, with both
#      settings of run_virsorter and bbmap_coverage_reads) using empty
#      placeholder inputs, to check that the rules connect.
set -euo pipefail
cd "$(dirname "$0")/.."

tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

echo "== 1. Summary steps on mock data"
out="$tmp/summary"
mkdir -p "$out/EVEREST"
cp -r tests/data/MMSEQ_eTaxonomy tests/data/BBMAP_stats "$out/EVEREST/"
snakemake -s tests/test_summary.smk -c 2 -q --config output_DIR="$out"

python - "$out/EVEREST/Summary_stats" tests/expected <<'PY'
import sys
import pandas as pd

got_dir, exp_dir = sys.argv[1], sys.argv[2]
failed = False
for mode in ("nt", "aa"):
    name = f"EVEREST_{mode}_summary.txt"
    got = pd.read_csv(f"{got_dir}/{name}", sep="\t")
    exp = pd.read_csv(f"{exp_dir}/{name}", sep="\t")
    keys = ["sample", "lca_query", "aln_target"]
    got = got.sort_values(keys).reset_index(drop=True)
    exp = exp.sort_values(keys).reset_index(drop=True)
    try:
        pd.testing.assert_frame_equal(got, exp)
        print(f"  ok  {name} ({len(got)} rows)")
    except AssertionError as err:
        failed = True
        print(f"  FAIL {name}\n{err}")
sys.exit(1 if failed else 0)
PY

echo "== 2. Dry run of the full workflow"
d="$tmp/dry"
mkdir -p "$d/in" "$d/db"
touch "$d"/in/A_R1.fastq.gz "$d"/in/A_R2.fastq.gz
touch "$d"/db/{adaptor.fa,genome.fa,transcriptome.fa,baltimore.txt,nt,aa}
mkdir -p "$d"/db/{virsorter,checkv,tax_nt,tax_aa}
for seq in PE_meta SE_meta PE_RNA SE_RNA; do
  for opts in "run_virsorter=True bbmap_coverage_reads=raw" \
              "run_virsorter=False bbmap_coverage_reads=dedup_norm"; do
    # shellcheck disable=SC2086
    snakemake -n -q -c 1 --config sequencing="$seq" \
      input_DIR="$d/in/" output_DIR="$d/out" \
      adaptor="$d/db/adaptor.fa" genome="$d/db/genome.fa" \
      transcriptome="$d/db/transcriptome.fa" BALTIMORE="$d/db/baltimore.txt" \
      MMSEQ_Viral_DB_nt="$d/db/nt" MMSEQ_Viral_DB_aa="$d/db/aa" \
      VIRSORTER_DB="$d/db/virsorter" CHECKV_DB="$d/db/checkv" \
      TAX_nt="$d/db/tax_nt" TAX_aa="$d/db/tax_aa" $opts > "$tmp/dry.log" 2>&1 \
      || { cat "$tmp/dry.log"; echo "  FAIL $seq ($opts)"; exit 1; }
    echo "  ok  $seq ($opts)"
  done
done

echo "All tests passed."
