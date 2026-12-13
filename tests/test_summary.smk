"""
Test workflow for the summary steps (rules in SMK/06, SMK/07 and SMK/08).
Run from the repository root through tests/run_tests.sh.

Inputs are small mock files in tests/data that tests/run_tests.sh copies into
<output_DIR>/EVEREST, so the MMseqs2 and BBMap steps are not run.
"""

import os

config.setdefault("output_DIR", "tests_out")
config.setdefault("BALTIMORE", os.path.join(os.getcwd(), "tests/data/db/baltimore_test.txt"))
for key in ("MMSEQ_Viral_DB_nt", "MMSEQ_Viral_DB_aa", "TAX_nt", "TAX_aa"):
	config.setdefault(key, "not_used")

SAMPLES = ["S1", "S2"]

include: "../SMK/06_Taxonomy_nt.smk"
include: "../SMK/07_Taxonomy_aa.smk"
include: "../SMK/08_Summary_stats.smk"

rule all:
	input:
		os.path.join(config["output_DIR"], "EVEREST/Summary/EVEREST_cohort_nt.txt"),
		os.path.join(config["output_DIR"], "EVEREST/Summary/EVEREST_cohort_aa.txt"),
		os.path.join(config["output_DIR"], "EVEREST/Summary_stats/EVEREST_nt_summary.txt"),
		os.path.join(config["output_DIR"], "EVEREST/Summary_stats/EVEREST_aa_summary.txt"),
