"""
workflow 08_Summary_stats.smk
Author: Patricia Agudelo-Romero
email : Patricia.AgudeloRomero@telethonkids.org.au

Post-taxonomy summary steps ported from everest_nf (bin/*.py), so EVEREST_meta
produces the same final tables:

  BBMAP_process                -> scr/bbmap_process.py              (RPKM + covstats GC per contig)
  MERGE_summary_bbmap          -> scr/merge_summary_bbmap.py        (taxonomy summary + contig stats)
  UPDATE_taxonomic_rank_manual -> scr/update_taxonomic_rank_manual.py (fixes "no rank" LCA calls)
  EVEREST_combine_summaries    -> scr/everest_combine_summaries.py  (EVEREST_nt/aa_summary.txt)

The Python scripts work on a folder (glob) and update_taxonomic_rank_manual.py
deletes its input files, so each rule copies its inputs into its own staging
folder first. This mirrors `stageInMode 'copy'` in the Nextflow modules and keeps
Snakemake's declared outputs from the previous rule intact.
"""

import os
DIR = os.getcwd()

STATS_DIR = os.path.join(config["output_DIR"], "EVEREST/Summary_stats")

rule BBMAP_process:
	input:
		rpkm     = expand(os.path.join(config["output_DIR"], "EVEREST/BBMAP_stats/{sample}_contig_rpkm.txt"), sample = SAMPLES),
		covstats = expand(os.path.join(config["output_DIR"], "EVEREST/BBMAP_stats/{sample}_covstats.txt"), sample = SAMPLES),
	output:
		expand(os.path.join(STATS_DIR, "bbmap_process/{sample}_bbmap_stats.txt"), sample = SAMPLES),
	params:
		dir = os.path.join(STATS_DIR, "bbmap_process"),
	log:
		os.path.join(config["output_DIR"], "EVEREST/logs/R08_S01_BBMAP_process.log"),
	conda:
		os.path.join(DIR, "envs/python.yml"),
	message:
		"merge BBMap RPKM and covstats (GC) per contig",
	shell:
		(" mkdir -p {params.dir} && cp {input.rpkm} {input.covstats} {params.dir}/ && \
		python {DIR}/scr/bbmap_process.py {params.dir} > {log} 2>&1 ")

rule MERGE_summary_bbmap:
	input:
		stats = rules.BBMAP_process.output,
		nt    = expand(os.path.join(config["output_DIR"], "EVEREST/Summary/{sample}_summary_nt.txt"), sample = SAMPLES),
		aa    = expand(os.path.join(config["output_DIR"], "EVEREST/Summary/{sample}_summary_aa.txt"), sample = SAMPLES),
	output:
		nt = expand(os.path.join(STATS_DIR, "merge_summary_bbmap/summary/{sample}_nt_summary_mmseqs2_stats.txt"), sample = SAMPLES),
		aa = expand(os.path.join(STATS_DIR, "merge_summary_bbmap/summary/{sample}_aa_summary_mmseqs2_stats.txt"), sample = SAMPLES),
	params:
		bbmap   = os.path.join(STATS_DIR, "merge_summary_bbmap/bbmap"),
		summary = os.path.join(STATS_DIR, "merge_summary_bbmap/summary"),
	log:
		os.path.join(config["output_DIR"], "EVEREST/logs/R08_S02_MERGE_summary_bbmap.log"),
	conda:
		os.path.join(DIR, "envs/python.yml"),
	message:
		"add contig coverage stats to the nt and aa taxonomy summaries",
	shell:
		(" mkdir -p {params.bbmap} {params.summary} && \
		cp {input.stats} {params.bbmap}/ && cp {input.nt} {input.aa} {params.summary}/ && \
		python {DIR}/scr/merge_summary_bbmap.py {params.bbmap} {params.summary} > {log} 2>&1 ")

rule UPDATE_taxonomic_rank_manual:
	input:
		nt = rules.MERGE_summary_bbmap.output.nt,
		aa = rules.MERGE_summary_bbmap.output.aa,
	output:
		nt = expand(os.path.join(STATS_DIR, "taxrank/{sample}_nt_summary_mmseqs2_stats_taxrank.txt"), sample = SAMPLES),
		aa = expand(os.path.join(STATS_DIR, "taxrank/{sample}_aa_summary_mmseqs2_stats_taxrank.txt"), sample = SAMPLES),
	params:
		dir = os.path.join(STATS_DIR, "taxrank"),
	log:
		os.path.join(config["output_DIR"], "EVEREST/logs/R08_S03_UPDATE_taxonomic_rank_manual.log"),
	conda:
		os.path.join(DIR, "envs/python.yml"),
	message:
		"assign the lowest classified rank to 'no rank' LCA calls",
	shell:
		(" mkdir -p {params.dir} && cp {input.nt} {input.aa} {params.dir}/ && \
		python {DIR}/scr/update_taxonomic_rank_manual.py {params.dir} > {log} 2>&1 ")

rule EVEREST_combine_summaries:
	input:
		nt = rules.UPDATE_taxonomic_rank_manual.output.nt,
		aa = rules.UPDATE_taxonomic_rank_manual.output.aa,
	output:
		nt = os.path.join(STATS_DIR, "EVEREST_nt_summary.txt"),
		aa = os.path.join(STATS_DIR, "EVEREST_aa_summary.txt"),
	params:
		dir = os.path.join(STATS_DIR, "combine"),
	log:
		os.path.join(config["output_DIR"], "EVEREST/logs/R08_S04_EVEREST_combine_summaries.log"),
	conda:
		os.path.join(DIR, "envs/python.yml"),
	message:
		"final EVEREST nt and aa summaries",
	shell:
		(" mkdir -p {params.dir} && cp {input.nt} {input.aa} {params.dir}/ && \
		python {DIR}/scr/everest_combine_summaries.py {params.dir} > {log} 2>&1 && \
		mv {params.dir}/EVEREST_nt_summary.txt {output.nt} && mv {params.dir}/EVEREST_aa_summary.txt {output.aa} ")
