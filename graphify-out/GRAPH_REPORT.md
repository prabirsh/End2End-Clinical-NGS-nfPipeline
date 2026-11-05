# Graph Report - End2End-Clinical-NGS-nfPipeline  (2026-11-05)

## Corpus Check
- 13 files · ~64,024 words
- Verdict: corpus is large enough that graph structure adds value.
- Unclassified: 21 file(s) not represented in the graph (top: .nf 11, .gz 6, .config 1)

## Summary
- 145 nodes · 280 edges · 12 communities (9 shown, 3 thin omitted)
- Extraction: 92% EXTRACTED · 8% INFERRED · 0% AMBIGUOUS · INFERRED: 21 edges (avg confidence: 0.8)
- Token cost: 0 input · 0 output

## Community Hubs (Navigation)
- Alignment, Coverage & Germline Flow
- QC Scripts & Reporting
- Variant Calling, Filtering & Config
- QC Gate, Annotation & Missing Params
- Flask API Server
- Entry Points & Workflow Wiring
- Environment & Install
- API Route Handlers
- Test Data & Run Artifacts
- Job Model (PipelineJob)
- Web UI & Result Serving
- Job Submission Runner

## God Nodes (most connected - your core abstractions)
1. `SOMATIC_WORKFLOW` - 17 edges
2. `GERMLINE_WORKFLOW` - 16 edges
3. `MARK_DUPLICATES` - 15 edges
4. `FILTER_VARIANTS` - 15 edges
5. `ANNOTATE_VARIANTS` - 12 edges
6. `FASTQC_FILTER` - 11 edges
7. `BWA_MEM` - 10 edges
8. `CALCULATE_COVERAGE` - 10 edges
9. `GENERATE_SOMATIC_REPORT` - 10 edges
10. `FASTQC` - 9 edges

## Surprising Connections (you probably didn't know these)
- `Issue: FASTQC_FILTER output is never consumed and Q30 is hard-coded to 85.0, so QC cannot stop downstream steps` --flags--> `parse_fastqc_zip()`  [EXTRACTED]
  modules/qc.nf → scripts/parse_fastqc.py
- `Issue: generate_report.py prints fixed coverage (142x, 98.3%), 47 variants, 3 actionable and a 'meets standards' verdict regardless of input` --affects--> `GENERATE_GERMLINE_REPORT`  [INFERRED]
  scripts/generate_report.py → modules/reporting.nf
- `Issue: generate_report.py prints fixed coverage (142x, 98.3%), 47 variants, 3 actionable and a 'meets standards' verdict regardless of input` --affects--> `GENERATE_SOMATIC_REPORT`  [INFERRED]
  scripts/generate_report.py → modules/reporting.nf
- `Issue: placeholder logic presented as clinical (purity estimate, failure analysis text, Q30)` --flags--> `generate_report()`  [EXTRACTED]
  modules/qc.nf → scripts/generate_report.py
- `Issue: placeholder logic presented as clinical (purity estimate, failure analysis text, Q30)` --flags--> `parse_fastqc_zip()`  [EXTRACTED]
  modules/qc.nf → scripts/parse_fastqc.py

## Import Cycles
- None detected.

## Hyperedges (group relationships)
- **Clinical QC checkpoints across the pipeline** — qc_fastqc_filter, alignment_bwa_mem, alignment_mark_duplicates, coverage_calculate_coverage, concept_qc_checkpoints [INFERRED 0.80]
- **Placeholder logic that reads as real output** — qc_tumor_purity_estimate, qc_failure_detection, scripts_parse_fastqc_parse_fastqc_zip, scripts_generate_report_generate_report [INFERRED 0.90]
- **Ways to launch the pipeline** — run_pipeline, web_api_server_run_pipeline, main_nf, readme_md [INFERRED 0.80]

## Communities (12 total, 3 thin omitted)

### Community 0 - "Alignment, Coverage & Germline Flow"
Cohesion: 0.15
Nodes (16): BQSR, BWA_MEM, MARK_DUPLICATES, CNV_COVERAGE, CALCULATE_COVERAGE, GERMLINE_WORKFLOW, main workflow (entry, routes by analysis_type), params.analysis_type (+8 more)

### Community 1 - "QC Scripts & Reporting"
Cohesion: 0.16
Nodes (10): Issue: placeholder logic presented as clinical (purity estimate, failure analysis text, Q30), Issue: generate_report.py prints fixed coverage (142x, 98.3%), 47 variants, 3 actionable and a 'meets standards' verdict regardless of input, Issue: report processes take 4-5 separate tuple channels not joined by sample_id (wrong pairing with multiple samples), FAILURE_DETECTION, FASTQC, TUMOR_PURITY_ESTIMATE, GENERATE_GERMLINE_REPORT, GENERATE_SOMATIC_REPORT (+2 more)

### Community 2 - "Variant Calling, Filtering & Config"
Cohesion: 0.17
Nodes (15): Issue: germline bcftools expression mixes && and || without parentheses (homozygous skips depth/VAF) and uses INFO/AF as VAF, Issue: Mutect2 FilterMutectCalls output is not emitted; raw VCF flows on and FILTER_VARIANTS keys on INFO/AF, params.min_base_quality, params.min_vaf_germline, params.min_vaf_somatic, params.min_variant_depth, params.variant_caller, profiles: singularity / slurm / local (+7 more)

### Community 3 - "QC Gate, Annotation & Missing Params"
Cohesion: 0.18
Nodes (13): ANNOTATE_VARIANTS, Clinical QC checkpoints (reads, Q30, mapping rate, duplicates, coverage), Issue: README promises ClinVar/COSMIC/OncoKB; module runs VEP --everything offline and TSV drops annotation columns, Issue: FASTQC_FILTER output is never consumed and Q30 is hard-coded to 85.0, so QC cannot stop downstream steps, Issue: 7 params used in modules but missing from nextflow.config (min_reads, min_q30, fail_on_qc, keep_intermediate, min_alt_reads, vep_assembly, vep_species), params.fail_on_qc (NOT in config), params.min_alt_reads (NOT in config), params.min_q30 (NOT in config) (+5 more)

### Community 5 - "Entry Points & Workflow Wiring"
Cohesion: 0.22
Nodes (6): Issue: MULTIQC and FAILURE_DETECTION are never called; CNV_COVERAGE output is never consumed; 6 params unused, Issue: run_pipeline.sh builds the command as a string and runs eval on unquoted user input, params.min_coverage, MULTIQC, run_pipeline.sh script, usage()

### Community 6 - "Environment & Install"
Cohesion: 0.22
Nodes (7): channels, dependencies, name, install.sh script, Issue: install.sh creates a Python-only env 'clinical_NGS_nf'; environment.yml (name 'ngs-pipeline') is used only by the conda profile; one GATK image for all docker steps, profile: conda (environment.yml), profile: docker (broadinstitute/gatk:latest for every process)

### Community 7 - "API Route Handlers"
Cohesion: 0.20
Nodes (6): cancel_job(), get_job(), get_job_logs(), health_check(), list_jobs(), pipeline_info()

### Community 8 - "Test Data & Run Artifacts"
Cohesion: 0.33
Nodes (3): Issue: FASTQ fixtures are ~370 B stubs, trace.txt has only a header, no .gitignore (results/ committed), results/report.html + timeline.html (Nextflow run reports), results/trace.txt (header only)

### Community 10 - "Web UI & Result Serving"
Cohesion: 0.40
Nodes (4): Issue: web UI and API are simulated; no fetch calls, subprocess run is commented out, result paths are invented, get_job_results(), index(), web/index.html (React demo UI)

## Knowledge Gaps
- **11 isolated node(s):** `results/trace.txt (header only)`, `results/report.html + timeline.html (Nextflow run reports)`, `profiles: singularity / slurm / local`, `Tumor-normal pairing is gold standard; matched normal subtracts germline background`, `Tumor-only needs PoN (>=30 normals), gnomAD filtering and VAF >=10% to limit false positives` (+6 more)
  These have ≤1 connection - possible missing edges or undocumented components. (Counts symbols only; 43 node(s) total have ≤1 connection when file, concept and rationale nodes are included.)
- **3 thin communities (<3 nodes) omitted from report** — run `graphify query` to explore isolated nodes.

## Suggested Questions
_Questions this graph is uniquely positioned to answer:_

- **Why does `GERMLINE_WORKFLOW` connect `Alignment, Coverage & Germline Flow` to `QC Scripts & Reporting`, `Variant Calling, Filtering & Config`, `QC Gate, Annotation & Missing Params`, `Entry Points & Workflow Wiring`?**
  _High betweenness centrality (0.134) - this node is a cross-community bridge._
- **What connects `results/trace.txt (header only)`, `results/report.html + timeline.html (Nextflow run reports)`, `profiles: singularity / slurm / local` to the rest of the system?**
  _11 weakly-connected nodes found - possible documentation gaps or missing edges._
- **Why does `main workflow (entry, routes by analysis_type)` connect `Alignment, Coverage & Germline Flow` to `Test Data & Run Artifacts`, `Entry Points & Workflow Wiring`?**
  _High betweenness centrality (0.115) - this node is a cross-community bridge._
- **Why does `SOMATIC_WORKFLOW` connect `Alignment, Coverage & Germline Flow` to `QC Scripts & Reporting`, `Variant Calling, Filtering & Config`, `QC Gate, Annotation & Missing Params`, `Entry Points & Workflow Wiring`?**
  _High betweenness centrality (0.102) - this node is a cross-community bridge._