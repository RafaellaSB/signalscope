<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/SignalScope_logo_dark.png">
    <img src="assets/SignalScope_logo_light.png" alt="SignalScope" width="520">
  </picture>
</p>

<h1 align="center">SignalScope</h1>
<p align="center"><b>From nanopore signal to a prioritised variant report, for adaptive-sampling gene panels.</b></p>

<p align="center">
  <a href="https://github.com/RafaellaSB/signalscope/releases"><img alt="Release" src="https://img.shields.io/github/v/release/RafaellaSB/signalscope?color=EF9E1C&label=release"></a>
  <a href="LICENSE"><img alt="Licence" src="https://img.shields.io/github/license/RafaellaSB/signalscope?color=1F2D3D"></a>
  <img alt="Snakemake" src="https://img.shields.io/badge/snakemake-5.10-1F2D3D">
  <img alt="Oxford Nanopore" src="https://img.shields.io/badge/Oxford%20Nanopore-R10.4.1-EF9E1C">
  <img alt="Benchmark" src="https://img.shields.io/badge/benchmark-GIAB%20HG002%20v5.0q-1F2D3D">
  <img alt="Research use" src="https://img.shields.io/badge/use-research-EF9E1C">
</p>

<p align="center">
  <a href="#key-features">Key features</a> ·
  <a href="#the-report">The report</a> ·
  <a href="#quick-start">Quick start</a> ·
  <a href="#installation">Installation</a> ·
  <a href="#citation">Citation</a>
</p>

<br>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/readme_pipeline_dark.png">
  <img src="assets/readme_pipeline_light.png" alt="SignalScope workflow: signal to reads, dual-caller detection, read-based phasing, prioritisation, report" width="100%">
</picture>

SignalScope is a Snakemake workflow for Oxford Nanopore (ONT) adaptive-sampling data from
disease gene panels. From aligned reads (or POD5/FASTQ) it calls single nucleotide variants
(SNVs) and small insertions/deletions with two callers (Clair3 and DeepVariant), structural
variants (SVs, 50 bp or more) with two callers (Sniffles2 and cuteSV), annotates them, applies a
decision tree based on a subset of the ACMG/AMP criteria, and writes a self-contained HTML report
with IGV screenshots for review.

## Key features

<table>
  <tr>
    <td width="50%" valign="top">
      <img src="assets/readme_icon_callers.png" width="44" align="left" hspace="10" alt="">
      <b>Two callers for every variant class</b><br>
      Clair3 and DeepVariant for SNVs and indels, Sniffles2 and cuteSV for structural variants. Every call carries its caller concordance.
    </td>
    <td width="50%" valign="top">
      <img src="assets/readme_icon_sv.png" width="44" align="left" hspace="10" alt="">
      <b>Structural variants, prioritised</b><br>
      Tiered by impact on the gene, read support, inheritance and population frequency from gnomAD-SV and the long-read catalogue CoLoRSdb.
    </td>
  </tr>
  <tr>
    <td width="50%" valign="top">
      <img src="assets/readme_icon_phasing.png" width="44" align="left" hspace="10" alt="">
      <b>Read-based phasing</b><br>
      SNVs, indels and structural variants share one set of phase blocks, so a pair in a recessive gene is reported as in trans, in cis or phase unknown.
    </td>
    <td width="50%" valign="top">
      <img src="assets/readme_icon_report.png" width="44" align="left" hspace="10" alt="">
      <b>A report built for review</b><br>
      One self-contained HTML file: tiered variants with their evidence, IGV screenshots, coverage of every gene, limitations, and the versions of all tools and databases.
    </td>
  </tr>
</table>

## The report

<p align="center">
  <img src="assets/readme_report_preview.png" alt="SignalScope report for HG002 (public reference sample): variant tiers and the decision-tree funnel" width="100%">
</p>

Report for the public reference sample HG002 (ONT Hereditary Cancer Panel data). Terms and column
headings show a short definition on hover, or on tap on touch screens.

## Quick start

```bash
git clone https://github.com/RafaellaSB/signalscope.git && cd signalscope
conda env create -f envs/signalscope.yml && conda activate signalscope
# 1. fill in config.yaml (tools, containers, reference, annotation resources): see Installation
# 2. copy config/sample.template.yaml to config/<sample>.yaml and fill it in
snakemake -n --configfile config/<sample>.yaml --config sample=<sample> --cores 12   # dry run
snakemake    --configfile config/<sample>.yaml --config sample=<sample> --cores 12
```

## Intended use

SignalScope is a **research tool**. Its output is a prioritised list of candidates to support
review by qualified staff; it is not a diagnostic test and does not replace a laboratory's own
validated methods. Any finding must be confirmed by the laboratory's validated workflow before
clinical use. Running it on patient samples requires the approvals of your own institution
(ethics, data governance).

**Patient data stay on your server by default.** One setting sends information outside:
`decision_tree.gnomad_remote: true` reads variant **positions** from the public gnomAD files on
Google Cloud (default `false`; keep it `false` for patients).

Links in the report (ClinVar, gnomAD, VarSome, OMIM) open those websites, and so share the variant
with them, only when the user clicks.

## Requirements

| | Tested with |
|---|---|
| Linux, 16+ cores, 60 GB+ RAM | Linux servers: 20 cores, 128 GB; 48 cores, 62 GB |
| Disk: about 15 GB for the containers (about 25 GB more of temporary space while building them), plus the conda environment and the annotation resources | |
| NVIDIA GPU (optional; used for whole genomes, see below) | GeForce RTX 3090, driver 550 |
| Apptainer | 1.4.5 (system), 1.5.4 (conda-forge, user install) |
| Snakemake | 5.10.0, 9.25.2 |
| Python 3 with pandas, numpy, matplotlib, pysam, pillow | |
| conda environment: minimap2, samtools, bcftools, Sniffles2, cuteSV, WhatsHap, mosdepth, NanoPlot | Sniffles2 2.7.5, cuteSV 2.1.3, WhatsHap 1.7, bcftools 1.24, samtools 1.23.1 |
| IGV desktop (headless, for screenshots) | 2.19.7 |

DeepVariant and Clair3 run on the CPU or the GPU, set by `deepvariant.use_gpu` and `clair3.use_gpu`
in `config.yaml` (`auto`, `true` or `false`). `auto` uses the CPU in panel mode, where a gene panel
takes minutes, and the GPU in WGS mode. If GPU runs fail or stop responding with your driver, set
both to `false`.

## Installation

```bash
git clone https://github.com/RafaellaSB/signalscope.git && cd signalscope
conda env create -f envs/signalscope.yml && conda activate signalscope
```

Install on a disk with space (not a nearly full system disk). Without administrator rights:
- conda: Miniforge installs in your own folder (`bash Miniforge3-Linux-x86_64.sh -b -p <folder>`).
- Apptainer: `conda create -n apptainer -c conda-forge apptainer` (needs unprivileged user
  namespaces). Add its `bin` folder to the END of `PATH` after activating `signalscope`, so that
  `python3` stays the one of the `signalscope` environment, and set `APPTAINER_TMPDIR` and
  `APPTAINER_CACHEDIR` to a folder on a disk with space.

Check before running: `which python3 snakemake apptainer` should show `python3` and `snakemake`
from the `signalscope` environment.

### Containers

Build the three Apptainer images once and give their paths in `config.yaml`:

```bash
apptainer pull deepvariant_1.10.0-gpu.sif   docker://google/deepvariant:1.10.0-gpu
apptainer pull clair3_v2.0.1_gpu.sif        docker://hkubal/clair3:v2.0.1_gpu
apptainer pull ensembl-vep_release_116.0.sif docker://ensemblorg/ensembl-vep:release_116.0
# check the versions
apptainer exec deepvariant_1.10.0-gpu.sif run_deepvariant --version     # DeepVariant version 1.10.0
apptainer exec clair3_v2.0.1_gpu.sif /opt/bin/run_clair3.sh --version  # Clair3 v2.0.1
```

### Clair3 models

Put the Clair3 models matching your basecaller in one folder (`clair3.model_dir`). With
`clair3.model: auto` the pipeline reads the basecaller model from the BAM header
(`@RG DS:basecall_model=...`) and selects the installed model with the same accuracy (fast, hac,
sup), version and chemistry; it stops, saying which model to install, when none matches. For a BAM
without that tag, set `clair3.basecall_model` in the sample config.

### Annotation resources

Download these once and give their paths under `resources:` in `config.yaml`. SignalScope does
not include or redistribute them; each has its own terms, which every user must check and accept.

| Setting | Resource | Terms (checked Nov 2026) |
|---|---|---|
| `clinvar_vcf` | ClinVar VCF, GRCh38 (NCBI) | NCBI; please check the ClinVar maintenance and use page |
| `clingen_genes`, `clingen_regions`, `clingen_validity` | ClinGen dosage sensitivity curation lists (gene, region) and gene-disease validity | CC0 1.0; ClinGen asks for attribution and date accessed, and states its content is not intended for direct diagnostic use without review by a genetics professional |
| `gnomad_sv`, `gene_constraint`, `gnomad_cache` | gnomAD v4.1 SV sites, constraint metrics; local frequency cache | gnomAD terms of use (gnomad.broadinstitute.org/terms) |
| `lr_sv` | CoLoRSdb v1.2.0 long-read SV frequencies, GRCh38 (`CoLoRSdb.GRCh38.v1.2.0.pbsv.jasmine.vcf.gz` and its index; Zenodo doi 10.5281/zenodo.14814308) | CC BY 4.0 (cite CoLoRSdb) |
| `mim2gene` | OMIM `mim2gene.txt` | OMIM terms (omim.org/downloads) |
| `vep_plugin_data/revel/` | REVEL v1.3 scores | free for non-commercial use; other uses: contact the REVEL authors |
| `vep_plugin_data/spliceai/` | SpliceAI precomputed scores (masked, SNV; indel optional) | free for academic and not-for-profit use; other use requires a commercial licence from Illumina |
| `gtf`, `region_index` | Ensembl GRCh38 release 116 GTF (the region index is built from it on the first run) | Ensembl terms (ensembl.org) |
| `sv_exon_bed` | protein-coding exons of all genes, +-20 bp, from the GTF | built locally (see below) |
| VEP cache | Ensembl VEP 116 offline cache, GRCh38 | Ensembl terms (ensembl.org) |
| `spliceai_env` | a separate environment with SpliceAI, used for variants without a precomputed score (see below) | SpliceAI: free for academic and not-for-profit use (Illumina) |

SpliceAI scores are used for SNVs; indel scores are used when the indel score file is present
(`spliceai_scores.masked.indel.hg38.vcf.gz` in `vep_plugin_data/spliceai/`).

SpliceAI environment (`spliceai_env`, a conda environment or a Python virtual environment; tested
versions):

```bash
conda create -n spliceai -c conda-forge python=3.10 pip
conda run -n spliceai pip install spliceai==1.3.1 tensorflow==2.13.1 keras==2.13.1 "setuptools<81"
```

## Running a sample

1. Fill in `config.yaml` once (tools, containers, reference, resources). The pipeline stops at the
   start and lists any setting still holding a `<placeholder>`.
2. Copy `config/sample.template.yaml` to `config/<sample>.yaml` and fill it in (BAM, panel BED,
   sex, panel name). Examples: `config/examples/`.
3. Dry run, then run:

```bash
snakemake -n --configfile config/<sample>.yaml --config sample=<sample> --cores 12
snakemake    --configfile config/<sample>.yaml --config sample=<sample> --cores 12
```

`--cores` caps the cores used by all jobs together; lower it on a shared server. A panel run takes
a few hours; run it inside `screen` or `tmux` so it continues after you log out.

### Panel BED

Four columns: chromosome, start, end, gene name. `chr1` and `1` naming both work (the BED is
harmonised to the reference). For DeepVariant give the same intervals with the first three
columns only (`deepvariant_bed`).

### Gene table

The decision tree needs, per gene, the mode of inheritance (MOI). Two tables are included:
- `assets/gene_tables/hcp_gene_table_panelapp.tsv`: the ONT Hereditary Cancer Panel genes rated
  green in PanelApp Australia (snapshot of 16 Oct 2026 in `assets/panels/`), with the MOI from
  PanelApp and its source in the `moi_source` column. Panel genes outside this table are still
  sequenced and called, but their variants do not enter the gene-based tiers;
- `assets/gene_tables/kidgen_gene_table.tsv`: the KidGen CKD panel (33 genes).

For another panel:
- leave `decision_tree.gene_table` empty: the table is built from the gene names in the panel
  BED, with the MOI from the ClinGen gene-disease validity file (Definitive, Strong or Moderate
  curations; genes without a usable curation keep an empty MOI and are tested under both
  models). Every gene gets a provenance line;
- give a curated table, for example from PanelApp Australia or UK with `scripts/panelapp_fetch.py`
  (its output has the columns the decision tree reads):

```bash
python3 scripts/panelapp_fetch.py --search kidney
python3 scripts/panelapp_fetch.py --panel <id> --out assets/gene_tables/<panel>.tsv
```

## WGS mode

For whole genomes (one or more flow cells per person, no adaptive sampling), set in `config.yaml`
or the sample config:

```yaml
mode: wgs
decision_tree:
  gene_table: assets/gene_tables/<your_gene_table>.tsv   # required in WGS mode
wgs:
  regions: genes        # genes: whole genes +- gene_flank | exons: coding exons +-20 bp (faster)
  gene_flank: 10000
```

Variants are called on the whole genome (DeepVariant and Clair3 on the GPU by default). The
decision tree looks only at the genes of the gene table; for a broad diagnostic list use, for
example, the PanelApp Australia Mendeliome green genes:

```bash
python3 scripts/panelapp_fetch.py --panel 137 --out assets/gene_tables/mendeliome_green.tsv   # Mendeliome
```

With `regions: genes`, intronic variants reach the tree only through SpliceAI or ClinVar; with
`regions: exons`, deep intronic variants are not looked at. Structural variants are looked at over
the whole genes with their flanks plus the ClinGen dosage regions in both settings.

Calls made elsewhere can be reused with `start_from: vcf`: give `existing_bam`,
`existing_clair3_vcf` and `existing_dv_vcf` (and, optionally, `existing_sniffles_vcf` and
`existing_cutesv_vcf`). Their chromosome names must match the reference (`chr1` or `1`). SV phasing
needs the supporting read names in the SV VCFs (Sniffles2 `--output-rnames`, cuteSV
`--report_readid`, as the pipeline runs them).

## What the decision tree reports

- **Small variants (SNVs, indels):** tiers from the decision tree (ACMG/AMP subset), with the mode
  of inheritance from the gene table. The rules are listed in the report's Methods section and at
  the top of `scripts/classify_small_variants.py`.
- **Structural variants (50 bp or more):** tiered by the impact on the gene (coding exon of the
  MANE/canonical transcript, whole transcript, ClinGen dosage region), the evidence (found by both
  callers, at least 3 supporting reads; an SV found by one caller only is capped at Tier 3), the
  population frequency (gnomAD-SV and CoLoRSdb; common = AF above 1% in either, absent from both =
  "frequency unknown") and the mode of inheritance, including a heterozygous SV in a recessive
  gene paired with a small variant in the same gene.
- **Phase:** small variants and SVs carry a haplotype (phase set) when the reads allow it. A pair of
  variants in a recessive gene is reported as in trans, in cis (not counted as two hits) or phase
  unknown.

## Output

`<samples_root>/<sample>/report/html/<sample>.report.html`: the report (self-contained; open in
a browser). Variant calls, annotation and the decision-tree tables are in the sample folder
(`variants/`, `interpretation/`); tool versions in `report/data/<sample>.tool_versions.tsv`.

## Settings and benchmark

The defaults in `config.yaml` are the settings benchmarked against GIAB HG002 v5.0q at 10x-40x
(whole genome, Clair3 v2.0.1 and DeepVariant 1.10.0, PASS calls):

| Setting | Default | Why |
|---|---|---|
| DeepVariant small model | off (`deepvariant.small_model: false`) | no gain at 20x-40x; at 10x it lowered SNV recall to 0.49 |
| SV minimum size | 50 bp (Sniffles2 and cuteSV) | the SV benchmark threshold |
| cuteSV minimum support | 10 (cuteSV default) | as benchmarked; 5 raises recall at 20x-30x with slightly lower precision |
| Clair3 model | `auto` | matched to the basecaller model of the reads |

SVs found by only one caller are labelled "found by one caller only: confirm in IGV" in the report.

## Tests

```bash
for t in tests/test_*.py; do python3 "$t" | tail -n 1; done
```

## Citation

A manuscript describing SignalScope is in preparation. Until it is published, please cite this
repository (see `CITATION.cff`, or "Cite this repository" on GitHub).

## Licence

SignalScope is released under the MIT licence (`LICENSE`). The annotation resources and tools it
uses are not included and keep their own licences and terms (see Annotation resources).
