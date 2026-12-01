# CECRET: A Nextflow pipeline for reference-based amplicon consensus generation

---
title: 'CECRET: A Nextflow pipeline for reference-based amplicon consensus generation'
tags:
  - nextflow
  - bioinformatics
  - genomics
  - public health
  - SARS-CoV-2
  - MPOX
  - amplicon sequencing
authors:
  - name: Erin L. Young
    orcid: 0000-0002-7535-006X
    affiliation: 1
  - name: Thomas Iverson
    orcid: 0009-0002-1670-0928
    affiliation: 1
  - name: John Arnn
    orcid: 0009-0005-2783-3744
    affiliation: 1
  - name: Olinto Linares-Perdomo
    orcid: 0009-0006-4344-7795
    affiliation: 2
  - name: Robert Sainsbury
    orcid: 0009-0001-7253-7777
    affiliation: 1
  - name: Elizabeth Anderson
    orcid: 0000-0002-1050-5470
    affiliation: 1
affiliations:
 - name: Utah Public Health Laboratory, Department of Health and Human Services, State of Utah, Salt Lake City, Utah, USA
   index: 1
 - name: Huntsman Cancer Institute, Department of Oncological Sciences, University of Utah, Salt Lake City, Utah, USA
   index: 2
date: 24 April 2026
bibliography: paper.bib
---

## Summary

CECRET is an open-source bioinformatics workflow for reference-based consensus genome generation from amplicon sequencing data. Developed at the Utah Public Health Laboratory (UPHL), the workflow is optimized for Illumina sequencing using ARTIC-style primer schemes and was designed to support high-throughput viral genomic surveillance in public health laboratories [@Kent:2024]. The pipeline automates preprocessing, alignment, primer trimming, consensus generation, quality assessment, and lineage assignment to produce standardized analysis-ready outputs from raw sequencing reads.

Unlike many early viral surveillance workflows that were primarily designed for Oxford Nanopore Technologies (ONT) data,[@Quick:2017] CECRET emphasizes accurate primer trimming, depth-aware filtering, and reproducible consensus generation for amplicon-based Illumina sequencing. The workflow is implemented in Nextflow with containerized dependencies,[@DiTommaso:2017; @Kurtzer:2017; @Florek:2025] enabling reproducible execution across local, high-performance computing, cloud, and restricted-access environments. Although initially developed for SARS-CoV-2 surveillance, CECRET has also been adapted for pathogens including MPOX and Measles virus. The software is released under the MIT license and is publicly available through GitHub and Zenodo [@cecret].


## Statement of Need

Amplicon-based sequencing protocols derived from the ARTIC framework became widely adopted during the SARS-CoV-2 pandemic because they enabled rapid and cost-effective viral genomic surveillance [@Quick:2017]. Many public health laboratories implemented these protocols using Illumina sequencing platforms [@Bull:2020; @Grubaugh:2019]. However, early bioinformatics workflows were primarily optimized for ONT data and did not consistently enforce processing steps required for reliable Illumina amplicon consensus generation, including post-alignment primer trimming and depth-aware consensus filtering.

CECRET was developed to provide a standardized, reference-based workflow specifically tailored to amplicon-based Illumina sequencing in public health surveillance settings. In these settings, accurate consensus generation requires post-alignment primer trimming and depth-aware variant filtering to avoid technical artifacts introduced during PCR amplification [@Bull:2020; @Grubaugh:2019]. The workflow encodes operational best practices for preprocessing, alignment, primer trimming, consensus generation, and lineage assignment while minimizing manual parameter tuning and local customization. This design emphasizes reproducibility and consistency across laboratories generating large volumes of surveillance data.

General-purpose workflows such as nf-core/viralrecon [@viralrecon:2024] support diverse sequencing strategies including metagenomics and de novo assembly. In contrast, CECRET prioritizes a constrained, production-oriented design optimized for high-throughput viral surveillance using small reference-guided genomes. The workflow is intended for public health laboratories, clinical genomics groups, and researchers requiring rapid and standardized consensus genome generation from amplicon sequencing data.

## State of the Field

Several workflows are available for viral genome reconstruction and genomic surveillance, including the ARTIC bioinformatics pipelines [@Quick:2017] and more general frameworks such as nf-core/viralrecon [@viralrecon:2024]. These workflows provide broad support for diverse sequencing platforms, metagenomic analyses, and flexible research-oriented configurations.

CECRET was developed to address a narrower operational niche: high-throughput consensus genome generation from amplicon-based Illumina sequencing in public health laboratory settings. In contrast to general-purpose workflows that prioritize flexibility across sequencing strategies, CECRET emphasizes constrained, reference-guided analysis with standardized defaults and minimal configuration requirements. The workflow encodes practices commonly required for Illumina amplicon surveillance, including post-alignment primer trimming, depth-aware consensus generation, and integrated lineage assignment.

Developing CECRET as a standalone workflow rather than contributing to an existing general-purpose framework allowed these operational assumptions and public health reporting requirements to be implemented as core workflow behaviors rather than optional configuration layers. This design prioritizes reproducibility, portability, and consistency across laboratories processing large volumes of surveillance samples under routine production conditions.

## Build vs. Contribute Justification

CECRET was developed as a standalone workflow because existing pipelines prioritized either ONT sequencing or broad multi-platform flexibility rather than operational standardization for Illumina amplicon surveillance. Public health laboratories required a workflow that enforced domain-specific best practices — including post-alignment primer trimming, depth-aware consensus generation, and standardized lineage assignment — as default behaviors rather than optional configuration choices.

Implementing these assumptions within a dedicated workflow enabled a constrained, production-oriented design optimized for reproducibility, minimal parameter tuning, and consistent outputs across laboratories. In contrast, general-purpose frameworks such as nf-core/viralrecon [@viralrecon:2024] are designed to support a broader range of sequencing strategies and analytical objectives.

This design philosophy also enabled tighter integration of pathogen-specific surveillance utilities, quality-control metrics, and operation in restricted or air-gapped public health computing environments.

## Example Usage

To verify installation and demonstrate end-to-end execution, CECRET includes a built-in `test` profile that analyzes public SARS-CoV-2 amplicon sequencing datasets (`SRR13957125`, `SRR13957170`, and `SRR13957177`) using the ARTIC V3 primer scheme:

```bash
nextflow run UPHL-BioNGS/Cecret -profile docker,test
```

Users may substitute `docker` with `singularity` or their local container manager. A successful execution completes without process errors and generates a standardized results directory (`cecret/` by default) containing 1) trimmed, depth-filtered FASTA consensus sequences for each sample in `consensus`, 2) primer-trimmed BAM and VCF files in `aligned/`, `ivar_trim/`, `bcftools/`, 3) per-sample lineage calls, clade classifications, wastewater/mixed-sample deconvolution estimates, and viral sequence annotations in `pangolin/`, `nextclade/`, `freyja/`, `vadr/`), and 4) tab-delimited summary table in `cecret_results.txt` and an interactive MultiQC HTML report at `multiqc/`.

For the test dataset, a successful run produces `PASS` VADR annotations, >99% genome coverage at 1X depth, and expected SARS-CoV-2 lineage assignments (including `B.1.1.7` / Nextclade `20I` for `SRR13957177`) in `cecret_results.txt`.

## Software Design

CECRET is implemented in Nextflow DSL2 [@DiTommaso:2017], enabling modular workflow composition, reproducible execution, and portability across local systems, high-performance computing clusters, and cloud environments. The workflow is organized into distinct subworkflows representing the major stages of viral amplicon consensus generation and downstream processing. Raw sequencing reads are preprocessed and quality-controlled using fastp [@Chen:2018] or SeqyClean [@Zhbannikov:2017] alongside FastQC [@Andrews:2010], with optional taxonomic profiling via Kraken2 [@Wood:2019]. Reads are aligned to a reference genome using BWA [@Li:2009; @Li:2013] or Minimap2 [@Li:2018], followed by primer trimming with iVar [@Grubaugh:2019] or samtools ampliconclip [@Danecek:2021]. Consensus sequences and variants are called using iVar [@Grubaugh:2019] and BCFTools [@Danecek:2021], while coverage and quality metrics are evaluated via SAMtools [@Danecek:2021] and ACI [@Young:ACI], then aggregated into a MultiQC [@Ewels:2016] report. For downstream characterization, lineage assignments and sequence annotations are performed using Pangolin [@OToole:2021], Nextclade [@Aksamentov:2021], Freyja [@Karthikeyan:2022], and VADR [@Schaffer:2020]. Finally, multiple sequence alignment, pairwise SNP distance matrices, phylogenetic trees, and interactive visual reports are generated using MAFFT [@Katoh:2013], snp-dists [@Seemann:snpdists], heatcluster [@BeckstromSternberg:heatcluster], IQ-TREE [@Nguyen:2015], phyTreeViz [@Moshi4:phytreeviz], and igv-reports [@igv-reports:2024].

A central design goal of CECRET was operational standardization for public health surveillance workflows. Rather than maximizing configurability across sequencing strategies, the pipeline adopts a constrained reference-guided architecture optimized for Illumina amplicon sequencing of small viral genomes. This design reduces the need for local customization and enforces consistent analytical behaviors across laboratories and sequencing runs.

The workflow integrates established bioinformatics tools for alignment, primer trimming, consensus generation, and lineage assignment, while exposing only a limited set of operationally relevant parameters. Depth-aware filtering and post-alignment primer trimming are implemented as core workflow behaviors to reduce amplification artifacts and improve reproducibility of consensus genome generation from tiled amplicon sequencing data [@Bull:2020]. 

All dependencies are distributed through containerized environments using Docker, Singularity, or Apptainer [@Kurtzer:2017], minimizing variability caused by local system configuration. Predefined execution profiles support local, Slurm, and containerized execution environments, while continuous integration testing and parameter validation improve reproducibility and workflow stability.

Because public health laboratories frequently operate in restricted-access or air-gapped computing environments, CECRET was designed to minimize runtime dependence on external network resources. The workflow supports predownloaded reference datasets, bundled lineage assignment resources, and optional disabling of database updates to ensure stable execution in secure environments.

Optional downstream modules support phylogenetic analysis, SNP distance calculation, and wastewater lineage deconvolution, allowing the workflow to extend beyond consensus generation while preserving the same reproducible execution framework.

## Research Impact Statement

CECRET has been used operationally for viral genomic surveillance in public health laboratories during the SARS-CoV-2 pandemic and subsequent outbreak responses. At the Utah Public Health Laboratory (UPHL), the workflow supported routine generation of consensus genomes and lineage assignments from Illumina amplicon sequencing data contributing to statewide surveillance efforts (BioProject PRJNA614995). The workflow has subsequently been adapted for additional pathogens including MPOX (PRJNA843095) and Measles virus (PRJNA1293457).

The software is distributed through the StaPH-B toolkit [@Florek:staphb], supporting adoption across public health laboratory networks and integration within a broader ecosystem of reproducible bioinformatics workflows. The repository includes continuous integration testing, predefined execution profiles, and reproducible test datasets to support validation across computing environments.

Within the StaPH-B consortium, CECRET is widely used for SARS-CoV-2 consensus genome generation from Illumina amplicon sequencing data [@CDCgov:SARS2Sequencing]. The CDC Enteric Diseases Laboratory Branch, with support from the Respiratory Viruses Branch, developed SC2CLIA Cecret, a CLIA-ready derivative workflow that extends CECRET with CDC-specific quality-control metrics, reporting, and automated NCBI submission capabilities [@CDCgov:SC2CLIA].

Together, these deployments demonstrate the workflow’s utility as a reproducible and production-oriented platform for high-throughput viral genomic surveillance in operational public health settings.

## Validation and Benchmarking

CECRET was evaluated on 21 amplicon sequencing samples (15 SARS-CoV-2 and 6 Measles virus) and compared against nf-core/viralrecon. Consensus genomes generated by both workflows were aligned to common reference genomes and compared using pairwise SNP differences and lineage assignment concordance.

Across the 19 samples successfully processed by both workflows, consensus sequences differed by a median of 0 SNPs (range: 0–7). CECRET successfully generated consensus genomes for all 21 samples, while nf-core/viralrecon failed on two low-coverage samples (<100,000 reads). Lineage assignment concordance was 76.9%, with discrepancies primarily occurring in low-quality or high-N consensus genomes classified as “Unassigned.” Measles clade assignment showed 100% concordance across all samples.

Discrepancies between CECRET and nf-core/viralrecon were primarily driven by differences in consensus frequency thresholds and pipeline quality gates. nf-core/viralrecon enforces strict mapping and coverage thresholds that caused it to abort processing on two low-coverage samples (<100,000 reads). In contrast, CECRET is designed to complete execution on low-depth samples by outputting consensus genomes heavily masked with Ns at low-coverage positions. Furthermore, subtle SNP differences (0–7 SNPs) occurred at sites with minor intra-host variation due to differing consensus allele frequency cutoffs (0.6 in CECRET vs. 0.75 in nf-core/viralrecon), which subsequently influenced Pangolin lineage assignments in high-N samples.

## AI Usage Disclosure

Generative AI tools (ChatGPT and Google Gemini) were used to assist with debugging, workflow refactoring, documentation drafting, and manuscript outlining. All generated code, text, and architectural suggestions were manually reviewed and validated by the maintainer for technical accuracy and biological relevance.
