---
title: 'A Snakemake workflow for differential expression analysis with alternative splicing detection using long-read data'
tags:
  - Snakemake
  - Nanopore
  - HPC
  - differential gene expression
  - alternative splicing detection
authors:
  - name: Yannic Eising
    orcid: 0009-0003-9103-5689
    affiliation: [1, 2]
  - name: Sören Lukas Hellmann
    orcid: 0000-0003-4958-1419
    affiliation: 1
  - name: Christiane Kraemer
    orcid: 0009-0000-6220-076X
    affiliation: 1
  - name: Christian Meesters
    corresponding: true
    orcid: 0000-0003-2408-7588
    affiliation: 3
affiliations:
  - name: Nucleic Acids Core Facility, Johannes Gutenberg-University, Mainz, Germany
    index: 1
  - name: NHR-SouthWest / Center for Scientific Computing, Johann Wolfgang Goethe University, Frankfurt, Germany
    index: 2
  - name: NHR-SouthWest / HPC Performance Computing Group, Johannes Gutenenberg-University, Mainz, Germany
    index: 3
   
date: 04 April 2025 <- update
bibliography: paper.bib

---

# Summary

Long-read RNA sequencing technologies enable the characterization of full-length transcript isoform identification and complex splicing patterns. While offering new opportunities for transcriptomic analysis, these data come with substantial computational demands, especially when scaling to multiple samples, replicates, and experimental conditions.

We present a modular, reproducible workflow tailored for differential expression and alternative splicing analysis from long-read RNA sequencing data.
The workflow is designed for use on high-performance compute (HPC) clusters or cloud systems, enabling efficient parallel execution of computationally intensive steps such as read alignment, quantification, and isoform detection.

It supports quality filtering, statistical analysis of gene expression across conditions, and isoform-level splicing analysis. For ill-annotated or novel genomes, it includes an optional annotation step based on local similarity searches to assign putative gene functions.
Reference data can be supplied via local files or retrieved automatically using NCBI accession numbers.

The workflow is well-suited for researchers working with large datasets and complex experimental designs who require reproducible, scalable, and HPC-compatible analysis workflows.

# Statement of Need

Long-read sequencing technologies, such as Oxford Nanopore Technologies (ONT) and Pacific Biosciences, have revolutionized transcriptomic studies by enabling detection of full-length RNA molecules [@delahaye_sequencing_2021]. This advancement facilitates more accurate analyses of differential gene expression [@dong_long_2021] and alternative splicing events, both of which are essential for understanding transcriptomic complexity and functional genomics. However, analysing long-read transcriptomic data remains technically challenging due to the intricacies of read preprocessing, isoform-level quantification, and the need for reproducible and scalable computational workflows. To address these gaps, we present a Snakemake-based workflow that automates the analysis of long-read sequencing data with a focus on differential gene expression and transcript isoform identification. A distinctive feature of our workflow is its capability to operate on ill-annotated or completely unannotated genomes, which is common for non-model organisms.
To support these cases, the workflow includes optional local alignments using tools such as BLAST [@altschul_basic_1990;@camacho_blast_2009] or lambda [@hauswedell_lambda3_2024], enabling the functional annotation of transcripts by identifying putative gene functions.


# State of the Field

While several tools exist for alternative splicing analysis — such as FLAIR [@tang_full-length_2020], ESPRESSO [gao_espresso_2023], Bambu [chen_context-aware_2023] or IsoQuant [prjibelski_accurate_2023]  as a stand-alone tool for isoform-level analysis — they often lack full reproducibility, HPC support, or automated end-to-end pipelines. Many require manual intervention (particularly for pre- and post-processing), lack transparent provenance, or are not designed for scalable execution across multiple samples and conditions.
Our workflow distinguishes itself by integrating differential expression analysis (via DESeq2 [@zhu_heavy-tailed_2019]) and alternative splicing detection (using FLAIR) into a modular Snakemake workflow. It supports automatic reference data retrieval, optional functional annotation for non-model organisms, and is designed for execution on HPC clusters or cloud environments — features rarely combined in existing tools.
We chose to build rather than contribute to existing frameworks because no current tool provides the combination of reproducibility, scalability, modularity, and annotation flexibility required for large-scale, complex experimental designs using long-read data. Our workflow fills this gap by offering a solution that is both user-friendly and robust.





Long-read sequencing technologies, such as Oxford Nanopore Technologies (ONT), have revolutionized transcriptomic studies by enabling direct detection of full-length RNA molecules [@delahaye_sequencing_2021].
This advancement facilitates more accurate analyses of differential gene expression [@dong_long_2021] and alternative splicing events, both of which are essential for understanding transcriptomic complexity and functional genomics.
However, analysing long-read transcriptomic data remains technically challenging due to the intricacies of read preprocessing, isoform-level quantification, and the need for reproducible and scalable computational workflows.

Several existing tools, such as FLAIR [@tang_full-length_2020], provide frameworks for isoform-level analysis of long-read transcriptomic data.
While these tools offer powerful features, they often rely on manual configuration, may not fully support reproducible execution across computing environments, and frequently lack integration with high-performance computing (HPC) infrastructure.

To address these gaps, we present a Snakemake-based workflow that automates the analysis of Nanopore long-read sequencing data with a focus on differential gene expression and alternative splicing detection.
While other workflows exist that support either differential expression analysis or isoform-level analysis, our workflow integrates both in a modular and reproducible workflow designed for scalability across local machines, HPC clusters, and cloud environments.

A distinctive feature of our workflow is its capability to operate on ill-annotated or completely unannotated genomes.
To support these cases, the workflow includes optional local alignments using tools such as BLAST [@altschul_basic_1990;@camacho_blast_2009] or lambda [@hauswedell_lambda3_2024], enabling the functional annotation of transcripts by identifying putative gene functions.
This enhances interpretability in non-model organisms and supports exploratory analyses in less-characterized transcriptomes.

By leveraging Snakemake’s robust workflow management capabilities [@molder_sustainable_2025], our workflow offers transparent provenance tracking, efficient resource handling, and reproducible execution.
It provides a flexible foundation for advanced long-read transcriptomic analyses and fills a critical gap in the ecosystem of accessible, reproducible, and extensible workflows for Nanopore RNA sequencing data.


# Software design

## Input data and reference handling

The workflow accepts raw ONT reads in FASTQ format, along with either user-specified or automatically downloaded reference data. Reference transcriptomes and genome assemblies can be provided as file paths, or alternatively, specified using NCBI accession numbers, in which case the required data are retrieved using `ncbi-datasets` [@oleary_exploring_2024].
This allows users to flexibly apply the workflow to well-characterized model organisms or newly sequenced, poorly annotated species.

## Quality filtering and assessment

Prior to downstream analysis, reads undergo a configurable quality control step. Users can specify a read length threshold. For this we make use of the BioPython library [@cock_biopython_2009]. To ensure sufficient quality, we rely on the ONT basecaller for filtering out low quality reads. Sample quality statistics and read length distributions are assessed using NanoPlot [@de_coster_nanopack_2018], which generates interactive and publication-ready QC plots. These are included in the workflow report and ensure high-confidence input for downstream expression and splicing analysis.

## Transcriptome alignment and differential expression analysis

Reads passing quality filters are aligned to the reference transcriptome by `minimap2` [@li_minimap2_2018]. Following alignment, read counts per transcript are computed and used for differential expression analysis using DESeq2 [@zhu_heavy-tailed_2019;@love_moderated_2014]. Any report of this workflow includes a cross-correlation analysis, a heatmap of expression changes and a principal component analysis as implemented in DESeq2.

## Alternative splicing analysis

For isoform-level analysis, the workflow integrates the FLAIR toolkit [@tang_full-length_2020]. We adapted the FLAIR plotting script to improve Snakemake compatibility and enable automated per-gene isoform visualization. Isoforms are collapsed, quantified, and categorized to identify splicing patterns and events across conditions.a

## Optional functional annotation via local alignments

When reference data are incomplete, unannotated, or of uncertain quality, the workflow offers optional functional annotation. Transcripts or isoforms can be locally aligned against curated UniRef protein databases using BLAST or lambda. This provides putative gene product functions that support biological interpretation in non-model organisms or exploratory studies.

## Workflow at a glance

![The "rulegraph" of the complete long-read RNA-Seq workflow.\label{fig:rulegraph}](rulegraph.svg)

- The so-called "rulegraph" \autoref{fig:rulegraph} helps to gain overview of all the steps performed by a workflow. Each box in this graph represents an individual work step of the workflow. Internally, they are called 'rules'. The figure was generated by the Snakemake command: 'snakemake <--configfile path/to/config> <directory /path/to/data/directory> --rulegraph | dot -Tsvg > rulegraph.svg'. (The '--configfile' option must be specified for a DAG to be build. If '--directory' was used to designate the input data, it has to be used to plot the graph, too.) 
- We defined all download and data preparation rules to be locally executed. This means that when using an HPC cluster (or a similar environment), such work items are not submitted as a batch job, but executed on a cluster's login node . Such jobs do not merit cluster execution as they take less than a minute. These include `download_ncbi_annotation` (download of the annotation data for a particular organism), `get_annotation` (the extraction of the actual annotation from such a download), `standardize_gff` (standardization of a gff file using the `agat` software [@jacques_dainat_nbiswedenagat_2026]·), `genome_to_transcriptome` (for the differential expression analysis we only need transcriptome data), `correct_transcriptome` (due to different formats for transcriptome, we need to standardize this format, too) and `download_ncbi_genome`, `get_genome` for the genome data, too.
- Eventually, the `deseq2_init`, `deseq2` and `alignment_qa_report` (the alignment quality assessment report) are carried out locally, too. 

## Example dataset and results


A complete example run using six RNA-Seq Nanopore sequencing datasets of reduced size is provided for easy testing at https://doi.org/10.5281/zenodo.18801920. The dataset is furthermore described as a nanopublication [@groth_anatomy_2010;@bucur_nanopublication-based_2023]: https://w3id.org/np/RAADj5Q7GRdIUraoI2xTbMhe_fF97e4nr6olQlFI8Sfnk. So is the workflow itself:\newline https://w3id.org/np/RAjHDlPDghZzc9ZvQ3uJQNJ9Jd_KAYzZt7dk5PXKgjRyE.

An analysis report example for those data is available at\newline https://doi.org/10.5281/zenodo.18860872\newline- a corresponding nanopublication at\newline https://w3id.org/np/RApK8IUY9KJJkFoasvMJhPQQtT8VvN0IQ__hAxKOeeIuk . The nanopublication template to define reports is\newline https://w3id.org/np/RAOT7z3RA0XYlHIikne8rfUUYZrtHyrzXBD1HpI_GvcRk.

The entire workflow configuration is deposited as a standalone nanopublication at https://w3id.org/np/RAmgzfta63xx0wWc_zzQVm7kwOc4tsEOA0JJJCfsiLL1g using the Snakemake reporter plugin for nanopublications (https://doi.org/10.5281/zenodo.19684066). The entire relationship between data, the workflow, its configuration and the final report is depicted in \autoref{fig:knowledge_graph}.


![A tiny knowledgegraph summarizing the example analyis with all nanopublication IDs we mentioned. It has been produced with the Snakemake reporter plugin for Nanopublications. Note the the w3id.org prefixes have been omitted.\label{fig:knowledge_graph}](dependency_knowledgegraph.svg)

## Usage

### Configuration
The workflow uses three configuration files to enable its full functionality:
1. **`samples.csv`**
contains sample metadata, including sample IDs and experimental conditions.
2. **`config/config.yaml`**
Defines general workflow behaviour, rule-specific options, and paths to input data.
3. **`profile/config.yaml`**
Stores cluster-specific variables, enabling resource allocation settings tailored to your computing environment.


### Running the workflow

The workflow can be started by executing the following Snakemake command:

```
snakemake -j unlimited \                    # Run snakemake with no job limit
--workflow-profile <profile_dir> \          # Use a specific Snakemake profile
--configfile ../config/<config_file> \      # Specify the main config file
--directory <results_dir> \                 # Set working directory
--sdm conda \                               # Enable conda software deployment
--conda_prefix <conda_envs_dir>             # Custom prefix for conda environments
```

Here, we assume the workflow directory as the current working directory. When working from a different directory specifying the workflow with `--snakefile <path to Snakefile>` is necessary.

The `profile_directory` contains a template configuration for the cluster "Mogon NHR" in Mainz, Germany. We encourage users to contribute their profiles to the repository.

For detailed information about these and additional options, see the [Snakemake command-line options](https://snakemake.readthedocs.io/en/stable/executing/cli.html#all-options).

# Research impact statement


# AI usage disclosure

No generative AI tools were used in the creation of this software, its documentation, or this paper. All code, configuration, and text were authored manually by the listed contributors.

# References
