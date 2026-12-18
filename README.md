# PiFerm3 manuscript analyses

## Metagenomics workflow

This directory contains scripts and a helper for the metagenomic analysis. The
stages below describe the intended workflow order; scripts in the same stage
may be run independently when their inputs are ready.

### 1. Raw data and read quality control

1. [`00_checksum.sh`](metagenomics/00_checksum.sh) — verifies checksums for the raw archive
   files in `00_data/01_raw`.
2. [`011_unzip.sh`](metagenomics/011_unzip.sh) — extracts raw `.tar` archives into
   `00_data/01_raw_untar`.
3. [`012_checksum.sh`](metagenomics/012_checksum.sh) — verifies checksums for the extracted
   sequencing files.
4. [`013_move_reads.sh`](metagenomics/013_move_reads.sh) — renames and moves paired reads
   using `sampleName_clientId.txt` into `00_data/01_raw_reads`.
5. [`021_fastqc.sh`](metagenomics/021_fastqc.sh) — runs FastQC and MultiQC on the raw reads.
   This is a quality-control report and can run alongside later read
   preparation.

### 2. Read preparation and host/reference filtering

1. [`022_bbduk.sh`](metagenomics/022_bbduk.sh) — trims adapters, filters sequencing
   contaminants, quality-trims reads, and produces FastQC/MultiQC reports.
2. [`023_bbmap_db.sh`](metagenomics/023_bbmap_db.sh) — downloads reference genomes and
   SILVA sequences, builds a combined reference, and masks it for host and
   other reference filtering. Run this before `023_bbmap.sh`.
3. [`023_bbmap_db_split.awk`](metagenomics/023_bbmap_db_split.awk) — helper used by
   `023_bbmap_db.sh` to split long FASTA sequences into shorter records.
4. [`023_bbmap.sh`](metagenomics/023_bbmap.sh) — maps quality-trimmed reads against the
   masked reference and writes unmapped reads to `00_data/02_reads_clean`.

### 3. Assembly and assembly quality

1. [`031_megahit.sh`](metagenomics/031_megahit.sh) — assembles the clean paired reads with
   MEGAHIT, separately for each sample.
2. [`0312_filter_contigs.sh`](metagenomics/0312_filter_contigs.sh) — filters each assembly
   to contigs at least 2,500 bases long.
3. [`032_metaquast.sh`](metagenomics/032_metaquast.sh) — evaluates the MEGAHIT assemblies
   with MetaQUAST and saves per-sample reports. This report uses the original
   MEGAHIT contigs, not the length-filtered assemblies.
4. [`034_bowtie2.sh`](metagenomics/034_bowtie2.sh) — maps clean reads back to filtered
   contigs and produces sorted BAM files for coverage-based binning.

### 4. Binning, bin selection, and quality filtering

The three binning scripts use filtered contigs; `041` and `042` also require
the sorted BAM files from `034`. They can be run as separate binning methods:

- [`041_metadecoder_cuda.sh`](metagenomics/041_metadecoder_cuda.sh) — bins each sample
  with MetaDecoder.
- [`042_semibin2.sh`](metagenomics/042_semibin2.sh) — bins each sample with SemiBin2.
- [`043_comebin_cuda.sh`](metagenomics/043_comebin_cuda.sh) — bins each sample with COMEBin.

Then continue with:

1. [`044_das_tool.sh`](metagenomics/044_das_tool.sh) — combines and refines the three
   methods' bins with DAS Tool.
2. [`045_drep.sh`](metagenomics/045_drep.sh) — dereplicates DAS Tool bins with dRep.
3. [`046_checkm2.sh`](metagenomics/046_checkm2.sh) — estimates genome completeness and
   contamination with CheckM2 and copies bins passing its configured
   thresholds.
4. [`047_rename_bins.sh`](metagenomics/047_rename_bins.sh) — renames filtered bins for
   downstream analyses.

### 5. MAG taxonomy, functional annotation, and abundance

These analyses use the renamed bins from `047` and can be run independently:

- [`051_gtdbtk.sh`](metagenomics/051_gtdbtk.sh) — classifies MAG taxonomy with GTDB-Tk and
  builds phylogenetic trees from its alignments.
- [`052_eggnog.sh`](metagenomics/052_eggnog.sh) — annotates renamed MAGs with eggNOG-mapper.
- [`053_coverm.sh`](metagenomics/053_coverm.sh) — estimates MAG relative abundance by
  mapping clean reads with CoverM.
- [`054_bin_assembly_stats.sh`](metagenomics/054_bin_assembly_stats.sh) — calculates
  assembly statistics for the renamed MAGs.

### 6. Pig-gut reference database and protein annotations

1. [`061_database_drep.sh`](metagenomics/061_database_drep.sh) — downloads pig-gut
   reference genomes from MGnify, combines them with the renamed study MAGs,
   and dereplicates the combined set.
2. [`062_prokka.sh`](metagenomics/062_prokka.sh) — predicts and annotates proteins with
   Prokka for both study MAGs and pig-gut reference genomes.
3. [`063_protein_eggnog.sh`](metagenomics/063_protein_eggnog.sh) — annotates the Prokka
   protein FASTA files with eggNOG-mapper.
4. [`064_db_creation.sh`](metagenomics/064_db_creation.sh) — assembles merged, dereplicated,
   and study-only database folders from the Prokka proteins, eggNOG
   annotations, and dRep genomes.
5. [`065_pig_gut_gtdbtk.sh`](metagenomics/065_pig_gut_gtdbtk.sh) — classifies the pig-gut
   reference genomes with GTDB-Tk and builds phylogenetic trees.

### Runtime requirements

The scripts are written for the original HPC environment and refer to
cluster-specific absolute paths and Conda environments. Provide the raw input
archives, checksum files, and `sampleName_clientId.txt`; create the `logs/`
directory used by the SLURM output directives and `00_data/00_databases/`
before running `023_bbmap_db.sh`; and ensure required reference databases and
software environments are available. That script looks for its AWK helper in
`01_code/`, while the helper is currently stored in this directory, so update
the helper path in the script or place the helper where the script expects it.
Review cluster paths and database locations before running them elsewhere.

## Statistics workflow

The R scripts cover data preparation, shared analysis functions, and downstream
bioinformatic/statistical analyses. Run preparation scripts before analyses
that consume their outputs; analysis modules generally branch from the cleaned
data and can be run independently. The scripts use project data and output
folders that are not included here.

### Design and data preparation

- [`00_experimental_design.R`](statistics/00_experimental_design.R) — creates a
  reproducibly randomized Latin-square treatment layout; saving the output is
  currently commented out.
- [`01_data_cleaning.R`](statistics/01_data_cleaning.R) — cleans sample
  metadata and NMR metabolomics data, then saves shared metadata and
  dry-matter-adjusted metabolite tables.
- [`05_data_cleaning_metagenomics.R`](statistics/05_data_cleaning_metagenomics.R)
  — combines MAG abundance, GTDB-Tk taxonomy, and eggNOG annotations, and
  creates cleaned RDS tables for downstream metagenomic analyses.
- [`06_data_cleaning_metaproteomics.R`](statistics/06_data_cleaning_metaproteomics.R)
  — processes metaproteomic protein, taxonomy, and function data; normalizes
  and imputes abundance values and saves cleaned tables for downstream
  analyses.
- [`06_database_creation_metagenomes.R`](statistics/06_database_creation_metagenomes.R)
  — combines pig-gut reference and study MAG metadata with taxonomy, quality,
  and assembly statistics to create metadata files for downstream databases.

### Shared statistical and plotting functions

- [`0_general_functions.R`](statistics/0_general_functions.R) — provides
  common data-reading, statistical-model, comparison, table, and plotting
  helpers used by several analysis scripts.
- [`30_enzyme_functions.R`](statistics/30_enzyme_functions.R) — provides
  shared filtering, comparison, and result helpers for enzyme analyses.
- [`40_nutrition_functions.R`](statistics/40_nutrition_functions.R) — provides
  data preparation and comparison helpers for nutrition analyses.
- [`50_omics_functions.R`](statistics/50_omics_functions.R) — provides shared
  omics filtering, diversity, ordination, differential-abundance,
  enrichment, and visualization functions.

### Enzyme, nutrition, and metagenomics analyses

- [`36_enzyme_dry_matter.R`](statistics/36_enzyme_dry_matter.R) — combines
  enzyme measurements with dry-matter data and saves dry-matter-adjusted
  enzyme activities.
- [`37_enzyme_analysis.R`](statistics/37_enzyme_analysis.R) — compares
  dry-matter-adjusted enzyme activities across diets and sample matrices.
- [`41_nutrition_analysis.R`](statistics/41_nutrition_analysis.R) — analyzes
  feed intake, digestibility, retention, excretion, and related nutrition
  measurements across treatments.
- [`54_metagenomics_bins_tax_func.R`](statistics/54_metagenomics_bins_tax_func.R)
  — analyzes MAG taxonomy and functional profiles, including diversity,
  abundance, differential signals, and functional annotations.

### Metaproteomics, metabolomics, and integrated analyses

- [`63_metaproteomics_basic.R`](statistics/63_metaproteomics_basic.R) — summarizes
  protein-group detection and abundance, compares shared proteins, and
  visualizes protein origins.
- [`64_metaproteomics_ordination.R`](statistics/64_metaproteomics_ordination.R)
  — performs and plots ordination analyses of protein, taxonomic, and
  functional profiles.
- [`65_metaproteomics_daa.R`](statistics/65_metaproteomics_daa.R) — analyzes
  differential abundance of metaproteomic taxa across diets and sample
  matrices.
- [`66_metaproteomics_dea.R`](statistics/66_metaproteomics_dea.R) — performs
  differential-expression/abundance and enrichment analyses for microbial,
  host, and feed proteins and functions.
- [`68_metaproteomics_nfr.R`](statistics/68_metaproteomics_nfr.R) — calculates,
  compares, and saves non-redundant functional redundancy (nFR) from
  metaproteomic functional and taxonomic profiles.
- [`69_comparison_fermented.R`](statistics/69_comparison_fermented.R) —
  compares fermented-feed and gut metaproteomic profiles, including protein
  overlap and FEAST source-contribution analyses.
- [`72_metabolomics_differential_analysis.R`](statistics/72_metabolomics_differential_analysis.R)
  — compares dry-matter-adjusted NMR metabolites between diets in ileal and
  faecal samples.
- [`96_animal_figures.R`](statistics/96_animal_figures.R) — assembles final
  animal and multi-omics figures from cleaned data and outputs of the
  metagenomic, metaproteomic, and metabolomic analyses.

### Statistics runtime requirements

The R scripts require their declared CRAN/Bioconductor packages, project data
and generated intermediate files. Several scripts also source plotting theme
files from an absolute Windows path that is not included in this repository.
Check the source paths, working directory, and required `data/`, `clean/`,
`temp/`, `tables/`, and `plots/` folders before running the analyses.
