# Somatic eQTL Analysis Pipeline


## Description

This pipeline integrates two tools: MutSpot, which detects noncoding mutation hotspots in cancer genomes, and a somatic eQTL analysis, which tests whether these mutations impact gene expression.



This pipeline aims to identify candidate noncoding driver mutations in cancer, which may point to find new therapeutic targets.



## Installation

### Prerequisites

- Linux or WSL2 (for Windows users)
- [Miniconda](https://docs.conda.io/en/latest/miniconda.html) or Anaconda

### Create environments 

**MutSpot environment** (requires R 3.6) :
```bash
conda create -n mutspot_env -c conda-forge -c bioconda r-base=3.6 r-devtools bioconductor-bsgenome.hsapiens.ucsc.hg19 conda-forge::r-pscl conda-forge::r-ggplot2
```

**eQTL environment:**
```bash
conda create -n eqtl_env -c conda-forge -c bioconda pandas matplotlib scipy scikit-learn networkx seaborn bioconda::bedtools wget samtools r-essentials bioconductor-deseq2 bioconductor-edger conda-forge::r-glmnet bioconda::bioconductor-qvalue bioconda::snpeff
```

### Install MutSpot

Activate the MutSpot environment and open R:

```bash
conda activate mutspot_env
R
```

Inside R, run:
```r
library(devtools)
install_github("skandlab/MutSpot", subdir="MutSpot_Rpackage")
```

> Note: MutSpot was tested by its authors on R 3.2.0–3.6.0. The environment above installs R 3.6.3, which works with MutSpot.


### Install PEER

PEER estimates hidden technical factors (batch effects) in gene expression data.
It is installed inside R in the eQTL environment

```bash
conda activate eqtl_env
conda install -c conda-forge r-devtools
R
```

Inside R, run:
```r
library(devtools)
install_github("belowlab/r-peer")
```

### Install HOMER and the hg19 genome

HOMER annotates mutation clusters with the nearest genes and genomic features.

```bash
conda activate eqtl_env
conda install -c bioconda homer
perl $CONDA_PREFIX/share/homer/configureHomer.pl -install hg19
```

> Note: all input files must use hg19 (GRCh37) coordinates.


## Usage

The pipeline runs in three steps. Each step uses its own conda environment; results are passed between steps as files.

### Step 1: Detect mutation hotspots with MutSpot

```bash
conda activate mutspot_env
Rscript run_mutspot.R
```

MutSpot is run separately for each tumor type. Input paths are currently set inside `run_mutspot.R` and must be edited before running.

### Step 2: Convert MutSpot output into eQTL input

Significant hotspots are restricted to 5'UTR regions, linked to target genes, and annotated with the patients carrying mutations in each hotspot.

```bash
conda activate eqtl_env

cat allMutSpotHotspots_significantFDR.tsv | sed 1d | cut -f1,2,4-6 \
  | awk '{print $3"\t"$4"\t"$5"\t"$1"_"$2}' | sort -k1,1 -k2,2n \
  | bedtools intersect -wao -a - -b fiveUTR_coord_addedUTR.bed4 \
  | sed 's/=/\t/g' | awk '{print $1"\t"$2"\t"$3"\t"$9"_"$4}' > MutSpot_hotspots_5UTR.tsv

cat MutSpot_hotspots_5UTR.tsv | bedtools intersect -wo -a - -b variants.tsv \
  | awk '{print $1"\t"$2"\t"$3"\t"$4"\t"$6"\t"$8"\t"$8":"$1":"$6":"$9">"$10}' \
  | bedtools groupby -i - -g 1,2,3,4 -c 5,6,7 -o freqdesc,count_distinct,collapse \
  | awk -F'\t' 'BEGIN{OFS="\t"} {sub(/,.*/, "", $5); sub(/.*:/, "", $5); print $1, $2, $3, $6, $7, sprintf("%.1f", $5/$6), $4}' \
  | awk -F'\t' 'BEGIN{OFS="\t"} {gsub(",", ".", $6); print}' \
  | cut -d"_" -f1 | sort -u | awk '{print $0"|UTR"}' | grep 'ENSG' > MutSpot_hotspots.tsv
```

### Alternative to Steps 1–2: simple clustering

Instead of MutSpot, mutation clusters can be detected by simple distance-based clustering and annotated with HOMER:

```bash
conda activate eqtl_env
python annotate_noncoding_mut.py -i variants.tsv -g annotation.gtf -e fiveUTR_coord.bed4 -o results/prefix
```

| Option | Description | Default |
|---|---|---|
| `-i`, `--input` | Mutation file (no header) | required |
| `-g`, `--gtf` | Reference GTF annotation | required |
| `-o`, `--out_prefix` | Output file prefix | required |
| `-e`, `--enhancer` | BED file with regulatory regions linked to genes | none |
| `--genome` | Genome version for HOMER | hg19 |
| `--merge_dist` | Max distance (bp) to merge mutations into a cluster | 50 |
| `--min_patients` | Min number of patients per cluster | 5 |
| `--min_concentration` | Min concentration score | 0.35 |

### Step 3: Somatic eQTL analysis

```bash
conda activate eqtl_env
python run_eqtl_pipeline.py \
  --mutations MutSpot_hotspots.tsv \
  --expression expression.tsv \
  --cna cna_matrix.tsv \
  --covariates covariates.tsv \
  --out_prefix results/prefix \
  --peer_factors 20
```

| Option | Description | Default |
|---|---|---|
| `--mutations` | Hotspot file from Step 2 | required |
| `--expression` | Gene expression matrix | required |
| `--cna` | Copy number matrix (gene x patient). 0 = no change, positive = amplification, negative = deletion | required |
| `--covariates` | Patient covariates | required |
| `--out_prefix` | Output file prefix | required |
| `--peer_factors` | Number of PEER hidden factors | 10 |
| `--fdr_threshold` | FDR cutoff for significant results | 0.20 |

> Tip: PEER factor estimation is slow. After the first run, `eQTL_input/peer_factors.csv` can be reused by commenting out the PEER step in `run_eqtl_pipeline.py`.
