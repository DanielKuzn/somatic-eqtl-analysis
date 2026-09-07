# Somatic eQTL Analysis Pipeline


## Description

This pipeline integrates two tools: MutSpot, which detects noncoding mutation hotspots in cancer genomes, and a somatic eQTL analysis, which tests whether these mutations impact gene expression.



This pipeline aims to identify noncoding driver mutations that cause cancer in order to find new therapeutic targets.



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

> Note: MutSpot requires R 3.2.0 - 3.6.0. This is handled automatically by the conda environment.


