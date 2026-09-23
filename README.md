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
