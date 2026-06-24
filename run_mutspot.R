# Package installation
#install.packages("devtools")
#library(devtools)
#install_github("skandlab/MutSpot", subdir="MutSpot_Rpackage")

# Replace the path below with the actual path to where you saved it
#install("../MutSpot_Rpackage")

library("MutSpot")

# Read the TSV file (one tissue per line, no header)
tissues <- read.delim("~/Documents/MutSpot/input_files/PCAWG_tumorTypes.tsv", header = FALSE, stringsAsFactors = FALSE) #PCAWG

# Extract the column as a vector
tissues <- tissues[[1]]

# Loop over tissues
for (tissue in tissues) {
  print(tissue)
  # Set working directory for this tissue
  setwd(file.path("~/Documents/MutSpot", tissue))
  
  # Run MutSpot
  MutSpot(
    snv.mutations = sprintf("../input_files/PCAWG_input_types/PCAWG_snv_%s.maf", tissue),
    #sample.snv.features = sprintf("../input_files/PCAWG_input_types/PCAWG_snv_features_%s.tsv", tissue), # if there is more than one tumor subtype per one tissue type it should be provided as coefficient
    indel.mutations = sprintf("../input_files/PCAWG_input_types/PCAWG_indel_%s.maf", tissue),
    #sample.indel.features = sprintf("../input_files/PCAWG_input_types/PCAWG_indel_features_%s.tsv", tissue),
    genomic.features = "../test-data/genomic_features_genome.txt",
    region.of.interest = "../input_files/fiveUTR_coord.bed3",
    cores = 32,
    cutoff.nucleotide.new = 1,
    fit.sparse = TRUE
  )
}
