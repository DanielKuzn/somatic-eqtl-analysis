# Run MutSpot for one dataset or for a list of tumor types.
# Example:
#   Rscript run_mutspot.R --snv snv_{tumor}.maf --indel indel_{tumor}.maf \
#     --features genomic_features_genome.txt --region fiveUTR_coord.bed3 \
#     --tumors tumor_types.txt --outdir results --cores 8

suppressPackageStartupMessages({
  library(optparse)
  library(MutSpot)
})

# Command-line options
option_list <- list(
  make_option("--snv", type = "character",
              help = "SNV mutation file (.maf), use {tumor} in the name together with --tumors [required]"),
  make_option("--features", type = "character",
              help = "Genomic features file [required]"),
  make_option("--indel", type = "character", default = NULL,
              help = "Indel mutation file (.maf)"),
  make_option("--snv_features", type = "character", default = NULL,
              help = "Sample features for SNVs, needed if there is more than one tumor subtype"),
  make_option("--indel_features", type = "character", default = NULL,
              help = "Sample features for indels"),
  make_option("--region", type = "character", default = NULL,
              help = "BED file with regions of interest, whole genome if not given"),
  make_option("--tumors", type = "character", default = NULL,
              help = "File with tumor types, one per line, no header"),
  make_option("--outdir", type = "character", default = ".",
              help = "Output directory [default: %default]"),
  make_option("--cores", type = "integer", default = 1,
              help = "Number of cores [default: %default]")
)
opt <- parse_args(OptionParser(option_list = option_list))

if (is.null(opt$snv) || is.null(opt$features)) {
  stop("--snv and --features are required, run with -h for help")
}

# Replace {tumor} in a path and make it absolute
resolve_path <- function(path, tumor) {
  if (is.null(path)) return(NULL)
  path <- gsub("{tumor}", tumor, path, fixed = TRUE)
  normalizePath(path, mustWork = TRUE)
}

# Read tumor types, without --tumors MutSpot runs once
if (is.null(opt$tumors)) {
  tumors <- ""
} else {
  tumors <- trimws(readLines(opt$tumors))
  tumors <- tumors[tumors != ""]
}

outdir <- normalizePath(opt$outdir, mustWork = FALSE)

# Loop over tumor types
for (tumor in tumors) {
  if (tumor != "") print(tumor)

  snv <- resolve_path(opt$snv, tumor)
  indel <- resolve_path(opt$indel, tumor)
  snv_features <- resolve_path(opt$snv_features, tumor)
  indel_features <- resolve_path(opt$indel_features, tumor)
  features <- resolve_path(opt$features, tumor)
  region <- resolve_path(opt$region, tumor)

  # Set working directory for this tumor type
  run_dir <- file.path(outdir, tumor)
  dir.create(run_dir, showWarnings = FALSE, recursive = TRUE)
  setwd(run_dir)

  # Run MutSpot
  MutSpot(
    snv.mutations = snv,
    sample.snv.features = snv_features,
    indel.mutations = indel,
    sample.indel.features = indel_features,
    genomic.features = features,
    region.of.interest = region,
    cores = opt$cores,
    cutoff.nucleotide.new = 1,
    fit.sparse = TRUE
  )
}
