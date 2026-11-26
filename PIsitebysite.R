############################################################
# PHYLOGENETIC INFORMATIVENESS PIPELINE (SITE-BY-SITE)
# Townsend-style PI implementation (MAT genes compatible)
# Townsend-style implementation using IQ-TREE site-specific rates
# Site-specific rates: Derived from IQ-TREE -wsr.
# Relative rate normalization: Mean rate set to 1.
# Ultrametric tree: Used to establish the evolutionary time framework.
# Site-specific PI: Calculated using the Townsend-style equation.
# Site metrics: PI_peak, t_peak and PI_AUC.
############################################################

#Rscript PI_pipeline.R  alignment.nex tree.nex rates.txt

library(ape)

# =========================
# 0. COMMAND LINE INPUT
# =========================
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  stop("
Usage:
Rscript PI_pipeline.R <base_dir> <alignment.nex> <tree.nex> <rates.txt>
")
}

base_dir <- args[1]
alignment_file <- file.path(base_dir, args[2])
tree_file      <- file.path(base_dir, args[3])
rate_file      <- file.path(base_dir, args[4])

# =========================
# 1. CHECK FILES
# =========================

stopifnot(file.exists(alignment_file))
stopifnot(file.exists(tree_file))
stopifnot(file.exists(rate_file))

# =========================
# 2. LOAD DATA
# =========================

cat("\nLoading alignment...\n")
aln <- read.nexus.data(alignment_file)

cat("Sequences:", length(aln), "\n")

cat("\nLoading tree...\n")
tree <- read.nexus(tree_file)

tree$node.label <- NULL
cat("Tips:", length(tree$tip.label), "\n")

# =========================
# 3. MAKE TREE ULTRAMETRIC
# =========================

if (!is.ultrametric(tree)) {
  cat("Tree not ultrametric → converting with chronos...\n")

  set.seed(123)
  tree <- chronos(tree, lambda = 1, quiet = TRUE)
}

cat("Ultrametric:", is.ultrametric(tree), "\n")

# =========================
# 4. LOAD RATES (IQ-TREE -wsr OUTPUT)
# =========================

rates_df <- read.table(rate_file, header = TRUE)

if (!"Rate" %in% colnames(rates_df)) {
  stop("Rate column not found in rate file")
}

lambda <- rates_df$Rate
lambda <- lambda / mean(lambda)  # normalize

cat("Sites:", length(lambda), "\n")

# =========================
# 5. TIME SCALE
# =========================

node_times <- ape::node.depth.edgelength(tree)

tip_times <- node_times[seq_along(tree$tip.label)]
max_time <- max(tip_times, na.rm = TRUE)

t_grid <- seq(0.001, max_time, length.out = 500)

cat("Tree depth:", max_time, "\n")

# =========================
# 6. PI FUNCTION (TOWNSEND STYLE)
# =========================

PI_function <- function(lambda, t) {
  16 * (lambda^2) * t * exp(-4 * lambda * t)
}

# =========================
# 7. PI MATRIX (site x time)
# =========================

PI_matrix <- sapply(lambda, function(l) {
  PI_function(l, t_grid)
})

PI_matrix <- as.matrix(PI_matrix)

cat("PI matrix:", dim(PI_matrix), "\n")

# =========================
# 8. SITE METRICS
# =========================

t_peak <- 1 / (4 * lambda)

PI_peak <- 16 * (lambda^2) * t_peak * exp(-4 * lambda * t_peak)

PI_auc <- apply(PI_matrix, 2, function(y) {
  sum(diff(t_grid) * (head(y, -1) + tail(y, -1)) / 2)
})

# =========================
# 9. NODE-LEVEL PI (optional summary)
# =========================

node_times_unique <- sort(unique(node_times))

PI_nodes <- sapply(node_times_unique, function(t) {
  PI_function(lambda, t)
})

# =========================
# 10. OUTPUT TABLE
# =========================

results <- data.frame(
  site = seq_along(lambda),
  rate = lambda,
  t_peak = t_peak,
  PI_peak = PI_peak,
  PI_auc = PI_auc
)

out_file <- file.path(base_dir, "PI_results_FULL.csv")

write.csv(results, out_file, row.names = FALSE)

cat("\nSaved:", out_file, "\n")

# =========================
# 11. SUMMARY
# =========================

cat("\n===== SUMMARY =====\n")
cat("Sites:", nrow(results), "\n")
cat("Best PI_auc site:", which.max(PI_auc), "\n")
cat("Highest PI_peak site:", which.max(PI_peak), "\n")
cat("Most conserved site:", which.min(lambda), "\n")
cat("Fastest-evolving site:", which.max(lambda), "\n")