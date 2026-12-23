# Shared ROH length-class definitions.
#
# Physical length (Mb) is converted to generations since common ancestry using
# G = 100/(2 × cM), with cM estimated from megabases assuming a uniform
# recombination rate of 1 cM/Mb.

ROH_RECOMBINATION_RATE_CM_PER_MB <- 1.0

# Shorter runs are not used (parameters.roh.min_length_mb). In RAD data they arise by chance.
ROH_MIN_LENGTH_MB <- as.numeric(snakemake@params[["min_length_mb"]])

# Short < 1 Mb, medium 1-5 Mb, long > 5 Mb, without the part below the minimum length
roh_class_lower <- pmax(c(0, 1, 5), ROH_MIN_LENGTH_MB)
roh_class_upper <- c(1, 5, Inf)
roh_generations <- function(mb) round(100 / (2 * mb * ROH_RECOMBINATION_RATE_CM_PER_MB))
ROH_CLASS_LEVELS <- paste0(c("Short", "Medium", "Long"), " (", ifelse(
  is.infinite(roh_class_upper),
  paste0(">", roh_class_lower, " Mb; <", roh_generations(roh_class_lower), " gen"),
  ifelse(
    roh_class_lower == 0,
    paste0("<", roh_class_upper, " Mb; >", roh_generations(roh_class_upper), " gen"),
    paste0(roh_class_lower, "-", roh_class_upper, " Mb; ", roh_generations(roh_class_upper), "-", roh_generations(roh_class_lower), " gen")
  )
), ")")[roh_class_upper > ROH_MIN_LENGTH_MB]
roh_class_lower <- roh_class_lower[roh_class_upper > ROH_MIN_LENGTH_MB]

assign_roh_class <- function(length_mb) {
  ROH_CLASS_LEVELS[findInterval(length_mb, roh_class_lower)]
}

plot_group_utils <- tryCatch({
  file.path(dirname(normalizePath(snakemake@script)), "plot_group_utils.R")
}, error = function(e) "workflow/scripts/plot_group_utils.R")
if (file.exists(plot_group_utils)) {
  source(plot_group_utils)
} else {
  source("workflow/scripts/plot_group_utils.R")
}

roh_group_fill_values <- group_fill_values
roh_group_sort_by <- group_sort_by
roh_group_levels <- group_levels
