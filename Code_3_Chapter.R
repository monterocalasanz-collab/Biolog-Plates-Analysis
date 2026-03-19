################################################################################
# CODE 3 - Clustering Analysis with pvclust
################################################################################

# Load required packages
library(pvclust)  # bootstrapped hierarchical clustering
library(opm)      # Biolog PM data handling


################################################################################
# Wrapper function for pvclust clustering with bootstrap support
################################################################################

# This wrapper tests combinations of distance measures and clustering methods.
# Reduce cmeth/dmeth/nboot for faster exploratory analyses. Use nboot ??? 1000
# for publication-quality results.
run_pvclust <- function(x,
                        cmeth = c("ward", "average"),
                        dmeth = c("correlation", "euclidean"),
                        nboot = 1000,
                        main = NULL) {
  
  result <- list()
  
  for (cm in cmeth)
    for (dm in dmeth) {
      label <- paste(cm, dm, sep = ".")
      result[[label]] <- pvclust(
        x,
        method.dist  = dm,
        method.hclust = cm,
        nboot        = nboot
      )
      plot(result[[label]], main = main, hang = -1)
      pvrect(result[[label]], max.only = FALSE)
    }
  
  invisible(result)
}


################################################################################
# DATA INPUT
################################################################################

# Read YAML files into an OPMS object
x <- read_opm(getwd(), convert = "yes", include = list("yaml"))

# Extract curve parameter matrix (default: curve.param = "A") and transpose it
mat <- t(extract(x, list("Strain", "Replicate")))


################################################################################
# RUN CLUSTERING ANALYSIS
################################################################################

pkgutils::mypdf("pvclust.pdf")
result <- run_pvclust(mat)
dev.off()


################################################################################
# Alternative clustering examples (optional)
################################################################################

# Example of clustering with Euclidean distance + Ward's method
x.ward <- pvclust(mat, method.dist = "euclidean", method.hclust = "ward")

mypdf("clustering_ward.pdf")
plot(x.ward, hang = -1)
pvrect(x.ward)
dev.off()


################################################################################
# OPTIONAL: CHANGING THE CURVE PARAMETER
################################################################################

# opm uses parameter "A" by default. Other parameters can be tested:
# opm_opt(curve.param = "A")      # default
# opm_opt(curve.param = "AUC")    # area under the curve
# opm_opt(curve.param = "mu")     # growth rate
# opm_opt(curve.param = "lambda") # lag phase

# Always return to the default setting when finished:
# opm_opt(curve.param = "A")
