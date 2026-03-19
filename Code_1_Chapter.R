################################################################################
# CODE 1 - Data Import and Generation of OPMS Objects
################################################################################

# Load required packages
library(pkgutils)  # required by opm for auxiliary utilities
library(opm)       # core package for Biolog PM data handling


################################################################################
# Helper function: extract strain and replicate from CSV metadata
################################################################################

# Extract and clean strain and replicate information from CSV data in an
# OPMS object 'x'. Assume that either 'Strain Number', 'Sample Number',
# 'Strain Name' or 'Strain Type' contain this information. The part after
# the last space is treated as the replicate ID, the part before it as the
# strain ID.
find_strain_and_replicate <- function(x) {
  
  clean <- function(x) {
    x <- gsub("[^\\w\\s]", "", x, perl = TRUE)
    x <- gsub("\\s+", " ", x, perl = TRUE)
    sub("^\\s", "", sub("\\s$", "", x, perl = TRUE), perl = TRUE)
  }
  
  stopifnot(is(x, "OPMS"), is.matrix(x <- csv_data(x)))
  stopifnot((sn <- "Strain Number") %in% colnames(x))
  
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  
  # If 'Strain Number' is empty for some rows, try to fill it from other fields
  for (name in c("Sample Number", "Strain Name", "Strain Type")) {
    if (!any(empty <- !nzchar(x$`Strain Number`)))
      break()
    if (pos <- match(name, colnames(x), nomatch = 0L))
      x[empty, sn] <- x[empty, pos]
  }
  
  x[, sn] <- clean(x[, sn])
  
  # Replicate: last token after the last whitespace
  x$Replicate <- sub(".*\\d+\\s+", "", x[, sn], perl = TRUE)
  
  # Strain: everything up to the first whitespace
  x$Strain <- gsub("\\s+.*", "", x[, sn], perl = TRUE)
  
  stopifnot(nzchar(x$Replicate), nzchar(x$Strain), x$Replicate != x$Strain)
  
  x[, c("Strain", "Replicate"), drop = FALSE]
}


################################################################################
# INPUT SECTION
################################################################################

# Import all plates and convert them into an OPMS object.
# This reads all CSV files in the current working directory.
#When using read_opm(), ensure that the correct plate-type argument is provided 
#(e.g., gen.iii = TRUE for GEN III plates). opm uses this information to assign
#substrate names and positions, and incorrect settings may result in unannotated
#or mislabelled wells.
x <- read_opm(getwd(), include = list("csv"), convert = "yes", gen.iii = TRUE)

# After this step, the metadata contain the entries 'Strain' and 'Replicate'
# with the obvious meaning.
metadata(x) <- find_strain_and_replicate(x)
print(do.call(rbind, metadata(x)))


################################################################################
# COMPUTING SECTION
################################################################################

# Aggregate replicate data. This step combines multiple technical or
# biological replicates into a single averaged object.
x1 <- do_aggr(
  x,
  method = "spline",
  boot   = 0,
  options = set_spline_options(type = "tp.spline")
)

# Discretize kinetic data. This converts growth curves into binary
# active/inactive calls based on the default threshold settings.
x1 <- do_disc(
  x1,
  cutoff = NULL,
  groups = "Strain"
)

# Export YAML file for reproducible storage and reuse in later analyses
write(to_yaml(x1), "data.yml")
