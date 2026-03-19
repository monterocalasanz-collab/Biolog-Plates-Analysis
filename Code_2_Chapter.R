################################################################################
# CODE 2 - Visualization and Basic Summaries
################################################################################

# Load required packages
library(pkgutils)  # needed for mypdf()
library(opm)       # core functions for Biolog data


################################################################################
# INPUT SECTION
################################################################################

# Create a new folder containing all YAML files that you want to compare
# and set that folder as the working directory before running this script.

# Read all YAML files from the current directory and convert to an OPMS object
y <- read_opm(".", convert = "yes")  # convert = "yes" required for xy_plot and heat_map


################################################################################
# PLOTTING SECTION
################################################################################

# XY plot grouped by strain
xy.plot <- xy_plot(y, include = list("Strain"))
mypdf("xyplot.pdf")
print(xy.plot)
dev.off()

# Heatmap of raw data
mypdf("heatmap_raw.pdf")
heat_map(
  y,
  as.labels = list("Strain", "Replicate"),
  as.groups = list("Strain"),
  r.col     = "brewer"
)
dev.off()

# Heatmap of discretized data
mypdf("heatmap_disc.pdf")
heat_map(
  y,
  as.labels = list("Strain", "Replicate"),
  as.groups = list("Strain"),
  subset    = "disc",
  r.col     = "brewer"
)
dev.off()

# Example of how to change the default color palette, if needed:
# opm_opt(colors = "jp28")


################################################################################
# TABLE & TEXT SECTION
################################################################################

# The 'opm' package includes a CSS file that defines the visual style for HTML tables.
# We copy it here so that any HTML output (e.g., from phylo_data()) renders with proper formatting.
# The CSS file must remain in the same directory as the exported HTML files.
file.copy(
  grep("[.]css$", opm_files("auxiliary"), value = TRUE),
  "opm_styles.css",
  overwrite = TRUE
)
opm_opt(css.file = "opm_styles.css")

# HTML table summarizing well responses by strain
x.j.html <- phylo_data(
  y,
  format    = "html",
  as.labels = "Strain",
  outfile   = "x.j.html"
)

# List of positive and negative reactions per strain
listing(y, as.groups = "Strain")
