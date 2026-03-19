################################################################################
# CODE 5 - Pathway Mapping and KEGG Integration
################################################################################
# ----------------------------
# INSTALLATION OF PATHVIEW
# ----------------------------
# Pathview is NOT on CRAN. It must be installed from Bioconductor.
# The following commands install BiocManager (if needed) and then Pathview.

install.packages("BiocManager")

BiocManager::install("pathview")

# Load pathview
# IMPORTANT: load pathview BEFORE opm to ensure that all methods are visible.
library(pathview)
# ----------------------------
# LOAD OPM
# ----------------------------
# If opm is already loaded, detach it to avoid conflicts with S4 methods.
if ("package:opm" %in% search())
  detach("package:opm", unload = TRUE)

library(opm)

# Optional additional packages
# library(KEGGREST)
# library(multcomp)
# library(pkgutils)

################################################################################
# DATA INPUT
################################################################################

# Read all YAML files from the current working directory into an OPMS object
y <- read_opm(".", convert = "yes")


################################################################################
# SUBSTRATE INFORMATION AND PLATE POSITIONS
################################################################################

# Search for specific substrates (exact name matching) in all Biolog plate types
substrates <- find_substrate(c("Glutamine", "Glutamic acid"))
substrates

# Find the positions of these substrates in Biolog plates (layout-level, not
# necessarily present in the current experiment)
positions <- find_positions(substrates)
positions

# Retrieve external identifiers for each substrate (CAS numbers by default)
subst.info <- substrate_info(substrates)
subst.info

# Retrieve identifiers from multiple databases (MeSH, ChEBI, KEGG, SEED, etc.)
subst.info <- substrate_info(substrates, "all")
subst.info


################################################################################
# CURVE PARAMETER SELECTION
################################################################################

# The following calls illustrate how to change the curve parameter used in
# subsequent analyses. "A" is the default used for most examples in this chapter.

# opm_opt(curve.param = "A")      # default: maximum curve height
# opm_opt(curve.param = "AUC")    # area under the curve
# opm_opt(curve.param = "mu")     # growth rate
# opm_opt(curve.param = "lambda") # lag phase


################################################################################
# STRAIN SELECTION AND ANNOTATED DATA
################################################################################

# Example: select two strains to compare (replace IDs with those from your data)
N <- subset(y, list(Strain = "AG13"))
D <- subset(y, list(Strain = "CT348"))

# Extract annotated data (continuous values of the chosen curve parameter)
anno.N <- annotated(N)
anno.D <- annotated(D)
head(anno.N)
head(anno.D)


################################################################################
# WRAPPER FUNCTION AROUND pathview
################################################################################

opm_path <- function(cpd.data, gene.data = NULL,
                     high = list(gene = "green4", cpd = "blue"),
                     mid  = list(gene = "lightsteelblue1", cpd = "yellow"),
                     low  = list(gene = "white", cpd = "yellow"),
                     species = "ko", out.suffix = "non-native",
                     key.pos = "topright", afactor = 1000,
                     limit = list(gene = 2, cpd = 400),
                     bins  = list(gene = 0.5, cpd = 40),
                     both.dirs = list(gene = FALSE, cpd = FALSE),
                     sign.pos = "topleft", cpd.lab.offset = 0,
                     same.layer = FALSE,
                     na.col = "white", ...) {
  
  pathview(cpd.data   = cpd.data,
           gene.data  = gene.data,
           high       = high,
           mid        = mid,
           low        = low,
           species    = species,
           out.suffix = out.suffix,
           key.pos    = key.pos,
           afactor    = afactor,
           limit      = limit,
           bins       = bins,
           both.dirs  = both.dirs,
           sign.pos   = sign.pos,
           cpd.lab.offset = cpd.lab.offset,
           same.layer = same.layer,
           na.col     = na.col, ...)
}


################################################################################
# PATHWAY MAPS USING KEGG REFERENCE PATHWAYS (species = "ko")
################################################################################

# Example pathway: Galactose metabolism (KEGG pathway.id = "00052")
# "ko" refers to KEGG orthology-based reference pathways.

map.N <- opm_path(
  cpd.data   = anno.N,
  species    = "ko",
  out.suffix = "N.ko",
  pathway.id = "00052"
)

map.D <- opm_path(
  cpd.data   = anno.D,
  species    = "ko",
  out.suffix = "D.ko",
  pathway.id = "00052"
)


################################################################################
# PATHWAY MAPS USING DISCRETIZED DATA
################################################################################

# Generate annotated data using discretized activity calls
anno.N.bin <- annotated(
  N,
  output = param_names("disc.name"),
  lmap   = 1:3
)

anno.D.bin <- annotated(
  D,
  output = param_names("disc.name"),
  lmap   = 1:3
)

# Use stricter limits and fewer bins appropriate for discrete data
map.N.bin <- opm_path(
  cpd.data   = anno.N.bin,
  species    = "ko",
  out.suffix = "N.ko.bin",
  pathway.id = "00052",
  limit      = list(gene = 2, cpd = c(1, 3)),
  bins       = list(gene = 0.5, cpd = 3)
)

map.D.bin <- opm_path(
  cpd.data   = anno.D.bin,
  species    = "ko",
  out.suffix = "D.ko.bin",
  pathway.id = "00052",
  limit      = list(gene = 2, cpd = c(1, 3)),
  bins       = list(gene = 0.5, cpd = 3)
)


################################################################################
# ORGANISM-SPECIFIC PATHWAY MAPS (EXAMPLE: E. coli, species = "eco")
################################################################################

# This example uses an E. coli KEGG organism code ("eco").
# A Bioconductor package including KEGG annotation for this species may be needed.

map.D.eco <- opm_path(
  cpd.data   = anno.D,
  species    = "eco",
  out.suffix = "D.eco",
  pathway.id = "00052",
  na.col     = "pink"   # color for missing values
)


################################################################################
# LINKING PATHWAY INFORMATION BACK TO BIOLOG PLATE POSITIONS
################################################################################

# Use annotated() to obtain a matrix of pathway-related values
anno.D.mat <- annotated(D, how = "value")

# Identify the most frequently mapped pathways (example: top 10)
col.sums <- sort(colSums(anno.D.mat, na.rm = TRUE), decreasing = TRUE)
col.sums[1:10]

# Find substrates involved in galactose metabolism (map00052) in the current data
e.subs <- rownames(anno.D.mat)[
  !is.na(anno.D.mat[, "map00052"]) & anno.D.mat[, "map00052"] > 0
]

# Find their positions on GEN III plates
e.subs.pos <- find_positions(e.subs, type = "Gen III")
e.subs.pos


################################################################################
# ADVANCED: MODEL-BASED IDENTIFICATION OF IMPORTANT PATHWAYS (OPTIONAL)
################################################################################

# The following section illustrates how to use opm_mcp(), annotated(), and
# mboost to identify pathways that contribute most strongly to differences
# between strains. This part is optional and intended for advanced users.

# Example skeleton (commented out):
# library("mboost")
# set.seed(1907)
#
# data <- annotated(
#   opm_mcp(N, ~ Strain + Replicate, output = "data", in.parens = FALSE),
#   how = "data.frame"
# )
# data <- data[complete.cases(data),
#              names(data) %in% c("Strain", "Replicate", "Value") |
#                grepl("^map", names(data))]
#
# data$ID <- extract_columns(
#   data, c("Strain", "Replicate"),
#   direct = TRUE, factor = TRUE
# )
#
# ## see mboost documentation and Vaas et al. (2013) / Göker et al. (2016)
# ## for details on boosted models and interaction terms.
