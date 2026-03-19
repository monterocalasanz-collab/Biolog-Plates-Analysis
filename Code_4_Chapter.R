################################################################################
# CODE 4 - Multiple-Comparison Tests with opm_mcp
################################################################################

library(pkgutils)  # needed for mypdf()
library(opm)
library(multcomp)  # multiple-comparison procedures


################################################################################
# DATA INPUT AND BASIC SUBSETTING
################################################################################

# Read all YAML files in the current working directory and convert to OPMS
y <- read_opm(".", convert = "yes")

# Example: subset a single well across all strains (e.g., well G06)
Z.G06 <- y[, , ~c(G06)]

#subset one strain

Z.AG13 <- subset(y, list (Strain ="AG13"))
# Example: subset one replicate from one strain

Z.AG13A <- subset(y.aggr, list(Replicate = "A", Strain = "AG13"))

# Optional: subset rows to reduce computational load (e.g., for pairs-type tests)
Z1 <- y[, , ~c(A01:A12)]
Z2 <- y[, , ~c(B01:B12)]
Z3 <- y[, , ~c(C01:C12)]
Z4 <- y[, , ~c(D01:D12)]
Z5 <- y[, , ~c(E01:E12)]
Z6 <- y[, , ~c(F01:F12)]
Z7 <- y[, , ~c(G01:G12)]
Z8 <- y[, , ~c(H01:H12)]


################################################################################
# 1. TUKEY'S TEST - ALL-AGAINST-ALL BETWEEN STRAINS (example: well G06)
################################################################################

# Create a data frame for inspection (output = "data")
head(
  x <- opm_mcp(
    y,
    model  = ~ Strain,
    m.type = "aov",
    linfct = c(Tukey = 1),
    output = "data"
  )
)

# Compute Tukey contrasts (all strains compared to each other)
Z.G06.mcp <- opm_mcp(
  y,
  model  = ~ Strain,
  m.type = "aov",
  linfct = c(Tukey = 1)
)

# Plot confidence intervals for pairwise strain comparisons
old.marg <- par(mar = c(3, 15, 3, 2))  # adapt margins for readability
plot(Z.G06.mcp)
par(old.marg)  # reset to default plotting settings

# Summarize significant differences
mcp.summary <- summary(Z.G06.mcp)
mcp.summary$model$call <- NULL
mcp.summary


################################################################################
# 2. TUKEY'S TEST - ALL-AGAINST-ALL BETWEEN REPLICATES
################################################################################

# Example: test differences between replicates (e.g., A vs B)
head(
  x <- opm_mcp(
    y,
    model  = ~ Replicate,
    m.type = "aov",
    linfct = c(Tukey = 1),
    output = "data"
  )
)

Z.G06.mcp <- opm_mcp(
  y,
  model  = ~ Replicate,
  m.type = "aov",
  linfct = c(Tukey = 1)
)

old.marg <- par(mar = c(3, 15, 3, 2))
plot(Z.G06.mcp)
par(old.marg)

mcp.summary <- summary(Z.G06.mcp)
mcp.summary$model$call <- NULL
mcp.summary


################################################################################
# 3. DUNNETT'S TEST - ONE WELL AGAINST ALL OTHER WELLS (WITHIN A STRAIN)
################################################################################

# Dunnett test within a single strain (e.g., strain AG13) across wells

# Create data frame for inspection
head(
  h <- opm_mcp(
    Z.AG13,
    model  = ~ Well,
    linfct = c(Dunnett = 1),
    output = "data"
  )
)

# Define a specific reference well (e.g., A03: D-Maltose) in the contrast label
A03.mcp <- opm_mcp(
  y,
  output = "mcp",
  model  = ~ Well,
  linfct = c(`Dunnett_A03 (D-Maltose)` = 1)
)

mcp.summary <- summary(A03.mcp)
mcp.summary$model$call <- NULL
mcp.summary

# Plot confidence intervals for the Dunnett contrasts
old.marg <- par(mar = c(3, 15, 3, 2))
plot(A03.mcp)
par(old.marg)


################################################################################
# 4. PAIRS-TYPE COMPARISON OF GROUPS - SAME WELL ACROSS STRAINS
################################################################################

# Compare the same wells (e.g., A01-A12) between strains using pairs-type contrasts.
# Helpful for comparing identical wells under different treatments or strains.

head(
  h <- opm_mcp(
    Z1,
    model  = ~ J(Well, Strain),
    m.type = "aov",
    linfct = c(Pairs.Well = 1),
    output = "data"
  )
)

pairs.mcp <- opm_mcp(
  Z1,
  output = "mcp",
  model  = ~ J(Well, Strain),
  m.type = "aov",
  linfct = c(Pairs.Well = 1)
)

mcp.summary <- summary(pairs.mcp)
mcp.summary$model$call <- NULL
mcp.summary

old.marg <- par(mar = c(3, 15, 3, 2))
plot(pairs.mcp)
par(old.marg)


################################################################################
# 5. PAIRS-TYPE COMPARISON OF GROUPS - WELLS WITHIN A STRAIN
################################################################################

# Compare specific wells within a strain (e.g., A01 vs A03, etc.).
# Example using the subset of a single well block (G06 or similar).

head(
  h <- opm_mcp(
    Z.G06,
    model  = ~ J(Well, Strain),
    m.type = "aov",
    linfct = c(Pairs.Strain = 1),
    output = "data"
  )
)

pairs.mcp <- opm_mcp(
  Z.G06,
  output = "mcp",
  model  = ~ J(Well, Strain),
  m.type = "aov",
  linfct = c(Pairs.Strain = 1)
)

mcp.summary <- summary(pairs.mcp)
mcp.summary$model$call <- NULL
mcp.summary

old.marg <- par(mar = c(3, 15, 3, 2))
plot(pairs.mcp)
par(old.marg)


################################################################################
# 6. DUNNETT'S TEST - ONE STRAIN AGAINST ALL OTHERS (PLATE LEVEL)
################################################################################

# Dunnett test comparing one reference strain (e.g., AG13) against all others

head(
  f <- opm_mcp(
    y,
    model  = ~ Strain,
    linfct = c(Dunnett.AG13 = 1),
    output = "data"
  )
)

y.mcp <- opm_mcp(
  y,
  output = "mcp",
  model  = ~ Strain,
  linfct = c(Dunnett.AG13 = 1)
)

mcp.summary <- summary(y.mcp)
mcp.summary$model$call <- NULL
mcp.summary

old.marg <- par(mar = c(3, 15, 3, 2))
plot(y.mcp)
par(old.marg)


################################################################################
# OPTIONAL: CHANGING THE CURVE PARAMETER USED FOR THE ANALYSIS
################################################################################

# opm_opt(curve.param = "A")      # default (maximum curve height)
# opm_opt(curve.param = "AUC")    # area under the curve
# opm_opt(curve.param = "mu")     # growth rate
# opm_opt(curve.param = "lambda") # lag phase

# Remember to reset the default setting when finished:
# opm_opt(curve.param = "A")
