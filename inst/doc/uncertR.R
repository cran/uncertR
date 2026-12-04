## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>"
)

## ----load---------------------------------------------------------------------
library(uncertR)

## ----simulate-----------------------------------------------------------------
set.seed(42)

n_genes <- 100
n_samples <- 80

expr <- matrix(
  rnorm(n_genes * n_samples),
  nrow = n_genes,
  ncol = n_samples,
  dimnames = list(
    paste0("Gene", seq_len(n_genes)),
    paste0("Sample", seq_len(n_samples))
  )
)

y <- 2 * expr[1, ] -
  1.5 * expr[2, ] +
  0.8 * expr[3, ] +
  rnorm(n_samples, sd = 1)

dim(expr)
length(y)

## ----boot---------------------------------------------------------------------
fit <- boot_uncertainty(
  expr = expr,
  y = y,
  B = 40,
  seed = 42
)

fit

## ----oob----------------------------------------------------------------------
dim(fit$oob)
head(fit$oob[, 1:5])

## ----score-sd-----------------------------------------------------------------
unc_sd <- uncertainty_score(
  fit,
  metric = "sd",
  min_oob = 5
)

head(unc_sd$scores)

## ----score-other--------------------------------------------------------------
unc_iqr <- uncertainty_score(
  fit,
  metric = "iqr",
  min_oob = 5
)

unc_ci <- uncertainty_score(
  fit,
  metric = "ci_width",
  min_oob = 5
)

head(unc_iqr$scores)
head(unc_ci$scores)

## ----plot-scores, fig.width = 5, fig.height = 4-------------------------------
plot(unc_sd)

## ----validate-----------------------------------------------------------------
validation <- validate_uncertainty(unc_sd)

validation

## ----drivers------------------------------------------------------------------
set.seed(42)

covariates <- data.frame(
  purity = runif(n_samples),
  technical_factor = rnorm(n_samples),
  row.names = rownames(unc_sd$scores)
)

drivers <- uncertainty_drivers(
  unc_sd,
  covariates,
  adjust_for = "prediction",
  n_perm = 100,
  seed = 42
)

drivers

## ----drivers-table------------------------------------------------------------
drivers$table

## ----covariates---------------------------------------------------------------
extra <- data.frame(
  tissue = sample(
    c("Tissue_A", "Tissue_B", "Tissue_C"),
    n_samples,
    replace = TRUE
  ),
  growth_rate = rnorm(n_samples),
  row.names = colnames(expr)
)

covariate_data <- tumor_covariates(
  expr,
  extra = extra,
  technical = TRUE
)

head(covariate_data)

## ----clr----------------------------------------------------------------------
fractions <- matrix(
  c(
    0.2, 0.3, 0.5,
    0.1, 0.1, 0.8
  ),
  nrow = 2,
  byrow = TRUE,
  dimnames = list(
    paste0("Sample", 1:2),
    c("CellTypeA", "CellTypeB", "CellTypeC")
  )
)

clr_transform(fractions)

## ----collapse-----------------------------------------------------------------
tissue <- c(
  rep("Tissue_A", 30),
  rep("Tissue_B", 30),
  rep("Rare", 5),
  rep("Rare_2", 5)
)

collapse_rare_levels(tissue, min_n = 10)

