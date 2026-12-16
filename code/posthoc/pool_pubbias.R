# Small-study / publication-bias diagnostics for the 10-trial GLP-1RA vs placebo MACE pool (data/k11_inputs.csv). Writes data/pubbias_results.json.
# Sensitivity only: k=10 gives low power for Egger; trim-and-fill is never a primary result. Funnel asymmetry != publication bias (heterogeneity, trial size/population differences).
suppressMessages({library(metafor); library(jsonlite)})
d <- read.csv("data/k11_inputs.csv", stringsAsFactors = FALSE)
source("scripts/precise.R"); d <- precise(d)
z <- qnorm(1 - (1 - d$ci_level) / 2)
yi <- log(d$hr); sei <- (log(d$hi) - log(d$lo)) / (2 * z)
ctl <- list(tol = 1e-12, threshold = 1e-12, maxiter = 1000)
r <- rma(yi, sei = sei, method = "REML", control = ctl)
eg <- regtest(r, model = "lm", predictor = "sei")          # Egger-type regression (precision-weighted)
rk <- ranktest(r)                                           # Begg rank correlation
tf <- trimfill(r)
pet <- rma(yi, sei = sei, mods = ~ sei, method = "REML", control = ctl)
out <- list(k = length(yi), trials = d$trial, n_total_info = list(min_se = min(sei), max_se = max(sei)),
  egger = list(z = as.numeric(eg$zval), p = eg$pval, intercept = as.numeric(eg$est)),
  begg = list(tau = as.numeric(rk$tau), p = rk$pval),
  trimfill = list(k0 = tf$k0, hr = exp(as.numeric(tf$b)), lo = exp(tf$ci.lb), hi = exp(tf$ci.ub), side = tf$side),
  pet = list(hr_at_se0 = exp(as.numeric(pet$b[1])), lo = exp(pet$ci.lb[1]), hi = exp(pet$ci.ub[1]), slope_p = pet$pval[2]),
  caveats = "k=10: low power for any asymmetry test; trim-and-fill and PET are sensitivity analyses only. All trials are large registered CVOTs, so selective non-publication of small trials is unlikely to be the main concern; registry-completeness is in the search validation.",
  metafor_version = as.character(packageVersion("metafor")))
write(toJSON(out, auto_unbox = TRUE, digits = NA, pretty = TRUE), "data/pubbias_results.json")
cat(sprintf("Egger z=%.3f p=%.3f | Begg tau=%.3f p=%.3f | trimfill k0=%d HR %.3f (%.3f-%.3f) | PET HR %.3f (%.3f-%.3f)\n",
  eg$zval, eg$pval, rk$tau, rk$pval, tf$k0, exp(as.numeric(tf$b)), exp(tf$ci.lb), exp(tf$ci.ub), exp(as.numeric(pet$b[1])), exp(pet$ci.lb[1]), exp(pet$ci.ub[1])))
