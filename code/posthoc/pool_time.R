# Pooled benefit by time since randomisation, from the rebuilt curves (scripts/km_wasserstein.py). ADDED AFTER RESULTS WERE KNOWN (2026-11-28).
# At each time: restricted mean event-free days gained, and events prevented per 1,000, pooled over the trials followed that long.
# REML with a Hartung-Knapp interval whose variance factor is held at 1 or above. The standard errors do not include curve-reading error.
# Writes data/time_to_benefit.json. Run from the project root.
suppressMessages({library(metafor); library(jsonlite)})
d <- read.csv("data/km_by_time.csv", stringsAsFactors = FALSE)
d <- d[d$pooled == "yes", ]
stopifnot(nrow(d) > 0, all(d$rmstd_se > 0), all(d$rd_se > 0))
pool <- function(y, se, trials) {
  k <- length(y); stopifnot(k >= 2)
  z <- rma(y, sei = se, method = "REML", test = "z", control = list(tol = 1e-12, threshold = 1e-12, maxiter = 1000))
  w <- 1 / (se^2 + z$tau2)
  q <- sum(w * (y - as.numeric(z$b))^2) / (k - 1)
  half <- qt(0.975, k - 1) * sqrt(max(1, q) / sum(w))
  list(k = k, trials = as.list(trials), estimate = as.numeric(z$b), lo = as.numeric(z$b) - half, hi = as.numeric(z$b) + half, tau2 = z$tau2, I2 = z$I2)
}
run <- function(keep, months = sort(unique(d$month))) {
  out <- list()
  for (m in months) {
    x <- d[d$month == m & d$trial %in% keep, ]
    if (nrow(x) < 2) next
    out[[length(out) + 1]] <- list(month = m, days = pool(x$rmstd_days, x$rmstd_se, x$trial), per_1000 = pool(x$rd_per_1000, x$rd_se, x$trial))
  }
  out
}
# the first time from which the interval stays above no difference
first_clear <- function(res, what) {
  ok <- vapply(res, function(r) r[[what]]$lo > 0, logical(1))
  for (i in seq_along(res)) if (all(ok[i:length(res)])) return(res[[i]]$month)
  NULL
}
everyone <- unique(d$trial)
long <- unique(d$trial[d$month == 36])
sets <- list(all = list(label = "All trials followed that long", trials = everyone, months = sort(unique(d$month))),
             same = list(label = "The same trials throughout (followed at least 3 years)", trials = long, months = seq(3, 36, 3)),
             no_elixa = list(label = "Without ELIXA", trials = setdiff(everyone, "ELIXA"), months = sort(unique(d$month))),
             no_amplitude = list(label = "Without AMPLITUDE-O (largest gap between rebuilt and published ratio)", trials = setdiff(everyone, "AMPLITUDE-O"), months = sort(unique(d$month))))
out <- lapply(sets, function(s) {
  res <- run(s$trials, s$months)
  list(label = s$label, trials = as.list(s$trials), times = res, clear_from_days = first_clear(res, "days"), clear_from_per_1000 = first_clear(res, "per_1000"))
})
write(toJSON(list(sets = out, metafor_version = as.character(packageVersion("metafor"))), auto_unbox = TRUE, digits = 10, pretty = TRUE, null = "null"), "data/time_to_benefit.json")
for (n in names(out)) {
  cat(sprintf("== %s | benefit clear from month: events %s, days %s\n", out[[n]]$label, format(out[[n]]$clear_from_per_1000), format(out[[n]]$clear_from_days)))
  for (r in out[[n]]$times) if (n %in% c("all", "same")) cat(sprintf("  m%2d k=%d  per1000 %6.2f (%6.2f to %6.2f)  days %6.2f (%6.2f to %6.2f)\n", r$month, r$days$k,
        r$per_1000$estimate, r$per_1000$lo, r$per_1000$hi, r$days$estimate, r$days$lo, r$days$hi))
}
