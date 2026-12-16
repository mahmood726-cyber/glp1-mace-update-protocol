# Meta-analysis of the patients rebuilt from the survival curves (scripts/build_km_ipd.py). ADDED AFTER RESULTS WERE KNOWN (2026-11-30).
# Plan: docs/KM-IPD-SPEC.md. The patients are not real; the intervals do not include curve-reading or reconstruction error.
# Writes data/km_ipd_pool.json. Run from the project root.
suppressMessages({library(survival); library(metafor); library(jsonlite)})
d <- read.csv("data/km_ipd.csv", stringsAsFactors = FALSE)
stopifnot(nrow(d) > 1000, all(d$month >= 0), all(d$event %in% 0:1), all(d$arm %in% 0:1))
d$month <- pmax(d$month, 1e-6)          # an event or loss in the first reading interval keeps a positive time
trials <- unique(d$trial)
pool <- function(y, se, who) {
  k <- length(y); stopifnot(k >= 2, all(is.finite(y)), all(se > 0))
  z <- rma(y, sei = se, method = "REML", test = "z", control = list(tol = 1e-12, threshold = 1e-12, maxiter = 1000))
  w <- 1 / (se^2 + z$tau2)
  q <- sum(w * (y - as.numeric(z$b))^2) / (k - 1)
  half <- qt(0.975, k - 1) * sqrt(max(1, q) / sum(w))          # Hartung-Knapp, variance factor held at 1 or above
  list(k = k, trials = as.list(who), estimate = as.numeric(z$b), lo = as.numeric(z$b) - half, hi = as.numeric(z$b) + half, tau2 = z$tau2, I2 = z$I2)
}
ratio <- function(p) { p$hr <- exp(p$estimate); p$lo <- exp(p$lo); p$hi <- exp(p$hi); p$estimate <- NULL; p }
one_trial <- function(x) {
  f <- coxph(Surv(month, event) ~ arm, data = x, ties = "efron")
  list(loghr = unname(coef(f)), se = sqrt(vcov(f)[1, 1]), ph_p = unname(cox.zph(f)$table["arm", "p"]), events = sum(x$event), n = nrow(x))
}
each <- lapply(setNames(trials, trials), function(t) one_trial(d[d$trial == t, ]))
published <- read.csv("data/precise_inputs.csv", stringsAsFactors = FALSE)
published <- published[published$set == "main", ]
published$trial <- sub("-MACE$", "", published$trial)
stopifnot(all(trials %in% published$trial))
published <- published[match(trials, published$trial), ]
published_pool <- function(keep) {
  x <- published[published$trial %in% keep, ]
  ratio(pool(log(x$hr), (log(x$hi) - log(x$lo)) / (2 * qnorm(0.975)), x$trial))
}
two_stage <- function(keep) ratio(pool(sapply(each[keep], `[[`, "loghr"), sapply(each[keep], `[[`, "se"), keep))
one_stage <- function(keep) {
  x <- d[d$trial %in% keep, ]
  f <- coxph(Surv(month, event) ~ arm + strata(trial), data = x, ties = "efron")
  s <- summary(f)
  z <- cox.zph(f)
  list(k = length(keep), patients = nrow(x), events = sum(x$event), hr = unname(s$conf.int[1, "exp(coef)"]), lo = unname(s$conf.int[1, "lower .95"]),
       hi = unname(s$conf.int[1, "upper .95"]), ph_p = unname(z$table["arm", "p"]))
}
furthest <- trials[which.max(abs(sapply(each, `[[`, "loghr") - log(published$hr)))]
sets <- list(all = list(label = "All rebuilt trials", trials = trials),
             no_elixa = list(label = "Without ELIXA", trials = setdiff(trials, "ELIXA")),
             no_furthest = list(label = paste0("Without ", furthest, " (rebuilt ratio furthest from published)"), trials = setdiff(trials, furthest)))
overall <- lapply(sets, function(s) list(label = s$label, one_stage = one_stage(s$trials), two_stage = two_stage(s$trials), published = published_pool(s$trials)))

# periods of follow-up: a separate effect in each, within trials
cuts <- c(6, 12, 24, 36)
labels <- c("0-6", "6-12", "12-24", "24-36", "after 36")
s <- survSplit(Surv(month, event) ~ ., data = d, cut = cuts, episode = "period")
stopifnot(sum(s$event) == sum(d$event), all(s$period %in% seq_along(labels)))
periods <- lapply(seq_along(labels), function(i) {
  x <- s[s$period == i, ]
  usable <- Filter(function(t) { y <- x[x$trial == t, ]; sum(y$event[y$arm == 1]) >= 5 && sum(y$event[y$arm == 0]) >= 5 }, trials)
  if (length(usable) < 2) return(NULL)
  fits <- lapply(usable, function(t) coxph(Surv(tstart, month, event) ~ arm, data = x[x$trial == t, ], ties = "efron"))
  two <- ratio(pool(sapply(fits, function(f) unname(coef(f))), sapply(fits, function(f) sqrt(vcov(f)[1, 1])), usable))
  y <- x[x$trial %in% usable, ]
  one <- summary(coxph(Surv(tstart, month, event) ~ arm + strata(trial), data = y, ties = "efron"))$conf.int[1, ]
  list(months = labels[i], k = length(usable), events = sum(y$event), two_stage = two,
       one_stage = list(hr = unname(one["exp(coef)"]), lo = unname(one["lower .95"]), hi = unname(one["upper .95"])))
})
periods <- Filter(Negate(is.null), periods)
s$p <- factor(s$period, levels = seq_along(labels))
same_effect <- coxph(Surv(tstart, month, event) ~ arm + strata(trial, p), data = s, ties = "efron")
by_period <- coxph(Surv(tstart, month, event) ~ arm:p + strata(trial, p), data = s, ties = "efron")
chi <- 2 * (by_period$loglik[2] - same_effect$loglik[2])
df <- sum(!is.na(coef(by_period))) - sum(!is.na(coef(same_effect)))
steady <- list(chisq = chi, df = df, p = pchisq(chi, df, lower.tail = FALSE))

# pooled curves for the trials all followed to 36 months
curves <- read.csv("data/km_by_time.csv", stringsAsFactors = FALSE)
long <- intersect(trials, unique(curves$trial[curves$month == 36 & curves$pooled == "yes"]))
at <- function(x, month) {
  f <- survfit(Surv(month, event) ~ 1, data = x)
  z <- summary(f, times = month, extend = TRUE)
  list(surv = z$surv, se = z$std.err)
}
curve <- lapply(1:36, function(m) {
  control <- lapply(long, function(t) at(d[d$trial == t & d$arm == 0, ], m))
  active <- lapply(long, function(t) at(d[d$trial == t & d$arm == 1, ], m))
  S <- sapply(control, `[[`, "surv"); V <- sapply(control, `[[`, "se")
  if (!all(S > 0 & S < 1 & V > 0)) return(NULL)
  placebo <- pool(log(-log(S)), V / (S * abs(log(S))), long)
  back <- function(v) 100 * (1 - exp(-exp(v)))
  gap <- sapply(control, `[[`, "surv") - sapply(active, `[[`, "surv")          # drug survival minus placebo survival = events prevented
  gap <- -gap
  gap_se <- sqrt(V^2 + sapply(active, `[[`, "se")^2)
  diff <- pool(100 * gap, 100 * gap_se, long)          # percentage points of events prevented, within trial
  list(month = m, placebo_pct = back(placebo$estimate), placebo_lo = back(placebo$lo), placebo_hi = back(placebo$hi),
       prevented_pct = diff$estimate, prevented_lo = diff$lo, prevented_hi = diff$hi, drug_pct = back(placebo$estimate) - diff$estimate)
})
curve <- Filter(Negate(is.null), curve)
out <- list(note = "Pseudo-patients rebuilt from published figures; not individual patient data. Added after the results were known.",
            trials = lapply(each, identity), furthest = furthest, overall = overall, periods = periods, steady_over_time = steady,
            curve = list(trials = as.list(long), months = curve),
            versions = list(R = R.version.string, survival = as.character(packageVersion("survival")), metafor = as.character(packageVersion("metafor"))))
write(toJSON(out, auto_unbox = TRUE, digits = 10, pretty = TRUE), "data/km_ipd_pool.json")
a <- overall$all
cat(sprintf("one stage  HR %.4f (%.4f-%.4f), %d patients, %d events, PH p %.3f\n", a$one_stage$hr, a$one_stage$lo, a$one_stage$hi, a$one_stage$patients, a$one_stage$events, a$one_stage$ph_p))
cat(sprintf("two stage  HR %.4f (%.4f-%.4f)\npublished  HR %.4f (%.4f-%.4f), same %d trials\n", a$two_stage$hr, a$two_stage$lo, a$two_stage$hi, a$published$hr, a$published$lo, a$published$hi, a$published$k))
for (p in periods) cat(sprintf("  months %-9s k=%d events %5d  two stage %.3f (%.3f-%.3f)  one stage %.3f\n", p$months, p$k, p$events, p$two_stage$hr, p$two_stage$lo, p$two_stage$hi, p$one_stage$hr))
cat(sprintf("same effect in every period: chi-square %.2f on %d df, p %.3f; furthest trial %s\n", steady$chisq, steady$df, steady$p, furthest))
