# Deeper analyses of the 10-trial MACE pool -> data/deep_analysis.json.
# ALL ARE POST HOC AND EXPLORATORY (chosen after the main result was known). Run from the project root.
suppressMessages({library(metafor); library(jsonlite)})
set.seed(20261126)
d <- read.csv("data/k11_inputs.csv", stringsAsFactors=FALSE)
source("scripts/precise.R"); d <- precise(d)
cnt <- read.csv("data/trial_counts.csv", stringsAsFactors=FALSE)
ch <- read.csv("data/trial_characteristics.csv", stringsAsFactors=FALSE)
ch$trial[ch$trial == "FLOW"] <- "FLOW-MACE"
d <- merge(merge(d[, c("trial","hr","lo","hi","ci_level")], cnt, by="trial", sort=FALSE), ch[, c("trial","formulation","backbone","primary_completion_year")], by="trial", sort=FALSE)
stopifnot(nrow(d) == 10, !any(is.na(d$formulation)), !any(is.na(d$median_followup_years)))
d <- d[order(d$primary_completion_year, d$trial), ]
d$yi <- log(d$hr); d$sei <- (log(d$hi) - log(d$lo)) / (2 * qnorm(1 - (1 - d$ci_level) / 2))
ctl <- list(tol=1e-12, threshold=1e-12, maxiter=1000)
fit <- function(y, s, method="REML", test="knha", ...) rma(y, sei=s, method=method, test=test, control=ctl, ...)
est <- function(m, tr=exp) list(est=tr(as.numeric(m$b[1])), lo=tr(m$ci.lb[1]), hi=tr(m$ci.ub[1]))
out <- list(status="post hoc, exploratory", metafor_version=as.character(packageVersion("metafor")))

# 1. Does the answer depend on the statistical method?
grid <- list()
for (mm in c("FE","DL","PM","REML","ML","SJ")) for (tt in c("z","knha")) {
  if (mm == "FE" && tt == "knha") next
  m <- rma(d$yi, sei=d$sei, method=mm, test=tt, control=if (mm %in% c("REML","ML","PM")) ctl else list())
  grid[[length(grid)+1]] <- c(list(method=mm, interval=tt, tau2=if (mm == "FE") 0 else m$tau2), est(m))
}
out$estimators <- grid

# 2. Other effect measures from event counts (a check on the hazard-ratio scale)
measures <- list()
for (ms in c("RR","OR","RD")) {
  e <- escalc(measure=ms, ai=drug_events, n1i=drug_n, ci=placebo_events, n2i=placebo_n, data=d)
  m <- rma(yi, vi, data=e, method="REML", test="knha", control=ctl)
  tr <- if (ms == "RD") function(x) 1000 * x else exp
  measures[[length(measures)+1]] <- c(list(measure=ms, I2=m$I2, tau2=m$tau2), est(m, tr))
}
out$measures <- measures
base <- d$placebo_events / d$placebo_n
out$baseline_risk <- list(min=min(base), max=max(base), sd=sd(base), sd_logit=sd(qlogis(base)), note="placebo-arm risk over each trial's own follow-up")

# 3. Subgroups (between-group test from a mixed-effects model with a common tau2)
sub <- list()
for (v in c("formulation","backbone")) {
  g <- factor(d[[v]])
  mix <- rma(d$yi, sei=d$sei, mods=~g, method="REML", test="knha", control=ctl)
  levs <- lapply(levels(g), function(l) {
    s <- d[g == l, ]
    m <- if (nrow(s) > 1) rma(s$yi, sei=s$sei, method="REML", test="z", control=ctl) else NULL
    r <- if (is.null(m)) list(est=s$hr, lo=s$lo, hi=s$hi) else est(m)
    c(list(level=l, k=nrow(s), trials=I(s$trial)), r)
  })
  sub[[length(sub)+1]] <- list(variable=v, p_between=mix$QMp, df=mix$QMdf, groups=levs)
}
out$subgroups <- sub

# 4. Meta-regression (k = 10: low power; permutation p-values)
reg <- list()
for (v in c("median_followup_years","primary_completion_year")) {
  x <- d[[v]]
  m <- rma(d$yi, sei=d$sei, mods=~x, method="REML", test="knha", control=ctl)
  p <- permutest(m, iter=20000, progbar=FALSE)
  reg[[length(reg)+1]] <- list(moderator=v, slope=as.numeric(m$b[2]), lo=m$ci.lb[2], hi=m$ci.ub[2], p=m$pval[2], p_permutation=p$pval[2], r2=if (is.null(m$R2)) NA else m$R2)
}
out$metaregression <- reg

# 5. Influence of each trial
m <- fit(d$yi, d$sei)
inf <- influence(m)
out$influence <- lapply(seq_len(nrow(d)), function(i) list(trial=d$trial[i], rstudent=inf$inf$rstudent[i], cooks=inf$inf$cook.d[i],
  weight=inf$inf$weight[i], flagged=isTRUE(inf$is.infl[i])))

# 6. Cumulative evidence and trial sequential analysis (information = 1/SE^2; O'Brien-Fleming boundary approximated as z/sqrt(t))
re <- fit(d$yi, d$sei, test="z"); fe <- rma(d$yi, sei=d$sei, method="FE")
diversity <- max(0, (re$se^2 - fe$se^2) / re$se^2)
cum <- lapply(seq_len(nrow(d)), function(i) {
  s <- d[seq_len(i), ]
  m <- if (i == 1) rma(s$yi, sei=s$sei, method="FE") else rma(s$yi, sei=s$sei, method="REML", test="z", control=ctl)
  list(trial=s$trial[i], year=s$primary_completion_year[i], k=i, hr=exp(as.numeric(m$b)), lo=exp(m$ci.lb), hi=exp(m$ci.ub), z=as.numeric(m$zval), information=1 / m$se^2)
})
required <- lapply(c(0.10, 0.15, 0.20), function(rrr) {
  ris <- (qnorm(0.975) + qnorm(0.90))^2 / log(1 - rrr)^2 / (1 - diversity)
  info <- sapply(cum, function(x) x$information); z <- sapply(cum, function(x) abs(x$z))
  frac <- pmin(info / ris, 1); bound <- qnorm(0.975) / sqrt(frac)
  crossed <- which(z >= bound)
  list(rrr=rrr, required_information=ris, fraction_reached=max(info) / ris, final_boundary=bound[length(bound)], final_z=z[length(z)],
       first_crossed_k=if (length(crossed)) crossed[1] else NA, first_crossed_trial=if (length(crossed)) cum[[crossed[1]]]$trial else NA,
       holds_at_end=z[length(z)] >= bound[length(bound)])
})
out$tsa <- list(diversity=diversity, power=0.90, alpha=0.05, boundary="O'Brien-Fleming approximation z_0.975 / sqrt(information fraction)", cumulative=cum, required=required)

# 7. Broader-definition SENSITIVITY pools: each trial gives its strictest available definition first. Definitions are MIXED; not for conclusions.
sec <- read.csv("data/secondary_extracted.csv", stringsAsFactors=FALSE)
all10 <- c("ELIXA","LEADER","SUSTAIN-6","EXSCEL","HARMONY","REWIND","PIONEER-6","AMPLITUDE-O","SOUL","FLOW")
recipes <- list(list(id="hf_mixed", label="Heart failure, any reported definition", keys=c("hf_hosp","hf_hosp_broad")),
  list(id="mi_mixed", label="Heart attack, non-fatal or any", keys=c("mi_nonfatal","mi_any")),
  list(id="stroke_mixed", label="Stroke, non-fatal or any", keys=c("stroke_nonfatal","stroke_any")),
  list(id="kidney_mixed", label="Kidney composite, each trial's own definition", keys=c("kidney_composite")))
out$mixed <- lapply(recipes, function(r) {
  pick <- do.call(rbind, lapply(all10, function(t) { if (r$id == "kidney_mixed" && t == "SOUL") return(NULL)   # its kidney outcome includes cardiovascular death
    for (k in r$keys) { s <- sec[sec$trial == t & sec$outcome_key == k, ]; if (nrow(s) == 1) return(s) }; NULL }))
  se <- (log(pick$hi) - log(pick$lo)) / (2 * qnorm(1 - (1 - pick$ci_pct / 100) / 2))
  m <- fit(log(pick$hr), se)
  c(list(id=r$id, label=r$label, k=nrow(pick), missing=I(setdiff(all10, pick$trial)), I2=m$I2,
         definitions=lapply(seq_len(nrow(pick)), function(i) list(trial=pick$trial[i], key=pick$outcome_key[i], definition=pick$definition[i]))), est(m))
})
for (x in out$mixed) cat(sprintf("%-14s k=%d HR %.3f (%.3f-%.3f) I2=%.0f missing: %s\n", x$id, x$k, x$est, x$lo, x$hi, x$I2, paste(x$missing, collapse=", ")))

write(toJSON(out, auto_unbox=TRUE, digits=NA, pretty=TRUE, na="null"), "data/deep_analysis.json")
for (g in out$estimators) cat(sprintf("%-4s %-4s HR %.3f (%.3f-%.3f)\n", g$method, g$interval, g$est, g$lo, g$hi))
for (g in out$measures) cat(sprintf("%s %.3f (%.3f to %.3f) I2=%.1f\n", g$measure, g$est, g$lo, g$hi, g$I2))
cat(sprintf("baseline risk %.3f-%.3f sd %.3f (logit sd %.3f)\n", min(base), max(base), sd(base), sd(qlogis(base))))
for (s in out$subgroups) { cat(sprintf("%s p=%.3f:", s$variable, s$p_between)); for (g in s$groups) cat(sprintf(" [%s k=%d %.2f (%.2f-%.2f)]", g$level, g$k, g$est, g$lo, g$hi)); cat("\n") }
for (r in out$metaregression) cat(sprintf("%s slope %.4f p=%.3f perm=%.3f\n", r$moderator, r$slope, r$p, r$p_permutation))
for (x in out$influence) if (x$flagged || abs(x$rstudent) > 1.96) cat("influential:", x$trial, x$rstudent, x$cooks, "\n")
cat(sprintf("diversity %.3f\n", diversity)); for (r in required) cat(sprintf("RRR %.0f%%: info fraction %.2f, first crossed k=%s (%s), holds at end %s\n", 100*r$rrr, r$fraction_reached, r$first_crossed_k, r$first_crossed_trial, r$holds_at_end))
