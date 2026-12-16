# Within-trial subgroup comparisons: ratio of hazard ratios per trial, pooled (REML). Post hoc. -> data/subgroup_pool.json
# Headline intervals: Hartung-Knapp with the variance factor floored at 1.
suppressMessages({library(metafor); library(jsonlite)})
d <- read.csv("data/subgroups.csv", stringsAsFactors=FALSE)
ctl <- list(tol=1e-12, threshold=1e-12, maxiter=1000)
pool <- function(y, s) {
  m <- rma(y, sei=s, method="REML", test="z", control=ctl)
  q <- sum((y - as.numeric(m$b))^2 / (s^2 + m$tau2)) / (length(y) - 1)
  half <- qt(0.975, length(y) - 1) * m$se * sqrt(max(1, q))
  list(est=exp(as.numeric(m$b)), lo=exp(as.numeric(m$b) - half), hi=exp(as.numeric(m$b) + half), z_lo=exp(m$ci.lb), z_hi=exp(m$ci.ub),
       p=2 * pt(-abs(as.numeric(m$b)) / (m$se * sqrt(max(1, q))), length(y) - 1), p_z=m$pval, I2=m$I2, k=length(y))
}
d$y <- log(d$hr); d$s <- (log(d$hi) - log(d$lo)) / (2 * qnorm(0.975))
dims <- unique(d$dimension)
res <- lapply(dims, function(v) {
  s <- d[d$dimension == v, ]; trials <- unique(s$trial)
  first <- s$group[1]; second <- s$group[2]
  per <- do.call(rbind, lapply(trials, function(t) { a <- s[s$trial == t & s$group == first, ]; b <- s[s$trial == t & s$group == second, ]
    stopifnot(nrow(a) == 1, nrow(b) == 1); data.frame(trial=t, y=a$y - b$y, s=sqrt(a$s^2 + b$s^2)) }))
  groups <- lapply(c(first, second), function(g) { x <- s[s$group == g, ]; c(list(group=g), pool(x$y, x$s)) })
  list(dimension=v, trials=I(trials), groups=groups, ratio=pool(per$y, per$s),
       per_trial=lapply(seq_len(nrow(per)), function(i) list(trial=per$trial[i], ratio=exp(per$y[i]), lo=exp(per$y[i] - 1.959964 * per$s[i]), hi=exp(per$y[i] + 1.959964 * per$s[i]))))
})
write(toJSON(list(status="post hoc, exploratory", n_dimensions=length(dims), dimensions=res, metafor_version=as.character(packageVersion("metafor"))), auto_unbox=TRUE, digits=NA, pretty=TRUE), "data/subgroup_pool.json")
for (r in res) cat(sprintf("%-6s k=%d | %s %.2f (%.2f-%.2f) | %s %.2f (%.2f-%.2f) | ratio %.2f floored %.2f-%.2f p=%.2f; normal %.2f-%.2f p=%.3f I2=%.0f\n", r$dimension, r$ratio$k,
  r$groups[[1]]$group, r$groups[[1]]$est, r$groups[[1]]$lo, r$groups[[1]]$hi, r$groups[[2]]$group, r$groups[[2]]$est, r$groups[[2]]$lo, r$groups[[2]]$hi,
  r$ratio$est, r$ratio$lo, r$ratio$hi, r$ratio$p, r$ratio$z_lo, r$ratio$z_hi, r$ratio$p_z, r$ratio$I2))
