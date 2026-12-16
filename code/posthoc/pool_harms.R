# Pools harms (REML; HK and normal CIs): serious adverse events (all 10 trials) and nausea/vomiting/diarrhoea where listed (k>=3). Writes data/harms_pool.json
suppressMessages({library(metafor); library(jsonlite)})
ctl <- list(tol=1e-12, threshold=1e-12, maxiter=1000)
pl <- function(yi, sei) { w <- 1/sei^2; Q <- sum(w*(yi-sum(w*yi)/sum(w))^2); k <- length(yi)
  z <- rma(yi, sei=sei, method="REML", test="z", control=ctl); h <- rma(yi, sei=sei, method="REML", test="knha", control=ctl)
  qf <- sum((1/(sei^2 + h$tau2)) * (yi - as.numeric(h$b))^2) / (length(yi) - 1)
  if (qf < 1) h <- rma(yi, sei = sei, method = "REML", test = "t", control = ctl)   # variance factor held at 1 or above
  list(k=k, Q=Q, I2_Q=max(0,(Q-(k-1))/Q)*100, tau2=z$tau2, z=list(rr=exp(as.numeric(z$b)), lo=exp(z$ci.lb), hi=exp(z$ci.ub)), knha=list(rr=exp(as.numeric(h$b)), lo=exp(h$ci.lb), hi=exp(h$ci.ub))) }
s <- read.csv("data/harms_sae.csv", stringsAsFactors=FALSE); out <- list(sae=c(list(trials=s$trial), pl(s$log_rr, s$se_log_rr)))
g <- read.csv("data/harms_gi.csv", stringsAsFactors=FALSE); out$gi <- list()
for (t in unique(sub("[ ,].*$", "", tolower(g$term)))) { r <- g[grepl(paste0("^", t), tolower(g$term)), ]; if (nrow(r) >= 3) {
  yi <- log((r$active_events/r$active_n)/(r$placebo_events/r$placebo_n)); vi <- 1/r$active_events - 1/r$active_n + 1/r$placebo_events - 1/r$placebo_n
  out$gi[[t]] <- c(list(trials=r$trial), pl(yi, sqrt(vi))) } }
write(toJSON(out, auto_unbox=TRUE, digits=NA, pretty=TRUE), "data/harms_pool.json")
o <- out$sae; cat(sprintf("SAE k=%d RR %.3f (HK %.3f-%.3f; z %.3f-%.3f) I2=%.0f%%\n", o$k, o$knha$rr, o$knha$lo, o$knha$hi, o$z$lo, o$z$hi, o$I2_Q))
for (n in names(out$gi)) { o <- out$gi[[n]]; cat(sprintf("%-10s k=%d RR %.2f (HK %.2f-%.2f; z %.2f-%.2f) I2=%.0f%%\n", n, o$k, o$knha$rr, o$knha$lo, o$knha$hi, o$z$lo, o$z$hi, o$I2_Q)) }
