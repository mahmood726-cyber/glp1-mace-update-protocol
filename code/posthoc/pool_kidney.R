# Pools data/kidney_outcomes.csv within each definition family (REML; Hartung-Knapp and normal intervals) -> data/kidney_pool.json. Post hoc.
suppressMessages({library(metafor); library(jsonlite)})
d <- read.csv("data/kidney_outcomes.csv", stringsAsFactors=FALSE)
ctl <- list(tol=1e-12, threshold=1e-12, maxiter=1000)
one <- function(s) {
  yi <- log(s$hr); sei <- (log(s$hi) - log(s$lo)) / (2 * qnorm(0.975))
  z <- rma(yi, sei=sei, method="REML", test="z", control=ctl); k <- rma(yi, sei=sei, method="REML", test="knha", control=ctl)
  trials <- unlist(strsplit(s$trials, ";"))
  q <- sum((yi - as.numeric(k$b))^2 / (sei^2 + k$tau2)) / (nrow(s) - 1)
  # HEADLINE for these small pools: Hartung-Knapp with the variance factor floored at 1, so it is never narrower than the model-based standard error
  half <- qt(0.975, nrow(s) - 1) * z$se * sqrt(max(1, q))
  list(units=nrow(s), n_trials=length(trials), trials=I(trials), I2=z$I2, tau2=z$tau2, q=q, hk_narrower=q < 1,
       floored=list(hr=exp(as.numeric(z$b)), lo=exp(as.numeric(z$b) - half), hi=exp(as.numeric(z$b) + half)),
       z=list(hr=exp(as.numeric(z$b)), lo=exp(z$ci.lb), hi=exp(z$ci.ub)), knha=list(hr=exp(as.numeric(k$b)), lo=exp(k$ci.lb), hi=exp(k$ci.ub)))
}
labels <- c(macro="New macroalbuminuria", broad="Kidney composite including new macroalbuminuria",
            "function"="Loss of kidney function or kidney failure (no albuminuria)", krt="Kidney replacement therapy")
res <- lapply(names(labels), function(f) {
  main <- d[d$family == f & d$tier == "main", ]; sens <- d[d$family == f, ]
  stopifnot(nrow(main) >= 3, !any(duplicated(unlist(strsplit(sens$trials, ";")))))
  list(family=f, label=labels[[f]], main=one(main), sensitivity=if (nrow(sens) > nrow(main)) one(sens) else NULL)
})
write(toJSON(list(status="post hoc, exploratory", families=res, metafor_version=as.character(packageVersion("metafor"))), auto_unbox=TRUE, digits=NA, pretty=TRUE, null="null"), "data/kidney_pool.json")
for (r in res) for (nm in c("main", "sensitivity")) { x <- r[[nm]]; if (!is.null(x)) cat(sprintf("%-9s %-11s trials=%d HR %.3f floored %.3f-%.3f raw-HK %.3f-%.3f normal %.3f-%.3f I2=%.0f\n", r$family, nm, x$n_trials, x$floored$hr, x$floored$lo, x$floored$hi, x$knha$lo, x$knha$hi, x$z$lo, x$z$hi, x$I2)) }
