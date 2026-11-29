#!/usr/bin/env Rscript
# Single-day intervention; other exposures and total ICU admissions held fixed.
# Average across May-September index dates with complete calendar lag windows.
suppressPackageStartupMessages({library(dlnm); library(splines)})
out <- 'output/final/excess_heat_admissions'
dir.create(out, recursive=TRUE, showWarnings=FALSE)
files <- Sys.glob('output/final/federated_exports/*_ohca_icu_admission_rate_daily_timeseries.csv')
results <- list()
for (p in files) {
  d <- read.csv(p)
  site <- unique(d$site_name)
  d <- d[is.finite(d$tmax_mean_c) & is.finite(d$rmax_mean_pct) & is.finite(d$n_icu_admissions) & d$n_icu_admissions>0, ]
  d$date <- as.Date(d$admission_date)
  stopifnot(!is.unsorted(d$date), !anyDuplicated(d$date))
  d$time_index <- seq_len(nrow(d))
  d$dow <- factor(d$dow)
  td <- length(unique(d$year))*4
  cb <- crossbasis(d$tmax_mean_c, lag=5, argvar=list(fun='ns',df=4), arglag=list(fun='ns',df=3))
  fit <- glm(ohca_admissions ~ cb + offset(log(n_icu_admissions)) + ns(time_index,df=td) + dow + factor(year) + ns(rmax_mean_pct,df=3), data=d, family=quasipoisson())
  stopifnot(fit$converged, all(is.finite(coef(fit))))
  ref <- median(d$tmax_mean_c)
  saved <- read.csv(sub('daily_timeseries','dlnm_site_estimates',p))
  saved <- subset(saved, stratum=='Overall' & model=='rate_median_humidity_adjusted' & reference_type=='median')
  stopifnot(nrow(saved)==1)
  pred <- crosspred(cb,fit,cen=ref,at=saved$hot_temp_c)
  validation_error <- abs(as.numeric(pred$allRRfit)-saved$cumulative_rate_ratio)
  if (validation_error>1e-5) stop(paste('Export reproduction failed',site,validation_error))
  # Each hypothetical index day contributes six outcome days. Require continuous
  # dates from index-5 through index+5, including the exposure histories.
  idx <- which(d$month %in% 5:9 & seq_len(nrow(d))>10 & seq_len(nrow(d))<=nrow(d)-5)
  idx <- idx[vapply(idx,function(i) all(diff(d$date[(i-5):(i+5)])==1),logical(1))]
  target <- as.vector(outer(idx,0:5,'+'))
  lag <- rep(0:5,each=length(idx))
  hist <- sapply(0:5,function(l) d$tmax_mean_c[target-l])
  X <- model.matrix(fit)
  # glm omits initial lag rows; identify model rows by original row names.
  X <- X[match(as.character(target),rownames(X)),,drop=FALSE]
  cbcols <- grep('^cb',colnames(X))
  stopifnot(length(cbcols)==ncol(cb),!anyNA(X))
  for (contrast in c('site_p99','fixed_98F')) {
    hot <- if (contrast=='site_p99') as.numeric(quantile(d$tmax_mean_c,.99)) else 36.5
    # Avoid extrapolation for the common-temperature supplementary scenario.
    if (hot>max(d$tmax_mean_c)) next
    h0 <- h1 <- hist
    pos <- cbind(seq_len(nrow(hist)),lag+1)
    h0[pos] <- ref
    h1[pos] <- hot
    X0 <- X1 <- X
    X0[,cbcols] <- crossbasis(h0,lag=5,argvar=attr(cb,'argvar'),arglag=attr(cb,'arglag'))
    X1[,cbcols] <- crossbasis(h1,lag=5,argvar=attr(cb,'argvar'),arglag=attr(cb,'arglag'))
    # Independently verify history-matrix predictions against replacement in
    # the full temperature series for one index day at all six lags.
    check_temp <- d$tmax_mean_c
    check_temp[idx[1]] <- hot
    check_cb <- crossbasis(check_temp,lag=5,argvar=attr(cb,'argvar'),arglag=attr(cb,'arglag'))
    check_rows <- seq(1,nrow(hist),by=length(idx))
    stopifnot(max(abs(X1[check_rows,cbcols]-check_cb[idx[1]+0:5,]))<1e-10)
    mu0 <- exp(drop(X0 %*% coef(fit))+log(d$n_icu_admissions[target]))
    mu1 <- exp(drop(X1 %*% coef(fit))+log(d$n_icu_admissions[target]))
    excess <- sum(mu1-mu0)/length(idx)
    grad <- colSums(X1*mu1-X0*mu0)/length(idx)
    se <- sqrt(drop(t(grad)%*%vcov(fit)%*%grad))
    results[[length(results)+1]] <- data.frame(site,contrast,n_days=nrow(d),n_ohca=sum(d$ohca_admissions),index_days=length(idx),reference_c=ref,hot_c=hot,baseline_six_day_admissions=sum(mu0)/length(idx),excess,se,lower=excess-1.96*se,upper=excess+1.96*se,validation_error)
  }
  cat(site,'validated; estimated\n')
}
r <- do.call(rbind,results)
write.csv(r,file.path(out,'site_excess_admissions.csv'),row.names=FALSE)
network <- do.call(rbind,lapply(split(r,r$contrast),function(z) {
  e <- sum(z$excess); se <- sqrt(sum(z$se^2))
  data.frame(contrast=z$contrast[1],n_sites=nrow(z),excess=e,se,lower=e-1.96*se,upper=e+1.96*se)
}))
write.csv(network,file.path(out,'network_excess_admissions.csv'),row.names=FALSE)
print(r)
print(network)
