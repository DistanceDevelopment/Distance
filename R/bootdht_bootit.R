# function to do a single bootstrap iteration
bootit <- function(bootdat, models, our_resamples, summary_fun,
                   convert_units, pb, multipliers_fun, sample_label,
                   select_adjustments, ...){

  # get resampled data
  bootdat <- bootdht_resample_data(bootdat, our_resamples)

  aics <- rep(NA, length(models))
  for(i in seq_along(models)){
    model <- models[[i]]

    # setup the call to ds
    df_call <- model$call

    # don't calculate standard errors
    df_call$dht_se <- FALSE

    # if we want the number of adjustments to be selected each iteration...
    if(select_adjustments){
      df_call$order <- NULL
    }
    # insert the new data into the model
    df_call$data <- bootdat
    if(!is.null(convert_units)){
      df_call$convert_units <- convert_units
    }

    # fit that and update what's in models
    models[[i]] <- try(suppressMessages(eval(df_call)),
                       silent=TRUE)

    if(inherits(models[[i]], "try-error") ||
       is.null(models[[i]]$dht)){
      # if the model failed, return NA
      aics[i] <- NA
    }else{
      # if that wasn't bad, grab the AIC
      aics[i] <- AIC(models[[i]])$AIC

      # apply multipliers
      rates <- unique(bootdat[, c("Region.Label", "rate")])
      # if there's only one stratum, it's always named Total
      if(nrow(rates)==1) rates$Region.Label <- "Total"
      # take the product of all the functional multipliers and the
      # non-functional ones too
      rates$rate <- rates$rate *
                      prod(unlist(lapply(multipliers_fun, function(f) f())))

      # Apply rates in the order of the estimates, even when strata sort
      # after the Total row.
      for(group in intersect(c("individuals", "clusters"), names(models[[i]]$dht))){
        ests <- models[[i]]$dht[[group]]
        for(est_type in intersect(c("N", "D"), names(ests))){
          est <- ests[[est_type]]
          rate <- rates$rate[match(est$Label, rates$Region.Label)]
          if(nrow(est)==1){
            est$Estimate <- est$Estimate/rate
          }else{
            strata <- seq_len(nrow(est)-1)
            scaled <- est$Estimate[strata]/rate[strata]
            # Abundances add, but densities must be weighted by stratum area.
            # mrds uses the covered areas for density-only surveys.
            if(est_type=="D"){
              index <- match(est$Label[strata], ests$summary$Region)
              total <- stats::weighted.mean(scaled, ests$summary$Area[index])
            }else{
              total <- sum(scaled)
            }
            est$Estimate <- c(scaled, total)
          }
          models[[i]]$dht[[group]][[est_type]] <- est
        }
      }
    }
  }

  # update progress bar
  pb$increment(pb$pb)

  if(all(is.na(aics))){
    # if no models fitted, return NA
    ret <- NA
    class(ret) <- "bootstrap_failure"
    return(ret)
  }else{
    fit <- models[[which.min(aics)]]
    # handle errors
    if(inherits(fit, "try-error") ||
       any(is.na(fit$ddf$hessian))){
      ret <- NA
      class(ret) <- "bootstrap_failure"
      return(ret)
    }else{
      return(summary_fun(fit$dht, fit$ddf))
    }
  }
}

