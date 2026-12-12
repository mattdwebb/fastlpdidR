fit <- function(data,y,time,unit=NULL,gvar=NULL,treatment=NULL,cluster=NULL,
                covariates=NULL,event_window=NULL,data_mode="auto",weighting="reweighted",
                covariate_lag=1L,inference="native",assignments=NULL,reps=99L,seed=0L,null=0,...) {
  .lpdid_fit_impl(data,y,time,unit,gvar,treatment,cluster,covariates,event_window,
    data_mode,weighting,covariate_lag,inference,assignments,reps,seed,null,...)
}

prepare_lpdid <- function(data,y,time,unit=NULL,gvar=NULL,treatment=NULL,cluster=NULL,
                          covariates=NULL,event_window=NULL,data_mode="auto",
                          weighting="reweighted",covariate_lag=1L) {
  .lpdid_fit_impl(data,y,time,unit,gvar,treatment,cluster,covariates,event_window,
    data_mode,weighting,covariate_lag,.prepare_only=TRUE)
}

evaluate_lpdid <- function(prepared,assignment=NULL,omit=NULL,native=TRUE,horizons=TRUE) {
  if(!inherits(prepared,"prepared_lpdid"))stop("INVALID_INPUT: prepared LP-DiD input required")
  f <- prepared$data;ids <- sort(unique(f$.c))
  if(!is.null(assignment)) {
    if(any(vapply(split(f$.g,f$.c),function(v)length(unique(v))!=1L,logical(1))))
      stop("UNSUPPORTED: one cohort per assignment cluster required")
    a <- as.numeric(assignment);a[is.na(a)|a==0] <- Inf
    original <- f$.g[match(ids,f$.c)]
    if(length(a)!=length(ids) || !identical(sort(a),sort(original)))stop("INVALID_INPUT: assignment cohort counts changed")
    f$.g <- a[match(f$.c,ids)];f$.d <- as.numeric(f$.t>=f$.g)
  }
  if(!is.null(omit)) {
    if(any(!as.character(omit) %in% as.character(ids)))stop("INVALID_INPUT: unknown omitted cluster")
    f <- f[!as.character(f$.c) %in% as.character(omit),,drop=FALSE]
  }
  out <- prepared$point(f,native)
  out$status <- "PASS";out$estimator <- "lpdid";out$data_mode <- "panel"
  out$weighting <- prepared$weighting;out$event_window <- prepared$event_window
  out$pooled_horizons <- prepared$pooled_horizons
  out$target_label <- sprintf("%s pooled LP-DiD ATT [%s,%s]",prepared$weighting,
    min(prepared$pooled_horizons),max(prepared$pooled_horizons))
  out$covariates_used <- prepared$covariates;out$covariate_timing <- paste0("t-",prepared$covariate_lag)
  if(horizons)out$horizons <- lapply(seq(prepared$event_window[1],prepared$event_window[2]),function(h) {
    result <- if(h==-1)list(estimate=0,native_se=NA,status="REFERENCE") else
      tryCatch(c(prepared$regress(f,h,native),list(status="PASS")),error=function(e)
        list(estimate=NA,status="IDENTIFICATION_FAILURE",error=conditionMessage(e)))
    c(list(horizon=h),result)
  })
  out$inference <- list()
  out
}
