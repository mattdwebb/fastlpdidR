library(fastlpdidR)
eq <- function(x,y) stopifnot(isTRUE(all.equal(x,y,tolerance=2e-10,check.attributes=FALSE)))
d <- expand.grid(state=1:8,time=1:8,person=1:6)
d$g <- c(4,6,0,0,0,0,0,0)[d$state]
d$x <- sin(d$person*.71+d$time*.31+d$state*.19)
d$y <- .2*d$state+.1*d$time+.3*d$x+sin(d$person*.17+d$state*d$time*.23)
d$id <- paste(d$state,d$person,sep="_")

for(weighting in c("reweighted","variance"))for(data in list(d,d[!(d$state==3 & d$time==2 & d$person==1),])) {
  args <- list(data=data,y="y",time="time",unit="id",cluster="state",gvar="g",covariates="x",event_window=c(0,2),data_mode="panel",weighting=weighting)
  p <- do.call(prepare_lpdid,args)
  ids <- sort(unique(p$data$.c));a0 <- p$data$.g[match(ids,p$data$.c)]
  for(a in list(a0,rev(a0)))for(omit in c(NA,ids)) {
    dd <- data;dd$g <- a[match(dd$state,ids)];dd$g[is.infinite(dd$g)] <- 0
    if(!is.na(omit))dd <- dd[dd$state!=omit,]
    args$data <- dd;args$inference <- "native"
    raw <- tryCatch(do.call(fit,args),error=function(e)e)
    got <- tryCatch(evaluate_lpdid(p,a,if(is.na(omit))NULL else omit),error=function(e)e)
    if(inherits(raw,"error"))stopifnot(inherits(got,"error")) else {
      eq(raw,got)
      point <- evaluate_lpdid(p,a,if(is.na(omit))NULL else omit,native=FALSE,horizons=FALSE)
      eq(point$estimate,got$estimate);stopifnot(is.na(point$native_se),is.null(point$horizons))
    }
  }
}
cat("PASS LP-DiD cached horizons, every deletion, missing unit-period and both weights\n")

# New private lookup indices must not overwrite arbitrary user column names.
named <- d;named$.row <- named$y;named$.lpdid_row <- named$x
reference <- fit(d,"y","time",unit="id",cluster="state",gvar="g",covariates="x",event_window=c(0,2))
renamed <- fit(named,".row","time",unit="id",cluster="state",gvar="g",covariates=".lpdid_row",event_window=c(0,2))
eq(reference$estimate,renamed$estimate);eq(reference$native_se,renamed$native_se)
cat("PASS collision-free private panel lookup field\n")
