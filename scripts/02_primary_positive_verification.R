
# ---- Common ----
# Run from project root. Keep R package patch-level build messages separate from data warnings.
attach_package <- function(pkg) {
  withCallingHandlers(suppressPackageStartupMessages(library(pkg,character.only=TRUE)),
    warning=function(w) if (grepl("was built under R version",conditionMessage(w),fixed=TRUE))
      invokeRestart("muffleWarning"))
}
# Fix the reduction order for mixed-model optimization and all tabulations.
Sys.setenv(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
attach_package("data.table")
setDTthreads(1L)
options(warn=2,stringsAsFactors=FALSE,scipen=999)
invisible(Sys.setlocale("LC_COLLATE","C"))
for (folder in c("results","data_clean","internal_audit")) if (!dir.exists(folder)) dir.create(folder)
bound <- function(x,lo,hi) replace(x,!is.finite(x) | x<lo | x>hi,NA_real_)
core <- c("age","sex_cat","bmi","smoke_cat","educ_cat","htn_num","dm_num","pa_cat")
cat_names <- c("pef_cat4","pef_lt80","sex_cat","smoke_cat","educ_cat","pa_cat","htn_cat","dm_cat","pef_traj4")
cc <- function(d,cols=core) d[complete.cases(d[,..cols])]
clean_path <- function(name) file.path("data_clean",paste0(name,".csv"))
read_clean <- function(name) fread(clean_path(name),colClasses=list(character="id"),na.strings=c("","NA"))
outputs <- c(inc="pooled_incident_cvd_5cohorts",mort="nhanes_prospective_mortality",
             lm="pooled_2wave_landmark_4cohorts",panel="discontinuous_cvd_panel_4cohorts",
             cal="spirometry_calibration_5cohorts")
write_result <- function(x,name) fwrite(x,file.path("results",paste0(name,".csv")),na="")
input_manifest <- function() {
  paths <- sort(c(if(file.exists(".gitignore")) ".gitignore",list.files(c("data_raw","website_originals"),recursive=TRUE,
                                           full.names=TRUE,all.files=TRUE,no..=TRUE)))
  data.table(path=paths,bytes=as.numeric(file.size(paths)),md5=unname(tools::md5sum(paths)))
}
assert_anchor <- function(d) {
  cats <- intersect(cat_names,names(d))
  stopifnot(nrow(d)>0L,nrow(cc(d[1]))==1L,all(!is.na(d$id)),!any(grepl("\\.0+$",d$id)))
  for (k in cats) {
    obs <- unique(d[[k]][!is.na(d[[k]])])
    if (!isTRUE(startsWith(d[[k]][1],"0_")) || !identical(obs,sort(obs)))
      stop("Reference/level order failed for ",k)
  }
  stopifnot(identical(unique(d$cohort),sort(unique(d$cohort))))
  invisible(TRUE)
}
# Unlock one or more new levels per iteration using only real, complete records.
# Simple lexicographic sorting is insufficient for cross-classified factors.
anchor_sort <- function(d) {
  x <- copy(d)
  setorderv(x,intersect(c("cohort","id","wave"),names(x)))
  cols <- intersect(cat_names,names(x))
  ok <- which(complete.cases(x[,..core]))
  mat <- do.call(cbind,lapply(x[,..cols],function(v) match(v[ok],sort(unique(v)))))
  top <- vapply(mat |> as.data.frame(),max,integer(1),na.rm=TRUE)
  seen <- integer(ncol(mat)); leading <- integer()
  while (any(seen<top)) {
    allowed <- rep(TRUE,nrow(mat)); score <- integer(nrow(mat))
    for (j in seq_along(seen)) {
      allowed <- allowed & !is.na(mat[,j]) & mat[,j]<=seen[j]+1L
      score <- score + as.integer(mat[,j]>seen[j])
    }
    score[!allowed] <- 0L
    i <- which.max(score)
    if (!length(i) || score[i]==0) stop("No feasible complete-case anchor sequence")
    leading <- c(leading,ok[i])
    seen <- pmax(seen,mat[i,])
  }
  # The cohort identifier has no 0_ level. Also preserve alphabetical first
  # appearance, even where an entire cohort lacks a core covariate.
  for (co in setdiff(sort(unique(x$cohort)),x$cohort[leading])) {
    ix <- ok[x$cohort[ok]==co]
    leading <- c(leading,if(length(ix)) ix[1] else match(co,x$cohort))
  }
  ans <- x[c(leading,setdiff(ok,leading),setdiff(seq_len(nrow(x)),c(ok,leading)))]
  assert_anchor(ans)
  ans
}
write_upload <- function(d,name,also_cc=FALSE) {
  x <- anchor_sort(d)
  fwrite(x,clean_path(name),na="",quote="auto")
  assert_anchor(read_clean(name))
  if (also_cc) write_upload(cc(x),paste0(name,"_cc"))
  message(name,"  ",nrow(x)," rows")
  invisible(NULL)
}


bundle_only <- "--bundle-only" %in% commandArgs(trailingOnly=TRUE)
if (!bundle_only) {
  set.seed(20261230L)
  attach_package("survival");attach_package("metafor")
}

# Independent seeded fits can run concurrently. Results retain input order.
parallel_map <- function(jobs,fun,workers=8L,exports=character()) {
  n <- min(length(jobs),workers,parallel::detectCores(),na.rm=TRUE)
  if(n<=1L) return(lapply(jobs,fun))
  cl <- parallel::makePSOCKcluster(n)
  on.exit(parallel::stopCluster(cl))
  fns <- names(Filter(is.function,as.list(.GlobalEnv)))
  parallel::clusterExport(cl,c(fns,"core","cat_names","mi_methods","outputs"))
  if(length(exports)) parallel::clusterExport(cl,exports,envir=parent.frame())
  parallel::clusterEvalQ(cl,{
    attach_package("data.table")
    attach_package("survival")
    setDTthreads(1L)
    options(warn=2,stringsAsFactors=FALSE,scipen=999)
    invisible(Sys.setlocale("LC_COLLATE","C"))
    mi_store <- new.env(parent=emptyenv())
    NULL
  })
  parallel::parLapplyLB(cl,jobs,fun,chunk.size=1L)
}

# ---- Mice stage2 ----
# Cache only inside Git-ignored RDS files. Keys include every predictor, row ID and ordering.
mi_methods <- c(bmi="pmm",smoke_cat="polyreg",educ_cat="polyreg",pa_cat="logreg",
                htn_num="logreg",dm_num="logreg")
hf_eligible <- function(d) d[cohort %chin% c("HRS","ELSA","UKHLS") &
                               !is.na(event_hf) & follow_hf>0]
mi_samples <- function(inc,land) list(inc=inc,land=land,land_compat=land,inc_hf=hf_eligible(inc))
mi_predictors <- function(design) c("age","sex_num","height_cm","pef_pct_pred",
    if(design=="land_compat") c("pef_pct_pred_landmark","landmark_lag","pef_traj4"),
    if(design=="inc_hf") c("event_hf","H0_hf") else c("event_cvd","H0_cvd"))
mi_frame <- function(d,design) {
  stopifnot(design %in% c("inc","land","land_compat","inc_hf"),uniqueN(d$cohort)==1L,!anyDuplicated(d$id))
  z <- d[order(id)]
  a <- z[,.(age,sex_num,height_cm,pef_pct_pred)]
  if(design=="land_compat") a[,':='(pef_pct_pred_landmark=z$pef_pct_pred_landmark,
      landmark_lag=z$landmark_lag,pef_traj4=factor(z$pef_traj4))]
  a <- as.data.frame(cbind(a,z[,.(bmi,smoke_cat=factor(smoke_cat),educ_cat=factor(educ_cat),
    pa_cat=factor(pa_cat),htn_num=factor(htn_num),dm_num=factor(dm_num))]))
  if(design=="inc_hf") {
    stopifnot(nrow(hf_eligible(z))==nrow(z))
    a$event_hf <- z$event_hf
    a$H0_hf <- mice::nelsonaalen(as.data.frame(z[,.(follow_hf,event_hf)]),follow_hf,event_hf)
  } else {
    a$event_cvd <- z$event_cvd
    a$follow_years <- if(startsWith(design,"land")) z$follow_years_post_landmark else z$follow_years
    stopifnot(all(a$follow_years>0))
    a$H0_cvd <- mice::nelsonaalen(a,follow_years,event_cvd)
    a$follow_years <- NULL
  }
  stopifnot(all(complete.cases(a[mi_predictors(design)])),all(is.finite(a[[ncol(a)]])))
  a
}
mi_file <- function(design,co) file.path("internal_audit",paste0("mice_",design,"_",co,".rds"))
mi_key <- function(a,ids) digest::digest(list(a,ids,mi_methods,20L,10L,20261230L,
                                             packageVersion("mice"),getRversion(),body(run_mi)))
run_mi <- function(d,design,co) {
  z <- d[cohort==co]
  a <- mi_frame(z,design)
  ids <- sort(z$id)
  key <- mi_key(a,ids)
  file <- mi_file(design,co)
  if(file.exists(file) && identical(readRDS(file)$key,key)) {
    message("Verified MICE inputs ",design," ",co)
    return(invisible(NULL))
  }
  message("Fitting ",design," ",co,", n=",nrow(a)," at ",Sys.time())
  meth <- setNames(rep("",ncol(a)),names(a))
  use <- names(which(colSums(is.na(a))>0))
  stopifnot(all(use %chin% names(mi_methods)))
  meth[use] <- mi_methods[use]
  pm <- mice::make.predictorMatrix(a)
  pm[meth=="",] <- 0
  # The UKHLS cumulative HF hazard has variance below the default 1e-4
  # screening cutoff. Retain it on its original scale in all HF fits.
  fit <- mice::mice(a,m=20L,maxit=10L,seed=20261230L,method=meth,predictorMatrix=pm,
                    eps=if(design=="inc_hf") 1e-6 else 1e-4,printFlag=FALSE)
  stopifnot(identical(fit$method,meth),is.null(fit$loggedEvents),
            all(fit$predictorMatrix[use,mi_predictors(design)]==1))
  saveRDS(list(key=key,ids=ids,fit=fit),file)
  message("Finished ",design," ",co," at ",Sys.time())
  invisible(NULL)
}
mi_store <- new.env(parent=emptyenv())
imputed_data <- function(d,design,i) {
  stopifnot(i %in% 1:20)
  out <- copy(d)
  for(co in sort(unique(d$cohort))) {
    file <- mi_file(design,co)
    if(!exists(file,mi_store,inherits=FALSE)) assign(file,readRDS(file),mi_store)
    m <- get(file,envir=mi_store)
    ix <- which(out$cohort==co)
    pos <- match(out$id[ix],m$ids)
    stopifnot(!anyNA(pos))
    a <- mice::complete(m$fit,i)
    for (nm in names(mi_methods)) {
      v <- a[[nm]][pos]
      if(is.factor(v)) v <- as.character(v)
      if(nm %in% c("htn_num","dm_num")) v <- as.integer(v)
      stopifnot(!anyNA(v))
      set(out,ix,nm,v)
    }
  }
  out[,':='(htn_cat=c("0_No","1_Yes")[1+htn_num],dm_cat=c("0_No","1_Yes")[1+dm_num])]
  out[]
}
ensure_mi <- function(inc,land) {
  message("Checking within-cohort imputations for incident CVD, landmark CVD and HF")
  samples <- mi_samples(inc,land)
  jobs <- unlist(lapply(names(samples),function(s)
    lapply(split(samples[[s]],by="cohort"),function(z) list(s=s,d=z))),recursive=FALSE)
  jobs <- jobs[order(vapply(jobs,function(j) nrow(j$d),integer(1)),decreasing=TRUE)]
  invisible(parallel_map(jobs,mi_job,workers=12L))
  message("Verified ",length(jobs)," within-cohort imputation fits")
}
mi_job <- function(job) run_mi(job$d,job$s,job$d$cohort[1L])

# Scalar pooling of contrasts, after transforming each draw on the log-risk scale.
# Barnard-Rubin finite-sample degrees of freedom with event-based complete df.
rubin_stats <- function(q,u,dfcom) {
  m <- length(q)
  stopifnot(m==20L,all(is.finite(q)),all(u>0),dfcom>0)
  Q <- mean(q); U <- mean(u); B <- var(q)
  Tvar <- U+(1+1/m)*B
  lambda <- (1+1/m)*B/Tvar
  riv <- (1+1/m)*B/U
  df_obs <- (dfcom+1)/(dfcom+3)*dfcom*(1-lambda)
  df <- 1/(lambda^2/(m-1)+1/df_obs)
  list(m=m,Q_bar=Q,U_bar=U,B=B,T_var=Tvar,RIV=riv,lambda=lambda,
       FMI=(riv+2/(df+3))/(riv+1),df=df)
}

mi_diagnostics <- function(inc,land) {
  ans <- pm <- list()
  samples <- mi_samples(inc,land)
  for(s in names(samples)) for(co in sort(unique(samples[[s]]$cohort))) {
    a <- readRDS(mi_file(s,co))$fit
    key <- paste(s,co)
    mat <- as.data.table(a$predictorMatrix,keep.rownames="target")
    mat[,':='(design=s,cohort=co,method=a$method)]
    pm[[key]] <- mat
    draws <- lapply(1:20,function(i) mice::complete(a,i))
    ans[[key]] <- rbindlist(lapply(names(mi_methods),function(v) {
      before <- a$data[[v]]
      cat <- is.factor(before)
      lv <- if(cat) levels(before) else "mean"
      rbindlist(lapply(lv,function(l) {
        f <- function(x) if(cat) as.numeric(x==l) else x
        z <- vapply(draws,function(d) {
          vals <- f(d[[v]])
          stopifnot(!anyNA(vals),all(vals[!is.na(before)]==f(before)[!is.na(before)]))
          c(mean(vals),var(vals)/length(vals))
        },numeric(2))
        b <- rubin_stats(z[1,],z[2,],length(before)-1L)
        cbind(data.table(design=s,cohort=co,variable=v,level=l,n=length(before),
          imputed_n=sum(is.na(before)),iterations=a$iteration,seed=a$seed,
          method=if(nzchar(a$method[v])) a$method[v] else "Complete by design",
          observed_mean_or_proportion=mean(f(before),na.rm=TRUE),
          completed_mean_or_proportion=b$Q_bar,
          imputed_mean_or_proportion=if(anyNA(before))
            mean(vapply(draws,function(d) mean(f(d[[v]])[is.na(before)]),numeric(1))) else NA_real_),
          as.data.table(b))
      }))
    }))
  }
  fwrite(rbindlist(pm,fill=TRUE),"internal_audit/mice_predictor_matrices.csv")
  rbindlist(ans)
}


# ---- Survival models ----
# Participant-level regression and synthesis. P values are two-sided Wald
# tests except for the spline LRT, Schoenfeld tests and Q test.
prepare_fit <- function(data,endpoint,model,ratio=FALSE,nola=FALSE) {
  d <- copy(data)
  d[,endpoint_event:=get(switch(endpoint,cvd="event_cvd",heart="event_heart",
         stroke="event_stroke",hf="event_hf",cvd_mort="event_cvd_mort",
         all_mort="event_all_mort",prevalence="prevalent_cvd",landmark="event_cvd"))]
  if(endpoint!="prevalence") d[,duration:=get(switch(endpoint,
      heart="follow_heart",stroke="follow_stroke",hf="follow_hf",
      landmark="follow_years_post_landmark","follow_years"))]
  adj <- c("age","sex_num")
  kr <- all(d$cohort=="KNHANES")
  complex <- all(d$cohort %chin% c("NHANES","KNHANES"))
  if(model!="M1") {
    adj <- c(adj,"bmi","smoke_cat","educ_cat","htn_num","dm_num",if(!kr) "pa_cat")
    if(model %in% c("M3","M3b")) adj <- c(adj,"sbp",if(model=="M3b") "log_crp")
    if(model=="M2_height") adj <- c(adj,"height_cm")
    if(nola) {
      adj[adj=="smoke_cat"] <- "smoke_cat_nola"
    } else if(uniqueN(d$smoke_cat)==1L) adj <- setdiff(adj,"smoke_cat")
  }
  if (ratio) adj <- c(adj,"fev1_fvc")
  cols <- c(adj,"endpoint_event",if(endpoint!="prevalence") "duration",
            if(complex) c("analysis_weight","psu_uid","SDMVSTRA","SDMVPSU"))
  d <- cc(d,cols)
  if(complex) {
    d <- d[analysis_weight>0]
    stopifnot(all(d$psu_uid==paste0(d$SDMVSTRA,"_",d$SDMVPSU)))
    d[,norm_weight:=analysis_weight/mean(analysis_weight)]
  }
  d[,pef_trend:=as.numeric(substr(pef_cat4,1,1))]
  nm <- paste(adj,collapse="+")
  if(uniqueN(d$cohort)>1L) adj <- c(adj,"strata(cohort)")
  list(d=d,adj=adj,label=nm,weighted=complex)
}

# GLM cluster score sandwich with the small-sample CR1 multiplier. Using
# quasibinomial yields the same logit coefficients with fractional weights.
cluster_logit_vcov <- function(fit,group) {
  X <- model.matrix(fit); n <- nrow(X)
  bread <- solve(crossprod(X,fit$weights*X))
  score <- rowsum(X*(fit$prior.weights*(fit$y-fitted(fit))),group,reorder=FALSE)
  G <- nrow(score)
  bread %*% crossprod(score) %*% bread * (G/(G-1)) * ((n-1)/(n-ncol(X)))
}

effect_rows <- function(fit,V,exposure) {
  b <- coef(fit); ids <- which(startsWith(names(b),exposure))
  restricted <- exposure=="pef_traj4" && length(ids)==1L
  categorical <- exposure %in% c("pef_cat4","pef_cat4_nola","pef_traj4")
  stopifnot(length(ids)==if (!restricted && categorical) 3L else 1L)
  terms <- names(b)[ids]
  if(categorical) terms <- substring(terms,nchar(exposure)+1L)
  M <- diag(length(b))[ids,,drop=FALSE]
  if (restricted) {
    stopifnot(terms=="1_Recovered_to_Normal")
    terms <- "Recovered_vs_Persistent_Impaired"
  } else if (exposure=="pef_traj4") {
    M <- rbind(M,M[1,]-M[3,])
    terms <- c(terms,"Recovered_vs_Persistent_Impaired")
  }
  est <- drop(M %*% b)
  se <- sqrt(diag(M %*% V %*% t(M)))
  stopifnot(all(is.finite(est)),all(se>0))
  data.table(exposure=exposure,term=terms,beta=est,se=se,estimate=exp(est),
             lower=exp(est-qnorm(.975)*se),upper=exp(est+qnorm(.975)*se),
             p=2*pnorm(-abs(est/se)))
}

fit_set <- function(data,endpoint,model,pop="all",ratio=FALSE,fg=FALSE,tag=NULL,metrics=NULL,fast=FALSE) {
  a <- prepare_fit(data,endpoint,model,ratio,nola=pop=="no_lookahead")
  d <- a$d
  co <- sort(unique(d$cohort))
  pool <- length(co)>1L
  if(is.null(tag)) tag <- if(pool) "Pooled" else co
  if(endpoint=="landmark" && endsWith(pop,"_spline_lag")) {
    extra_adj <- c("splines::ns(pef_pct_pred, df = 3)","landmark_lag")
    a$adj <- c(a$adj,extra_adj)
    a$label <- paste(c(a$label,extra_adj),collapse="+")
    if(pop=="initially_impaired_spline_lag") {
      stopifnot(all(d$pef_pct_pred<80))
      d[,pef_traj4:=relevel(factor(pef_traj4),"3_Persistent_Impaired")]
    }
    if(pop=="country_strata_spline_lag") {
      d[,site:=fifelse(cohort=="SHARE",paste0("SHARE_",country_code),cohort)]
      stopifnot(!fast,pool,!anyNA(d$country_code))
      a$adj[a$adj=="strata(cohort)"] <- "strata(site)"
      a$label <- paste0(a$label,"+strata(cohort and SHARE country)")
    }
  }
  logistic <- endpoint=="prevalence"
  kind <- if (fg) "sHR" else if(logistic) "OR" else "HR"
  exposures <- if(!is.null(metrics)) metrics else if(endpoint=="landmark") "pef_traj4" else
    c("pef_dec10","pef_dec1sd","pef_cat4","pef_trend")
  extra <- NA_integer_
  if(fg) {
    d[,status:=factor(if(endpoint=="cvd") competing_cvd_death else competing_mort,
      levels=0:2,labels=c("censored","target","other_death"))]
    extra <- d[status=="other_death",.N]
    d[,cluster_id:=if(a$weighted) psu_uid else id]
    if(!a$weighted) d[,norm_weight:=1]
    f <- reformulate(c(exposures,a$adj,"cluster_id"),"Surv(duration,status)")
    fgdata <- finegray(f,data=d,weights=norm_weight,etype="target")
  }
  if(fast) {
    stopifnot(!fg,!logistic,!a$weighted)
    X <- model.matrix(reformulate(setdiff(a$adj,"strata(cohort)")),d)[,-1,drop=FALSE]
    st <- if(pool) as.integer(factor(d$cohort)) else NULL
    Y <- Surv(d$duration,d$endpoint_event)
  }
  ans <- rbindlist(lapply(exposures,function(ex) {
    f <- reformulate(c(ex,a$adj),if(logistic) "endpoint_event" else
         if(fg) "Surv(fgstart,fgstop,fgstatus)" else "Surv(duration,endpoint_event)")
    if(fast) {
      Z <- cbind(model.matrix(reformulate(ex),d)[,-1,drop=FALSE],X)
      fit <- coxph.fit(Z,Y,st,NULL,NULL,coxph.control(),NULL,"efron",rownames(Z),
                       resid=FALSE,nocenter=c(-1,0,1))
      V <- fit$var
    } else if(logistic) {
      fit <- if(a$weighted) glm(f,data=d,family=quasibinomial(),weights=norm_weight) else
                             glm(f,data=d,family=binomial())
      stopifnot(fit$converged)
      V <- if(a$weighted) cluster_logit_vcov(fit,d$psu_uid) else vcov(fit)
    } else {
      fit <- if(fg) coxph(f,data=fgdata,weights=fgwt,cluster=cluster_id,robust=TRUE,ties="breslow") else
             if(a$weighted) coxph(f,data=d,weights=norm_weight,cluster=psu_uid,robust=TRUE,x=TRUE) else
             coxph(f,data=d,x=TRUE)
      V <- vcov(fit)
    }
    rows <- effect_rows(fit,V,ex)
    if (!fast && !fg && !logistic && ex=="pef_dec10" && pop=="all" && model=="M2") {
      test <- cox.zph(fit)$table
      rows[,':='(ph_exposure_p=test[ex,"p"],ph_global_p=test["GLOBAL","p"])]
    }
    rows
  }),fill=TRUE)
  ans[,':='(analysis=if(fg) "Fine-Gray" else if(logistic) "logistic" else if(pool)
              "stratified Cox" else "Cox",cohort=tag,k=length(co),studies=paste(co,collapse="+"),
            endpoint=endpoint,model=model,adjustment=a$label,population=pop,measure=kind,
            n=nrow(d),events=sum(d$endpoint_event),competing=extra,
            clusters=if(a$weighted) uniqueN(d$psu_uid) else NA_integer_,
            weighted=a$weighted)]
  ans[]
}

# Profile the intercept-only restricted log likelihood independently. A
# zero-variance boundary and multiple local extrema are possible with few
# studies and dissimilar variances. Start Fisher scoring at the best peak.
profile_tau2 <- function(y,v) {
  loss <- function(t) {
    w <- 1/(v+t)
    mu <- sum(w*y)/sum(w)
    (sum(log(v+t))+log(sum(w))+sum(w*(y-mu)^2))/2
  }
  grid <- c(0,exp(seq(log(min(v)*1e-8),log(100*max(v,var(y))),length.out=240L)))
  l <- vapply(grid,loss,numeric(1))
  i <- which(diff(sign(diff(l)))>0)+1L
  peaks <- c(0,vapply(i,function(j)
    optimize(loss,grid[c(j-1L,j+1L)],tol=1e-14)$minimum,numeric(1)))
  best <- peaks[which.min(vapply(peaks,loss,numeric(1)))]
  list(tau=best,loss=loss)
}

meta_effects <- function(tab,label,new_ep=NULL,test="z") {
  stopifnot(nrow(tab)>0)
  tab <- copy(tab)
  if(!is.null(new_ep)) tab[,endpoint:=new_ep]
  tab[,{
    stopifnot(.N>=2L,!anyDuplicated(cohort))
    tmp <- data.frame(y=beta,s=se)
    pr <- profile_tau2(tmp$y,tmp$s^2)
    m <- metafor::rma(yi=y,sei=s,data=tmp,method="REML",test=test,
             control=list(maxiter=1000,stepadj=.5,tau2.init=pr$tau,threshold=1e-10))
    stopifnot(abs(pr$loss(m$tau2)-pr$loss(pr$tau))<1e-7)
    z <- predict(m)
    .(analysis="REML",inference=test,cohort=label,k=m$k,studies=paste(sort(cohort),collapse="+"),
      adjustment=paste(unique(adjustment),collapse=" | "),n=sum(n),events=sum(events),
      beta=as.numeric(m$b),se=m$se,estimate=exp(z$pred),lower=exp(z$ci.lb),upper=exp(z$ci.ub),
      p=m$pval,I2=m$I2,tau2=m$tau2,profile_tau2=pr$tau,Q=m$QE,Q_p=m$QEp,
      prediction_lower=exp(z$pi.lb),prediction_upper=exp(z$pi.ub))
  },by=.(endpoint,model,population,measure,exposure,term)]
}

spline_tests <- function(data,tag) {
  a <- prepare_fit(data,"cvd","M2")
  d <- a$d
  k <- unname(quantile(d$pef_pct_pred,c(.05,.35,.65,.95)))
  # Natural cubic spline = restricted cubic spline with linear tails.
  basis <- splines::ns(d$pef_pct_pred,knots=k[2:3],Boundary.knots=k[c(1,4)])
  d[,c("s1","s2","s3"):=as.data.table(basis)]
  ll <- function(v) {
    f <- reformulate(c(a$adj,v),"Surv(duration,endpoint_event)")
    coxph(f,d)$loglik[2]
  }
  null <- ll(NULL); linear <- ll("pef_pct_pred")
  fit <- coxph(reformulate(c(a$adj,"s1","s2","s3"),"Surv(duration,endpoint_event)"),d)
  full <- fit$loglik[2]
  grid <- 30:165
  contrast <- sweep(predict(basis,grid),2L,drop(predict(basis,100)))
  ix <- paste0("s",1:3)
  lp <- drop(contrast %*% coef(fit)[ix])
  se <- sqrt(pmax(0,rowSums((contrast %*% vcov(fit)[ix,ix])*contrast)))
  curve <- data.table(cohort=tag,track="Complete_Case",n=nrow(d),events=sum(d$endpoint_event),
                      pef_pct_pred=grid,reference=100,estimate=exp(lp),
                      lower=exp(lp-qnorm(.975)*se),upper=exp(lp+qnorm(.975)*se))
  test <- data.table(analysis="restricted cubic spline",cohort=tag,endpoint="cvd",model="M2",
             adjustment=a$label,population="all",n=nrow(d),events=sum(d$endpoint_event),
             k=uniqueN(d$cohort),exposure="pef_pct_pred",term="spline_LRT",knot05=k[1],
             knot35=k[2],knot65=k[3],knot95=k[4],overall_chisq=2*(full-null),
             nonlinear_chisq=2*(full-linear),p_overall=pchisq(2*(full-null),3,lower.tail=FALSE),
             p_nonlinear=pchisq(2*(full-linear),2,lower.tail=FALSE))
  list(test=test,curve=curve)
}

combine_models <- function(parts) {
  out <- rbindlist(parts,use.names=TRUE,fill=TRUE)
  setcolorder(out,c("analysis","cohort","endpoint","model","population","exposure","term",
                    "measure","n","events","estimate","lower","upper","p","beta","se"))
  out[,p_trend:=fifelse(exposure=="pef_trend",p,NA_real_)]
  out[,reference:=fcase(exposure %chin% c("pef_cat4","pef_cat4_nola"),"0_Preserved_100plus",
                         term=="Recovered_vs_Persistent_Impaired","3_Persistent_Impaired",
                         exposure=="pef_traj4","0_Persistent_Normal")]
  out[]
}


# Incident and landmark use the identical covariate design. Restrict to at-risk
# assessed participants for each component, independently of the CVD composite.
primary_draw <- function(d,design,track) {
  ep <- if(design=="inc") c("cvd","heart","stroke","hf") else "landmark"
  tag <- switch(track,MICE_m20="Pooled_MICE",Complete_Case="Pooled_core_CC",Full_sample="Pooled")
  model <- if(track=="Full_sample") "M1" else "M2"
  fast <- track=="MICE_m20"
  rbindlist(lapply(ep,function(e) {
    x <- if(e=="hf") d[cohort %chin% c("HRS","ELSA","UKHLS")] else d
    by_co <- lapply(sort(unique(x$cohort)),function(co) fit_set(x[cohort==co],e,model,fast=fast))
    rbindlist(c(by_co,list(fit_set(x,e,model,tag=tag,fast=fast))),fill=TRUE)
  }),fill=TRUE)[,track:=track][]
}

primary_synthesis <- function(est,design,track) {
  label <- switch(track,Full_sample=if(design=="inc") "REML_incident" else "REML_landmark",
                  Complete_Case="REML_core_CC",
                  MICE_m20=if(design=="inc") "REML_MICE_incident" else "REML_MICE_landmark",
                  MICE_compat_m20="REML_MICE_compat")
  x <- est[analysis=="Cox"]
  meta <- list(meta_effects(x,label))
  if(track=="MICE_m20" && all(x$population=="all")) {
    # Report conventional Knapp-Hartung and its modified version separately.
    # metafor's adhoc option floors the KNHA variance multiplier at one.
    meta[[2L]] <- meta_effects(x,"REML_MICE_knha",test="knha")
  }
  if(track!="Full_sample") {
    mod_label <- switch(track,MICE_m20="REML_MICE_modified_knha",
      Complete_Case="REML_CC_modified_knha",MICE_compat_m20="REML_MICE_compat_modified_knha")
    meta[[length(meta)+1L]] <- meta_effects(x,mod_label,test="adhoc")
  }
  track_name <- track
  combine_models(c(list(est),meta))[,track:=track_name][]
}

pool_cox <- function(raw) {
  raw[,{
    stopifnot(.N==20L,uniqueN(imputation)==20L)
    categorical <- exposure %in% c("pef_cat4","pef_traj4") && population!="initially_impaired_spline_lag"
    dfcom <- events-10L-4L*endsWith(population,"_spline_lag")-if(categorical) 3L else 1L
    b <- rubin_stats(beta,se^2,dfcom)
    s <- sqrt(b$T_var)
    q <- b$Q_bar
    ci <- qt(.975,b$df)*s
    c(b,list(beta=q,se=s,estimate=exp(q),lower=exp(q-ci),upper=exp(q+ci),
             p=2*pt(-abs(q/s),b$df),inference="Rubin"))
  },by=.(analysis,cohort,k,studies,endpoint,model,adjustment,population,measure,n,events,
         weighted,exposure,term,track)]
}

mi_primary <- function(d,design) {
  force(d)
  message("Cox MICE ",design,", 20 draws")
  pieces <- parallel_map(1:20,function(i)
    primary_draw(imputed_data(d,design,i),design,"MICE_m20")[,imputation:=i])
  raw <- rbindlist(pieces)
  fwrite(raw[,.(cohort,endpoint,exposure,term,n,events,imputation,beta,se)],
         paste0("internal_audit/cox_imputations_",design,".csv"))
  primary_synthesis(pool_cox(raw),design,"MICE_m20")
}

landmark_draw <- function(d,track_name) {
  tag <- switch(track_name,MICE_m20="Pooled_MICE",MICE_compat_m20="Pooled_MICE_compat",
                Complete_Case="Pooled_core_CC")
  one <- function(pop) {
    x <- if(pop=="initially_impaired_spline_lag") d[pef_pct_pred<80] else d
    fit <- function(z,label=NULL) fit_set(z,"landmark","M2",pop,tag=label,fast=track_name!="Complete_Case")
    pooled <- fit(x,tag)
    if(pop=="country_strata_spline_lag") return(pooled)
    rbindlist(c(lapply(sort(unique(x$cohort)),function(co) fit(x[cohort==co])),list(pooled)))
  }
  pops <- c("baseline_spline_lag",if(track_name!="MICE_m20") "initially_impaired_spline_lag",
    if(track_name=="Complete_Case") "country_strata_spline_lag",
    if(track_name=="MICE_compat_m20") "target_compatible_mice")
  rbindlist(lapply(pops,one))[,track:=track_name][]
}

landmark_sensitivities <- function(land) {
  force(land)
  message("Landmark models with baseline severity, lag and target-compatible imputation")
  draws <- parallel_map(1:20,function(i) {
    a <- landmark_draw(imputed_data(land,"land",i),"MICE_m20")
    b <- landmark_draw(imputed_data(land,"land_compat",i),"MICE_compat_m20")
    rbindlist(list(a,b))[,imputation:=i]
  })
  raw <- rbindlist(draws)
  fwrite(raw[,.(population,track,cohort,term,n,events,imputation,beta,se)],
         "internal_audit/cox_imputations_land_sensitivity.csv")
  fit <- rbindlist(list(landmark_draw(land,"Complete_Case"),pool_cox(raw)),fill=TRUE)
  groups <- split(fit,by=c("population","track"))
  ans <- combine_models(lapply(groups,function(x)
    if(x$population[1]=="country_strata_spline_lag") x else primary_synthesis(x,"land",x$track[1])))
  stopifnot(nrow(ans)==130L)
  ans
}

observed_primary <- function(d,design) {
  combine_models(lapply(c("Full_sample","Complete_Case"),function(track)
    primary_synthesis(primary_draw(d,design,track),design,track)))
}

other_endpoints <- function(inc,mort,cal) {
  parts <- list()
  add <- function(x) {force(x); parts[[length(parts)+1L]] <<- x}
  for(model in c("M1","M2")) {
    for(pop in c("all","gold","lln","ratio_adjusted","gold_ratio_adjusted")) {
      message("Spirometry / other endpoints ",model," ",pop)
      restrict <- function(d) switch(pop,all=d,gold=d[non_obstructive_gold==1],
        lln=d[non_obstructive_lln==1],ratio_adjusted=d[!is.na(fev1_fvc)],
        gold_ratio_adjusted=d[non_obstructive_gold==1])
      ratio <- grepl("adjusted",pop)
      for(e in c("cvd_mort","all_mort")) add(fit_set(restrict(mort),e,model,pop,ratio))
      for(co in c("LASI","KNHANES"))
        add(fit_set(restrict(cal[cohort==co]),"prevalence",model,pop,ratio))
      if(pop!="all") {
        x <- restrict(inc[cohort %chin% c("ELSA","UKHLS")])
        for(e in c("cvd","hf","stroke")) {
          for(co in c("ELSA","UKHLS")) add(fit_set(x[cohort==co],e,model,pop,ratio))
          add(fit_set(x,e,model,pop,ratio,tag="Pooled_spirometry"))
        }
      }
    }
  }
  # Retain the prior HRS restriction requiring explicit baseline HF assessment.
  hh <- inc[cohort=="HRS" & w0>=10]
  add(fit_set(hh[baseline_hf==0],"hf","M2","HRS_HF_baseline_assessed"))
  for(co in c("CHARLS","HRS","SHARE"))
    add(fit_set(inc[cohort==co],"cvd","M2","death_before_CVD_cause_unknown",fg=TRUE))
  add(fit_set(mort,"cvd_mort","M2","non_CVD_death",fg=TRUE))
  sc <- c("Pooled_core_CC",sort(unique(inc$cohort)))
  curves <- lapply(sc,function(co) spline_tests(if(co==sc[1]) inc else inc[cohort==co],co))
  write_result(rbindlist(lapply(curves,"[[","curve")),"figure_rcs_curve")
  add(rbindlist(lapply(curves,"[[","test")))
  combine_models(parts)[,track:=fifelse(model=="M1","Full_sample","Complete_Case")][]
}

observed_pillar1 <- function(inc,mort,cal) {
  a <- observed_primary(inc,"inc")
  b <- other_endpoints(inc,mort,cal)
  x <- combine_models(list(a,b))[analysis=="Cox"]
  extra <- combine_models(list(meta_effects(x[population=="all" &
    endpoint %chin% c("cvd","cvd_mort")],"REML_six","cvd_or_cvd_mort"),
    meta_effects(x[population=="gold" & endpoint=="cvd"],"REML_gold_incident"),
    meta_effects(x[population=="gold" & endpoint %chin% c("cvd","cvd_mort")],
                 "REML_gold_three","cvd_or_cvd_mort")))
  extra[,track:=fifelse(model=="M1","Full_sample","Complete_Case")]
  combine_models(list(a,b,extra))
}


if (!bundle_only) {
  inc <- read_clean(outputs["inc"])
  land <- read_clean(outputs["lm"])
  mort <- read_clean(outputs["mort"])
  cal <- read_clean(outputs["cal"])
  panel <- read_clean(outputs["panel"])
}

# ---- Provenance ----
# Table S1. Resolve exact names from the local extract headers and dictionaries.
# The source identifier is the dictionary's own file, module or composite ID.
write_provenance <- function() {
  releases <- c(CHARLS="Harmonized CHARLS D, blood 2011/2015 and CVD through 2023",
                HRS="RAND HRS 1992-2022 v2, 2006-2022 RAND Fat Files, Harmonized HRS Version D, cross-wave CRP and 2016 VBS v3",
                ELSA="Harmonised ELSA H (W1-10), SN 5050 nurse W2/4/6/11",
                SHARE="Harmonized SHARE G release 9.0.0, W6 DBS releases 1.0.0 and 2.0.0",
                UKHLS="Understanding Society SN 7251 nurse W2-3 and SN 6614 W1-16",
                NHANES="NHANES 2007-2008, 2009-2010, 2011-2012 and public mortality linkage 2019",
                LASI="Harmonized LASI A3 and Wave 1 spirometry 2026 v2",
                KNHANES="KNHANES 2014-2019, annual integrated files")
  domains <- c("PEF","Height","FEV1 & FVC","Age & Sex","BMI","Smoking","Education",
               "Physical Activity","Hypertension & Diabetes","Systolic BP & Biomarkers",
               "Baseline Respiratory Exclusion","CVD Endpoints & Mortality/Weights")
  read_json <- function(folder,name) jsonlite::fromJSON(file.path("data_raw",folder,name))
  # Survey cycles and module identifiers from the original extraction dictionary.
  nhid <- c(
    "nhanes:2007-2008:examination:spx_e:spxnpef",
    "nhanes:2007-2008:examination:spx_e:spxnfev1",
    "nhanes:2007-2008:examination:spx_e:spxnfvc",
    "nhanes:2007-2008:examination:spx_e:spxnqfv1",
    "nhanes:2007-2008:examination:bmx_e:bmxht",
    "nhanes:2007-2008:examination:bmx_e:bmxbmi",
    "nhanes:2007-2008:examination:bmx_e:bmxwaist",
    "nhanes:2007-2008:examination:bpx_e:bpxsy1",
    "nhanes:2007-2008:examination:bpx_e:bpxsy2",
    "nhanes:2007-2008:examination:bpx_e:bpxdi1",
    "nhanes:2007-2008:examination:bpx_e:bpxdi2",
    "nhanes:2007-2008:demographics:demo_e:ridageyr",
    "nhanes:2007-2008:demographics:demo_e:riagendr",
    "nhanes:2007-2008:demographics:demo_e:ridreth1",
    "nhanes:2007-2008:demographics:demo_e:dmdeduc2",
    "nhanes:2007-2008:demographics:demo_e:indfmpir",
    "nhanes:2007-2008:demographics:demo_e:wtmec2yr",
    "nhanes:2007-2008:demographics:demo_e:sdmvpsu",
    "nhanes:2007-2008:demographics:demo_e:sdmvstra",
    "nhanes:2007-2008:questionnaire:smq_e:smq020",
    "nhanes:2007-2008:questionnaire:smq_e:smq040",
    "nhanes:2007-2008:questionnaire:paq_e:paq650",
    "nhanes:2007-2008:questionnaire:paq_e:paq665",
    "nhanes:2007-2008:questionnaire:mcq_e:mcq010",
    "nhanes:2007-2008:questionnaire:mcq_e:mcq160g",
    "nhanes:2007-2008:questionnaire:mcq_e:mcq160k",
    "nhanes:2007-2008:questionnaire:mcq_e:mcq160b",
    "nhanes:2007-2008:questionnaire:mcq_e:mcq160c",
    "nhanes:2007-2008:questionnaire:mcq_e:mcq160d",
    "nhanes:2007-2008:questionnaire:mcq_e:mcq160e",
    "nhanes:2007-2008:questionnaire:mcq_e:mcq160f",
    "nhanes:2007-2008:questionnaire:bpq_e:bpq020",
    "nhanes:2007-2008:questionnaire:bpq_e:bpq050a",
    "nhanes:2007-2008:questionnaire:diq_e:diq010",
    "nhanes:2007-2008:laboratory:tchol_e:lbxtc",
    "nhanes:2007-2008:laboratory:hdl_e:lbdhdd",
    "nhanes:2007-2008:laboratory:ghb_e:lbxgh",
    "nhanes:2007-2008:laboratory:biopro_e:lbxscr",
    "nhanes:2007-2008:laboratory:crp_e:lbxcrp",
    "nhanes:2007-2008:mortality:mort_2019_public:mortstat",
    "nhanes:2007-2008:mortality:mort_2019_public:ucod_leading",
    "nhanes:2007-2008:mortality:mort_2019_public:permth_int",
    "nhanes:2009-2010:examination:spx_f:spxnpef",
    "nhanes:2009-2010:examination:spx_f:spxnfev1",
    "nhanes:2009-2010:examination:spx_f:spxnfvc",
    "nhanes:2009-2010:examination:spx_f:spxnqfv1",
    "nhanes:2009-2010:examination:bmx_f:bmxht",
    "nhanes:2009-2010:examination:bmx_f:bmxbmi",
    "nhanes:2009-2010:examination:bmx_f:bmxwaist",
    "nhanes:2009-2010:examination:bpx_f:bpxsy1",
    "nhanes:2009-2010:examination:bpx_f:bpxsy2",
    "nhanes:2009-2010:examination:bpx_f:bpxdi1",
    "nhanes:2009-2010:examination:bpx_f:bpxdi2",
    "nhanes:2009-2010:demographics:demo_f:ridageyr",
    "nhanes:2009-2010:demographics:demo_f:riagendr",
    "nhanes:2009-2010:demographics:demo_f:ridreth1",
    "nhanes:2009-2010:demographics:demo_f:dmdeduc2",
    "nhanes:2009-2010:demographics:demo_f:indfmpir",
    "nhanes:2009-2010:demographics:demo_f:wtmec2yr",
    "nhanes:2009-2010:demographics:demo_f:sdmvpsu",
    "nhanes:2009-2010:demographics:demo_f:sdmvstra",
    "nhanes:2009-2010:questionnaire:smq_f:smq020",
    "nhanes:2009-2010:questionnaire:smq_f:smq040",
    "nhanes:2009-2010:questionnaire:paq_f:paq650",
    "nhanes:2009-2010:questionnaire:paq_f:paq665",
    "nhanes:2009-2010:questionnaire:mcq_f:mcq010",
    "nhanes:2009-2010:questionnaire:mcq_f:mcq160g",
    "nhanes:2009-2010:questionnaire:mcq_f:mcq160k",
    "nhanes:2009-2010:questionnaire:mcq_f:mcq160b",
    "nhanes:2009-2010:questionnaire:mcq_f:mcq160c",
    "nhanes:2009-2010:questionnaire:mcq_f:mcq160d",
    "nhanes:2009-2010:questionnaire:mcq_f:mcq160e",
    "nhanes:2009-2010:questionnaire:mcq_f:mcq160f",
    "nhanes:2009-2010:questionnaire:bpq_f:bpq020",
    "nhanes:2009-2010:questionnaire:bpq_f:bpq050a",
    "nhanes:2009-2010:questionnaire:diq_f:diq010",
    "nhanes:2009-2010:laboratory:tchol_f:lbxtc",
    "nhanes:2009-2010:laboratory:hdl_f:lbdhdd",
    "nhanes:2009-2010:laboratory:ghb_f:lbxgh",
    "nhanes:2009-2010:laboratory:biopro_f:lbxscr",
    "nhanes:2009-2010:laboratory:crp_f:lbxcrp",
    "nhanes:2009-2010:mortality:mort_2019_public:mortstat",
    "nhanes:2009-2010:mortality:mort_2019_public:ucod_leading",
    "nhanes:2009-2010:mortality:mort_2019_public:permth_int",
    "nhanes:2011-2012:examination:spx_g:spxnpef",
    "nhanes:2011-2012:examination:spx_g:spxnfev1",
    "nhanes:2011-2012:examination:spx_g:spxnfvc",
    "nhanes:2011-2012:examination:spx_g:spxnqfv1",
    "nhanes:2011-2012:examination:bmx_g:bmxht",
    "nhanes:2011-2012:examination:bmx_g:bmxbmi",
    "nhanes:2011-2012:examination:bmx_g:bmxwaist",
    "nhanes:2011-2012:examination:bpx_g:bpxsy1",
    "nhanes:2011-2012:examination:bpx_g:bpxsy2",
    "nhanes:2011-2012:examination:bpx_g:bpxdi1",
    "nhanes:2011-2012:examination:bpx_g:bpxdi2",
    "nhanes:2011-2012:demographics:demo_g:ridageyr",
    "nhanes:2011-2012:demographics:demo_g:riagendr",
    "nhanes:2011-2012:demographics:demo_g:ridreth1",
    "nhanes:2011-2012:demographics:demo_g:dmdeduc2",
    "nhanes:2011-2012:demographics:demo_g:indfmpir",
    "nhanes:2011-2012:demographics:demo_g:wtmec2yr",
    "nhanes:2011-2012:demographics:demo_g:sdmvpsu",
    "nhanes:2011-2012:demographics:demo_g:sdmvstra",
    "nhanes:2011-2012:questionnaire:smq_g:smq020",
    "nhanes:2011-2012:questionnaire:smq_g:smq040",
    "nhanes:2011-2012:questionnaire:paq_g:paq650",
    "nhanes:2011-2012:questionnaire:paq_g:paq665",
    "nhanes:2011-2012:questionnaire:mcq_g:mcq010",
    "nhanes:2011-2012:questionnaire:mcq_g:mcq160g",
    "nhanes:2011-2012:questionnaire:mcq_g:mcq160k",
    "nhanes:2011-2012:questionnaire:mcq_g:mcq160b",
    "nhanes:2011-2012:questionnaire:mcq_g:mcq160c",
    "nhanes:2011-2012:questionnaire:mcq_g:mcq160d",
    "nhanes:2011-2012:questionnaire:mcq_g:mcq160e",
    "nhanes:2011-2012:questionnaire:mcq_g:mcq160f",
    "nhanes:2011-2012:questionnaire:bpq_g:bpq020",
    "nhanes:2011-2012:questionnaire:bpq_g:bpq050a",
    "nhanes:2011-2012:questionnaire:diq_g:diq010",
    "nhanes:2011-2012:laboratory:tchol_g:lbxtc",
    "nhanes:2011-2012:laboratory:hdl_g:lbdhdd",
    "nhanes:2011-2012:laboratory:ghb_g:lbxgh",
    "nhanes:2011-2012:laboratory:biopro_g:lbxscr",
    "nhanes:2011-2012:mortality:mort_2019_public:mortstat",
    "nhanes:2011-2012:mortality:mort_2019_public:ucod_leading",
    "nhanes:2011-2012:mortality:mort_2019_public:permth_int")
  if (file.exists("data_raw/extraction_variable_manifest_8cohorts.json"))
    stopifnot(identical(nhid,read_json("","extraction_variable_manifest_8cohorts.json")$latest_previews$NHANES$variable_ids))
  # Match the FVC quality attribute to the same three cycle-specific modules.
  fvcid <- sub("spxnqfv1$","spxnqfvc",grep(":spxnqfv1$",nhid,value=TRUE))
  supp <- read_json("NHANES_supp","column_dictionary.json")
  stopifnot(length(fvcid)==3L,fvcid[1] %in% unlist(supp$source_variable_ids[supp$output_column=="SPXNQFVC"]))
  exmid <- sub("permth_int$","permth_exm",grep(":permth_int$",nhid,value=TRUE))
  exam <- read_json("NHANES_supp2","column_dictionary.json")
  stopifnot(length(exmid)==3L,exmid[1] %in% unlist(exam$source_variable_ids[exam$output_column=="PERMTH_EXM"]))
  nhmod <- tstrsplit(c(nhid,fvcid,exmid),":",fixed=TRUE)
  collapse <- function(v) paste(unique(v),collapse=", ")
  # The same export filename may occur in different folders, and the same
  # native variable can be renamed when joining several waves in one CSV.
  dictionary <- function(folder) {
    if (startsWith(folder,"UKHLS")) {
      z <- as.data.table(read_json(folder,"dictionary.json"))
      z <- z[!is.na(variable_id) & grepl("::",variable_id,fixed=TRUE) &
             (name!="wave" | grepl("xindresp_ns",export_file,fixed=TRUE)),
             .(field=name, raw=name, file=file.path(folder,export_file),
               source=sub("::.*$","",basename(variable_id)))]
      for (p in unique(z$file)) {
        cols <- names(fread(file.path("data_raw",p),nrows=0))
        stopifnot(all(z[file==p,field] %in% cols))
      }
      return(z)
    }
    path <- file.path(folder,"extract.csv")
    cols <- names(fread(file.path("data_raw",path),nrows=0))
    d <- read_json(folder,"column_dictionary.json")
    ix <- match(cols,d$output_column)
    src <- d$source_file[ix]
    raw <- d$variable_name[ix]
    raw[is.na(raw) | !nzchar(raw)] <- cols[is.na(raw) | !nzchar(raw)]
    # Derived composites have no single questionnaire code. Cite their actual
    # export columns alongside the component items and dictionary source.
    composite <- d$kind[ix] %in% "composite"
    if (any(composite)) raw[composite] <- cols[composite]
    if (folder %in% c("NHANES","NHANES_supp","NHANES_supp2")) {
      # Individual export dictionary rows show the first cycle. Recover all
      # matching modules by cycle from the manifest.
      src <- vapply(tolower(cols),function(k) collapse(nhmod[[4]][nhmod[[5]]==k]),"")
      src[cols=="analysis_weight"] <- "derived from WTMEC2YR"
      src[cols=="NHANES__CYCLE"] <- "cycle identifier"
    }
    if (folder=="KNHANES") {
      src <- vapply(d$source_files[ix],collapse,"")
      src[is.na(src) | !nzchar(src)] <- collapse(paste0("hn",14:19,"_all"))
    }
    data.table(field=cols,raw=raw,file=path,source=src)
  }
  results <- list()
  for (co in names(releases)) {
    folders <- switch(co, CHARLS=c(co,"CHARLS_supp","CHARLS_supp2"),
        ELSA=c(co,"ELSA_supp"), HRS=c(co,"HRS_supp"), NHANES=c(co,"NHANES_supp","NHANES_supp2"),
        UKHLS=c(co,"UKHLS_supp","UKHLS_supp2","UKHLS_supp3","UKHLS_supp4"), co)
    book <- rbindlist(lapply(folders,dictionary))
    if(co=="NHANES") book <- book[file=="NHANES/extract.csv" |
        (file=="NHANES_supp/extract.csv" & field=="SPXNQFVC") |
        (file=="NHANES_supp2/extract.csv" & field=="PERMTH_EXM")]
    by_name <- function(rx) grep(paste0("^(",rx,")$"),book$field,value=TRUE,ignore.case=TRUE)
    add <- function(j, fields, unit, conversion, rule) {
      if (length(fields)==1L) fields <- strsplit(fields," ",fixed=TRUE)[[1L]]
      if (!length(fields)) stop("Empty selection for ",co," ",domains[j])
      d <- book[field %chin% fields]
      if (!setequal(d$field,fields)) stop("Unknown source fields for ",co,": ",collapse(setdiff(fields,d$field)))
      if (anyNA(d$source) || any(!nzchar(d$source))) stop("Unresolved source for ",co,": ",collapse(d[is.na(source) | !nzchar(source),field]))
      results[[length(results)+1L]] <<- data.table(
        cohort=co,domain=domains[j],release=unname(releases[co]),source_file=collapse(d$source),
        extract_file=collapse(d$file),raw_codes=collapse(d$raw),extract_columns=collapse(d$field),
        native_units=unit,conversion=conversion,missing_and_coding_rules=rule)
    }
    absent <- function(j,note="Unavailable in these extracts") {
      results[[length(results)+1L]] <<- data.table(cohort=co,domain=domains[j],
        release=unname(releases[co]),source_file="Unavailable",extract_file="Unavailable",
        raw_codes="Unavailable",extract_columns="Unavailable",native_units="Not applicable",
        conversion="Not applicable",missing_and_coding_rules=note)
    }
    pef <- "Retain 40-1100 L/min and 10-220% predicted. Nonpositive values are missing."
    height <- "Retain 115-220 cm."
    ratio <- "Retain finite ratios in (0,1]."
    yes <- "Flag 1 = yes and 0 = no. Other or missing values are unknown."
    us <- "Code 1 = yes and 2 = no. Codes 7, 9 and missing responses are unknown."
    kr <- "Code 1 = yes and 0 = no. Codes 8, 9 and missing responses are unknown."
    anypos <- "Any positive establishes disease. A negative requires all components negative."
    crp <- "SBP outside 50-300 mmHg and nonpositive CRP are missing."
    demog <- function(f,note="") add(4,f,"Years and sex codes",
      "Age x1, sex 1 = male, 2 = female",trimws(paste("Age >=40 at entry. Unrecorded age or sex remains missing.",note)))
    bmi <- function(f) add(5,f,"kg/m^2","x1","Retain 12-70 kg/m^2.")
    smoke <- function(f,note="") add(6,f,"0/1 indicators","0 never, 1 former, 2 current",
      trimws(paste("Current if now=1, else never if ever=0, former if now=0 and ever=1. Unresolved or negative codes are missing.",note)))
    educ <- function(f,codes="3 high, 2 middle, 1 low") add(7,f,"Qualification codes",
      paste(codes,"to 0, 1, 2 respectively"),"All other codes are missing.")
    if (co %in% c("CHARLS","ELSA","HRS","SHARE")) {
      add(1,by_name("r[0-9]+puff|htpf(_w4)?|htpef(_w11)?|inw[246]"),
          if(co=="ELSA") "W2/4 L/min, W6/11 L/s" else "L/min",
          if(co=="ELSA") "W2/4 x1, W6/11 x60" else "x1",
          paste(pef,switch(co,CHARLS="Use measured peak flow at W1-3.",
             ELSA="W2/4 nurse peak flow substitutes for unavailable harmonised readings.",
             SHARE="Require in-wave status=1. Enter at first valid W2 or W4.",
             HRS="Enter at first valid wave from W8 through W14.")))
      add(2,by_name("r[0-9]+m?height"),"m","x100 if <3, otherwise x1",
          trimws(paste(height,switch(co,HRS="Use latest preceding or first subsequent height for gaps. S17 uses only current or preceding values.",
             ELSA="W11 uses most recent valid height from W8/6/4/2.",""))))
      if (co=="ELSA") add(3,by_name("ht(fev|fvc)(_w[0-9]+)?"),"L","FEV1 / FVC",
                         paste("Negative measurements are missing.",ratio)) else absent(3)
      demog(by_name("ra(sex|gender)|r[0-9]+agey(_e)?"),
             if(co=="ELSA") "W11 age uses W2 age plus elapsed interview years." else "")
      bmi(by_name("r[0-9]+m?bmi"))
      smoke(by_name("r[0-9]+smoke[nv]"),if(co=="HRS") "Use the latest ever-smoking response at or before entry, including W9/11/13/14." else "")
      if(co=="HRS") educ("raeduc","5 high, 2-4 middle, 1 low") else educ(by_name("raeducl"))
      add(8,by_name("r[0-9]+(md|vg)act.*"),"Activity codes","0 active, 1 inactive",
          paste(if(co=="CHARLS") "Active if either response is 1." else "Active if either frequency is <=3.",
                "Exclude negative codes. Inactive requires both responses to be observed and below the activity criterion."))
      add(9,by_name("r[0-9]+(hibpe|diabe)"),"0/1","x1",
          trimws(paste(yes,if(co=="HRS") "Use the most recent answer at or before entry, including W9/11/13." else "")))
      add(10,by_name("r[0-9]+systo1?|[k-p]xcrp_adj|pcysc|newcrp|bl_crp|cystatinc|bl_cysc|hscrp(_w[46])?|cyc_raw|crp_x4"),
          switch(co,SHARE="CRP mg/L, raw cystatin C in assay units",
                 HRS="SBP mmHg, NHANES-equivalent CRP and cystatin C mg/L",
                 ELSA="SBP mmHg, CRP mg/L","SBP mmHg, CRP and cystatin C mg/L"),
          "Natural log of CRP, other values x1",switch(co,
            SHARE="W6 dried blood spots only. No SBP in extract. Exclude nonpositive CRP and negative cystatin C.",
            CHARLS=paste(crp,"Exclude negative cystatin C. Blood at W1 and W3."),
            HRS=paste(crp,"Use first SBP. Exclude negative cystatin C. CRP W8-13 and cystatin C W13."),
            ELSA=paste(crp,"Nurse CRP from W2, W4 and W6.")))
      add(11,by_name("r[0-9]+(lunge|asthmae)"),"0/1","Any recorded disease = 1",
          paste(yes,switch(co,CHARLS=paste("Waves 1-4 require negative responses for both chronic lung disease",
             "(DA007_5_, R1LUNGE-R4LUNGE) and asthma (DA007_14_, R1ASTHMAE-R4ASTHMAE)."),
                           ELSA="Require negative lung history at W2.","Any pre-entry positive also excludes.")))
      late <- switch(co,CHARLS=by_name("iyear(_w6_2023)?|da00[23]_[78]|da01[12]_[78]_w6_202[123]"),
                     ELSA=by_name("i?intdaty|hedi.*"),character())
      add(12,c(by_name("r[0-9]+(hearte|stroke|conhrtfe|iwy|iwendy|iwstat)|radyear|cvd_w.*|[k-s]c048|[m-s]c263"),late),
          "Diagnosis codes and calendar years","Heart disease or stroke, including HF where available. Years x1.",
          paste("First positive determines onset.",switch(co,
            CHARLS=paste("Verify CVD_w5 against da003_7/8 and da002_7/8 at W5 (iyear, fallback 2020).",
              "Verify CVD_w6_2021 to CVD_w6_2023 against da011_7/8 and da012_7/8 by sub-round.",
              "The single-visit W6 analysis uses iyear_w6_2023 where positive.",
              "Missing death year uses W2-4 reporting year if status=5."),
            ELSA=paste("Verify CVD_w11 from 22 raw cardiac, stroke and validity items (hediacan to hediiam10).",
              "Confirmed prior diagnoses take priority. For new reports and negative coding,",
              "require hediiam9 and hediiam10 each -1 or 0. Interview status 9 is unknown.",
              "Use positive iintdaty then intdaty (2023-2024), otherwise 2023 for observed CVD or PEF. No linked death in analysis."),
            HRS=paste("Pre-entry positives exclude. Same-year follow-up uses 0.5 y. Death without earlier diagnosis competes.",
              "In 2006 and 2008 kc048 and lc048 queried CHF in the past two years after a heart problem screen.",
              "Harmonized HRS Version D provides lifetime HF at W10-15 (r10conhrtfe-r15conhrtfe),",
              "checked against mc263-rc263 and hearte skip routing. W16 raw items do not extend follow-up.",
              "Raw HF codes are 1 yes, 5 no, 8 unknown and 9 refused. A skip alone does not establish absence."),
            SHARE="Pre-entry positives exclude. Death without earlier diagnosis competes.")))
    }
    if (co=="UKHLS") {
      add(1,"htpef","L/s","x60",pef)
      add(2,"htval","cm","x1",height)
      add(3,"htfev htfevfvc htfvc htfvc_sc","L and fraction","Use recorded htfevfvc x1, or x0.01 if >1.5",
          paste(ratio,"Verify against htfev divided by positive htfvc, using positive htfvc_sc if needed."))
      demog("confage nsex","Require positive age.")
      bmi("bmival")
      add(6,"b_smever b_smnow b_smcigs c_evrsmo e_smever e_smnow","1 yes, 2 no",
          "0 never, 1 former, 2 current",
          paste("B main then nurse. Ever=2 is never, ever=1 with now=2 is former and now=1 is current.",
                "W3 gaps use only C or E never responses. S17 uses C alone for these gaps. Negative and unresolved codes are missing. Cigarette frequency and E current status do not assign baseline smoking."))
      add(7,"a_hiqual_dv b_hiqual_dv c_hiqual_dv hiqual_dv","Qualification codes",
          "1/2 high, 3/4 middle, 5/9 low to 0, 1, 2 respectively",
          "Other codes missing. Prefer B/nurse/A at W2 or C/nurse/B/A at W3.")
      add(8,"b_sportsfreq b_sportact b_sports3freq b_wlk10m","Activity codes","0 active, 1 inactive",
          paste("Exclude negative codes. Active for frequency 1-2, score >=3 or mild frequency 1-2 with walk=1.",
                "Otherwise inactive for frequency 3-7, score 0-2 or walk 2-3. Unresolved responses remain missing."))
      hist <- "A history and B interval, plus C history and interval for W3 nurses. Any positive overrides negatives. Negative requires all relevant history items zero within A or C. Negative response codes are unknown."
      add(9,by_name("[abc]_hcondn?(14|16)"),"0/1","Items 16 and 14 to hypertension and diabetes",hist)
      add(10,by_name("omsysval|hscrp|chol|hdl|hba1c|cst3|icam1|vcam1|eng|ltbp2|ccl5|ccl14|f11|sell|pltp|nep|gdf_8|msr1|siglec1|proc"),
          "SBP mmHg, hsCRP mg/L, lipids mmol/L, HbA1c mmol/mol, Olink NPX",
          "Natural log of hsCRP, others x1",
          paste(crp,"Exclude nonpositive laboratory results except Olink. From the 184-protein serum panels",
            "(xproteo_ns), 15 pre-selected cardiorenal, vascular and inflammatory proteins use relative NPX.",
            "Exclude exact codes -43, -42, -41, -34, -33, -32, -31, -22, -21, -9, -8, -2, -1.",
            "CST3 is relative abundance. High below-detection fractions for LTBP2 and PLTP motivate a 13-protein sensitivity analysis."))
      add(11,by_name("[abc]_hcondn?(1|8|11)"),"0/1","Asthma, emphysema or chronic bronchitis",hist)
      add(12,by_name("[a-p]_hcond(n|code|new|ncode|ever)?([3-7]|96)|j_hcondn(heart|stroke)|[b-p]_intdaty_dv|wave"),
          "0/1, nurse wave and calendar years","Items 3-6 heart disease, 3 HF, 7 stroke. Years x1.",
          paste(hist,"After entry use W3-9 interval and W11-16 new/code items.",
                "W10 j_hcondever3-7,96 and j_hcondncode3-7,96 encode the same lifetime catch-up question.",
                "j_hcondnheart and j_hcondnstroke identify MI or stroke since the last interview.",
                "New entrants use j_hcondcode3-7,96 and j_hcond3-7,96.",
                "Positive overrides item 96. Otherwise require 96=1 or a complete zero component set for a negative.",
                "Exclude nonpositive years. Same-year follow-up uses 0.5 y. No linked death in analysis."))
    }
    if (co=="NHANES") {
      add(1,"SPXNPEF","mL/s","x0.06",pef)
      add(2,"BMXHT","cm","x1",height)
      add(3,"SPXNFEV1 SPXNFVC SPXNQFV1 SPXNQFVC","mL and ATS quality grades","FEV1 / FVC",
          paste("Require positive volumes.",ratio,"Require grades A-C for both FEV1 (SPXNQFV1) and FVC (SPXNQFVC)",
            "before calibration and classification. S14 tests A-B for FEV1 alone or both volumes and all grades A-F without restriction."))
      demog("RIDAGEYR RIAGENDR")
      bmi("BMXBMI")
      add(6,"SMQ020 SMQ040","Smoking codes","0 never, 1 former, 2 current",
          "SMQ020=2 never. If SMQ020=1, SMQ040=3 former and 1/2 current. Otherwise missing.")
      educ("DMDEDUC2","4/5 high, 3 middle, 1/2 low")
      add(8,"PAQ650 PAQ665","1/2","0 active if either yes, 1 inactive if both no",us)
      add(9,"BPQ020 DIQ010","1/2/3","1 yes, 2 no. Diabetes code 3 counted as no.",us)
      add(10,"BPXSY1 BPXSY2 LBXCRP LBXTC LBDHDD LBXGH LBXSCR",
          "SBP mmHg, CRP/lipids/creatinine mg/dL, HbA1c %",
          "Mean available SBP, natural log of CRP x10 (mg/L), others x1",paste(crp,"CRP available only in 2007-2010."))
      add(11,"MCQ010 MCQ160G MCQ160K","1/2","Asthma, emphysema or chronic bronchitis",paste(us,anypos))
      add(12,"NHANES__CYCLE MCQ160B MCQ160C MCQ160D MCQ160E MCQ160F MORTSTAT UCOD_LEADING PERMTH_EXM PERMTH_INT WTMEC2YR analysis_weight SDMVSTRA SDMVPSU",
          "Questionnaire codes, linked death status and cause, months, design variables",
          "PERMTH_EXM / 12 from MEC examination. S14 also tests PERMTH_INT / 12 from home interview. MEC weight / 3.",
          paste(us,anypos,"Exclude unlinked or nonpositive mortality follow-up. Death=1 with cause 1 or 5 is cardiovascular. Other deaths compete."))
    }
    if (co=="KNHANES") {
      add(1,"HE_pef","L/s","x60",pef)
      add(2,"HE_ht","cm","x1",height)
      add(3,"HE_fev1 HE_fvc HE_fev1fvc","L and fraction","Use supplied ratio x1",ratio)
      demog("age sex")
      bmi("HE_BMI")
      add(6,"BS3_1","Smoking codes","0 never, 1 former, 2 current",
          "Code 8 at age >=19 is never, 3 former, 1/2 current, 9 and other responses missing.")
      educ("edu","4 high, 3 middle, 1/2 low")
      absent(8,"No activity field in extract. No activity imputation.")
      add(9,"DI1_dg DE1_dg","0/1","x1",kr)
      add(10,"HE_sbp HE_chol HE_HDL_st2 HE_HbA1c HE_crea","SBP mmHg, lipids/creatinine mg/dL, HbA1c %",
          "x1","SBP outside 50-300 mmHg and unrecorded values are missing.")
      add(11,"DJ4_dg HE_PFTdr","0/1","Asthma or COPD",paste(kr,anypos))
      add(12,"year DI3_dg DI5_dg DI6_dg wt_pft kstrata psu","Year, 0/1, design variables",
          "Prevalent stroke, MI or angina. Pulmonary weight / 6.",paste(kr,anypos,"No mortality linkage. Missing weights remain missing."))
    }
    if (co=="LASI") {
      add(1,"pef","L/s","x60",pef)
      add(2,"r1mheight","m","x100",height)
      add(3,"fev1 fvc fev1fvc","L and %","Use supplied percentage x0.01",ratio)
      demog("r1agey ragender")
      bmi("r1mbmi")
      smoke("r1smokev r1smoken")
      educ("raeducl")
      add(8,"r1vgactx r1mdactx","Frequency codes","0 active, 1 inactive",
          "Active if either 1-3. Inactive if both 4-5. Other combinations are missing.")
      add(9,"r1hibpe r1diabe","0/1","x1",yes)
      add(10,"r1systo","mmHg","x1","SBP outside 50-300 mmHg is missing. No biomarker in extract.")
      add(11,"r1lunge","0/1","x1",yes)
      add(12,"r1hearte r1stroke r1wtresp","0/1, respondent weight","Prevalent heart disease or stroke. Weight x1.",
          paste(yes,anypos,"No mortality linkage. Interview year unavailable."))
    }
  }
  tab <- rbindlist(results)
  stopifnot(nrow(tab)==96L,all(table(tab$cohort,tab$domain)==1L),!anyNA(tab))
  write_result(tab,"table_s1_variable_provenance_8cohorts")
  invisible(tab)
}



# ---- Descriptives ----
# All denominators are people. Summaries use observed values before imputation.
table1_pef <- function(inc) {
  stopifnot(!anyNA(inc$pef_cat4),!anyDuplicated(inc,by=c("cohort","id")))
  group <- factor(inc$pef_cat4,levels=sort(unique(inc$pef_cat4)))
  ix <- c(list(seq_len(nrow(inc))),split(seq_len(nrow(inc)),group))
  names(ix) <- c("overall","pef_ge100","pef_80_99","pef_60_79","pef_lt60")
  rows <- list()
  max_smd <- function(x,binary) {
    by_group <- lapply(ix[-1],function(i) na.omit(x[i]))
    avg <- vapply(by_group,mean,numeric(1))
    v <- if(binary) avg*(1-avg) else vapply(by_group,var,numeric(1))
    max(combn(4L,2L,FUN=function(j) abs(diff(avg[j]))/sqrt(mean(v[j]))))
  }
  add <- function(key,label,x,stat="Mean (SD)",category=NULL,omnibus=NULL) {
    # Binary proportions use their observed denominators. Nominal P values
    # refer to the whole variable. SMDs are level-specific binary contrasts.
    binary <- stat=="n (%)"
    smd <- pval <- NA_real_
    test <- NA_character_
    if(binary) {
      test <- "Pearson chi-square"
      pval <- chisq.test(table(group,if(is.null(omnibus)) x else omnibus))$p.value
      smd <- max_smd(as.numeric(x),TRUE)
    } else if(stat=="Mean (SD)") {
      test <- "Welch ANOVA"
      pval <- oneway.test(x~group)$p.value
      smd <- max_smd(x,FALSE)
    } else if(stat=="Median [IQR]") {
      test <- "Kruskal-Wallis"
      pval <- kruskal.test(x~group)$p.value
      smd <- max_smd(log(x),FALSE)
    } else if(stat=="Per 1000 person-years") {
      test <- "Poisson rate score"
      events <- tapply(x,group,sum)
      years <- tapply(inc$follow_years,group,sum)
      expected <- years*sum(events)/sum(years)
      pval <- pchisq(sum((events-expected)^2/expected),length(events)-1L,lower.tail=FALSE)
    }
    display <- vapply(ix,function(i) {
      z <- na.omit(x[i])
      switch(stat, "N"=as.character(length(z)),
        "Mean (SD)"=sprintf("%.1f (%.1f)",mean(z),sd(z)),
        "n (%)"=sprintf("%d (%.1f)",sum(z),100*mean(z)),
        "Median [IQR]"=sprintf("%.2f [%.2f, %.2f]",median(z),quantile(z,.25),quantile(z,.75)),
        "Person-years"=sprintf("%.1f",sum(z)),
        "Per 1000 person-years"=sprintf("%.2f",1000*sum(z)/sum(inc$follow_years[i])))
    },character(1))
    denom <- vapply(ix,function(i) sum(!is.na(x[i])),integer(1))
    names(denom) <- paste0(names(ix),"_n")
    rows[[length(rows)+1L]] <<- cbind(
      data.table(variable=key,characteristic=label,category=if(is.null(category)) NA_character_ else category,
                 statistic=stat),as.data.table(as.list(display)),
      data.table(max_abs_smd=smd,p=pval,test=test),as.data.table(as.list(denom)))
  }
  add("n","Participants",inc$id,"N")
  add("age","Age, years",inc$age)
  add("sex_cat","Female",inc$sex_num==0,"n (%)")
  add("height_cm","Height, cm",inc$height_cm)
  add("pef_lmin","Peak expiratory flow, L/min",inc$pef_lmin)
  add("pef_pct_pred","Peak expiratory flow, % predicted",inc$pef_pct_pred)
  add("bmi","Body mass index, kg/m^2",inc$bmi)
  for (v in c("smoke_cat","educ_cat")) {
    z <- inc[[v]]
    for (lev in sort(unique(z))) add(v,if(v=="smoke_cat") "Smoking" else "Education",
      z==lev,"n (%)",sub("^[0-9]_","",lev),z)
  }
  add("pa_cat","Physical inactivity",inc$pa_cat=="1_Inactive","n (%)")
  add("htn_num","Hypertension",inc$htn_num,"n (%)")
  add("dm_num","Diabetes",inc$dm_num,"n (%)")
  add("sbp","Systolic blood pressure, mmHg",inc$sbp)
  add("log_crp","hsCRP / CRP, mg/L",exp(inc$log_crp),"Median [IQR]")
  add("follow_years","Follow-up, years",inc$follow_years)
  add("person_years","Total follow-up",inc$follow_years,"Person-years")
  add("event_cvd","Incident cardiovascular disease",inc$event_cvd,"n (%)")
  add("incidence_rate","Incidence rate",inc$event_cvd,"Per 1000 person-years")
  z <- rbindlist(rows)
  z[,p_display:=fcase(is.na(p),NA_character_,p<.001,"<0.001",default=sprintf("%.3f",p))]
  z[,smd_scale:=fcase(variable=="log_crp","Natural logarithm",statistic=="n (%)","Proportion",
                     statistic=="Mean (SD)","Original units")]
  z[]
}

missingness_by_sample <- function(d,pop) {
  methods <- c(bmi="pmm",smoke_cat="polyreg",educ_cat="polyreg",
               pa_cat="logreg",htn_num="logreg",dm_num="logreg")
  cols <- c(core,"height_cm","pef_lmin","pef_pct_pred","sbp","log_crp","cysc","fev1_fvc",
    switch(pop,incident=c("event_cvd","follow_years","follow_heart","follow_stroke","follow_hf"),
                landmark=c("pef_pct_pred_landmark","event_cvd","follow_years_post_landmark"),
                mortality=c("event_cvd_mort","event_all_mort","follow_years","analysis_weight"),
                calibration=c("prevalent_cvd","analysis_weight")))
  use_mi <- pop %in% c("incident","landmark")
  tab <- d[,{
    keys <- if(cohort[1]=="KNHANES") setdiff(core,"pa_cat") else core
    absent <- vapply(.SD,function(v) sum(is.na(v)),integer(1))
    cc8 <- sum(complete.cases(.SD[,core,with=FALSE]))
    complete_covariates <- complete.cases(.SD[,keys,with=FALSE])
    weighted <- cohort[1] %in% c("NHANES","KNHANES")
    cca <- if(weighted) sum(complete_covariates & analysis_weight>0,na.rm=TRUE) else sum(complete_covariates)
    imputed <- names(absent) %in% names(methods) & use_mi
    meth <- fcase(absent==0L,"Complete by design",absent==.N,"Not collected",
                  imputed,unname(methods[names(absent)]),default="Not imputed")
    note <- fcase(names(absent)=="pa_cat" & cohort[1]=="CHARLS",
        "Wave 1 activity questions went to a random household subsample (~50%). MCAR by design for non-selection. Other gaps may reflect nonresponse.",
      absent==.N,"Unavailable in this analytic extract or wave.",
      absent==0L,"All values observed in this sample.",
      imputed,"Within-cohort imputation assumes missing at random conditional on the predictors.",
      names(absent) %chin% c("sbp","log_crp","cysc","fev1_fvc"),
        "Available measurements only. Assay, visit or examination coverage varies.",
      names(absent)=="analysis_weight","No valid examination weight. Excluded from weighted models.",
      startsWith(names(absent),"follow_"),"No valid assessment for this endpoint.",
      default="Observed values only. Missingness mechanism unknown.")
    .(population=pop,variable=names(absent),n=.N,observed_n=.N-absent,missing_n=absent,
      missing_pct=100*absent/.N,core_cc_n=cc8,core_cc_pct=100*cc8/.N,
      available_covariate_cc_n=sum(complete_covariates),weight_required=weighted,
      model_cc_n=cca,model_cc_pct=100*cca/.N,model_covariates=paste(keys,collapse="+"),
      imputation_method=meth,missingness_note=note)
  },by=cohort,.SDcols=cols]
  if(pop=="incident") {
    entry <- d[cohort=="UKHLS",.(n=.N,complete=sum(complete.cases(.SD)),
             pa=sum(is.na(pa_cat)),smoke=sum(is.na(smoke_cat))),by=w0,.SDcols=core][order(w0)]
    stopifnot(identical(as.integer(entry$w0),2:3))
    note <- sprintf(paste("Wave 2 entry, %d of %d complete cases. Wave 3 entry, %d of %d complete cases,",
             "%d missing Wave 2 activity and %d missing smoking. Wave 3 entry contributes to imputation",
             "under the within-cohort missing-at-random assumption."),
             entry$complete[1],entry$n[1],entry$complete[2],entry$n[2],entry$pa[2],entry$smoke[2])
    tab[cohort=="UKHLS" & variable %chin% c("smoke_cat","pa_cat"),missingness_note:=note]
  }
  tab[]
}

spirometry_source <- function(co) {
  fcase(co=="ELSA","HTFEV / HTFVC proxy. Same-blow origin unverified",
        co=="NHANES","SPXNFEV1 / SPXNFVC",co=="UKHLS","Recorded HTFEVFVC",
        co=="LASI","Recorded FEV1FVC",co=="KNHANES","Recorded HE_fev1fvc")
}

cohort_architecture <- function(inc,mort,cal) {
  key <- data.table(
    cohort=c("CHARLS","ELSA","HRS","KNHANES","LASI","NHANES","SHARE","UKHLS"),
    country_region=c("China","England","United States","South Korea","India",
                     "United States","Europe and Israel","United Kingdom"),
    pef_device=c("Everpure peak flow meter","Vitalograph Escort spirometer at entry, device changed at wave 6",
                 "Mini-Wright peak flow meter","Model 2130 or Vyntus Spiro spirometer",
                 "Field spirometer","Ohio 822/827 spirometer","Mini-Wright peak flow meter",
                 "NDD Easy On-PC or Vitalograph Escort spirometer"),
    pef_native_unit=c("L/min","L/min at waves 2 and 4, L/s at waves 6 and 11","L/min","L/s","L/s","mL/s","L/min","L/s"),
    pef_unit="L/min")
  d <- rbindlist(list(inc,mort,cal[cohort %chin% c("KNHANES","LASI")]),fill=TRUE,use.names=TRUE)
  sums <- d[,{
    label <- cohort[1]
    baseline <- switch(label,LASI="2017-2018 (Sikkim 2020-2021)",NHANES="2007-2012",
                       paste(range(baseline_year),collapse="-"))
    end <- if(label=="NHANES") "2007-2019" else if (label %in% c("LASI","KNHANES")) "Cross-sectional" else
      paste(min(baseline_year),floor(max(baseline_year+follow_years)),sep="-")
    .(population=if(label=="NHANES") "mortality" else if(label %in% c("LASI","KNHANES"))
      "calibration" else "incident",n=.N,baseline_years=baseline,follow_up_years=end,
      age_mean=mean(age),age_sd=sd(age),female_pct=100*mean(sex_num==0),
      pef_lmin_mean=mean(pef_lmin),pef_lmin_sd=sd(pef_lmin),
      pef_pct_pred_mean=mean(pef_pct_pred),pef_pct_pred_sd=sd(pef_pct_pred),
      low_pef_pct=100*mean(pef_pct_pred<80),person_years=sum(follow_years),
      median_follow_years=median(follow_years),incident_cvd=sum(event_cvd),
      cvd_deaths=sum(event_cvd_mort),all_deaths=sum(event_all_mort))
  },by=cohort]
  spi <- cal[,.(calibration_n=.N,prevalent_cvd_n=sum(prevalent_cvd),
    low_pef_n=sum(pef_pct_pred<80),low_pef_gold_n=sum(pef_pct_pred<80 & non_obstructive_gold==1),
    low_pef_gold_pct=100*mean(non_obstructive_gold[pef_pct_pred<80]),
    low_pef_lln_pct=100*mean(non_obstructive_lln[pef_pct_pred<80]),
    low_pef_silent_obstruction_pct=100*mean(non_obstructive_gold[pef_pct_pred<80]==0),
    silent_obstruction_n=sum(non_obstructive_gold==0),
    silent_obstruction_pct=100*mean(non_obstructive_gold==0)),by=cohort]
  out <- merge(merge(sums,key,by="cohort"),spi,by="cohort",all.x=TRUE)
  out[,':='(spirometry_available=!is.na(calibration_n),ratio_source=spirometry_source(cohort))]
  setcolorder(out,c("cohort","country_region","population","n","baseline_years","follow_up_years",
                    "pef_device","pef_native_unit","pef_unit","spirometry_available"))
  out[]
}

calibration_counts <- function(cal) {
  stopifnot(all(cal$non_obstructive_gold==(cal$fev1_fvc>=.70)),
            all(cal$non_obstructive_lln==(cal$fev1_fvc_z>= -1.645)))
  tab <- rbindlist(lapply(c("pef_cat4","pef_lt80"),function(ex) {
    cal[,.(exposure=ex,n=.N,gold_ge70_n=sum(non_obstructive_gold==1L),
      gold_lt70_n=sum(non_obstructive_gold==0L),gold_ge70_pct=100*mean(non_obstructive_gold),
      gold_lt70_pct=100*mean(non_obstructive_gold==0L),lln_ge_n=sum(non_obstructive_lln==1L),
      lln_lt_n=sum(non_obstructive_lln==0L),lln_ge_pct=100*mean(non_obstructive_lln),
      lln_lt_pct=100*mean(non_obstructive_lln==0L)),by=.(cohort,category=get(ex))]
  }))
  setcolorder(tab,c("cohort","exposure","category"))
  tab[,ratio_source:=spirometry_source(cohort)]
  setorder(tab,cohort,exposure,category)
  stopifnot(nrow(tab)==30L,all(tab$gold_ge70_n+tab$gold_lt70_n==tab$n),
            all(tab$lln_ge_n+tab$lln_lt_n==tab$n),all(tab[,sum(n),by=exposure]$V1==nrow(cal)))
  tab[]
}

descriptives <- function(inc,mort,cal,land) {
  s2 <- rbindlist(list(missingness_by_sample(inc,"incident"),missingness_by_sample(mort,"mortality"),
    missingness_by_sample(cal,"calibration"),missingness_by_sample(land,"landmark")))
  s3 <- cohort_architecture(inc,mort,cal)
  stopifnot(uniqueN(s2$cohort)==8L,nrow(s3)==8L,all(s2$n==s2$missing_n+s2$observed_n),
            all(s2$missing_n[s2$imputation_method=="Not collected"]==s2$n[s2$imputation_method=="Not collected"]))
  write_result(table1_pef(inc),"table1_baseline_by_pef_cat4")
  write_result(s2,"table_s2_missingness_audit_8cohorts")
  write_result(s3,"table_s3_cohort_overview_8cohorts")
  write_result(calibration_counts(cal),"spirometry_calibration_summary")
  writeLines(c(
    "Table 1 uses non-missing observations for each characteristic and pairwise standardized differences.",
    "The denominator columns report the number with data per category. Smoking and education tests are omnibus.",
    "SMD is the maximum absolute difference in means divided by the square root of the average group variance.",
    "The incidence rate score test uses person-time and a common null Poisson rate across categories.",
    "S2 distinguishes eight-covariate completeness, available covariate completeness and model eligibility after required weights.",
    "Not collected denotes structural absence in this baseline extract. Other samples do not undergo imputation.",
    "CHARLS activity sampling design, harmonized codebook p. 164 https://charls.pku.edu.cn/en/team/Codebook.pdf#page=165",
    "CHARLS household selection for DA051 https://charls.pku.edu.cn/sj/jiahuwenjuan2013.pdf#page=91",
    "S3 follow-up years extend from earliest entry to last observed endpoint or censoring in the analytic sample.",
    "NHANES years are survey cycle and public mortality linkage periods. LASI years are survey-wide dates from https://www.iipsindia.ac.in/content/LASI-data",
    "ELSA W2 and W4 peak FEV and FVC values may come from separate blows. The supplied summary fields do not allow a same-blow check.",
    "ELSA uses a new spirometer at W6 and W11. Interpret cross-wave trajectories cautiously. See section 4.5 of the ELSA guide.",
    "https://doc.ukdataservice.ac.uk/doc/5050/mrdoc/pdf/5050_elsa_waves_2_4_6_8_9_11_health_visit_data_user_guide.pdf#page=15",
    "S3 describes study protocols. Individual instrument identifiers are unavailable.",
    "CHARLS device https://www.frontiersin.org/journals/public-health/articles/10.3389/fpubh.2021.706524/full",
    "HRS, SHARE and ELSA https://hrs.isr.umich.edu/sites/default/files/biblio/Collecting%20PM-Bio%20Data_DocumentationReport.pdf#page=7",
    "KNHANES spirometry https://pmc.ncbi.nlm.nih.gov/articles/PMC10086381/",
    "LASI spirometry https://www.iipsindia.ac.in/sites/default/files/LASI_India_Report_2020_compressed.pdf#page=621",
    "NHANES spirometry https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2011/DataFiles/SPX_G.htm",
    "SHARE device https://www.share-project.org/uploads/tx_sharepublications/WP_Series_45_2019_Scales_and_Multi-Item_Indicators.pdf#page=17",
    "UKHLS nurse spirometry https://doc.ukdataservice.ac.uk/doc/7251/mrdoc/pdf/7251_nurse_user_guide.pdf#page=20",
    "Calibration counts and percentages for obstruction and prevalence use calibration participants, including those with prevalent CVD.",
    "The other S3 characteristics refer to the indicated primary sample. All descriptive counts and means are unweighted."
  ),"internal_audit/descriptive_methods.txt")
  invisible(NULL)
}

# Recalculate key counts from disk exports independently of the table builders.
audit_descriptives <- function(inc,mort,cal,land,panel,check) {
  load_table <- function(nm) fread(file.path("results",paste0(nm,".csv")),na.strings=c("","NA"))
  t1 <- load_table("table1_baseline_by_pef_cat4")
  s2 <- load_table("table_s2_missingness_audit_8cohorts")
  s3 <- load_table("table_s3_cohort_overview_8cohorts")
  spi <- load_table("spirometry_calibration_summary")
  cols <- c("overall","pef_ge100","pef_80_99","pef_60_79","pef_lt60")
  idx <- list(rep(TRUE,nrow(inc)),inc$pef_pct_pred>=100,inc$pef_pct_pred>=80 & inc$pef_pct_pred<100,
              inc$pef_pct_pred>=60 & inc$pef_pct_pred<80,inc$pef_pct_pred<60)
  for(i in seq_along(cols)) {
    z <- inc[idx[[i]]]
    value <- function(var) t1[variable==var,get(cols[i])]
    stopifnot(as.integer(value("n"))==nrow(z),
      as.integer(sub(" .*","",value("event_cvd")))==sum(z$event_cvd),
      abs(as.numeric(value("person_years"))-sum(z$follow_years))<=.051,
      abs(as.numeric(value("incidence_rate"))-1000*sum(z$event_cvd)/sum(z$follow_years))<=.0051)
    for(v in intersect(t1$variable,names(z))) {
      denom <- t1[variable==v,get(paste0(cols[i],"_n"))]
      stopifnot(all(denom==sum(!is.na(z[[v]]))))
    }
  }
  check(nrow(t1)==22L && all(t1[!is.na(test),between(p,0,1)]) &&
        all(t1[!is.na(smd_scale),is.finite(max_abs_smd) & max_abs_smd>=0]),
        "Table 1 observed denominators, incidence, person-time and group contrasts")
  sets <- list(incident=inc,landmark=land,calibration=cal,mortality=mort)
  meth <- c(bmi="pmm",smoke_cat="polyreg",educ_cat="polyreg",
            pa_cat="logreg",htn_num="logreg",dm_num="logreg")
  for(sample_name in names(sets)) {
    d <- sets[[sample_name]]
    for(co in unique(d$cohort)) {
      m <- s2[cohort==co & population==sample_name]
      rows <- d[cohort==co]
      stopifnot(all(core %chin% m$variable),all(m$n==nrow(rows)),
                all(m$core_cc_n==nrow(cc(rows))),all(m$missing_n==vapply(m$variable,
                  function(v) sum(is.na(rows[[v]])),integer(1))))
      if(sample_name %in% c("incident","landmark")) {
        gap <- m[variable %in% names(meth) & missing_n>0]
        stopifnot(all(gap$imputation_method==meth[gap$variable]))
      }
    }
  }
  check(!anyDuplicated(s2,by=c("population","cohort","variable")) &&
        all(s2$n==s2$observed_n+s2$missing_n) &&
        all(abs(s2$missing_pct-100*s2$missing_n/s2$n)<1e-8) &&
        all(abs(s2$core_cc_pct-100*s2$core_cc_n/s2$n)<1e-8) &&
        any(grepl("MCAR",s2[cohort=="CHARLS" & variable=="pa_cat",missingness_note])) &&
        any(grepl("Wave 3",s2[cohort=="UKHLS" & variable=="pa_cat",missingness_note])),
        "S2 missing data and imputation methods, including household and wave coverage")
  for(j in seq_len(nrow(spi))) {
    g <- cal$cohort==spi$cohort[j] & cal[[spi$exposure[j]]]==spi$category[j]
    stopifnot(sum(g)==spi$n[j],sum(cal$fev1_fvc[g]>=.7)==spi$gold_ge70_n[j],
              sum(cal$fev1_fvc_z[g]>= -1.645)==spi$lln_ge_n[j])
  }
  for(co in unique(cal$cohort)) {
    row <- s3[cohort==co]
    low <- cal[cohort==co & pef_pct_pred<80]
    stopifnot(row$low_pef_n==nrow(low),row$low_pef_gold_n==sum(low$fev1_fvc>=.7),
      abs(row$low_pef_gold_pct-100*mean(low$fev1_fvc>=.7))<1e-8,
      abs(row$silent_obstruction_pct-100*mean(cal[cohort==co,fev1_fvc]<.7))<1e-8)
  }
  check(nrow(spi)==30L && !anyDuplicated(spi,by=c("cohort","exposure","category")) &&
        all(spi$gold_ge70_n+spi$gold_lt70_n==spi$n) && all(spi$lln_ge_n+spi$lln_lt_n==spi$n) &&
        all(spi[,sum(n),by=exposure]$V1==nrow(cal)),
        "S3 and spirometry cross-tabulations reproduce fixed-ratio and LLN counts")
  fit <- load_table("pillar3_discontinuous_trajectory")
  curves <- load_table("figure_trajectory_curve_data")
  support <- fread("internal_audit/pillar3_event_support.csv")
  for(t in c("Full_Minimal","Complete_Case","MICE_m20")) {
    d <- if(t=="Complete_Case") cc(panel) else panel
    cases <- d[ever_incident_cvd==1]
    members <- uniqueN(cases,by=c("cohort","id"))
    est <- fit[track==t & analysis=="case_segmented" & cohort=="Pooled"]
    matched <- fit[track==t & analysis=="matched_segmented" & cohort=="Pooled"]
    spec <- support[track==if(t=="MICE_m20") "Full_Minimal" else t]
    stopifnot(nrow(est)==8L,all(est$n==members),all(est$n_obs==nrow(cases)),
      sum(spec$cases)==members,all(spec$max_abs_age_gap<=5),
      all(matched$n==2L*matched$n_cases),all(matched$n_cases==sum(spec$matched_pairs)))
    for(s in c("pef_pct_pred","pef_lmin")) {
      for(flag in 0:1) {
        c0 <- curves[track==t & outcome_scale==s & ever_incident_cvd==flag]
        a <- matched[outcome_scale==s]
        jump <- a[term==if(flag==1L) "case_acute_cvd_jump" else "control_acute_cvd_jump",beta]
        at0 <- c0[time_rel_cvd==0]
        stopifnot(nrow(c0)==22L,setequal(c0$time_rel_cvd,-10:10),nrow(at0)==2L,length(jump)==1L,
          abs(at0[segment=="post",predicted]-at0[segment=="pre",predicted]-jump)<1e-7)
      }
    }
  }
  mi <- fit[track=="MICE_m20"]
  check(nrow(fit)==832L && nrow(mi)==48L && all(mi$m==20L) &&
        all(abs(mi$se^2-mi$U_bar-1.05*mi$B)<1e-8) && all(abs(mi$Q_bar-mi$beta)<1e-8) &&
        all(fit$lower<=fit$beta & fit$beta<=fit$upper & fit$n_obs>=fit$n) &&
        all(grepl("height_cm",fit[outcome_scale=="pef_lmin",adjustment])),
        "Pillar 3 double-scale mixed models, matching, visit counts and Rubin totals")
  check(nrow(curves)==264L && all(curves$lower<=curves$predicted & curves$predicted<=curves$upper) &&
        all(curves$n<=curves$n_obs) && all(is.na(curves$empirical_mean)==(curves$n==0L)),
        "Both one-sided trajectory predictions agree with fitted case and control jumps")
  invisible(NULL)
}



# ---- Pillar3 ----
# Repeated PEF before and after first CVD report. For risk-set matches
# the same person may contribute two roles with distinct random intercepts.
p3_samples <- function(panel,complete) {
  keep <- c("id","cohort","wave","baseline_year","age","sex_cat","sex_num","height_cm",
    "educ_cat","smoke_cat","pa_cat","bmi","htn_num","dm_num","pef_pct_pred","pef_lmin",
    "time_from_baseline","ever_incident_cvd","follow_years","last_cvd_assessment",
    "time_rel_cvd","pre_cvd_time","acute_cvd_jump","post_cvd_time")
  x <- panel[,..keep]
  if(complete) x <- cc(x)
  setorder(x,cohort,id,wave)
  x[,person:=.GRP,by=.(cohort,id)]
  stopifnot(setequal(x$cohort,c("CHARLS","HRS","ELSA","SHARE")),
            !anyDuplicated(x,by=c("person","wave")),all(x$ever_incident_cvd %in% 0:1),
            x[ever_incident_cvd==1,all(pre_cvd_time==pmin(time_rel_cvd,0) &
                  acute_cvd_jump==(time_rel_cvd>=0) & post_cvd_time==pmax(time_rel_cvd,0))])
  support <- x[,.(cohort=cohort[1],case=ever_incident_cvd[1],
                  n_visits=uniqueN(time_from_baseline),
                  pre=uniqueN(time_rel_cvd[which(time_rel_cvd<0)]),
                  at=sum(time_rel_cvd==0,na.rm=TRUE),
                  post=uniqueN(time_rel_cvd[which(time_rel_cvd>0)])),by=person]
  stopifnot(all(support$n_visits>=2L),all(support[case==1,pre>=1L]))
  counts <- support[case==1,.(cases=.N,repeat_pre=sum(pre>=2),at_index=sum(at>0),
                    any_strictly_after=sum(post>0),repeat_strictly_after=sum(post>=2),
                    repeat_at_or_after=sum(at+post>=2),pre_only=sum(at+post==0)),by=cohort]
  extra <- x[ever_incident_cvd==1 & post_cvd_time>0,
             .(post_observations=.N,distinct_positive_years=uniqueN(post_cvd_time),
               first_post_year=min(post_cvd_time),last_post_year=max(post_cvd_time)),by=cohort]
  base <- x[time_from_baseline==0]
  stopifnot(nrow(base)==uniqueN(x$person),!anyNA(base$last_cvd_assessment))
  # Greedy nearest age within cohort and sex, 5-year caliper. Later case
  # times are matched first as they have fewer eligible controls. Ties use
  # proximity of baseline year followed by stable participant order.
  pairs <- base[,{
    ca <- which(ever_incident_cvd==1)
    ct <- which(ever_incident_cvd==0)
    available <- last_cvd_assessment[ct]
    ctl_age <- age[ct]
    ctl_year <- baseline_year[ct]
    selected <- rep(NA_integer_,length(ca))
    for(j in order(-follow_years[ca],person[ca])) {
      u <- ca[j]
      ok <- which(available>=follow_years[u] & abs(ctl_age-age[u])<=5)
      if(!length(ok)) next
      pick <- ok[which.min(100*abs(ctl_age[ok]-age[u])+abs(ctl_year[ok]-baseline_year[u]))]
      selected[j] <- ct[pick]
      available[pick] <- -1
    }
    .(case_id=person[ca],control_id=person[selected],index=follow_years[ca],
      age_gap=abs(age[ca]-age[selected]),censor=last_cvd_assessment[selected])
  },by=.(cohort,sex_num)][!is.na(control_id)]
  stopifnot(all(pairs$age_gap<=5),!anyDuplicated(pairs$case_id),!anyDuplicated(pairs$control_id),
            all(pairs$censor>=pairs$index))
  matched <- x[person %in% c(pairs$case_id,pairs$control_id)]
  matched[ever_incident_cvd==0,time_rel_cvd:=time_from_baseline-pairs$index[match(person,pairs$control_id)]]
  matched[,':='(pre_cvd_time=pmin(time_rel_cvd,0),acute_cvd_jump=as.integer(time_rel_cvd>=0),
                 post_cvd_time=pmax(0,time_rel_cvd))]
  stopifnot(!anyNA(matched$time_rel_cvd),uniqueN(matched$person)==2L*nrow(pairs))
  # Classify both members on the case's time scale without rematching.
  limits <- matched[,.(first=min(time_rel_cvd),last=max(time_rel_cvd)),by=person]
  spanning <- limits[first<0 & last>=0,person]
  strict <- limits[first<0 & last>0,person]
  pairs[,':='(spans=case_id %in% spanning & control_id %in% spanning,
              strict_both=case_id %in% strict & control_id %in% strict)]
  stopifnot(!any(pairs$strict_both & !pairs$spans))
  diag <- merge(merge(counts,extra,by="cohort",all.x=TRUE),
                pairs[,.(matched_pairs=.N,spanning_report_pairs=sum(spans),
                         strict_pre_post_pairs=sum(strict_both),
                         mean_abs_age_gap=mean(age_gap),max_abs_age_gap=max(age_gap)),by=cohort],
                by="cohort",all.x=TRUE)
  list(support=diag,pairs=pairs,samples=list(
    case_segmented=x[ever_incident_cvd==1],
    case_control_all_visits=x,
    case_control_pre_cvd=x[ever_incident_cvd==0 |
         (time_rel_cvd<0 & person %in% support[case==1 & pre>=2,person])],
    matched_segmented=matched))
}

# One contribution per person per observed year. Retain empty year bins
# and distinguish the interview year from subsequent follow-up.
p3_yearly_support <- function(x,track_name) {
  stopifnot(all(x$time_rel_cvd==round(x$time_rel_cvd)))
  obs <- x[between(time_rel_cvd,-10,10),
           .(lmin=mean(pef_lmin),pct=mean(pef_pct_pred),visits=.N),
           by=.(ever_incident_cvd,person,time_rel_cvd)]
  emp <- obs[,.(n_participants=.N,n_visits=sum(visits),empirical_mean_lmin=mean(lmin),
                empirical_mean_pct=mean(pct)),by=.(ever_incident_cvd,time_rel_cvd)]
  z <- emp[CJ(ever_incident_cvd=1:0,time_rel_cvd=-10:10,sorted=FALSE),
           on=.(ever_incident_cvd,time_rel_cvd)]
  z[is.na(n_participants),':='(n_participants=0L,n_visits=0L)]
  z[,.(track=track_name,group=ifelse(ever_incident_cvd==1,"Incident CVD","Matched never-CVD"),
       time_rel_cvd,segment=ifelse(time_rel_cvd<0,"pre","at_or_post"),
       exact_segment=fcase(time_rel_cvd<0,"pre",time_rel_cvd==0,"at_report",default="strictly_post"),
       n_participants,n_visits,empirical_mean_lmin,empirical_mean_pct)]
}

# At each index time, a future case remains eligible only until their
# own first report. Selecting them as a control leaves their case role intact.
p3_riskset_sample <- function(x) {
  base <- x[time_from_baseline==0]
  stopifnot(nrow(base)==uniqueN(x$person),!anyDuplicated(base$person),
            !is.unsorted(base$person),all(base$follow_years>0))
  pairs <- base[,{
    ca <- which(ever_incident_cvd==1L)
    available <- rep(TRUE,.N)
    selected <- rep(NA_integer_,length(ca))
    for(j in order(-follow_years[ca],person[ca])) {
      u <- ca[j]
      idx_t <- follow_years[u]
      ok <- which(available & abs(age-age[u])<=5 &
             ((ever_incident_cvd==0L & last_cvd_assessment>=idx_t) |
              (ever_incident_cvd==1L & follow_years>idx_t)))
      if(!length(ok)) next
      pick <- ok[which.min(100*abs(age[ok]-age[u])+abs(baseline_year[ok]-baseline_year[u]))]
      selected[j] <- pick
      available[pick] <- FALSE
    }
    .(case_id=person[ca],control_id=person[selected],idx_t=follow_years[ca],
      age_gap=abs(age[ca]-age[selected]),future=ever_incident_cvd[selected]==1L,
      own_follow_years=follow_years[selected],last_assessed=last_cvd_assessment[selected])
  },by=.(cohort,sex_num)][!is.na(control_id)]
  stopifnot(all(pairs$age_gap<=5),all(pairs$case_id!=pairs$control_id),
            !anyDuplicated(pairs$case_id),!anyDuplicated(pairs$control_id),
            pairs[future==TRUE,all(own_follow_years>idx_t)],
            pairs[future==FALSE,all(last_assessed>=idx_t)])
  members <- rbindlist(list(pairs[,.(person=case_id,idx_t,group_case=1L)],
                            pairs[,.(person=control_id,idx_t,group_case=0L)]))
  members[,pair_member_id:=.I]
  d <- x[members,on="person",allow.cartesian=TRUE]
  d <- d[group_case==1L | ever_incident_cvd==0L | time_from_baseline<follow_years]
  d[,time_rel_cvd:=time_from_baseline-idx_t]
  d[,':='(pre_cvd_time=pmin(time_rel_cvd,0),acute_cvd_jump=as.integer(time_rel_cvd>=0),
          post_cvd_time=pmax(0,time_rel_cvd))]
  stopifnot(!anyNA(d$time_rel_cvd),uniqueN(d$pair_member_id)==2L*nrow(pairs),
            d[group_case==0L & ever_incident_cvd==1L,all(time_from_baseline<follow_years)],
            d[group_case==1L,all(ever_incident_cvd==1L & follow_years==idx_t)])
  summary <- pairs[,.(matched_pairs=.N,future_case_controls_n=sum(future),
                      never_cvd_controls_n=sum(!future)),by=cohort]
  summary <- merge(summary,d[,.(n_unique_people=uniqueN(person),n_visits=.N),by=cohort],by="cohort")
  list(matched=d,summary=summary)
}

# Exact Gaussian random-intercept REML for all observed and imputed fits.
# For m observations per person, the inverse of I + lambda * 11' is
# I - lambda/(1+m*lambda) * 11'. Group cross-products once by visit count.
# Check this scalar profile against lmer in every observed-data fit.
p3_profile <- function(X,y,person) {
  A <- cbind(X,y)
  G <- crossprod(A)
  sums <- rowsum(A,person,reorder=FALSE)
  size <- sums[,1L]
  sizes <- sort(unique(size))
  freq <- tabulate(match(size,sizes),nbins=length(sizes))
  blocks <- vapply(sizes,function(m)
    as.numeric(crossprod(sums[size==m,,drop=FALSE])),numeric(length(G)))
  p <- ncol(X)
  df <- nrow(X)-p
  profile <- function(raw,extract=FALSE) {
    lambda <- exp(raw)
    U <- chol(G-matrix(blocks %*% (lambda/(1+sizes*lambda)),nrow(G)))
    sigma2 <- U[p+1L,p+1L]^2/df
    crit <- sum(freq*log1p(sizes*lambda))+2*sum(log(diag(U)[seq_len(p)]))+
            df*(log(2*pi)+1+log(sigma2))
    if(!extract) return(crit)
    T <- U[seq_len(p),seq_len(p)]
    list(b=setNames(backsolve(T,U[seq_len(p),p+1L]),colnames(X)),V=chol2inv(T)*sigma2,
         residual_sd=sqrt(sigma2),intercept_sd=sqrt(lambda*sigma2),criterion=crit)
  }
  opt <- optimize(profile,c(-16,16),tol=1e-8)
  stopifnot(abs(opt$minimum)<15.99)
  profile(opt$minimum,TRUE)
}

p3_contrasts <- function(model,coefficients) {
  seg <- list(pre_cvd_slope=c(pre_cvd_time=1),acute_cvd_jump=c(acute_cvd_jump=1),
              post_cvd_slope=c(post_cvd_time=1),
              post_minus_pre_slope=c(post_cvd_time=1,pre_cvd_time=-1))
  if(startsWith(model,"matched_")) {
    prefix <- if(model=="matched_risk_set") "group_case:" else "ever_incident_cvd:"
    effects <- lapply(seg,function(z) setNames(z,paste0(prefix,names(z))))
    ctrl <- setNames(seg,paste0("control_",names(seg)))
    case <- setNames(Map(c,seg,effects),paste0("case_",names(seg)))
    diff <- setNames(effects,paste0("case_minus_control_",names(seg)))
    terms <- c(ctrl,case,diff)
  } else if(model %in% c("case_segmented","case_cohort_wave_fe")) {
    terms <- seg
  } else {
    terms <- list(case_minus_control_at_baseline=c(ever_incident_cvd=1),
                  control_slope=c(time_from_baseline=1),
                  case_slope=c(time_from_baseline=1,"ever_incident_cvd:time_from_baseline"=1),
                  case_minus_control_slope=c("ever_incident_cvd:time_from_baseline"=1))
  }
  L <- matrix(0,length(terms),length(coefficients),dimnames=list(names(terms),coefficients))
  for(term in names(terms)) L[term,names(terms[[term]])] <- terms[[term]]
  L
}

p3_curve <- function(dat,X,fit,scale_name,track_name) {
  std <- colMeans(X[dat$time_from_baseline==0,,drop=FALSE])
  # Include both one-sided predictions at zero to draw the discontinuity.
  curves <- rbindlist(lapply(0:1,function(i) {
    times <- c(-10:0,0:10)
    after <- rep(0:1,each=11L)
    W <- matrix(std,nrow=length(times),ncol=length(std),byrow=TRUE,dimnames=list(NULL,names(std)))
    time_cols <- c("pre_cvd_time","acute_cvd_jump","post_cvd_time")
    W[,time_cols] <- cbind(pmin(times,0),after,pmax(times,0))
    W[,"ever_incident_cvd"] <- i
    W[,paste0("ever_incident_cvd:",time_cols)] <- W[,time_cols]*i
    y <- drop(W %*% fit$b)
    se <- sqrt(rowSums((W %*% fit$V)*W))
    data.table(ever_incident_cvd=i,time_rel_cvd=times,segment=ifelse(after,"post","pre"),
               predicted=y,se=se,lower=y-qnorm(.975)*se,upper=y+qnorm(.975)*se)
  }))
  observed <- dat[between(time_rel_cvd,-10,10),
    .(value=mean(get(scale_name)),visits=.N),
    by=.(ever_incident_cvd,person,segment=ifelse(time_rel_cvd>=0,"post","pre"),
         bin=sign(time_rel_cvd)*floor(abs(time_rel_cvd)+.5))]
  empirical <- observed[,.(empirical_mean=mean(value),empirical_sd=sd(value),n=.N,n_obs=sum(visits)),
                         by=.(ever_incident_cvd,time_rel_cvd=bin,segment)]
  z <- merge(curves,empirical,by=c("ever_incident_cvd","time_rel_cvd","segment"),all.x=TRUE,sort=FALSE)
  z[is.na(n),':='(n=0L,n_obs=0L)]
  z[,':='(track=track_name,outcome_scale=scale_name,
          group=ifelse(ever_incident_cvd==1,"Incident CVD","Matched never-CVD"))]
  z[]
}

p3_fit <- function(dat,model,name,scale_name,track_name) {
  pooled <- name=="Pooled"
  minimal <- track_name=="Full_Minimal"
  risk_set <- model=="matched_risk_set"
  intercept <- if(risk_set) "pair_member_id" else "person"
  group <- if(risk_set) "group_case" else "ever_incident_cvd"
  adjust <- c("age","sex_num",if(minimal || scale_name=="pef_lmin") "height_cm",
              if(!minimal) c("educ_cat","smoke_cat","bmi","htn_num","dm_num","pa_cat"),
              if(model=="case_cohort_wave_fe") "interaction(cohort, wave, drop = TRUE)" else
                if(pooled) "cohort")
  exposure <- if(startsWith(model,"matched_")) {
    paste(group,"* (pre_cvd_time + acute_cvd_jump + post_cvd_time)")
  } else if(model %in% c("case_segmented","case_cohort_wave_fe")) {
    "pre_cvd_time + acute_cvd_jump + post_cvd_time"
  } else "ever_incident_cvd * time_from_baseline"
  # Use the same fixed summation order and scalar optimizer on every track.
  # Independent sparse fits check both the variance profile and the contrasts.
  X <- model.matrix(reformulate(c(exposure,adjust)),dat)
  stopifnot(nrow(X)==nrow(dat))
  fit <- p3_profile(X,dat[[scale_name]],dat[[intercept]])
  if(track_name!="MICE_m20") {
    f <- reformulate(c(exposure,adjust,paste0("(1 | ",intercept,")")),response=scale_name)
    mod <- lme4::lmer(f,dat,REML=TRUE,na.action=na.fail,
                     control=lme4::lmerControl(check.rankX="stop.deficient"))
    stopifnot(mod@optinfo$conv$opt==0,!length(mod@optinfo$conv$lme4$messages),
              !lme4::isSingular(mod),nobs(mod)==nrow(dat))
    b <- lme4::fixef(mod)
    V <- as.matrix(vcov(mod))
    stopifnot(identical(names(fit$b),names(b)),
              abs(fit$criterion-lme4::REMLcrit(mod))<.001,
              max(abs(fit$b-b)/(1+abs(b)))<.001,
              max(abs(fit$V-V)/(1+abs(V)))<.001)
  }
  L <- p3_contrasts(model,names(fit$b))
  beta <- as.numeric(L %*% fit$b)
  se <- sqrt(diag(L %*% fit$V %*% t(L)))
  stopifnot(all(is.finite(beta)),all(is.finite(se) & se>0))
  unit <- if(scale_name=="pef_lmin") "L/min" else "percentage points"
  est <- data.table(analysis=model,outcome_scale=scale_name,track=track_name,cohort=name,
      term=rownames(L),unit=ifelse(grepl("slope",rownames(L)),paste0(unit,"/year"),unit),
      n=uniqueN(dat[[intercept]]),n_obs=nrow(dat),n_cases=uniqueN(dat[[intercept]][dat[[group]]==1L]),
      n_unique_people=uniqueN(dat$person),
      k=uniqueN(dat$cohort),adjustment=paste(adjust,collapse="+"),
      beta=beta,se=unname(se),lower=beta-qnorm(.975)*se,upper=beta+qnorm(.975)*se,
      p=2*pnorm(-abs(beta/se)),intercept_sd=fit$intercept_sd,residual_sd=fit$residual_sd)
  curve <- if(model=="matched_segmented" && pooled) p3_curve(dat,X,fit,scale_name,track_name)
  list(est=est,curve=curve)
}

p3_once <- function(samples,track_name) {
  out <- list()
  for(model in names(samples)) {
    d <- samples[[model]]
    for(name in c(if(track_name!="MICE_m20") sort(unique(d$cohort)),"Pooled")) {
      dat <- if(name=="Pooled") d else d[cohort==name]
      for(scale in c("pef_pct_pred","pef_lmin"))
        out[[length(out)+1L]] <- p3_fit(dat,model,name,scale,track_name)
    }
  }
  list(est=rbindlist(lapply(out,"[[","est")),curve=rbindlist(lapply(out,"[[","curve")))
}

p3_observed <- function(panel,track) {
  sample <- p3_samples(panel,track=="Complete_Case")
  out <- p3_once(sample$samples,track)
  meta <- out$est[cohort!="Pooled",{
    stopifnot(.N==4L,uniqueN(cohort)==4L)
    tmp <- data.frame(y=beta,s=se)
    fit <- metafor::rma(yi=y,sei=s,data=tmp,method="REML",test="z",
                        control=list(maxiter=1000L,stepadj=.5))
    pred <- predict(fit)
    .(cohort="REML",n=sum(n),n_obs=sum(n_obs),n_cases=sum(n_cases),n_unique_people=sum(n_unique_people),k=fit$k,
      beta=as.numeric(fit$b),se=fit$se,lower=fit$ci.lb,upper=fit$ci.ub,p=fit$pval,
      I2=fit$I2,tau2=fit$tau2,Q=fit$QE,Q_p=fit$QEp,pi_lower=pred$pi.lb,pi_upper=pred$pi.ub)
  },by=.(analysis,outcome_scale,track,term,unit,adjustment)]
  out$est <- rbindlist(list(out$est,meta),fill=TRUE,use.names=TRUE)
  out$support <- sample$support[,track:=track]
  matched <- sample$samples$matched_segmented
  out$yearly <- p3_yearly_support(matched,track)
  risk <- p3_riskset_sample(sample$samples$case_control_all_visits)
  out$risk_summary <- risk$summary[,track:=track]
  keep_pairs <- function(pair_set) {
    z <- matched[person %in% c(pair_set$case_id,pair_set$control_id)]
    stopifnot(uniqueN(z$person)==2L*nrow(pair_set))
    z
  }
  restricted <- list(
    matched_spanning_report=keep_pairs(sample$pairs[spans==TRUE]),
    matched_strict_pre_post=keep_pairs(sample$pairs[strict_both==TRUE]),
    matched_omit_ELSA=matched[cohort!="ELSA"],
    matched_risk_set=risk$matched,
    case_cohort_wave_fe=sample$samples$case_segmented)
  out$sensitivity <- rbindlist(lapply(names(restricted),function(model) {
    rbindlist(lapply(c("pef_pct_pred","pef_lmin"),function(scale)
      p3_fit(restricted[[model]],model,"Pooled",scale,track)$est))
  }))
  out
}

p3_mi <- function(panel,inc) {
  samples <- p3_samples(panel,FALSE)$samples
  z <- inc[cohort!="UKHLS"]
  rows <- lapply(samples,function(a) z[a,on=.(cohort,id),which=TRUE])
  stopifnot(!anyNA(unlist(rows)))
  draws <- vector("list",20L)
  for(i in 1:20) {
    complete <- imputed_data(z,"inc",i)
    for(nm in names(samples)) {
      for(v in names(mi_methods)) set(samples[[nm]],j=v,value=complete[[v]][rows[[nm]]])
    }
    draws[[i]] <- p3_once(samples,"MICE_m20")
  }
  # Pool scalar contrasts after deriving within-draw covariance contrasts.
  pool <- function(which_table,beta_col) {
    tables <- lapply(draws,"[[",which_table)
    key <- if(which_table=="est") c("analysis","outcome_scale","cohort","term","n","n_obs") else
                                      c("outcome_scale","group","time_rel_cvd","segment","n","n_obs")
    stopifnot(!anyDuplicated(tables[[1]],by=key),
              all(vapply(tables,function(tab) identical(as.list(tab[,..key]),
                          as.list(tables[[1]][,..key])),logical(1))))
    d <- rbindlist(tables,idcol="draw")
    d[,rownum:=seq_len(.N),by=draw]
    d[,':='(Q_bar=mean(get(beta_col)),U_bar=mean(se^2),B=var(get(beta_col)),m=.N),by=rownum]
    ans <- d[draw==1L]
    stopifnot(all(ans$m==20L))
    ans[,':='(T_var=U_bar+(1+1/m)*B,RIV=(1+1/m)*B/U_bar)]
    ans[,df:=(m-1)*(1+1/pmax(RIV,1e-12))^2]
    ans[,':='(se=sqrt(T_var),FMI=(RIV+2/(df+3))/(1+RIV),
              lower=Q_bar-qt(.975,df)*sqrt(T_var),upper=Q_bar+qt(.975,df)*sqrt(T_var))]
    ans[,(beta_col):=Q_bar]
    if(which_table=="est") {
      ans[,p:=2*pt(-abs(beta/se),df)]
      ans[,c("intercept_sd","residual_sd"):=NULL]
    }
    ans[,c("draw","rownum"):=NULL]
    ans[]
  }
  list(est=pool("est","beta"),curve=pool("curve","predicted"))
}

p3_cached <- function(panel,inc,track) {
  is_mi <- track=="MICE_m20"
  file <- file.path("internal_audit",paste0("pillar3_",track,".rds"))
  methods <- list(cc,p3_samples,p3_yearly_support,p3_riskset_sample,p3_profile,p3_contrasts,
                  p3_curve,p3_fit,p3_once,p3_observed,p3_mi,imputed_data)
  if(is_mi) {
    inputs <- mi_file("inc",sort(unique(panel$cohort)))
    stopifnot(all(file.exists(inputs)))
  }
  # Secondary indices on a data.table can differ after exploratory queries.
  key <- digest::digest(list(track,core,mi_methods,lapply(methods,deparse),as.list(panel),
      if(is_mi) list(tools::md5sum(inputs),as.list(inc)),
      getRversion(),lapply(c("lme4","metafor","data.table","Matrix","mice"),packageVersion)))
  if(file.exists(file)) {
    cached <- readRDS(file)
    if(identical(key,cached$key)) return(cached$result)
  }
  message("Fitting repeated PEF models ",track)
  attach_package("lme4")
  attach_package("metafor")
  result <- if(is_mi) p3_mi(panel,inc) else p3_observed(panel,track)
  saveRDS(list(key=key,result=result),file)
  result
}

pillar3 <- function(panel,inc) {
  attach_package("lme4")
  attach_package("metafor")
  force(panel)
  force(inc)
  fits <- parallel_map(c("Full_Minimal","Complete_Case","MICE_m20"),
                       function(t) p3_cached(panel,inc,t),workers=3L)
  combine <- function(name) rbindlist(lapply(fits,"[[",name),fill=TRUE,use.names=TRUE)
  est <- combine("est")
  curve <- combine("curve")
  sensitivity <- combine("sensitivity")
  stopifnot(nrow(est)==624L,nrow(sensitivity)==208L,all(sensitivity$cohort=="Pooled"))
  est <- rbindlist(list(est,sensitivity),fill=TRUE,use.names=TRUE)
  stopifnot(nrow(curve)==264L,
            all(is.finite(est$beta)),all(is.finite(est$se) & est$se>0),
            all(is.finite(est$p)),all(is.finite(curve$predicted)),
            all(curve$n<=curve$n_obs),all(curve$n==0L | is.finite(curve$empirical_mean)))
  setcolorder(curve,c("track","outcome_scale","group","time_rel_cvd","segment",
                      "predicted","lower","upper","empirical_mean","n","n_obs"))
  support <- combine("support")
  fwrite(support,"internal_audit/pillar3_event_support.csv")
  counts <- support[,.(track,cohort,cases,pre_only,at_index,any_strictly_after,repeat_strictly_after,
                       matched_pairs,spanning_report_pairs,strict_pre_post_pairs)]
  pooled <- counts[,lapply(.SD,sum),by=track,.SDcols=setdiff(names(counts),c("track","cohort"))]
  pooled[,cohort:="Pooled"]
  counts <- rbindlist(list(counts,pooled),use.names=TRUE)
  stopifnot(nrow(counts)==10L,all(counts$strict_pre_post_pairs<=counts$spanning_report_pairs),
            all(counts$spanning_report_pairs<=counts$matched_pairs))
  write_result(counts,"trajectory_support_counts")
  yearly <- combine("yearly")
  risk_summary <- combine("risk_summary")
  setcolorder(risk_summary,c("track","cohort"))
  stopifnot(nrow(yearly)==84L,all(yearly$n_visits>=yearly$n_participants),
            nrow(risk_summary)==8L,all(risk_summary$matched_pairs==
                        risk_summary$future_case_controls_n+risk_summary$never_cvd_controls_n),
            est[analysis=="matched_risk_set",all(n==2L*n_cases & n_unique_people<=n)])
  write_result(yearly,"trajectory_yearly_support")
  fwrite(risk_summary,"internal_audit/pillar3_riskset_match_summary.csv")
  write_result(curve,"figure_trajectory_curve_data")
  writeLines(c(
    "Mixed models include a participant random intercept. Pooled models include cohort fixed effects.",
    "Full_Minimal adjusts for baseline age, sex and visit height. Complete_Case includes all eight baseline covariates.",
    "Full models of PEF in L/min also adjust for visit height. Percentage predicted already incorporates height.",
    "MICE_m20 reuses the 20 incident-sample baseline covariate completions for four cohorts and pools contrasts by Rubin's rules.",
    "Pooled mixed-model contrasts use Rubin's large-sample degrees of freedom (m-1)*(1+1/RIV)^2.",
    "This sensitivity uses the incident imputation model without additional post-baseline PEF predictors.",
    "Every track uses the Gaussian REML variance-ratio profile. All observed-data models are also fitted with lmer to verify the criterion, coefficients and covariance matrix.",
    "The event index is the first positive CVD interview. The step models a reporting-time discontinuity.",
    "All cases contribute observed visits to the segmented model, including cases observed only before CVD.",
    "The separate baseline-time case-control model compares all visits. The pre-event variant requires two pre-event times in cases.",
    "Post-event slopes can rely on sparse data and selective survival. See pillar3_event_support.csv.",
    "ELSA instruments changed after wave 4. The trajectories include all available PEF measurements. See descriptive_methods.txt.",
    "Matched analyses use one control per case without replacement within cohort and sex, nearest baseline age within 5 years.",
    "Primary matches require controls with no reported CVD assessed at least through the case's time to first report.",
    "Risk-set matching also allows later cases as controls, retaining every visit strictly before their own first report.",
    "At least one eligible visit is required per role. Each pair member has a separate random intercept.",
    "For risk-set fits n counts pair members and n_unique_people counts distinct people across both roles.",
    "Later events are matched first. Ties use baseline-year proximity then participant order. Controls inherit the case's index time.",
    "Restricted analyses retain whole pairs with measurements in both members before and at or after the report, or strictly before and after.",
    "Additional pooled models omit ELSA from matched pairs or include cohort-by-wave fixed effects among cases.",
    "Matched models interact case status with all three time terms. Curves average fixed effects over matched baseline covariates.",
    "The two year-zero predictions are the pre-report limit and the post-report value. Intervals are pointwise for the mean.",
    "Empirical bins round to the nearest year within [-10,10], half-years away from zero. Observations are averaged per person within bin.",
    "n counts people and n_obs counts observations. REML meta-analysis combines only the four independent cohort-specific estimates."
  ),"internal_audit/pillar3_methods.txt")
  est[]
}



# ---- Pillar4 ----
# Pooled empirical standardization after fitting separate Weibull AFT models
# in each cohort. Resample participants, recompute both models (if mediated),
# and restandardize over the resample. All five prospective cohorts use M2.
# Cache only aggregate draws keyed to data, estimator, software and seed.

p4_vars <- function(co, ratio = FALSE) {
    c("age", "sex_num", "bmi", "smoke_cat", "educ_cat", "pa_cat", "htn_num", "dm_num",
      if (ratio) "fev1_fvc")
}

p4_complete <- function(d, vars) {
    stopifnot(all(vars %in% names(d)))
    d[complete.cases(d[, ..vars])]
}

# Indicators are explicit to permit exact counterfactual transformations.
# No value is imputed for variables not collected in a given study.
p4_x <- function(d, co, ratio = FALSE) {
    stopifnot(all(d$smoke_cat %in% c("0_Never", "1_Former", "2_Current")))
    X <- with(d, cbind(age10 = (age - 60) / 10, sex_num, bmi5 = (bmi - 25) / 5,
                       former = smoke_cat == "1_Former", current = smoke_cat == "2_Current"))
    stopifnot(all(d$educ_cat %in% c("0_High", "1_Middle", "2_Low")),
              all(d$pa_cat %in% c("0_Active", "1_Inactive")))
    X <- cbind(X, with(d, cbind(middle = educ_cat == "1_Middle", low = educ_cat == "2_Low",
                                inactive = pa_cat == "1_Inactive", htn_num, dm_num)))
    if (ratio) X <- cbind(X, ratio = d$fev1_fvc)
    X[, apply(X, 2, sd) > 0, drop = FALSE]
}

# Cross-sectional association in PEF percentage points per 1 SD marker.
# Independent participant (or NHANES PSU) score sandwich with CR1 correction.
p4_assoc <- function(d, co, m, visit, population, type, ratio) {
    design <- co == "NHANES"
    fields <- c(p4_vars(co, ratio), "pef_pct_pred", m, if (design) c("analysis_weight", "psu_uid"))
    d <- p4_complete(d, fields)
    if (design) d <- d[analysis_weight > 0]
    n <- nrow(d)
    if (!n) return(NULL)
    w <- if (design) d$analysis_weight / mean(d$analysis_weight) else rep(1, n)
    z <- d[[m]] - weighted.mean(d[[m]], w)
    s <- sqrt(sum(w * z^2) / (n - 1))
    stopifnot(is.finite(s), s > 0)
    dat <- data.frame(pef = d$pef_pct_pred, marker = z / s, p4_x(d, co, ratio), norm_weight = w)
    fit <- glm(pef ~ . - norm_weight, data = dat, family = gaussian(), weights = norm_weight)
    X <- model.matrix(fit)
    h <- solve(crossprod(X, w * X))[, "marker"]
    score <- as.numeric(X %*% h) * w * residuals(fit, type = "response")
    if (design) score <- rowsum(score, d$psu_uid, reorder = FALSE)
    G <- length(score)
    se <- sqrt(sum(score^2) * G / (G - 1) * (n - 1) / (n - ncol(X)))
    b <- unname(coef(fit)["marker"])
    delta <- qt(.975, G - 1) * se
    stopifnot(is.finite(b), is.finite(se), se > 0)
    data.table(analysis = type, cohort = co, population, visit, marker = m, n,
               adjustment = paste(p4_vars(co, ratio), collapse = "+"),
               measure = "PEF_pct_points_per_marker_SD", marker_sd = s,
               beta = b, se, lower = b - delta, upper = b + delta,
               p = 2 * pt(-abs(b / se), G - 1),
               clusters = G, design = if (design) "weighted_PSU_CR1" else "participant_HC1")
}

# survreg.fit uses log time with extreme-value errors for a Weibull model.
# Integer replication weights exactly represent repeated bootstrap subjects.
p4_fit <- function(x, y, w, init) {
    fit <- survival::survreg.fit(x = x, y = y, weights = w, offset = NULL,
                                 init = init, controlvals = survival::survreg.control(maxiter = 60),
                                 dist = "extreme")
    stopifnot(all(is.finite(fit$coefficients)), all(diag(fit$var) > 0))
    fit$coefficients
}

p4_resample <- function(d, co, horizon, B, ratio = FALSE, mediator = NULL) {
    n <- nrow(d)
    X <- cbind(intercept = 1, dec10 = (100 - d$pef_pct_pred) / 10, p4_x(d, co, ratio))
    if (!is.null(mediator)) X <- cbind(X, marker = as.numeric(scale(d[[mediator]])))
    stopifnot(all(d$follow_years > 0), all(d$event_cvd %in% 0:1))
    # All observed event times are used to fit the Weibull model.
    Y <- cbind(log(d$follow_years), d$event_cvd)
    initial <- p4_fit(X, Y, NULL, NULL)
    estimate <- function(x, w, b) {
        risk <- function(eta) {
            prob <- -expm1(-exp((log(horizon) - eta) / exp(b["Log(scale)"])))
            sum(w * prob) / n
        }
        lp <- drop(x %*% b[colnames(x)])
        a <- x[, "dec10"]
        if (is.null(mediator)) {
            floor80 <- lp - b["dec10"] * pmax(a - 2, 0)
            floor90 <- lp - b["dec10"] * pmax(a - 1, 0)
            # Lifestyle change alone preserves each observed PEF reading.
            lp_life <- lp + x[, "current"] * (b["former"] - b["current"]) -
                       b["inactive"] * x[, "inactive"]
            joint <- lp_life - b["dec10"] * pmax(a - 2, 0)
            return(c(risk(lp), risk(floor80), risk(floor90), risk(lp_life), risk(joint)))
        }
        # In the linear no-interaction mediator model, keeping each residual
        # fixed gives M(a*) = M + alpha_A * (a* - a), on the standardized scale.
        Z <- x[, colnames(x) != "marker", drop = FALSE]
        alpha <- solve(crossprod(Z, w * Z), crossprod(Z, w * x[, "marker"]))["dec10", 1]
        eta00 <- lp - a * (b["dec10"] + b["marker"] * alpha)
        eta10 <- eta00 + b["dec10"]
        eta11 <- eta10 + b["marker"] * alpha
        c(risk(eta00), risk(eta10), risk(eta11))
    }
    point <- estimate(X, rep(1, n), initial)
    draws <- vapply(seq_len(B), function(i) {
        counts <- tabulate(sample.int(n, n, replace = TRUE), nbins = n)
        take <- counts > 0L
        w <- counts[take]
        x <- X[take, , drop = FALSE]
        b <- p4_fit(x, Y[take, , drop = FALSE], w, initial)
        estimate(x, w, b)
    }, numeric(length(point)))
    risks <- rbind(point, t(draws))
    stopifnot(all(is.finite(risks)), all(risks > 0 & risks < 1))
    list(co = co, n = n, events = sum(d$event_cvd), at_horizon = sum(d$follow_years >= horizon),
         max_follow = max(d$follow_years), risks = risks, horizon = horizon,
         adj = paste(p4_vars(co, ratio), collapse = "+"))
}

p4_combine <- function(sets) {
    n <- vapply(sets, function(s) s$n, numeric(1))
    total <- sum(n)
    risks <- Reduce(`+`, lapply(sets, function(s) s$risks * s$n)) / total
    co <- vapply(sets, function(s) s$co, character(1))
    ex <- co[vapply(sets, function(s) s$max_follow < s$horizon, logical(1))]
    meta <- data.table(cohort = paste(co, collapse = "+"), n = total,
                       events = sum(vapply(sets, function(s) s$events, numeric(1))),
                       horizon_years = sets[[1]]$horizon,
                       n_followed_to_horizon = sum(vapply(sets, function(s) s$at_horizon, numeric(1))),
                       extrapolated_cohorts = paste(ex, collapse = "+"),
                       bootstrap_reps = nrow(risks) - 1L,
                       adjustment = paste(unique(vapply(sets, function(s) s$adj, character(1))), collapse = " | "))
    list(meta = meta, risks = risks)
}

# Point estimate followed by participant-bootstrap percentile limits.
p4_ci <- function(z) {
    stopifnot(all(is.finite(z)))
    c(z[1], quantile(z[-1], c(.025, .975), names = FALSE))
}

p4_g_rows <- function(sets, population_label) {
    a <- p4_combine(sets)
    natural <- a$risks[, 1]
    scenarios <- c("0_Natural", "1_PEF_ge80", "2_PEF_ge90", "3_Active_quit_only", "4_PEF_ge80_active_quit")
    stopifnot(ncol(a$risks) == length(scenarios))
    rbindlist(lapply(seq_along(scenarios), function(j) {
        r <- a$risks[, j]
        risk <- p4_ci(100 * r)
        rd <- p4_ci(1000 * (r - natural))
        rr <- p4_ci(r / natural)
        ppf <- p4_ci(100 * (1 - r / natural))
        # A positive NNI is defined only for a benefit. Invert the RD interval
        # rather than dropping non-beneficial draws from the bootstrap.
        nni <- if (rd[1] < 0) -1000 / rd[1] else NA_real_
        nni_l <- if (rd[2] < 0) -1000 / rd[2] else NA_real_
        nni_u <- if (rd[3] < 0) -1000 / rd[3] else NA_real_
        flag <- if (j == 1) "reference" else if (rd[1] >= 0) "no_benefit" else
                if (rd[3] >= 0) "upper_unbounded" else "finite"
        cbind(a$meta, data.table(analysis = "gformula", population = population_label,
              scenario = scenarios[j],
              risk_pct = risk[1], risk_lower = risk[2], risk_upper = risk[3],
              rd_per_1000 = rd[1], rd_lower = rd[2], rd_upper = rd[3],
              rr = rr[1], rr_lower = rr[2], rr_upper = rr[3],
              ppf_pct = ppf[1], ppf_lower = ppf[2], ppf_upper = ppf[3],
              nni = nni, nni_lower = nni_l, nni_upper = nni_u, nni_status = flag))
    }))
}

p4_med_row <- function(sets, marker_name, timing, population_label) {
    a <- p4_combine(sets)
    r <- a$risks
    total <- 1000 * (r[, 3] - r[, 1])
    indirect <- 1000 * (r[, 3] - r[, 2])
    te <- p4_ci(total)
    de <- p4_ci(total - indirect)
    ie <- p4_ci(indirect)
    stable <- (te[2] > 0 || te[3] < 0) && all(total != 0)
    mp <- if (stable) p4_ci(100 * indirect / total) else
        c(if (total[1] == 0) NA_real_ else 100 * indirect[1] / total[1], NA_real_, NA_real_)
    cbind(a$meta, data.table(analysis = "exploratory_mediation", population = population_label,
          marker = marker_name, visit = timing, scenario = "PEF_90_vs_100",
          risk100_pct = r[1, 1] * 100, risk90_pct = r[1, 3] * 100,
          total_rd_1000 = te[1], total_lower = te[2], total_upper = te[3],
          direct_rd_1000 = de[1], direct_lower = de[2], direct_upper = de[3],
          indirect_rd_1000 = ie[1], indirect_lower = ie[2], indirect_upper = ie[3],
          mediated_pct = mp[1], mediated_lower = mp[2], mediated_upper = mp[3],
          ratio_status = if (stable) "finite" else "unstable_total_RD_includes_zero"))
}

p4_cached_refit <- function(d, co, horizon, B, seed, ratio, mediator = NULL) {
    cols <- c("pef_pct_pred", "event_cvd", "follow_years", p4_vars(co, ratio), mediator)
    key <- digest::digest(list(R.version.string, packageVersion("survival"), RNGkind(),
        lapply(list(p4_vars, p4_x, p4_fit, p4_resample), function(f) deparse(f)),
        co, horizon, B, seed, ratio, mediator, lapply(d[, ..cols], identity)), algo = "md5")
    path <- file.path("internal_audit", paste0("weibull_", key, ".rds"))
    if (file.exists(path)) {
        out <- readRDS(path)
        stopifnot(out$co == co, out$n == nrow(d), out$events == sum(d$event_cvd),
                  out$horizon == horizon, nrow(out$risks) == B + 1L,
                  ncol(out$risks) == if (is.null(mediator)) 5L else 3L,
                  all(is.finite(out$risks)), all(out$risks > 0 & out$risks < 1))
        return(out)
    }
    set.seed(seed)
    out <- p4_resample(d, co, horizon, B, ratio, mediator)
    tmp <- tempfile(tmpdir = "internal_audit", fileext = ".rds")
    saveRDS(out, tmp)
    if (!file.exists(path)) stopifnot(file.rename(tmp, path))
    out
}

# For each imputation refit both the regression and the empirical distribution.
# Use the same 200 participant index vectors across imputations so imputation-
# to-imputation differences in U reflect the completed data. Pool probability,
# RD, log(RR), and PPF separately, invert the pooled RD for NNI limits.
p4_pool_mi <- function(sets, population_label) {
    m <- length(sets)
    stopifnot(m == 20L)
    out <- p4_g_rows(sets[[1]], population_label)
    arr <- simplify2array(lapply(sets, function(s) p4_combine(s)$risks))
    stopifnot(identical(dim(arr), c(201L, 5L, m)))
    natural <- arr[, 1, ]
    pool <- function(x) {
        q <- mean(x[1, ])
        u <- mean(apply(x[-1, ], 2, var))
        b <- var(x[1, ])
        v <- u + (1 + 1/m) * b
        df <- if (b > 0) (m - 1) * (v / ((1 + 1/m) * b))^2 else Inf
        delta <- qt(.975, df) * sqrt(v)
        c(q, q - delta, q + delta)
    }
    for (j in seq_len(nrow(out))) {
        r <- arr[, j, ]
        risk <- pool(100 * r)
        rd <- pool(1000 * (r - natural))
        rr <- exp(pool(log(r / natural)))
        ppf <- pool(100 * (1 - r / natural))
        nni <- rep(NA_real_, 3)
        nni[rd < 0] <- -1000 / rd[rd < 0]
        flag <- if (j == 1) "reference" else if (rd[1] >= 0) "no_benefit" else
                if (rd[3] >= 0) "upper_unbounded" else "finite"
        set(out, i = j, j = c("risk_pct","risk_lower","risk_upper",
             "rd_per_1000","rd_lower","rd_upper","rr","rr_lower","rr_upper",
             "ppf_pct","ppf_lower","ppf_upper","nni","nni_lower","nni_upper","nni_status"),
             value = c(as.list(c(risk, rd, rr, ppf, nni)), list(flag)))
    }
    out[, `:=`(track = "MICE_m20", imputations = m, inference = "Rubin_within_bootstrap_log_RR")][]
}

p4_gformula <- function(inc, imp = 0L) {
    cohorts <- c("CHARLS", "HRS", "ELSA", "SHARE", "UKHLS")
    spiro <- c("ELSA", "UKHLS")
    all_inc <- confirmed <- list()
    d0 <- if (!imp) cc(inc) else imputed_data(inc, "inc", imp)
    stopifnot(nrow(cc(d0)) == nrow(d0), setequal(d0$cohort, cohorts))
    for (co in cohorts) {
        for (gold in if (co %in% spiro) c(FALSE, TRUE) else FALSE) {
            d <- d0[cohort == co]
            if (gold) d <- d[non_obstructive_gold == 1]
            stopifnot(nrow(d) > 0, !anyDuplicated(d$id))
            s <- p4_cached_refit(d, co, 10, 200L, 20261230L + match(co, cohorts) + 10L * gold, gold)
            if (gold) confirmed[[co]] <- s else all_inc[[co]] <- s
        }
    }
    screened <- all_inc
    screened[spiro] <- confirmed
    list(all_lung_disease_free_5 = all_inc, FEV1_FVC_ge070_2 = confirmed,
         confirmed_where_measured_5 = screened)
}

# Check all seven complete-case fits using the high-level formula interface,
# explicit counterfactual records and the Weibull distribution function.
p4_check_standardization <- function(inc, complete) {
    check <- list()
    for (population in names(complete)[1:2]) {
        gold <- population == "FEV1_FVC_ge070_2"
        for (co in names(complete[[population]])) {
            d <- cc(inc[cohort == co])
            if (gold) d <- d[non_obstructive_gold == 1]
            f <- reformulate(c("pef_dec10", core, if (gold) "fev1_fvc"), "Surv(follow_years,event_cvd)")
            fit <- survival::survreg(f, data = d, dist = "weibull")
            high_level <- vapply(1:5, function(j) {
                z <- copy(d)
                if (j %in% c(2L, 5L)) z[, pef_dec10 := (100 - pmax(pef_pct_pred, 80)) / 10]
                if (j == 3L) z[, pef_dec10 := (100 - pmax(pef_pct_pred, 90)) / 10]
                if (j >= 4L) {
                    z[smoke_cat == "2_Current", smoke_cat := "1_Former"]
                    z[, pa_cat := "0_Active"]
                }
                lp <- predict(fit, newdata = z, type = "lp")
                mean(pweibull(10, shape = 1 / fit$scale, scale = exp(lp)))
            }, numeric(1))
            matrix_fit <- complete[[population]][[co]]$risks[1, ]
            stopifnot(max(abs(high_level - matrix_fit)) < 1e-8)
            check[[length(check) + 1L]] <- data.table(population, cohort = co,
                scenario = c("0_Natural", "1_PEF_ge80", "2_PEF_ge90", "3_Active_quit_only", "4_PEF_ge80_active_quit"),
                high_level, matrix_fit, absolute_difference = abs(high_level - matrix_fit))
        }
    }
    check <- rbindlist(check)
    stopifnot(nrow(check) == 35L)
    fwrite(check, "internal_audit/pillar4_standardization_check.csv")
}

# Send only the incident sample to workers that refit the survival model.
p4_draw <- function(d) {
    force(d)
    function(i) p4_gformula(d, i)
}

pillar4 <- function(inc, mort, cal, include_mi = TRUE) {
    stopifnot(is.data.table(inc), is.data.table(mort), is.data.table(cal))
    cohorts <- c("CHARLS", "HRS", "ELSA", "SHARE", "UKHLS")
    spiro <- c("ELSA", "UKHLS")
    proteins <- c("cst3", "icam1", "vcam1", "eng", "ltbp2", "ccl5", "ccl14",
                  "f11", "sell", "pltp", "nep", "gdf_8", "msr1", "siglec1", "proc")
    markers <- c("log_crp", "cysc")
    # Local seed, with independent, fixed substreams by cohort and endpoint.
    B <- 200L
    seed <- 20261230L
    log_rows <- list()
    record <- function(analysis, co, m, visit, n, reason, events = NA_integer_, succeeded = NA_integer_) {
        log_rows[[length(log_rows) + 1L]] <<- data.table(analysis, cohort = co, marker = m, visit,
                                                         n, events, status = reason,
                                                         bootstrap_refits_completed = succeeded)
    }
    message("Pillar 4: standardizing Weibull risks (200 bootstrap refits per study and population)")
    # Independent refits reuse the same cohort-specific draws in each imputation.
    fits <- if (include_mi) parallel_map(0:20, p4_draw(inc), workers = 11L) else
            list(p4_gformula(inc))
    complete <- fits[[1]]
    p4_check_standardization(inc, complete)
    for (pop in names(complete)[1:2]) for (s in complete[[pop]])
        record("gformula_CC", s$co, "none", pop, s$n, "estimated", s$events, nrow(s$risks) - 1L)
    g <- rbindlist(Map(p4_g_rows, complete, names(complete)))
    g[, `:=`(track = "Complete_Case", imputations = 0L, inference = "bootstrap_percentile")]
    if (include_mi) {
        completed <- fits[-1L]
        for (pop in names(complete)[1:2]) for (s in completed[[1]][[pop]]) {
            successes <- vapply(completed, function(obj) {
                z <- obj[[pop]][[s$co]]
                stopifnot(s$n == z$n, s$events == z$events, all(is.finite(z$risks)))
                nrow(z$risks) - 1L
            }, integer(1))
            stopifnot(length(successes) == 20L, all(successes == B))
            record("gformula_MICE_m20", s$co, "none", pop, s$n, "estimated", s$events, sum(successes))
        }
        gmi <- rbindlist(lapply(names(complete), function(pop)
            p4_pool_mi(lapply(completed, `[[`, pop), pop)))
        g <- rbindlist(list(gmi, g))
    }

    stopifnot(nrow(g) == if (include_mi) 30L else 15L)
    # Restrict spirometry cohorts to FEV1/FVC >= 0.70. Baseline lung-disease
    # screen only in the three cohorts with no spirometric ratio available.
    assoc <- list()
    for (co in c(cohorts, "NHANES")) {
        gold <- co %in% c(spiro, "NHANES")
        pop <- if (gold) "FEV1_FVC_ge070_calibration" else "lung_screen_only_no_ratio"
        dd <- if (gold) cal[cohort == co & non_obstructive_gold == 1] else inc[cohort == co]
        for (m in markers) {
            later <- co == "SHARE" || (co == "HRS" && m == "cysc")
            timing <- if (later) "later_concurrent" else "baseline"
            d <- dd
            if (later) {
                # Later-wave associations require PEF and biomarker at the
                # same visit. Include the subset still eligible at that visit.
                d <- dd[eligible_later == 1]
                d[, `:=`(age = age_later, pef_pct_pred = pef_pct_pred_later)]
                d[, (m) := get(paste0(m, "_later"))]
            }
            a <- if (m %in% names(d) && any(is.finite(d[[m]]))) {
                p4_assoc(d, co, m, timing, pop, "biomarker", gold)
            }
            if (is.null(a)) {
                record("biomarker", co, m, timing, 0L, "marker_unavailable_or_no_complete_records")
            } else {
                assoc[[length(assoc) + 1L]] <- a
                record("biomarker", co, m, timing, a$n, "estimated")
            }
        }
    }
    olink <- rbindlist(lapply(proteins, function(m) {
        p4_assoc(cal[cohort == "UKHLS" & non_obstructive_gold == 1],
                 "UKHLS", m, "baseline", "FEV1_FVC_ge070_calibration", "olink", TRUE)
    }))
    stopifnot(nrow(olink) == length(proteins), setequal(olink$marker, proteins))
    olink[, `:=`(q=p.adjust(p,"BH"),q_excl_high_lod=NA_real_,p_bonferroni_184=pmin(1,p*184))]
    olink[!marker %chin% c("ltbp2","pltp"),q_excl_high_lod:=p.adjust(p,"BH")]
    qc <- read_result("ukhls_olink_qc_summary")
    stopifnot(identical(qc$protein,olink$marker),all(qc$n_analytic_gold_ge070==olink$n),
              identical(qc$high_lod_excluded_in_sensitivity,is.na(olink$q_excl_high_lod)))
    qc[olink,on=.(protein=marker),`:=`(q=i.q,q_excl_high_lod=i.q_excl_high_lod,
                                       p_bonferroni_184=i.p_bonferroni_184)]
    write_result(qc,"ukhls_olink_qc_summary")

    message("Pillar 4: decomposing baseline and subsequent-marker risk differences")
    med <- list()
    for (later in c(FALSE, TRUE)) {
        for (m in markers) {
            timing <- if (later) "later_CVD_free_landmark" else "concurrent_baseline"
            groups <- list()
            for (co in cohorts) {
                gold <- co %in% spiro
                d <- inc[cohort == co]
                if (gold) d <- d[non_obstructive_gold == 1]
                if (later) {
                    d <- d[eligible_later == 1 & biomarker_time > 0 & follow_years > biomarker_time]
                    d[, follow_years := follow_years - biomarker_time]
                    d[, (m) := get(paste0(m, "_later"))]
                }
                d <- p4_complete(d, c(p4_vars(co, gold), "pef_pct_pred", m, "follow_years", "event_cvd"))
                n <- nrow(d)
                ev <- sum(d$event_cvd)
                if (!n || ev <= 3L + ncol(p4_x(d, co, gold))) {
                    record("mediation", co, m, timing, n, if (n) "insufficient_events" else
                            "marker_unavailable_or_no_eligible_records", ev)
                    next
                }
                group <- p4_cached_refit(d, co, horizon = if (later) 3 else 10, B = B,
                    seed = seed + match(co, cohorts) + 100L * match(m, markers) + 1000L * later,
                    ratio = gold, mediator = m)
                groups[[co]] <- group
                record("mediation", co, m, timing, n, "estimated", ev, nrow(group$risks) - 1L)
                med[[length(med) + 1L]] <- p4_med_row(list(group), m, timing,
                      if (gold) "FEV1_FVC_ge070" else "lung_screen_only_no_ratio")
            }
            if (length(groups) > 1L) {
                med[[length(med) + 1L]] <- p4_med_row(groups, m, timing, "pooled_confirmed_where_measured")
                sg <- groups[intersect(names(groups), spiro)]
                if (length(sg) > 1L && length(sg) < length(groups))
                    med[[length(med) + 1L]] <- p4_med_row(sg, m, timing, "pooled_FEV1_FVC_ge070")
            }
        }
    }
    fwrite(rbindlist(log_rows), "internal_audit/pillar4_availability.csv", na = "")
    out <- rbindlist(list(g, rbindlist(assoc), olink, rbindlist(med)), use.names = TRUE, fill = TRUE)
    out[is.na(track), track := "Complete_Case"]
    out[analysis == "exploratory_mediation", inference := "bootstrap_percentile"]
    stopifnot(all(vapply(out, function(v) !is.numeric(v) || !any(is.infinite(v) | is.nan(v)), logical(1))))
    out
}



# ---- Clinical ----
# Apparent incremental discrimination in the same core-complete participants.
# Cohort-specific Kaplan-Meier estimates for the censoring distribution.
# Censoring at t documents event-free status through t. At tied visits, record
# diagnosed cases before censoring. Controls have no event through the horizon.
clinical_weights <- function(y, strata_id, horizon) {
    w <- numeric(nrow(y))
    for (ix in split(seq_len(nrow(y)), strata_id)) {
        t <- y[ix, 1L]
        event <- y[ix, 2L] == 1
        time <- sort(unique(t))
        bins <- match(t, time)
        freq <- tabulate(bins, length(time))
        n_risk <- rev(cumsum(rev(freq)))
        cens <- tabulate(bins[!event], length(time))
        # At a time with only failures there is no censoring decrement.
        G <- cumprod(1 - cens / pmax(1, n_risk - freq + cens))
        Gprev <- c(1, G)[bins]
        Gt <- c(1, G)[1L + sum(time < horizon)]
        case <- t <= horizon & event
        control <- t > horizon | (t == horizon & !event)
        stopifnot(sum(case) > 0, sum(control) > 0, Gt > 0, all(Gprev[case] > 0))
        w[ix[case]] <- 1 / Gprev[case]
        w[ix[control]] <- -1 / Gt
    }
    w
}

# Absolute risk at the horizon using the Efron baseline hazard in each stratum.
# Work with the sorted risk sets and retain repeated rows in bootstrap samples.
clinical_risk <- function(lp, y, strata_id, horizon) {
    risk <- numeric(length(lp))
    for (ix in split(seq_along(lp), strata_id)) {
        time <- y[ix, 1L]
        event <- y[ix, 2L] == 1L
        erisk <- exp(lp[ix])
        times <- sort(unique(time))
        bins <- match(time, times)
        denom <- rev(cumsum(rev(drop(rowsum(erisk, bins, reorder = TRUE)))))
        n_events <- tabulate(bins[event], length(times))
        ties <- drop(rowsum(erisk * event, bins, reorder = TRUE))
        fail <- which(times <= horizon & n_events > 0)
        H <- sum(vapply(fail, function(b) {
            frac <- (seq_len(n_events[b]) - 1) / n_events[b]
            sum(1 / (denom[b] - frac * ties[b]))
        }, numeric(1)))
        risk[ix] <- -expm1(-H * erisk)
    }
    risk
}

clinical_reclassification <- function(lp0, lp1, y, strata_id, horizon) {
    w <- clinical_weights(y, strata_id, horizon)
    risks <- clinical_risk(lp1, y, strata_id, horizon) - clinical_risk(lp0, y, strata_id, horizon)
    case <- w > 0
    ctrl <- w < 0
    net <- function(z) weighted.mean(z[case], w[case]) - weighted.mean(z[ctrl], -w[ctrl])
    c(cNRI = net(sign(risks)), IDI = net(risks))
}

clinical_core <- function(endpoint) {
    if (endpoint=="cvd_no_lookahead") sub("^smoke_cat$","smoke_cat_nola",core) else core
}

clinical_refit <- function(d, endpoint, B = 200L, horizon = 10) {
    landmark <- endpoint %chin% c("landmark","landmark_beyond_latest")
    set.seed(20261230L + 2000L + as.integer(landmark))
    base <- c(clinical_core(endpoint), "strata(cohort)", switch(endpoint, landmark="pef_pct_pred",
                landmark_beyond_latest=c("landmark_lag","splines::ns(pef_pct_pred_landmark, df = 3)")))
    extra <- if (landmark) "pef_traj4" else if (endpoint=="cvd_no_lookahead") "pef_pct_pred_nola" else "pef_pct_pred"
    response <- if (landmark) "Surv(follow_years_post_landmark, event_cvd)" else
                              "Surv(follow_years, event_cvd)"
    model <- function(vars) coxph(reformulate(vars, response), data = d, x = TRUE, y = TRUE, model = TRUE,
                                  singular.ok = FALSE, ties = "efron")
    fit0 <- model(base)
    fit1 <- model(c(base, extra))
    stopifnot(nrow(fit0$x) == nrow(d), nrow(fit1$x) == nrow(d), !anyDuplicated(d, by = c("cohort","id")))
    # Compare paired C statistics using their full infinitesimal-jackknife covariance.
    stopifnot(horizon == 10)
    both <- concordance(fit0, fit1, ymax = 10, timewt = "n")
    C <- both$concordance
    dc <- unname(C[2] - C[1])
    v <- c(-1, 1)
    ds <- sqrt(drop(v %*% both$var %*% v))
    quant <- qnorm(.975)
    lr <- 2 * (fit1$loglik[2] - fit0$loglik[2])
    df <- length(coef(fit1)) - length(coef(fit0))
    groups <- as.integer(factor(d$cohort))
    y <- unclass(fit0$y)
    lp0 <- fit0$linear.predictors
    lp1 <- fit1$linear.predictors
    # Check the independent risk-set calculation against survival::basehaz.
    for (fit in list(fit0, fit1)) {
        bh <- as.data.table(basehaz(fit, centered = TRUE))
        base_h <- bh[time <= horizon, .(h = max(hazard)), by = strata]
        h <- base_h$h[match(as.character(fit$strata), as.character(base_h$strata))]
        chk <- -expm1(-h * exp(fit$linear.predictors))
        pred <- clinical_risk(fit$linear.predictors, y, groups, horizon)
        stopifnot(length(chk) == length(pred), max(abs(chk - pred)) < 1e-8)
    }
    point <- clinical_reclassification(lp0, lp1, y, groups, horizon)
    rows <- split(seq_len(nrow(d)), groups)
    draws <- vapply(seq_len(B), function(b) {
        # Independent sampling with replacement in each cohort. Efron ties need
        # explicit repeated subjects rather than integer case weights.
        index <- unlist(lapply(rows, function(i) i[sample.int(length(i), replace = TRUE)]), use.names = FALSE)
        Y <- y[index, , drop = FALSE]
        s <- groups[index]
        refit <- function(fit) {
            # Tighten the likelihood tolerance for near-zero effects in resampled data.
            # Retain the default relative check for infinite coefficients.
            m <- survival::coxph.fit(fit$x[index, , drop = FALSE], y = Y, strata = s, offset = NULL,
                 init = coef(fit), control = survival::coxph.control(eps=1e-11,toler.inf=sqrt(1e-9)),
                 weights = NULL, method = "efron",
                 rownames = NULL, resid = FALSE)
            stopifnot(all(is.finite(m$coefficients)))
            m$linear.predictors
        }
        clinical_reclassification(refit(fit0), refit(fit1), Y, s, horizon)
    }, numeric(2))
    stopifnot(all(is.finite(draws)))
    limits <- t(apply(draws, 1, quantile, c(.025, .975), names = FALSE))
    boot_se <- apply(draws, 1, sd)
    wald_p <- 2 * pnorm(-abs(point / boot_se))
    tail_p <- pmin(1, 2 * pmin(rowMeans(draws <= 0), rowMeans(draws >= 0)))
    note <- paste("Cohort KM IPCW, bootstrap percentile CI, two-sided Wald P using bootstrap SE.",
                  "Bootstrap sign-tail P is descriptive and uses twice the smaller fraction on either side of zero.")
    if (landmark) {
        note <- paste(note, sprintf(paste("The nested 3-df trajectory model maximizes partial likelihood.",
                    "Its apparent IPCW IDI can be negative (%d/%d positive draws)."),sum(draws[2,] > 0),B))
        if (limits[2,1] <= 0 && limits[2,2] >= 0)
            note <- paste(note,"The IDI percentile interval includes zero. The likelihood-ratio test evaluates model fit.")
        if (limits[2,1] > 0 && wald_p[2] >= .05 && pchisq(lr,df,lower.tail=FALSE) >= .05)
            note <- paste(note,"The percentile interval excludes zero despite nonsignificant Wald and likelihood-ratio tests.")
    }
    out <- data.table(analysis = "prediction", track = "Complete_Case", model = "M2",
        cohort = "Pooled_core_CC", studies = paste(sort(unique(d$cohort)), collapse = "+"),
        endpoint = endpoint, exposure = extra,
        base_terms = paste(base, collapse = "+"), horizon_years = horizon, n = nrow(d), events = sum(y[, 2]),
        cases_by_horizon = sum(y[, 2] == 1 & y[, 1] <= horizon),
        controls_at_horizon = sum(y[, 1] > horizon | (y[, 1] == horizon & y[, 2] == 0)),
        C_base = C[1], C_plus_pef = C[2], delta_C = dc, delta_C_se = ds,
        delta_C_lower = dc - quant * ds, delta_C_upper = dc + quant * ds, delta_C_p = 2 * pnorm(-abs(dc / ds)),
        LR_chisq = lr, LR_df = df, LR_p = pchisq(lr, df, lower.tail = FALSE), delta_AIC = AIC(fit1) - AIC(fit0),
        cNRI = point[1], cNRI_se = boot_se[1], cNRI_lower = limits[1, 1], cNRI_upper = limits[1, 2],
        cNRI_p = wald_p[1], cNRI_boot_p = tail_p[1], IDI = point[2], IDI_se = boot_se[2], IDI_lower = limits[2, 1],
        IDI_upper = limits[2, 2], IDI_p = wald_p[2], IDI_boot_p = tail_p[2],
        IDI_positive_draws = sum(draws[2,] > 0), bootstrap_reps = B,
        performance = "apparent", C_inference = "paired IJ, comparable pairs within cohort through 10 y",
        reclassification = note)
    list(out=out, draws=data.table(endpoint=endpoint,replicate=seq_len(B),cNRI=draws[1,],IDI=draws[2,]))
}

clinical_one <- function(endpoint) {
        landmark <- endpoint %chin% c("landmark","landmark_beyond_latest")
        pef <- if (endpoint=="cvd_no_lookahead") "pef_pct_pred_nola" else "pef_pct_pred"
        columns <- c("cohort", "id", clinical_core(endpoint), "event_cvd", pef,
                     if (endpoint=="landmark_beyond_latest") c("landmark_lag","pef_pct_pred_landmark"),
                     if (landmark) c("follow_years_post_landmark", "pef_traj4") else "follow_years")
        d <- cc(if (landmark) land else inc, columns)[, ..columns]
        # IPCW weighted case and control totals should recover the separate
        # cohort Kaplan-Meier failure and survival probabilities at year 10.
        check_data <- d[, .(cohort, event_cvd,
            duration = if (landmark) follow_years_post_landmark else follow_years)]
        check_data[, w := clinical_weights(cbind(duration, event_cvd), cohort, 10)]
        checks <- check_data[, {
            km <- summary(survfit(Surv(duration, event_cvd) ~ 1), times = 10)$surv
            controls <- -sum(w[w < 0]) / .N
            cases <- sum(w[w > 0]) / .N
            stopifnot(abs(km - controls) < 1e-8, abs(1 - km - cases) < 1e-8)
            .(endpoint = endpoint, n = .N,
              km_survival_10y = km, ipcw_controls = controls, ipcw_cases = cases)
        }, by = cohort]
        key <- digest::digest(list(R.version.string, packageVersion("survival"), RNGkind(), endpoint,
            lapply(list(clinical_core, clinical_weights, clinical_risk, clinical_reclassification, clinical_refit),
                   function(f) deparse(f)), lapply(d, identity)), algo = "md5")
        path <- file.path("internal_audit", paste0("prediction_", key, ".rds"))
        if (file.exists(path)) {
            fit <- readRDS(path)
        } else {
            fit <- clinical_refit(d, endpoint)
            tmp <- tempfile(tmpdir = "internal_audit", fileext = ".rds")
            saveRDS(fit, tmp)
            if (!file.exists(path)) stopifnot(file.rename(tmp, path))
        }
        list(out=fit$out,draws=fit$draws,checks=checks)
}

clinical_prediction <- function(inc, land) {
    message("Paired prediction comparisons with 200 bootstrap refits each")
    fits <- parallel_map(c("cvd","landmark","landmark_beyond_latest","cvd_no_lookahead"),clinical_one,
                         workers=4L,exports=c("inc","land"))
    out <- rbindlist(lapply(fits,"[[","out"))
    checks <- lapply(fits,"[[","checks")
    draws <- rbindlist(lapply(fits,"[[","draws"))
    stopifnot(nrow(out)==4L,nrow(draws)==800L,!anyDuplicated(draws,by=c("endpoint","replicate")),
              all(out$bootstrap_reps == 200L), all(is.finite(out$cNRI)), all(is.finite(out$IDI)))
    fwrite(rbindlist(checks), "internal_audit/clinical_ipcw_check.csv")
    fwrite(draws,"internal_audit/clinical_bootstrap_draws.csv")
    out
}

# Compare unweighted participant-level M2 fits within prespecified strata.
# ESS is Kish's effective sample size with unit case weights. Every participant
# contributes one record. Separate subgroup fits allow all nuisance slopes to vary.
subgroup_suite <- function(inc) {
    d <- cc(inc)
    stopifnot(!anyDuplicated(d, by = c("cohort","id")), uniqueN(d$cohort) == 5)
    groups <- with(d, list(
        Age = ifelse(age < 65, "<65", ">=65"),
        Sex = ifelse(sex_num == 0, "Female", "Male"),
        Smoking = ifelse(smoke_cat == "0_Never", "Never", "Ever"),
        Hypertension = ifelse(htn_num == 1, "Yes", "No"),
        Diabetes = ifelse(dm_num == 1, "Yes", "No"),
        BMI = as.character(cut(bmi, c(-Inf, 25, 30, Inf), right = FALSE,
                              labels = c("<25", "25-29.9", ">=30"))),
        Physical_activity = ifelse(pa_cat == "0_Active", "Active", "Inactive"),
        Region = ifelse(cohort == "CHARLS", "East Asia (CHARLS)", "Europe/Israel & North America")))
    levels_by_group <- list(Age = c("<65", ">=65"), Sex = c("Female", "Male"),
                            Smoking = c("Never","Ever"), Hypertension = c("No","Yes"),
                            Diabetes = c("No","Yes"), BMI = c("<25", "25-29.9", ">=30"),
                            Physical_activity = c("Active","Inactive"),
                            Region = c("Europe/Israel & North America","East Asia (CHARLS)"))
    response <- "Surv(follow_years, event_cvd)"
    fit <- function(x, vars) coxph(reformulate(c(vars, "strata(cohort)"), response),
                                  data = x, singular.ok = FALSE)
    subgroup <- list()
    for (name in names(groups)) {
        d[, grp := factor(groups[[name]], levels = levels_by_group[[name]])]
        stopifnot(!anyNA(d$grp))
        for (ex in c("pef_dec10","pef_lt80")) {
            d[, x := if (ex == "pef_dec10") pef_dec10 else as.integer(pef_pct_pred < 80)]
            # Separate numeric product columns avoid introducing the region
            # main effect, which is already absorbed by cohort strata. Age and
            # BMI retain continuous adjustment plus category-specific intercepts.
            ij <- paste0("int", seq_len(nlevels(d$grp) - 1L))
            d[, (ij) := lapply(levels(grp)[-1], function(g) x * (grp == g))]
            interaction <- fit(d, c("x", core, ij, if (name %in% c("Age","BMI")) "grp"))
            b <- coef(interaction)[ij]
            V <- vcov(interaction)[ij, ij, drop = FALSE]
            chi <- drop(crossprod(b, solve(V, b)))
            pint <- pchisq(chi, length(b), lower.tail = FALSE)
            for (label in levels(d$grp)) {
                z <- d[grp == label]
                adjust <- core[vapply(z[, ..core], uniqueN, integer(1)) > 1L]
                m <- fit(z, c("x", adjust))
                est <- coef(m)["x"]
                se <- sqrt(vcov(m)["x","x"])
                subgroup[[length(subgroup) + 1L]] <- data.table(analysis = "subgroup",
                    subgroup = name, level = label, exposure = ex, measure = "HR",
                    adjustment = paste(adjust, collapse = "+"),
                    studies = paste(sort(unique(z$cohort)), collapse = "+"),
                    n = nrow(z), events = sum(z$event_cvd), ESS = nrow(z),
                    beta = est, se = se, se_scale = "log HR", estimate = exp(est),
                    lower = exp(est - qnorm(.975) * se), upper = exp(est + qnorm(.975) * se),
                    p = 2 * pnorm(-abs(est/se)), interaction_df = length(ij),
                    wald_interaction = chi, p_interaction = pint)
            }
            d[, (ij) := NULL]
        }
    }
    # Saturate the binary impaired x modifier terms. Smoking is parameterized
    # as Ever vs Never for the four-cell additive contrast. Other M2 terms stay.
    add <- list()
    for (name in c("Physical_activity","Hypertension","Smoking")) {
        modifier <- switch(name, Physical_activity="pa_cat", Hypertension="htn_num", Smoking="smoke_cat")
        adjust <- setdiff(core, modifier)
        d[, `:=`(x = as.integer(pef_pct_pred < 80), z = as.integer(groups[[name]] == levels_by_group[[name]][2]))]
        m <- fit(d, c("x", "z", "x:z", adjust))
        ix <- c("x", "z", "x:z")
        b <- unname(coef(m)[ix])
        V <- vcov(m)[ix, ix]
        H10 <- exp(b[1])
        H01 <- exp(b[2])
        H11 <- exp(sum(b))
        excess <- H11 - H10 - H01 + 1
        denom <- H10 + H01 - 2
        stopifnot(abs(denom) > 1e-10)
        vals <- c(RERI = excess, AP = excess/H11, SI = (H11 - 1)/denom)
        # Derivatives in the joint covariance basis beta_x, beta_z, beta_x:z.
        dH11 <- rep(H11, 3)
        ddenom <- c(H10, H01, 0)
        deriv <- rbind(dH11 - ddenom,
                       (dH11 - ddenom) / H11 - excess * dH11 / H11^2,
                       dH11 / denom - (H11 - 1) * ddenom / denom^2)
        se <- sqrt(diag(deriv %*% V %*% t(deriv)))
        add[[name]] <- data.table(analysis = "additive_interaction", subgroup = name,
            level = paste(rev(levels_by_group[[name]]), collapse = " vs "), exposure = "pef_lt80",
            measure = names(vals), adjustment = paste(c(adjust, name), collapse = "+"),
            studies = paste(sort(unique(d$cohort)), collapse = "+"),
            n = nrow(d), events = sum(d$event_cvd), ESS = nrow(d),
            HR10 = H10, HR01 = H01, HR11 = H11, estimate = vals, se = se, se_scale = "delta, natural",
            lower = vals - qnorm(.975) * se, upper = vals + qnorm(.975) * se,
            p = 2 * pnorm(-abs((vals - c(0,0,1))/se)))
    }
    out <- rbindlist(c(subgroup, add), fill = TRUE)
    out[, `:=`(model = "M2", track = "Complete_Case", endpoint = "cvd",
               reference = fifelse(exposure == "pef_lt80", ">=80%", "per 10 percentage-point decrease"))][]
}

# VanderWeele & Ding 2017, Table 2. Do not infer rarity from an event
# fraction diluted by censoring. Report both common-outcome approximations
# and, separately, the direct ratio-as-RR sensitivity for rare outcomes.
evalues <- function(p1, p2) {
    cols <- c("analysis","cohort","endpoint","model","population","exposure","term",
              "measure","n","events","estimate","lower","upper","track")
    z <- rbindlist(list(p1[, ..cols], p2[, ..cols]))
    z <- z[model == "M2" & measure %chin% c("HR","OR") & exposure != "pef_trend"]
    stopifnot(nrow(z) > 0, all(z$lower > 0), all(z$lower <= z$estimate), all(z$upper >= z$estimate))
    ev <- function(r) {
        a <- pmax(r, 1/r)
        a + sqrt(a * (a - 1))
    }
    toRR <- function(r, measure) ifelse(measure == "HR",
        (1 - .5^sqrt(r)) / (1 - .5^sqrt(1/r)), sqrt(r))
    z[, ci_limit := pmin(upper, pmax(1, lower))]
    z[, `:=`(source_analysis = analysis, analysis = "E_value",
            RR_approx = toRR(estimate, measure),
            E_value_point = ev(toRR(estimate, measure)),
            E_value_ci_limit = ev(toRR(ci_limit, measure)),
            E_value_point_rare = ev(estimate), E_value_ci_limit_rare = ev(ci_limit))]
    z[]
}



# ---- Sensitivity ----
hf_screen <- function(d) d[cohort!="HRS" | (w0>=10L & baseline_hf==0L)]
hf_cell_counts <- function(inc) {
  eligible <- hf_eligible(inc)
  domains <- list(primary=eligible,explicit_HF_free=hf_screen(eligible),
    UK_GOLD_ge070=eligible[cohort %chin% c("ELSA","UKHLS") & non_obstructive_gold==1])
  labels <- c(primary="Pooled_3cohorts",explicit_HF_free="Pooled_explicit_HF_free",
              UK_GOLD_ge070="Pooled_UK_GOLD_ge070")
  count <- function(d) d[,.(n=.N,events=sum(event_hf),person_years=sum(follow_hf)),by=.(cohort,pef_cat4)]
  rows <- rbindlist(lapply(names(domains),function(nm) {
    rbindlist(lapply(c("Full_sample","Complete_Case"),function(tk) {
      d <- if(tk=="Full_sample") copy(domains[[nm]]) else cc(domains[[nm]])
      by_study <- count(d)
      d[,cohort:=unname(labels[nm])]
      rbindlist(list(by_study,count(d)))[,':='(track_sample=tk,scope=nm)]
    }))
  }))
  rows[,rate_per_1000_py:=1000*events/person_years]
  setcolorder(rows,c("scope","cohort","track_sample","pef_cat4"))
  stopifnot(nrow(rows)==88L,all(rows$n>0),all(rows$person_years>0))
  rows[order(scope,track_sample,cohort,pef_cat4)]
}

hf_sensitivity <- function(inc) {
  d <- hf_eligible(inc)
  fit <- function(x,pop,tk) {
    tag <- switch(tk,Complete_Case="Pooled_core_CC",MICE_m20="Pooled_MICE",MICE_hf_m20="Pooled_MICE_hf")
    fit_set(x,"hf","M2",pop,tag=tag,fast=TRUE)[,track:=tk]
  }
  screened <- function(x,tk) {
    strict <- hf_screen(x)
    rbindlist(list(fit(strict,"explicit_HF_free",tk),
      fit(x[follow_hf>2],"HF_lag_2y",tk),fit(strict[follow_hf>2],"explicit_HF_free_lag_2y",tk)))
  }
  # Restrict to the risk set before deriving the HF-specific cumulative hazard.
  raw <- rbindlist(parallel_map(1:20,function(i) {
    a <- screened(imputed_data(d,"inc",i),"MICE_m20")
    b <- fit(imputed_data(d,"inc_hf",i),"HF_imputation","MICE_hf_m20")
    rbindlist(list(a,b))[,imputation:=i]
  }))
  fwrite(raw[,.(population,track,cohort,term,n,events,imputation,beta,se)],
         "internal_audit/cox_imputations_hf_sensitivity.csv")
  rbindlist(list(screened(d,"Complete_Case"),pool_cox(raw)),fill=TRUE)
}

sensitivity_suite <- function(inc,p1,p2,mort) {
  parts <- list()
  add <- function(section,label,x) {
    y <- copy(x)
    if(!"track" %in% names(y)) y[,track:="Complete_Case"]
    y[,y_label:=label]
    y[,sensitivity:=section]
    parts[[length(parts)+1L]] <<- y
  }
  primary <- p1[endpoint=="cvd" & population=="all" & model=="M2" & measure=="HR"]
  add("S1","Multiple imputation, including both Knapp-Hartung variants",
      primary[track=="MICE_m20" & k==5])
  add("S2","Complete cases",primary[track=="Complete_Case" & k==5])
  fit <- function(x,label,m="M2",metrics=NULL) fit_set(x,"cvd",m,pop=label,metrics=metrics,fast=TRUE)
  add("S3","Exclude events and censorings through year 2",fit(inc[follow_years>2],"lag_2y"))
  add("S4","Never smokers",fit(inc[smoke_cat=="0_Never"],"never_smokers"))
  add("S5","M2 plus systolic BP",fit(inc,"measured_sbp","M3"))
  add("S5","M2 plus systolic BP and log CRP",fit(inc,"measured_sbp_crp","M3b"))
  a <- inc[cohort=="CHARLS"]
  b <- readRDS("internal_audit/charls_lunge_only_extra.rds")
  stopifnot(all(a$asthma==0),all(b$lung_lunge_only==0),!any(b$id %in% a$id))
  add("S6","CHARLS, no chronic lung disease or asthma",fit(a,"R1LUNGE_0_R1ASTHMAE_0"))
  add("S6","CHARLS, no chronic lung disease, asthma unrestricted",
      fit(rbindlist(list(a,b),fill=TRUE),"R1LUNGE_0"))
  alt <- copy(inc)
  stopifnot(all(alt$pef_pred_external>0))
  alt[,':='(external_dec10=(100-100*pef_lmin/pef_pred_external)/10,raw_dec50= -pef_lmin/50)]
  add("S7","Pooled eight-cohort reference, per 10 percentage points lower",
      fit(alt,"pooled_reference","M2","external_dec10"))
  add("S7","Cohort and sex reference, per SD lower",primary[cohort=="Pooled_core_CC" & exposure=="pef_dec1sd"])
  add("S7","Raw PEF, per 50 L/min lower, adjusted for height",fit(alt,"raw_pef","M2_height","raw_dec50"))
  for(pp in c("gold","lln","ratio_adjusted","gold_ratio_adjusted"))
    add("S8",switch(pp,gold="FEV1/FVC >= 0.70",lln="FEV1/FVC >= LLN",
      ratio_adjusted="Continuous FEV1/FVC adjustment",
      gold_ratio_adjusted="FEV1/FVC >= 0.70 with continuous adjustment"),
      p1[population==pp & model=="M2" & analysis!="REML"])
  add("S9","Cause-specific hazard",p1[model=="M2" & population=="all" & analysis=="Cox" &
    ((cohort %chin% c("CHARLS","HRS","SHARE") & endpoint=="cvd") |
     (cohort=="NHANES" & endpoint=="cvd_mort")) & track=="Complete_Case"])
  add("S9","Subdistribution hazard",p1[analysis=="Fine-Gray"])
  last <- inc[!is.na(last_cvd_assessment)]
  last[event_cvd==0,follow_years:=last_cvd_assessment]
  add("S10","Last CVD assessment",fit(last,"censor_last_assessed"))
  early <- copy(inc)
  early[follow_years>5,':='(event_cvd=0L,follow_years=5)]
  late <- inc[follow_years>5]
  late[,follow_years:=follow_years-5]
  add("S10","First five years",fit(early,"years_0_to_5"))
  add("S10","After year five",fit(late,"after_year_5"))
  for(tk in c("Complete_Case","MICE_m20")) for(co in sort(unique(inc$cohort))) {
    y <- meta_effects(primary[track==tk & analysis=="Cox" & cohort!=co],paste0("REML_without_",co))
    y[,':='(omitted=co,track=tk)]
    add("S11",paste("Omit",co),y)
  }
  uk <- inc[cohort=="UKHLS"]
  w9 <- uk[!is.na(follow_years_w9)]
  add("S12","UKHLS Waves 3-16 (full Wave-10 routing)",fit(uk,"W16"))
  confirmed <- uk[follow_years_w10_confirmed_new>0 & !is.na(event_cvd_w10_confirmed_new)]
  confirmed[,':='(event_cvd=event_cvd_w10_confirmed_new,follow_years=follow_years_w10_confirmed_new)]
  add("S12","UKHLS Waves 3-16 (Wave-10 confirmed interval reports, lifetime-only reports unassessed)",
      fit(confirmed,"W10_confirmed_new"))
  add("S12","UKHLS Waves 3-16 excluding participants with Wave-10 lifetime-only first reports",
      fit(uk[uk_w10_everonly_flag==0L],"W10_excl_everonly"))
  strict <- uk[!is.na(follow_years_w10_strict)]
  strict[,':='(event_cvd=event_cvd_w10_strict,follow_years=follow_years_w10_strict)]
  add("S12","UKHLS Waves 3-16 (strict Wave-9 negative confirmation for Wave-10 ever-positives)",
      fit(strict,"W10_strict"))
  add("S12","UKHLS waves 3-16 among those assessed by wave 9",fit(w9,"W16_matched"))
  w9[,':='(follow_years=follow_years_w9,event_cvd=event_cvd_w9)]
  add("S12","UKHLS Waves 3-9",fit(w9,"W9"))
  add("S12","Four cohorts omitting UKHLS",fit(inc[cohort!="UKHLS"],"Pooled_without_UKHLS"))
  harm <- inc[!is.na(follow_years_harm_waves)]
  harm[,':='(event_cvd=event_cvd_harm_waves,follow_years=follow_years_harm_waves)]
  add("S13","Restrict CHARLS to Wave 4 and ELSA to Wave 10",fit(harm,"harm_waves"))
  single <- copy(inc)
  single[,':='(event_cvd=event_cvd_w6_collapsed,follow_years=follow_years_w6_collapsed)]
  add("S13","Collapse CHARLS Wave 6 sub-rounds to a single visit",fit(single,"w6_collapsed"))
  add("S13","Omit CHARLS and ELSA",fit(inc[!cohort %chin% c("CHARLS","ELSA")],"omit_CHARLS_ELSA"))
  us <- mort[non_obstructive_gold==1]
  ab <- us[fev1_grade %chin% c("A","B")]
  add("S14","NHANES FEV1/FVC >= 0.70, both grades A-C, MEC examination follow-up",
      p1[endpoint=="cvd_mort" & population=="gold" &
      cohort=="NHANES" & model=="M2"])
  add("S14","FEV1/FVC >= 0.70, FEV1 grade A-B and FVC grade A-C, MEC examination follow-up",
      fit_set(ab,"cvd_mort","M2","gold_fev1_AB"))
  add("S14","FEV1/FVC >= 0.70, both grades A-B, MEC examination follow-up",
      fit_set(ab[fvc_grade %chin% c("A","B")],"cvd_mort","M2","gold_both_AB"))
  interview <- us[follow_years_int>0]
  interview[,follow_years:=follow_years_int]
  add("S14","FEV1/FVC >= 0.70, both grades A-C, home interview follow-up",
      fit_set(interview,"cvd_mort","M2","gold_permth_int"))
  add("S14","FEV1/FVC >= 0.70, all grades A-F, MEC examination follow-up",
      fit_set(mort[non_obstructive_gold_all_grades==1L],"cvd_mort","M2","gold_all_grades_AF"))
  add("S15","Three cohorts, primary CVD imputation",p1[cohort=="Pooled_MICE" & endpoint=="hf" &
      population=="all" & model=="M2"])
  hf <- hf_sensitivity(inc)
  add("S15","Three cohorts, HF-specific imputation",hf[population=="HF_imputation"])
  hf_verified <- function(suffix,pop) {
    x <- inc[cohort %chin% c("HRS","ELSA","UKHLS")]
    x[,':='(event_hf=get(paste0("event_hf_",suffix)),follow_hf=get(paste0("follow_hf_",suffix)))]
    fit_set(hf_eligible(x),"hf","M2",pop,tag="Pooled_core_CC",fast=TRUE)
  }
  add("S15","Three cohorts, HRS raw CHF history and item routing reconciled",
      hf_verified("rawclean","HRS_rawclean"))
  add("S15","Three cohorts, HRS Wave 8-9 entrants followed from first confirmed HF-negative visit at Wave 10 or later",
      hf_verified("first_neg","HRS_first_confirmed_HF_neg"))
  hf_labels <- c(
    explicit_HF_free="Three cohorts, HRS Wave 10 or later with explicit negative baseline HF",
    HF_lag_2y="Three cohorts, follow-up beyond two years",
    explicit_HF_free_lag_2y="Explicit baseline HF screen and follow-up beyond two years")
  for(nm in names(hf_labels)) add("S15",unname(hf_labels[nm]),hf[population==nm])
  recovery <- p2[term=="Recovered_vs_Persistent_Impaired" & model=="M2" &
       ((analysis=="stratified Cox" & (population!="all" | track=="MICE_m20")) |
        (cohort %chin% c("REML_MICE_modified_knha","REML_MICE_compat_modified_knha") &
         population %chin% c("baseline_spline_lag","initially_impaired_spline_lag")))]
  labels <- c(all="Primary landmark imputation",target_compatible_mice="Target-compatible landmark imputation",
    baseline_spline_lag="Four trajectories with baseline PEF spline and inter-wave lag",
    initially_impaired_spline_lag="Initially below 80% with baseline PEF spline and inter-wave lag",
    country_strata_spline_lag="SHARE country strata with baseline PEF spline and inter-wave lag")
  for(nm in names(labels)) add("S16",unname(labels[nm]),recovery[population==nm])
  zero <- inc[complete.cases(pef_pct_pred_nola,pef_dec10_nola,pef_cat4_nola,smoke_cat_nola)]
  add("S17","Five cohorts using baseline or earlier height and smoking only",
      fit(zero,"no_lookahead",metrics=c("pef_dec10_nola","pef_cat4_nola")))
  ans <- combine_models(parts)
  setnames(ans,"y_label","description")
  setcolorder(ans,c("sensitivity","description","track"))
  ans[]
}

km_coordinates <- function(inc,land) {
  one <- function(d,design,exposure,time) {
    d[,{
      y <- get(time)
      fit <- survfit(Surv(y,event_cvd)~1,conf.type="log-log")
      grid <- sort(unique(c(0:floor(max(y)),fit$time)))
      k <- findInterval(grid,fit$time)+1L
      event <- match(grid,fit$time,nomatch=0L)+1L
      # Risk counts immediately before t. Include every event or censoring time.
      risk <- length(y)-findInterval(grid,sort(y),left.open=TRUE)
      low <- c(1,fit$lower)[k]
      high <- c(1,fit$upper)[k]
      p <- c(1,fit$surv)[k]
      .(design=design,exposure=exposure,year=grid,n_at_risk=risk,
        n_event=c(0,fit$n.event)[event],n_censor=c(0,fit$n.censor)[event],
        survival=p,incidence=1-p,incidence_lower=1-high,incidence_upper=1-low)
    },by=.(category=get(exposure))]
  }
  rbindlist(list(one(inc,"inc","pef_cat4","follow_years"),one(inc,"inc","pef_lt80","follow_years"),
                 one(land,"land","pef_traj4","follow_years_post_landmark")))
}

mi_spline <- function(inc) {
  k <- unname(quantile(inc$pef_pct_pred,c(.05,.35,.65,.95)))
  ns <- splines::ns(inc$pef_pct_pred,knots=k[2:3],Boundary.knots=k[c(1,4)])
  grid <- 30:165
  D <- sweep(predict(ns,grid),2L,drop(predict(ns,100)))
  parts <- lapply(1:20,function(i) {
    x <- imputed_data(inc,"inc",i)
    X <- cbind(ns,model.matrix(reformulate(core),x)[,-1])
    fit <- coxph.fit(X,Surv(x$follow_years,x$event_cvd),as.integer(factor(x$cohort)),NULL,NULL,
                     coxph.control(),NULL,"efron",rownames(X),resid=FALSE,nocenter=c(-1,0,1))
    list(b=fit$coefficients[1:3],V=fit$var[1:3,1:3])
  })
  b <- t(vapply(parts,"[[",numeric(3),"b"))
  U <- Reduce("+",lapply(parts,"[[","V"))/20
  B <- cov(b)
  V <- U+1.05*B
  Q <- colMeans(b)
  beta <- drop(D%*%Q)
  se <- sqrt(pmax(0,rowSums((D%*%V)*D)))
  half <- vapply(seq_along(grid),function(i) {
    if(grid[i]==100) return(0)
    r <- rubin_stats(drop(b%*%D[i,]),vapply(parts,function(x)
      drop(D[i,]%*%x$V%*%D[i,]),numeric(1)),sum(inc$event_cvd)-13L)
    qt(.975,r$df)*se[i]
  },numeric(1))
  # Second differences annihilate the linear component in this spline basis.
  rot <- svd(diff(predict(ns,seq(k[1],k[4],length.out=50)),differences=2))$v[,1:2]
  w <- function(R) drop(crossprod(crossprod(R,Q),solve(crossprod(R,V%*%R),crossprod(R,Q))))
  stats <- c(w(diag(3)),w(rot))
  list(curve=data.table(cohort="Pooled_MICE",track="MICE_m20",n=nrow(inc),events=sum(inc$event_cvd),
              pef_pct_pred=grid,reference=100,estimate=exp(beta),lower=exp(beta-half),upper=exp(beta+half)),
       tests=data.table(cohort="Pooled_MICE",track="MICE_m20",test="Rubin covariance, asymptotic Wald",
         knot05=k[1],knot35=k[2],knot65=k[3],knot95=k[4],overall_chisq=stats[1],nonlinear_chisq=stats[2],
         p_overall=pchisq(stats[1],3,lower.tail=FALSE),p_nonlinear=pchisq(stats[2],2,lower.tail=FALSE)))
}



# ---- Publication ----
# The numbered display tables are views of the unrounded analysis exports.
p_label <- function(p) fifelse(is.na(p),NA_character_,fifelse(p<.001,"<0.001",sprintf("%.3f",p)))
interval <- function(q,l,u,places=3) {
  pattern <- paste0("%.",places,"f (%.",places,"f to %.",places,"f)")
  fifelse(is.na(q)|is.na(l)|is.na(u),NA_character_,sprintf(pattern,q,l,u))
}
display_ratios <- function(z) {
  x <- copy(z)
  x[,outcome:=fcase(endpoint=="cvd","Incident CVD",endpoint=="heart","Heart disease",
    endpoint=="stroke","Stroke",endpoint=="hf","Heart failure",
    endpoint=="cvd_mort","Cardiovascular mortality",endpoint=="all_mort","All-cause mortality",
    endpoint=="landmark","Post-landmark CVD",endpoint=="prevalence","Prevalent CVD",default=endpoint)]
  x[,contrast:=fcase(term %chin% c("pef_dec10","pef_dec10_nola"),"Per 10 percentage points lower",
    term=="pef_dec1sd","Per 1 SD lower",term=="1_Mild_80_99","80 to <100% vs >=100%",
    term=="2_Moderate_60_79","60 to <80% vs >=100%",term=="3_Reduced_lt60","<60% vs >=100%",
    term=="pef_trend","Per lower category",term=="1_Recovered_to_Normal","Recovered vs persistently normal",
    term=="2_Incident_Decline","Declined vs persistently normal",
    term=="3_Persistent_Impaired","Persistently impaired vs persistently normal",
    term=="Recovered_vs_Persistent_Impaired","Recovered vs persistently impaired",
    term=="external_dec10","Pooled reference, per 10 points lower",term=="raw_dec50","Per 50 L/min lower",
    default=term)]
  x[,sample:=fcase(track=="MICE_m20","Multiple imputation",
                    track=="MICE_compat_m20","Landmark-compatible imputation",
                    track=="MICE_hf_m20","HF-specific imputation",track=="Complete_Case","Complete cases",
                    default="Full eligible sample")]
  x[,method:=fcase(endsWith(cohort,"_modified_knha"),"REML, modified Knapp-Hartung",
                   cohort=="REML_MICE_knha","REML, Knapp-Hartung",
                   analysis=="REML","Random effects, REML",analysis=="stratified Cox","Stratified Cox",
                   default=analysis)]
  x[,.(outcome,contrast,sample,model,method,cohort,population,n,events,measure,
       estimate_95_CI=interval(estimate,lower,upper),P=p_label(p),
       I2_pct=round(I2,1),prediction_interval=ifelse(is.na(prediction_lower),NA_character_,
          sprintf("%.3f to %.3f",prediction_lower,prediction_upper)))]
}
# Align estimates on a verified endpoint/contrast key. All eligible M1 and
# imputed M2 records share a denominator. Core complete cases have their own.
main_table <- function(x,landmark=FALSE) {
  tags <- c(M1="Pooled",M2_MICE="Pooled_MICE",M2_CC="Pooled_core_CC",
            REML_MICE=if(landmark) "REML_MICE_landmark" else "REML_MICE_incident",
            REML_MICE_modKH="REML_MICE_modified_knha",
            REML_CC="REML_core_CC",REML_CC_modKH="REML_CC_modified_knha")
  target <- if(landmark) "landmark" else c("cvd","heart","stroke","hf")
  z <- display_ratios(x[population=="all" & cohort %chin% tags & endpoint %chin% target &
                        measure=="HR"])
  stopifnot(!anyDuplicated(z,by=c("cohort","outcome","contrast")))
  ans <- z[cohort=="Pooled_MICE",.(outcome,contrast,n,events)]
  stopifnot(nrow(ans)==if(landmark) 4L else 24L)
  for(nm in names(tags)) {
    a <- z[cohort==tags[nm]][ans[,.(outcome,contrast)],on=.(outcome,contrast)]
    stopifnot(nrow(a)==nrow(ans),!anyNA(a$estimate_95_CI),!anyNA(a$P))
    if(nm=="M2_CC") ans[,':='(n_CC=a$n,events_CC=a$events)]
    if(grepl("_CC",nm,fixed=TRUE)) stopifnot(all(a$n==ans$n_CC),all(a$events==ans$events_CC))
    else stopifnot(all(a$n==ans$n),all(a$events==ans$events))
    ans[,(paste0(nm,c("_HR_95_CI","_P"))):=list(a$estimate_95_CI,a$P)]
    if(nm=="REML_MICE") ans[,REML_MICE_I2_pct:=a$I2_pct]
  }
  ans[]
}

# Tables use human-readable effect and interval columns. Numeric data and
# variable-specific denominators remain available in the corresponding section.
numbered_tables <- function(p1,p2,p3,p4,diag,sens,sg,clinical,calibration) {
  pooled <- c("Pooled","Pooled_MICE","Pooled_core_CC","REML_MICE_incident","REML_core_CC",
              "REML_incident","REML_landmark","REML_MICE_landmark",
              "REML_MICE_modified_knha","REML_CC_modified_knha")
  write_result(main_table(p1),"table2_incident_cvd")
  write_result(main_table(p2,TRUE),"table3_landmark_cvd")
  write_result(calibration[,.(cohort,ratio_source,exposure,category,n,
        preserved_070=sprintf("%d (%.1f%%)",gold_ge70_n,gold_ge70_pct),
        below_070=sprintf("%d (%.1f%%)",gold_lt70_n,gold_lt70_pct),
        preserved_lln=sprintf("%d (%.1f%%)",lln_ge_n,lln_ge_pct),
        below_lln=sprintf("%d (%.1f%%)",lln_lt_n,lln_lt_pct))],"table_s4_spirometry")
  x <- rbindlist(list(p1,p2),fill=TRUE)
  write_result(display_ratios(x[population=="all" & k==1 & analysis %chin% c("Cox","logistic")]),
               "table_s5_cohort_estimates")
  write_result(diag[,.(design,cohort,variable,level,n,imputed_n,method,
    observed=round(observed_mean_or_proportion,4),completed=round(completed_mean_or_proportion,4),
    imputed_only=round(imputed_mean_or_proportion,4),RIV=round(RIV,4),FMI=round(FMI,4))],
    "table_s6_imputation")
  write_result(p3[,.(analysis,track,outcome_scale,cohort,term,n,n_obs,n_cases,unit,
      change_95_CI=interval(beta,lower,upper),P=p_label(p))],"table_s7_trajectories")
  write_result(p4[analysis=="gformula",.(population,track,scenario,n,events,horizon_years,
        risk_pct_95_CI=interval(risk_pct,risk_lower,risk_upper,2),
        RD_per_1000_95_CI=fifelse(abs(rd_per_1000)<.005 & rd_per_1000!=0,
          interval(rd_per_1000,rd_lower,rd_upper,4),interval(rd_per_1000,rd_lower,rd_upper,2)),
        RR_95_CI=interval(rr,rr_lower,rr_upper),preventable_pct_95_CI=interval(ppf_pct,ppf_lower,ppf_upper,2),
        NNI=fifelse(nni_status=="finite",round(nni,1),NA_real_),nni_status)],"table_s8_standardized_risks")
  write_result(p4[analysis!="gformula",.(analysis,cohort,population,marker,visit,n,horizon_years,
        PEF_points_per_SD_95_CI=interval(beta,lower,upper),P=p_label(p),BH_q=p_label(q),
        total_RD_per_1000_95_CI=interval(total_rd_1000,total_lower,total_upper),
        direct_RD_per_1000_95_CI=interval(direct_rd_1000,direct_lower,direct_upper),
        indirect_RD_per_1000_95_CI=interval(indirect_rd_1000,indirect_lower,indirect_upper))],
        "table_s9_biomarkers_mediation_olink")
  write_result(cbind(sens[,.(sensitivity,description)],display_ratios(sens)),"table_s10_sensitivity")
  write_result(sg[,.(analysis,subgroup,level,exposure,n,events,ESS,measure,
      estimate_95_CI=interval(estimate,lower,upper),P=p_label(p),P_interaction=p_label(p_interaction))],
      "table_s11_interaction")
  pred <- clinical[analysis=="prediction",.(endpoint,cohort,track,exposure,n,events,
        C_base=round(C_base,5),C_plus=round(C_plus_pef,5),
        delta_C_95_CI=interval(delta_C,delta_C_lower,delta_C_upper,5),P_delta_C=p_label(delta_C_p),
        LR_chisq=round(LR_chisq,2),LR_df,P_LR=p_label(LR_p),delta_AIC=round(delta_AIC,2),
        cNRI_95_CI=interval(cNRI,cNRI_lower,cNRI_upper,4),P_cNRI=p_label(cNRI_p),
        IDI_95_CI=interval(IDI,IDI_lower,IDI_upper,5),P_IDI=p_label(IDI_p))]
  ev <- clinical[analysis=="E_value" & population=="all" & cohort %chin% c(pooled,"NHANES","LASI","KNHANES"),
    .(endpoint,cohort,track,exposure,n,events,term,measure,estimate_95_CI=interval(estimate,lower,upper),
      E_value_point=round(E_value_point,3),E_value_ci_limit=round(E_value_ci_limit,3))]
  write_result(rbindlist(list(pred,ev),fill=TRUE),"table_s12_prediction_evalues")
}

stage_sections <- c("cohort_flow","pef_reference_equations_8cohorts","table1_baseline_by_pef_cat4",
  "table2_incident_cvd","table3_landmark_cvd","table_s1_variable_provenance_8cohorts",
  "table_s2_missingness_audit_8cohorts","table_s3_cohort_overview_8cohorts",
  "table_s4_spirometry","table_s5_cohort_estimates","table_s6_imputation","table_s7_trajectories",
  "table_s8_standardized_risks","table_s9_biomarkers_mediation_olink","table_s10_sensitivity",
  "table_s11_interaction","table_s12_prediction_evalues","mice_diagnostics_summary",
  "spirometry_calibration_summary","pillar1_survival_meta","pillar2_landmark_evolution",
  "pillar3_discontinuous_trajectory","pillar4_gformula_and_proteomics","sensitivity_analyses_suite",
  "subgroup_and_interaction_suite","clinical_prediction_and_evalues","figure_rcs_curve",
  "rcs_tests","figure_km_curves_and_risktable","figure_trajectory_curve_data",
  "country_and_denominator_summary","hf_cell_counts","trajectory_support_counts",
  "hrs_hf_verification_summary","ukhls_wave10_four_way_audit","ukhls_olink_qc_summary",
  "nhanes_spirometry_quality_by_cycle","trajectory_yearly_support")

read_result <- function(s) {
  # Retain display precision even in P columns containing no '<0.001' values.
  fields <- if(s %in% c("table2_incident_cvd","table3_landmark_cvd"))
    list(character=c("M1_P","M2_MICE_P","M2_CC_P","REML_MICE_P","REML_CC_P",
                     "REML_MICE_modKH_P","REML_CC_modKH_P")) else NULL
  fread(paste0("results/",s,".csv"),na.strings=c("","NA"),encoding="UTF-8",colClasses=fields)
}
export_publication <- function() {
  # Format from the numerical CSVs so regenerating display tables alone never
  # requires refitting a survival or bootstrap model.
  do.call(numbered_tables,lapply(c("pillar1_survival_meta","pillar2_landmark_evolution",
    "pillar3_discontinuous_trajectory","pillar4_gformula_and_proteomics","mice_diagnostics_summary",
    "sensitivity_analyses_suite","subgroup_and_interaction_suite","clinical_prediction_and_evalues",
    "spirometry_calibration_summary"),read_result))
  bundle_results()
}
bundle_results <- function() {
  sections <- setNames(lapply(stage_sections,read_result),stage_sections)
  for(s in sections) stopifnot(nrow(s)>0L,!any(c("id","pid","pidp","merge_id","hrs_person_id","seqn","psu_uid") %in% tolower(names(s))),
    all(vapply(s,function(v) !is.numeric(v) || !any(is.nan(v)|is.infinite(v)),logical(1))))
  meta <- list(protocol="Stage 2",seed=20261230L,m=20L,maxit=10L,bootstrap_reps=200L,
    confidence_level=.95,reference="Cohort and sex-specific never smokers aged 40-85 without lung disease or CVD",
    exposure="PEF percentage predicted. Per 10 percentage points lower, per residual SD lower or relative to >=100%.",
    M1="Age and sex",M2=core,exception="KNHANES lacks activity. Its adjusted prevalence models use seven covariates.",
    follow_up="Component-specific follow-up. Landmark time resets at the second PEF visit. NHANES mortality starts at the MEC examination.",
    imputation=paste("Within-cohort incident and landmark fits include the event and Nelson-Aalen hazard.",
      "Sensitivity fits use HF-specific predictors or both landmark readings, lag and trajectory."),
    inference="Rubin pooling on the log ratio scale precedes REML. knha is conventional and adhoc is variance-floored.",
    spirometry="FEV1/FVC >=0.70 or internal residual z >= -1.645. Both NHANES grades must be A-C. The ELSA ratio uses summary maxima and same-blow origin is unverified.",
    effect_scale="Ratios for survival and prevalence. Beta and SE on log scale. Absolute changes for trajectories.",
    prediction="Apparent 10-year discrimination and Kaplan-Meier censoring-weighted reclassification in complete cases.",
    interpretation="Associations and model-based standardized risks. Mediation is exploratory.",
    tables=setNames(as.list(stage_sections[3:17]),c(paste0("Table",1:3),paste0("TableS",1:12))),
    figures=list(
      Graphical_Abstract=c("cohort_flow","table2_incident_cvd","table3_landmark_cvd","table_s7_trajectories"),
      Fig1=c("spirometry_calibration_summary","figure_rcs_curve","rcs_tests","figure_km_curves_and_risktable"),
      Fig2=c("pillar2_landmark_evolution","table3_landmark_cvd","figure_km_curves_and_risktable"),
      Fig3=c("figure_trajectory_curve_data","pillar3_discontinuous_trajectory","table_s7_trajectories"),
      FigS1=c("cohort_flow","table_s3_cohort_overview_8cohorts","country_and_denominator_summary"),
      FigS2="pef_reference_equations_8cohorts",
      FigS3=c("pillar1_survival_meta","table2_incident_cvd","table_s10_sensitivity"),
      FigS4=c("pillar4_gformula_and_proteomics","table_s8_standardized_risks"),
      FigS5="table_s10_sensitivity",
      FigS6="subgroup_and_interaction_suite",
      FigS7=c("clinical_prediction_and_evalues","table_s12_prediction_evalues")))
  out <- "results/Source_Results.json"
  jsonlite::write_json(c(list(metadata=meta),sections),out,dataframe="rows",digits=NA,
                      na="null",null="null",auto_unbox=TRUE,pretty=FALSE)
  stopifnot(file.size(out)<7.5*1024^2,jsonlite::validate(readLines(out,warn=FALSE,encoding="UTF-8")))
  message("Source_Results.json ",file.size(out)," bytes, ",length(sections)," CSV sections")
}
if (bundle_only) {
  bundle_results()
  quit(save="no",status=0L)
}

record <- function(tab,name) {
  stopifnot(nrow(tab)>0L,all(vapply(tab,function(x)
    !is.numeric(x) || !any(is.nan(x)|is.infinite(x)),logical(1))))
  write_result(tab,name)
  message(name,"  ",nrow(tab)," rows")
}
write_provenance()
descriptives(inc,mort,cal,land)
record(hf_cell_counts(inc),"hf_cell_counts")
record(km_coordinates(inc,land),"figure_km_curves_and_risktable")
sg <- subgroup_suite(inc)
record(sg,"subgroup_and_interaction_suite")
pred <- clinical_prediction(inc,land)
observed <- observed_pillar1(inc,mort,cal)
observed_land <- observed_primary(land,"land")

ensure_mi(inc,land)
diag_table <- mi_diagnostics(inc,land)
record(diag_table,"mice_diagnostics_summary")
p1 <- combine_models(list(mi_primary(inc,"inc"),observed))
p2 <- combine_models(list(mi_primary(land,"land"),observed_land,landmark_sensitivities(land)))
record(p1,"pillar1_survival_meta")
record(p2,"pillar2_landmark_evolution")
spline_mi <- mi_spline(inc)
record(rbindlist(list(spline_mi$curve,read_result("figure_rcs_curve"))),"figure_rcs_curve")
spline_cc <- p1[term=="spline_LRT",.(cohort,track,test="Likelihood ratio",knot05,knot35,
                      knot65,knot95,overall_chisq,nonlinear_chisq,p_overall,p_nonlinear)]
record(rbindlist(list(spline_mi$tests,spline_cc)),"rcs_tests")
sens <- sensitivity_suite(inc,p1,p2,mort)
record(sens,"sensitivity_analyses_suite")
clinical <- rbindlist(list(pred,evalues(p1,p2)),fill=TRUE)
record(clinical,"clinical_prediction_and_evalues")
p3 <- pillar3(panel,inc)
record(p3,"pillar3_discontinuous_trajectory")
p4 <- pillar4(inc,mort,cal)
record(p4,"pillar4_gformula_and_proteomics")
export_publication()
writeLines(capture.output(sessionInfo()),"internal_audit/sessionInfo.txt")
message("Stage 2 estimates and source tables complete.")
