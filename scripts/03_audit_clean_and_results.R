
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


set.seed(20261230L)
attach_package("survival")

# ---- Audit ukhls ----
# Independent checks on all nurse participants. Use matched raw vectors, not the
# harmonizer or its wave-level records, to reconstruct both analytic populations.
audit_ukhls <- function(inc,cal) {
  dirs <- file.path("data_raw",c("UKHLS","UKHLS_supp","UKHLS_supp2","UKHLS_supp3","UKHLS_supp4"))
  read_uk <- function(f) {
    stopifnot(length(f)==1L)
    d <- fread(f,colClasses=c(pidp="character"))
    d[,pidp:=sub("[.]0+$","",trimws(pidp))]
    stopifnot(all(grepl("^[0-9]+$",d$pidp)),!anyNA(d$pidp),!anyDuplicated(d$pidp))
    d
  }
  nurse <- read_uk(list.files(dirs[1],"_xindresp_ns[.]csv$",full.names=TRUE))
  id <- nurse$pidp
  w3 <- nurse$wave==3L
  stopifnot(all(nurse$wave %in% 2:3))
  linked <- function(f) {
    d <- read_uk(f)
    d[match(id,d$pidp)]
  }
  school <- linked(list.files(dirs[2],"_xindresp_ns[.]csv$",full.names=TRUE))
  volumes <- linked(file.path(dirs[5],"SN7251_02_xindresp_ns.csv"))
  fv <- volumes$htfvc
  fallback <- is.na(fv) | fv<=0
  fv[fallback] <- volumes$htfvc_sc[fallback]
  comparable <- which(fv>0 & nurse$htfev>0 & nurse$htfevfvc>0)
  errors <- abs(nurse$htfevfvc-nurse$htfev/fv)[comparable]
  ratio_check <- fread("internal_audit/ukhls_spirometry_ratio_check.csv")
  stopifnot(identical(id,volumes$pidp),all(volumes$wave==nurse$wave),
            nrow(ratio_check)==1L,ratio_check$n_linked==length(id),
            ratio_check$n_compared==length(comparable),length(comparable)==16610L,
            ratio_check$n_fallback_sc==sum(fallback[comparable]),
            same(ratio_check$max_abs_difference,max(errors)),
            max(errors)<1e-7,ratio_check$n_discordant==0)
  sn <- linked(list.files(dirs[1],"_b_indresp_ns[.]csv$",full.names=TRUE))
  labs <- linked(list.files(dirs[1],"_xlabblood_ns[.]csv$",full.names=TRUE))
  stopifnot(identical(id,school$pidp),all(nurse$wave==school$wave))
  files <- list.files(dirs,"_[a-p]_indresp[.]csv$",full.names=TRUE)
  interviews <- list()
  years <- vector("list",16L)
  for (f in files) {
    full <- read_uk(f)
    w <- match(sub(".*_([a-p])_indresp[.]csv$","\\1",basename(f)),letters)
    year_field <- paste0(letters[w],"_intdaty_dv")
    if(year_field %chin% names(full)) {
      stopifnot(is.null(years[[w]]))
      years[[w]] <- full[,.(wave=w,n=.N,year_field_available=TRUE),by=.(intdaty_dv=get(year_field))]
    } else if(w==1L) years[[w]] <- data.table(intdaty_dv=NA_integer_,wave=1L,n=nrow(full),
                                                year_field_available=FALSE)
    d <- full[match(id,full$pidp)]
    fields <- grep("^[a-p]_(hcond|intdaty|hiqual|sm|sport|wlk|evrsmo)",names(d),value=TRUE)
    stopifnot(length(fields)>0L,!length(intersect(fields,names(interviews))))
    interviews[fields] <- as.list(d[,..fields])
  }
  by_year <- fread("internal_audit/ukhls_interview_years_by_wave.csv")
  stopifnot(fsetequal(by_year,rbindlist(years)[,names(by_year),with=FALSE]),
            setequal(by_year$wave,1:16),all(2024:2026 %in% by_year[wave==16L,intdaty_dv]))
  val <- function(k) {
    v <- interviews[[k]]
    stopifnot(length(v)==length(id))
    v
  }
  # Count logical positives and observed zeros by diagnosis and interview source.
  count <- function(prefix,items,value) {
    rowSums(vapply(paste0(prefix,items),function(k) val(k)==value,logical(length(id))),na.rm=TRUE)
  }
  history <- function(items) {
    no <- count("a_hcond",items,0)==length(items) |
      (w3 & count("c_hcond",items,0)==length(items))
    npos <- count("a_hcond",items,1)+count("b_hcondn",items,1)+
      w3*(count("c_hcond",items,1)+count("c_hcondn",items,1))
    ifelse(npos>0,1L,ifelse(no,0L,NA_integer_))
  }
  lung <- history(c(1,8,11))
  cvd <- as.integer(history(3:6) | history(7))
  ht <- history(16)
  dm <- history(14)
  # Fill in reverse preference order. Ignore all nonvalid qualification codes.
  edu <- rep(NA_character_,length(id))
  preferred <- ifelse(w3,val("c_hiqual_dv"),val("b_hiqual_dv"))
  for(v in list(val("a_hiqual_dv"),val("b_hiqual_dv"),school$hiqual_dv,preferred)) {
    edu[v %in% c(5,9)] <- "2_Low"
    edu[v %in% 3:4] <- "1_Middle"
    edu[v %in% 1:2] <- "0_High"
  }
  sm <- rep(NA_character_,length(id))
  for(z in list(sn,interviews)){
    sm[z$b_smever %in% 1 & z$b_smnow %in% 1] <- "2_Current"
    sm[z$b_smever %in% 1 & z$b_smnow %in% 2] <- "1_Former"
    sm[z$b_smever %in% 2] <- "0_Never"
  }
  sm[w3 & is.na(sm) & val("c_evrsmo") %in% 2L] <- "0_Never"
  sm_nola <- sm
  sm[w3 & is.na(sm) & val("e_smever") %in% 2L] <- "0_Never"
  pa <- rep(NA_character_,length(id))
  pa[val("b_sportsfreq") %in% 3:7 | val("b_sportact") %in% 0:2 | val("b_wlk10m") %in% 2:3] <- "1_Inactive"
  pa[val("b_sportsfreq") %in% 1:2 | (!is.na(val("b_sportact")) & val("b_sportact")>=3) |
       (val("b_sports3freq") %in% 1:2 & val("b_wlk10m") %in% 1)] <- "0_Active"
  valid <- function(x,lo,hi) ifelse(is.finite(x) & x>=lo & x<=hi,x,NA_real_)
  yr <- ifelse(w3,val("c_intdaty_dv"),val("b_intdaty_dv"))
  yr[yr<=0] <- NA_real_
  crp <- labs$hscrp
  crp[crp<=0] <- NA_real_
  measured <- data.table(id=id,w0=nurse$wave,baseline_year=yr,age=valid(nurse$confage,1,Inf),
     sex_num=match(nurse$nsex,c(2,1))-1L,pef_lmin=valid(nurse$htpef*60,40,1100),
     height_cm=valid(nurse$htval,115,220),bmi=valid(nurse$bmival,12,70),
     sbp=valid(nurse$omsysval,50,300),log_crp=log(crp),smoke_cat=sm,educ_cat=edu,pa_cat=pa,
     htn_num=ht,dm_num=dm,prevalent_cvd=cvd,lung=lung,
     fev1_fvc=valid(ifelse(nurse$htfevfvc>1.5,nurse$htfevfvc/100,nurse$htfevfvc),.Machine$double.eps,1))
  ref <- fread("results/pef_reference_equations_8cohorts.csv")[cohort=="UKHLS"]
  measured[,smoke_cat_nola:=sm_nola]
  for(s in 0:1) {
    sub <- measured[sex_num==s & age>=40 & age<=85 & smoke_cat=="0_Never" & prevalent_cvd==0 &
                      lung==0 & !is.na(pef_lmin) & !is.na(height_cm)]
    reg <- lm(pef_lmin~age+I(age^2)+height_cm,data=sub)
    stopifnot(nrow(sub)==ref[sex_num==s,n],
              isTRUE(all.equal(unname(coef(reg)),ref[sex_num==s,c(intercept,b_age,b_age2,b_height)],tolerance=1e-9)))
    measured[sex_num==s,pef_pred:=predict(reg,newdata=.SD)]
    strict_sample <- measured[sex_num==s & between(age,40,85) & smoke_cat_nola=="0_Never" &
      prevalent_cvd==0 & lung==0 & complete.cases(pef_lmin,height_cm)]
    strict_reg <- lm(pef_lmin~age+I(age^2)+height_cm,data=strict_sample)
    eq <- ref_nola[cohort=="UKHLS" & sex_num==s]
    stopifnot(nrow(strict_sample)==eq$n,same(unname(coef(strict_reg)),
              eq[,c(intercept,b_age,b_age2,b_height)]),same(sigma(strict_reg),eq$resid_sd))
  }
  measured[,pef_pct_pred:=valid(100*pef_lmin/pef_pred,10,220)]
  eligible <- measured[age>=40 & lung==0 & !is.na(pef_pct_pred) & !is.na(prevalent_cvd)]
  verify <- function(actual,expected) {
    stopifnot(!anyDuplicated(actual$id),!anyDuplicated(expected$id),setequal(actual$id,expected$id))
    ix <- match(expected$id,actual$id)
    for(k in setdiff(names(expected),c("lung","prevalent_cvd"))) {
      stopifnot(k %in% names(actual))
      if(!isTRUE(all.equal(actual[[k]][ix],expected[[k]],check.attributes=FALSE,tolerance=1e-10)))
        stop("UKHLS raw recheck failed for ",k)
    }
    if ("prevalent_cvd" %in% names(actual)) stopifnot(all(actual$prevalent_cvd[ix]==expected$prevalent_cvd))
  }
  verify(cal[cohort=="UKHLS"],eligible[!is.na(fev1_fvc),setdiff(names(eligible),"smoke_cat_nola"),with=FALSE])
  # Independently compute a person-by-wave matrix per endpoint. Exclude the
  # nurse visit, undated interviews and unresolved routes before risk time.
  use <- eligible[prevalent_cvd==0 & !is.na(baseline_year)]
  pos <- match(use$id,id)
  waves <- 3:16
  times <- vapply(waves,function(w) {
    t <- val(paste0(letters[w],"_intdaty_dv"))[pos]-use$baseline_year
    t[t==0] <- .5
    t[use$w0>=w | t<0] <- NA_real_
    t
  },numeric(nrow(use)))
  status <- function(items,w10=c("ncode","ever","","code")) vapply(waves,function(w) {
    suffix <- if(w<=9) "n" else if(w==10) w10 else c("code","new")
    answer <- rep(NA_integer_,length(id))
    for(stem in paste0(letters[w],"_hcond",suffix)) {
      clear <- count(stem,96,1)>0 | count(stem,items,0)==length(items)
      answer[clear & is.na(answer)] <- 0L
      answer[count(stem,items,1)>0] <- 1L
    }
    answer[pos]
  },integer(nrow(use)))
  heart <- status(3:6)
  stroke <- status(7)
  composite <- heart | stroke
  derive <- function(x,cut=16L) {
    tt <- times
    tt[,waves>cut] <- NA_real_
    tt[is.na(x)] <- NA_real_
    last <- do.call(pmax,c(as.list(as.data.table(tt)),list(na.rm=TRUE)))
    tt[which(x==0)] <- NA_real_
    first <- do.call(pmin,c(as.list(as.data.table(tt)),list(na.rm=TRUE)))
    first_wave <- waves[max.col(!is.na(tt) & tt==first,ties.method="first")]
    first_wave[is.na(first)] <- NA_integer_
    list(event=ifelse(is.na(last),NA_integer_,as.integer(!is.na(first))),
         follow=ifelse(is.na(first),last,first),last=last,wave=first_wave)
  }
  endpoint <- derive(composite)
  short <- derive(composite,9L)
  w10 <- match(10L,waves)
  w9 <- match(9L,waves)
  observed <- !is.na(times) & !is.na(composite)
  retained <- !is.na(endpoint$follow)
  stopifnot(sum(retained & !is.na(times[,w10]))==4555L,sum(retained & observed[,w10])>=4500L)
  # The earlier extraction included only the two Wave 10 new-entrant series.
  old <- status(3:6,c("","code")) | status(7,c("","code"))
  stopifnot(sum(retained & !is.na(times[,w10]) & !is.na(old[,w10]))==3L)
  continuing_only <- status(3:6,c("ncode","ever")) | status(7,c("ncode","ever"))
  continuing_n <- sum(retained & !is.na(times[,w10]) & !is.na(continuing_only[,w10]))
  stopifnot(continuing_n==4528L)
  old_endpoint <- derive(old)
  strict <- composite
  previous <- short$event %in% 1
  confirmed <- observed[,w9] & !composite[,w9]
  continuing <- (count("j_hcondncode",3:7,1)+count("j_hcondever",3:7,1))[pos]>0
  new_dx <- count("j_hcondcode",3:7,1)[pos]>0
  strict[!previous & !confirmed & continuing & !new_dx,w10] <- NA
  strict_endpoint <- derive(strict)
  acute <- (val("j_hcondnheart") %in% 1L | val("j_hcondnstroke") %in% 1L)[pos]
  not_recent <- !acute & (val("j_hcondnheart") %in% 2L | val("j_hcondnstroke") %in% 2L)[pos]
  current <- composite[,w10]
  first_report <- !previous & current %in% 1L
  interval <- acute | old[,w10] %in% 1L
  lifetime <- first_report & !interval
  linked10 <- retained & !is.na(times[,w10])
  routes <- list(Confirmed_new_since_last_interview=first_report & interval,
                 Wave10_lifetime_only_positive=lifetime,
                 Prior_positive_Waves_3_to_9=previous & current %in% 1L,
                 Negative_at_Wave_10=current %in% 0L,
                 Undetermined_at_Wave_10=is.na(current))
  audit10 <- read_result("ukhls_wave10_four_way_audit")
  stopifnot(all(current[acute] %in% 1L),all(rowSums(do.call(cbind,routes))==1L),
            sum(linked10 & lifetime)==60L,nrow(audit10)==5L,sum(audit10$n)==4555L,
            setequal(audit10$category,names(routes)))
  for(type in names(routes)) {
    selected <- linked10 & routes[[type]]
    z <- audit10[category==type]
    stopifnot(z$n==sum(selected),z$with_earlier_positive==sum(selected & previous),
              z$without_earlier_positive==sum(selected & !previous))
    if(type=="Wave10_lifetime_only_positive") stopifnot(
      z$w9_confirmed_negative==sum(selected & confirmed),
      z$w9_unassessed==sum(selected & !observed[,w9]),
      z$mi_stroke_answered_not_recent==sum(selected & not_recent),
      z$chd_angina_hf_no_recent_prompt==sum(selected & !not_recent))
  }
  revised <- composite
  revised[lifetime,w10] <- NA
  interval_endpoint <- derive(revised)
  use[,':='(event_cvd_w10_confirmed_new=interval_endpoint$event,
            follow_years_w10_confirmed_new=interval_endpoint$follow,
            uk_w10_everonly_flag=as.integer(linked10 & lifetime))]
  # Count each person at most once in a wave. Risk sets precede the current report.
  expected <- rbindlist(lapply(seq_along(waves),function(j) {
    risk <- retained & !is.na(times[,j]) & (is.na(endpoint$wave) | endpoint$wave>=waves[j])
    data.table(wave=waves[j],linked_positive_interview_year=sum(retained & !is.na(times[,j])),
      CVD_assessable=sum(retained & observed[,j]),positive_any=sum(retained & observed[,j] & composite[,j]),
      first_CVD=sum(endpoint$wave %in% waves[j]),no_earlier_recorded_CVD=sum(risk),
      assessable_no_earlier_CVD=sum(risk & observed[,j]),
      previous_routing_assessable=sum(retained & !is.na(times[,j]) & !is.na(old[,j])),
      continuing_items_assessable=if(j==w10) continuing_n else NA_integer_)
  }))
  assessed <- fread("internal_audit/ukhls_wave_assessment.csv")
  rec <- fread("internal_audit/ukhls_wave10_reconciliation.csv")
  positive <- retained & observed[,w10] & composite[,w10]
  stopifnot(fsetequal(expected,assessed),assessed[wave==10,CVD_assessable]>=4500L,
    nrow(rec)==3L,!anyDuplicated(rec$prior_status),
    rec[prior_status=="Positive at Waves 3-9",n_positive]==sum(positive & previous),
    rec[prior_status=="Negative at Wave 9",n_positive]==sum(positive & !previous & confirmed),
    rec[prior_status=="Last negative before Wave 9, Wave 9 unassessed",n_positive]==
      sum(positive & !observed[,w9] & short$event %in% 0),
    sum(rec$n_positive)==sum(positive),
    sum(rec$first_CVD)==sum(endpoint$wave %in% 10L),
    sum(rec$strict_first_CVD)==sum(strict_endpoint$wave %in% 10L),
    sum(rec$old_event_before_w10)==sum(positive & old_endpoint$wave %in% 3:9),
    sum(rec$old_event_at_w10)==sum(positive & old_endpoint$wave %in% 10L),
    sum(rec$old_event_after_w10)==sum(positive & old_endpoint$wave %in% 11:16),
    sum(rec$old_no_event)==sum(positive & old_endpoint$event %in% 0L),
    sum(rec$old_no_follow_up)==sum(positive & is.na(old_endpoint$follow)))
  use[,':='(event_cvd_w10_strict=strict_endpoint$event,follow_years_w10_strict=strict_endpoint$follow,
            baseline_hf=history(3L)[pos])]
  use[,':='(event_cvd=endpoint$event,follow_years=endpoint$follow,event_wave=endpoint$wave,
            last_cvd_assessment=endpoint$last,event_cvd_w9=short$event,follow_years_w9=short$follow)]
  for (ep in c("heart","stroke","hf")) {
    a <- derive(switch(ep,heart=heart,stroke=stroke,hf=status(3)))
    if(ep!="hf") a$event[is.na(a$event)] <- 0L
    use[,(paste0("event_",ep)):=a$event]
    use[,(paste0("follow_",ep)):=a$follow]
  }
  use <- use[!is.na(follow_years)]
  verify(inc[cohort=="UKHLS"],use)
  check <- fread("internal_audit/ukhls_w9_vs_w16_check.csv")
  counts <- use[,.(n=.N),by=.(w0,event_cvd_w9,follow_years_w9,event_cvd,follow_years)]
  stopifnot(fsetequal(check,counts),any(use$event_wave>9,na.rm=TRUE),
            all(use$follow_years>=use$follow_years_w9,na.rm=TRUE))
  TRUE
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

# Reconcile pair membership against the longitudinal file, without using saved matches.
audit_matches <- function(d,tk,fit) {
  base <- d[time_from_baseline==0,.(cohort,id,sex_num,age,baseline_year,ever_incident_cvd,
                                   follow_years,last_cvd_assessment)]
  setorder(base,cohort,sex_num,id)
  stopifnot(nrow(base)==uniqueN(d,by=c("cohort","id")),!anyNA(base))
  choose_pairs <- function(riskset) base[,{
    # A future case is available strictly before their own first report.
    cases <- which(ever_incident_cvd==1)
    cases <- cases[order(-follow_years[cases],id[cases])]
    free <- ifelse(ever_incident_cvd==0,last_cvd_assessment,
                   if(riskset) follow_years else -1)
    pick <- integer(length(cases))
    for(i in seq_along(cases)) {
      z <- cases[i]
      delta <- abs(age-age[z])
      possible <- which(delta<=5 & (free>follow_years[z] |
                         (free==follow_years[z] & ever_incident_cvd==0)))
      if(!length(possible)) next
      cost <- 100*delta[possible]+abs(baseline_year[possible]-baseline_year[z])
      j <- possible[which.min(cost)]
      pick[i] <- j
      free[j] <- -1
    }
    ok <- pick>0L
    .(case=id[cases[ok]],control=id[pick[ok]],index=follow_years[cases[ok]],
      future=ever_incident_cvd[pick[ok]]==1)
  },by=.(cohort,sex_num)]
  members <- function(pairs) {
    stopifnot(!anyDuplicated(pairs,by=c("cohort","case")),!anyDuplicated(pairs,by=c("cohort","control")),
              all(pairs$case!=pairs$control))
    keys <- rbind(pairs[,.(cohort,id=case,index,role=1L)],pairs[,.(cohort,id=control,index,role=0L)])
    keys[,member:=.I]
    visits <- d[keys,on=.(cohort,id),allow.cartesian=TRUE]
    visits <- visits[role==1L | ever_incident_cvd==0L | time_from_baseline<follow_years]
    stopifnot(uniqueN(visits$member)==nrow(keys),visits[role==1L,all(follow_years==index)],
      visits[role==0L & ever_incident_cvd==1L,all(follow_years>index)],
      visits[role==0L & ever_incident_cvd==0L,all(last_cvd_assessment>=index)])
    visits[,year_rel:=time_from_baseline-index]
    visits
  }
  never <- choose_pairs(FALSE)
  obs <- members(never)
  last <- obs[,.(last=max(year_rel)),by=member][order(member)]
  never[,through:=pmin(head(last$last,.N),tail(last$last,.N))]
  paired <- never[,.(matched_pairs=.N,spanning_report_pairs=sum(through>=0),
                     strict_pre_post_pairs=sum(through>0)),by=cohort]
  yearly <- read_result("trajectory_yearly_support")[track==tk]
  stopifnot(nrow(yearly)==42L,!anyDuplicated(yearly,by=c("time_rel_cvd","group")),
    all(yearly$segment==ifelse(yearly$time_rel_cvd<0,"pre","at_or_post")),
    all(yearly$exact_segment==c("pre","at_report","strictly_post")[2+sign(yearly$time_rel_cvd)]))
  person_year <- obs[between(year_rel,-10,10),
    .(visits=.N,lmin=mean(pef_lmin),pct=mean(pef_pct_pred)),by=.(member,role,year_rel)]
  for(g in 0:1) for(y in -10:10) {
    a <- person_year[role==g & year_rel==y]
    b <- yearly[group==c("Matched never-CVD","Incident CVD")[1L+g] & time_rel_cvd==y]
    stopifnot(nrow(b)==1L,b$n_participants==nrow(a),b$n_visits==sum(a$visits))
    if(nrow(a)) stopifnot(same(b$empirical_mean_lmin,mean(a$lmin)),same(b$empirical_mean_pct,mean(a$pct)))
    else stopifnot(is.na(b$empirical_mean_lmin),is.na(b$empirical_mean_pct))
  }
  risk <- choose_pairs(TRUE)
  obs <- members(risk)
  expected <- merge(risk[,.(matched_pairs=.N,future_case_controls_n=sum(future),
                    never_cvd_controls_n=sum(!future)),by=cohort],
                    obs[,.(n_unique_people=uniqueN(id),n_visits=.N),by=cohort],by="cohort")
  actual <- fread("internal_audit/pillar3_riskset_match_summary.csv")[track==tk]
  est <- fit[analysis=="matched_risk_set" & track==tk]
  stopifnot(nrow(actual)==4L,fsetequal(expected,actual[,names(expected),with=FALSE]),
    nrow(est)==24L,all(est$n==2L*nrow(risk)),all(est$n_cases==nrow(risk)),
    all(est$n_unique_people==sum(expected$n_unique_people)),all(est$n_obs==nrow(obs)),
    any(risk$future),all(est$cohort=="Pooled"),all(est$k==4L))
  # Recover the fixed effects by generalized least squares at the reported
  # variance components. Repeated people have separate intercepts for each role.
  obs[,':='(pre=pmin(0,year_rel),jump=as.integer(year_rel>=0),post=pmax(0,year_rel))]
  for(outcome in c("pef_lmin","pef_pct_pred")) {
    q <- est[outcome_scale==outcome]
    adjustment <- c("age","sex_num","cohort",if(tk=="Full_Minimal" || outcome=="pef_lmin") "height_cm",
      if(tk=="Complete_Case") c("smoke_cat","bmi","educ_cat","pa_cat","htn_num","dm_num"))
    X <- model.matrix(reformulate(c("role*(pre+jump+post)",adjustment)),obs)
    r <- unique(q$residual_sd)^2
    u <- unique(q$intercept_sd)^2
    stopifnot(nrow(q)==12L,length(r)==1L,length(u)==1L,r>0,u>0,nrow(X)==nrow(obs))
    total <- rowsum(X,obs$member)
    inverseX <- (X-(total/(tabulate(obs$member)+r/u))[obs$member,])/r
    V <- solve(crossprod(X,inverseX))
    beta <- V %*% crossprod(inverseX,obs[[outcome]])
    contrasts <- rbind(diag(3),c(-1,0,1))
    for(prefix in c("control_","case_","case_minus_control_")) {
      L <- matrix(0,4,ncol(X),dimnames=list(NULL,colnames(X)))
      if(prefix!="case_minus_control_") L[,c("pre","jump","post")] <- contrasts
      if(prefix!="control_") L[,c("role:pre","role:jump","role:post")] <- contrasts
      labels <- paste0(prefix,c("pre_cvd_slope","acute_cvd_jump","post_cvd_slope","post_minus_pre_slope"))
      z <- q[match(labels,term)]
      stopifnot(max(abs(z$beta-drop(L%*%beta)))<1e-6,max(abs(z$se-sqrt(diag(L%*%V%*%t(L)))))<1e-6)
    }
  }
  paired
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
  public_support <- load_table("trajectory_support_counts")
  additions <- c("matched_spanning_report","matched_strict_pre_post","matched_omit_ELSA","case_cohort_wave_fe")
  s7 <- fit[,.(analysis,track,outcome_scale,cohort,term,n,n_obs,n_cases,unit,
               change_95_CI=interval(beta,lower,upper),P=p_label(p))]
  stopifnot(nrow(public_support)==10L,nrow(support)==8L,
            fsetequal(public_support[cohort!="Pooled"],support[,names(public_support),with=FALSE]),
            same(load_table("table_s7_trajectories"),s7))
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
    if(t!="MICE_m20") {
      paired <- audit_matches(d,t,fit)
      histories <- cases[,.(at=any(time_rel_cvd==0),after=uniqueN(time_rel_cvd[time_rel_cvd>0])),
                         by=.(cohort,id)]
      support_counts <- histories[,.(cases=.N,pre_only=sum(!at & after==0L),at_index=sum(at),
        any_strictly_after=sum(after>0L),repeat_strictly_after=sum(after>1L)),by=cohort]
      calculated <- merge(support_counts,paired,by="cohort")
      total <- calculated[,lapply(.SD,sum),.SDcols=setdiff(names(calculated),"cohort")]
      total[,cohort:="Pooled"]
      calculated <- rbind(calculated,total,use.names=TRUE)
      stopifnot(fsetequal(public_support[track==t, names(calculated),with=FALSE],calculated))
      denominators <- c(total$spanning_report_pairs,total$strict_pre_post_pairs,
                        spec[cohort!="ELSA",sum(matched_pairs)],members)
      for(j in seq_along(additions)) {
        a <- fit[track==t & analysis==additions[j]]
        stopifnot(nrow(a)==if(j==4L) 8L else 24L,all(a$cohort=="Pooled"),
                  all(a$n_cases==denominators[j]),all(a$n==(if(j==4L) 1L else 2L)*a$n_cases),
                  setequal(a$outcome_scale,c("pef_lmin","pef_pct_pred")),
                  !anyDuplicated(a,by=c("outcome_scale","term")))
        if(j==4L) stopifnot(all(grepl("interaction(cohort, wave",a$adjustment,fixed=TRUE)))
      }
    }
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
  check(nrow(load_table("trajectory_yearly_support"))==84L &&
        nrow(fread("internal_audit/pillar3_riskset_match_summary.csv"))==8L &&
        fit[analysis=="matched_risk_set",.N]==48L,
        "Yearly matched support, risk-set selection, strict control censoring and 48 mixed-model contrasts")
  check(nrow(fit)==832L && fit[!analysis %chin% c(additions,"matched_risk_set"),.N]==624L && nrow(mi)==48L && all(mi$m==20L) &&
        all(abs(mi$se^2-mi$U_bar-1.05*mi$B)<1e-8) && all(abs(mi$Q_bar-mi$beta)<1e-8) &&
        all(fit$lower<=fit$beta & fit$beta<=fit$upper & fit$n_obs>=fit$n) &&
        all(grepl("height_cm",fit[outcome_scale=="pef_lmin",adjustment])),
        "Pillar 3 double-scale mixed models, matching, visit counts and Rubin totals")
  check(nrow(curves)==264L && all(curves$lower<=curves$predicted & curves$predicted<=curves$upper) &&
        all(curves$n<=curves$n_obs) && all(is.na(curves$empirical_mean)==(curves$n==0L)),
        "Both one-sided trajectory predictions agree with fitted case and control jumps")
  invisible(NULL)
}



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
expected_figures <- list(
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
  FigS7=c("clinical_prediction_and_evalues","table_s12_prediction_evalues"))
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
    figures=expected_figures)
  out <- "results/Source_Results.json"
  jsonlite::write_json(c(list(metadata=meta),sections),out,dataframe="rows",digits=NA,
                      na="null",null="null",auto_unbox=TRUE,pretty=FALSE)
  stopifnot(file.size(out)<7.5*1024^2,jsonlite::validate(readLines(out,warn=FALSE,encoding="UTF-8")))
  message("Source_Results.json ",file.size(out)," bytes, ",length(sections)," CSV sections")
}



out <- "internal_audit"
passed <- character()
# All assertions operate on disk exports. No intermediate in-memory object is trusted.
check <- function(ok,what) {
  if(!isTRUE(ok)) stop("Audit failed: ",what,call.=FALSE)
  passed <<- c(passed,what)
  message("PASS  ",what)
}
same <- function(a,b) isTRUE(all.equal(a,b,tolerance=1e-10,check.attributes=FALSE))
pre <- fread(file.path(out,"read_only_inputs.csv"))
check(same(pre,input_manifest()),"Input hashes and .gitignore unchanged since cleaning began")
check(length(list.files("website_originals",pattern="[.]zip$",ignore.case=TRUE))==18L,
      "All 18 read-only source archives are present")
if(dir.exists(".git") && nzchar(Sys.which("git"))) {
  git_out <- function(args) {
    res <- suppressWarnings(system2("git", args, stdout=TRUE, stderr=FALSE))
    if(!is.null(attr(res, "status"))) stop("Git command failed: ", paste(args, collapse=" "), call.=FALSE)
    res
  }
  restricted <- c("data_raw","data_clean","website_originals")
  check(!length(git_out(c("status","--porcelain","--untracked-files=all","--",restricted))) &&
        !length(git_out(c("diff","--cached","--name-only","--",restricted))) &&
        !length(git_out(c("diff","--name-only","HEAD","--",".gitignore"))) &&
        length(git_out(c("check-ignore",restricted)))==3L,
        "Git exclusions intact, no staged/untracked inputs or cleaned records")
  check(!length(git_out(c("status","--porcelain","--untracked-files=all","--","*.zip","*.rds","*.RData"))) &&
        length(git_out(c("check-ignore","example.zip","example.rds","example.RData")))==3L,
        "Git ignores all protected file types")
} else message("No local Git repository or Git binary. Source-control checks do not apply to a stand-alone copy.")
files <- list.files("data_clean",pattern="[.]csv$",ignore.case=TRUE)
check(setequal(files,basename(clean_path(c(outputs,paste0(outputs[1:3],"_cc"))))),"Eight intended upload files")
allco <- c("CHARLS","HRS","ELSA","SHARE","UKHLS","LASI","NHANES","KNHANES")
s1 <- fread("results/table_s3_cohort_overview_8cohorts.csv")
ref <- fread("results/pef_reference_equations_8cohorts.csv")
ref_nola <- fread(file.path(out,"pef_reference_equations_no_lookahead.csv"))
shared <- c("cohort","sex_num","n","intercept","b_age","b_age2","b_height","resid_sd")
other <- setdiff(allco,c("HRS","UKHLS"))
check(nrow(ref_nola)==16L && !anyDuplicated(ref_nola,by=c("cohort","sex_num")) &&
      same(ref_nola[cohort %chin% other,..shared][order(cohort,sex_num)],
           ref[cohort %chin% other,..shared][order(cohort,sex_num)]) &&
      all(ref_nola$b_height>0 & ref_nola$resid_sd>0),"Reference equations unaffected outside HRS and UKHLS")
check(nrow(s1)==8L && setequal(s1$cohort,allco) &&
      all(between(s1$pef_lmin_mean,270,490)) && all(between(s1$pef_pct_pred_mean,70,130)),
      "Eight cohorts and plausible PEF means in L/min")
check(nrow(ref)==16L && !anyDuplicated(ref,by=c("cohort","sex_num")) &&
      all(ref$b_height>0 & ref$b_age+100*ref$b_age2<0 & ref$b_age+170*ref$b_age2<0 &
            ref$resid_sd>0 & between(ref$r_squared,0,1)), "Sixteen reference equations and slope checks")
anchors <- list()
for (file in files) {
  d <- read_clean(sub("[.]csv$","",file))
  assert_anchor(d)
  stopifnot(all(d$age>=40),all(d$sex_num %in% 0:1),all(between(d$pef_lmin,40,1100)),
            all(between(d$height_cm,115,220)),all(between(d$bmi,12,70) | is.na(d$bmi)),
            all(between(d$pef_pct_pred,10,220)),all(is.na(d$fev1_fvc) | between(d$fev1_fvc,0,1)),
            same(d$non_obstructive_gold,as.integer(d$fev1_fvc>=.7)),
            same(d$pef_pct_pred,100*d$pef_lmin/d$pef_pred),
            same(d$pef_dec10,(100-d$pef_pct_pred)/10),same(d$pef_dec1sd,-d$pef_z))
  for (v in grep("(^id$|_id$|_uid$|^pidp$)",names(d),value=TRUE))
    stopifnot(!any(grepl("[.]0+$",d[[v]])))
  catcols <- intersect(names(d),cat_names)
  stopifnot(all(grep("_cat$|^pef_cat4$|^pef_lt80$|^pef_traj4$",names(d),value=TRUE) %in% catcols))
  anchors[[file]] <- rbindlist(lapply(catcols,function(v) {
    values <- unique(na.omit(d[[v]]))
    stopifnot(identical(as.integer(substr(values,1,1)),seq_along(values)-1L))
    data.table(file=file,n=nrow(d),field=v,first=d[[v]][1],levels=paste(values,collapse=" | "))
  }))
  p <- ref[d,on=.(cohort,sex_num)]
  ag <- if ("age_wave" %in% names(p)) p$age_wave else p$age
  stopifnot(same(p$pef_pred,p$intercept+p$b_age*ag+p$b_age2*ag^2+p$b_height*p$height_cm),
            same(p$pef_z,(p$pef_lmin-p$pef_pred)/p$resid_sd),
            all(substr(p$pef_cat4,1,1)==(p$pef_pct_pred<100)+(p$pef_pct_pred<80)+(p$pef_pct_pred<60)),
            all(substr(p$pef_lt80,1,1)==as.integer(p$pef_pct_pred<80)))
  if (!"age_wave" %in% names(d)) stopifnot(!anyDuplicated(d,by=c("cohort","id")))
  if (endsWith(file,"_cc.csv")) {
    full <- cc(read_clean(sub("_cc[.]csv$","",file)))
    setorder(d,cohort,id); setorder(full,cohort,id)
    stopifnot(same(d,full),all(complete.cases(d[,..core])))
  }
  check(TRUE,paste(file,"IDs, anchors, levels, core and exposure arithmetic"))
}
fwrite(rbindlist(anchors),file.path(out,"upload_anchors.csv"))
inc <- read_clean(outputs["inc"]); mort <- read_clean(outputs["mort"])
land <- read_clean(outputs["lm"]); cal <- read_clean(outputs["cal"])
panel <- read_clean(outputs["panel"])
nola <- c("height_cm_nola","smoke_nola","smoke_cat_nola","pef_pct_pred_nola","pef_dec10_nola","pef_cat4_nola")
for(d in list(inc,land)) {
  stopifnot(all(nola %chin% names(d)))
  r <- ref_nola[d,on=.(cohort,sex_num)]
  pred <- with(r,intercept+b_age*age+b_age2*age^2+b_height*height_cm_nola)
  pct <- bound(100*r$pef_lmin/pred,10,220)
  label <- c("3_Reduced_lt60","2_Moderate_60_79","1_Mild_80_99","0_Preserved_100plus")
  stopifnot(same(r$pef_pct_pred_nola,pct),same(r$pef_dec10_nola,(100-pct)/10),
            identical(r$smoke_cat_nola,c("0_Never","1_Former","2_Current")[1L+r$smoke_nola]),
            identical(r$pef_cat4_nola,label[1L+findInterval(pct,c(60,80,100))]),
            r[cohort!="HRS",same(height_cm_nola,height_cm)],
            r[cohort!="UKHLS",identical(smoke_cat_nola,smoke_cat)])
}
baseline_land <- inc[land[,.(id,cohort)],on=.(cohort,id)]
check(same(land[,..nola],baseline_land[,..nola]),"Entry-only exposures and covariates agree in incident and landmark samples")
stopifnot(setequal(inc$cohort,allco[1:5]),setequal(land$cohort,allco[1:4]),
          setequal(panel$cohort,allco[1:4]),setequal(cal$cohort,c("ELSA","UKHLS","NHANES","KNHANES","LASI")),
          all(inc$follow_years>0),all(inc$event_cvd %in% 0:1),all(mort$follow_years>0),
          all(inc[cohort %chin% c("ELSA","UKHLS"),is.na(competing_cvd_death) & is.na(death_year)]),
          all(land[cohort=="ELSA",is.na(competing_cvd_death)]),
          all(inc[!cohort %chin% c("ELSA","UKHLS"),(competing_cvd_death==1)==(event_cvd==1)]),
          all(inc[competing_cvd_death==2,follow_years==death_year-baseline_year]),
          all(!is.na(cal$non_obstructive_gold)),all(cal$prevalent_cvd %in% 0:1))
for (co in allco) {
  a <- s1[cohort==co]
  b <- switch(a$population,incident=inc[cohort==co],mortality=mort,calibration=cal[cohort==co])
  stopifnot(a$n==nrow(b),same(a$pef_lmin_mean,mean(b$pef_lmin)),
            same(a$pef_pct_pred_mean,mean(b$pef_pct_pred)))
  if (co %chin% inc$cohort) stopifnot(a$incident_cvd==sum(b$event_cvd))
  if (co %chin% cal$cohort) stopifnot(same(a$low_pef_gold_pct,
    cal[cohort==co & pef_pct_pred<80,100*mean(non_obstructive_gold)]))
}
check(TRUE,"Cohort denominators and endpoint restrictions")
coverage <- read_result("country_and_denominator_summary")
primary <- rbindlist(list(inc[,.(cohort,id)],mort[,.(cohort,id)],
                          cal[cohort %chin% c("KNHANES","LASI"),.(cohort,id)]))
joint <- merge(primary,cal[,.(cohort,id)],by=c("cohort","id"))
all_people <- unique(rbind(primary,cal[,.(cohort,id)]))
check(nrow(coverage)==8L && !anyDuplicated(coverage$cohort) && setequal(coverage$cohort,allco) &&
      nrow(primary)==158116L && nrow(cal)==92163L && nrow(all_people)==161203L &&
      all(coverage$total_distinct_countries==24L) &&
      length(unique(c(inc[cohort=="SHARE",country_code],"CN","GB","US","KR","IN")))==24L,
      "Country coverage and distinct people in primary and calibration samples")
english <- c(AT="Austria",BE="Belgium",CH="Switzerland",CN="China",CZ="Czechia",DE="Germany",
  DK="Denmark",EE="Estonia",ES="Spain",FR="France",GB="United Kingdom",GR="Greece",HU="Hungary",
  IE="Ireland",IL="Israel",IN="India",IT="Italy",KR="South Korea",NL="Netherlands",PL="Poland",
  PT="Portugal",SE="Sweden",SI="Slovenia",US="United States")
for(co in allco) {
  total <- coverage[cohort==co]
  expected <- if(co=="SHARE") sort(unique(inc[cohort==co,country_code])) else
    switch(co,HRS="US",NHANES="US",ELSA="GB",UKHLS="GB",CHARLS="CN",LASI="IN",KNHANES="KR")
  stopifnot(total$primary_sample_n==primary[cohort==co,.N],
            setequal(strsplit(total$country_codes,", ")[[1L]],expected),
            identical(strsplit(total$country_names,", ")[[1L]],unname(english[strsplit(total$country_codes,", ")[[1L]]])),
            total$calibration_n==cal[cohort==co,.N],
            total$overlap_primary_and_calibration_n==joint[cohort==co,.N],
            total$unique_union_n==all_people[cohort==co,.N],
            total$calibration_only_extra_n==total$unique_union_n-total$primary_sample_n,
            total$n_countries==if(co=="SHARE") 19L else 1L)
}
check(all(inc[cohort!="UKHLS",is.na(event_cvd_w10_strict) & is.na(follow_years_w10_strict)]) &&
      all(inc[cohort!="UKHLS",is.na(event_cvd_w10_confirmed_new) &
        is.na(follow_years_w10_confirmed_new) & uk_w10_everonly_flag==0]) &&
      all(inc[cohort %chin% c("ELSA","UKHLS"),c(same(event_hf,event_hf_rawclean),
        same(event_hf,event_hf_first_neg),same(follow_hf,follow_hf_rawclean),same(follow_hf,follow_hf_first_neg))]) &&
      all(inc[!cohort %chin% c("CHARLS","ELSA"),event_cvd_harm_waves==event_cvd &
        follow_years_harm_waves==follow_years]) &&
      all(inc[cohort!="CHARLS",event_cvd_w6_collapsed==event_cvd & follow_years_w6_collapsed==follow_years]),
      "Alternative follow-up definitions leave other cohorts unchanged")
check(all(land$landmark_wave==land$w0+ifelse(land$cohort=="CHARLS",1L,2L)) &&
      all(land$follow_years_post_landmark>0) &&
      same(land$follow_years_post_landmark,land$follow_years-land$landmark_lag) &&
      all(substr(land$pef_traj4,1,1)==(land$pef_pct_pred<80)+2L*(land$pef_pct_pred_landmark<80)),
      "Landmark pairs, trajectory classes and reset follow-up")
check(!anyDuplicated(panel,by=c("cohort","id","wave")) &&
      all(panel[,uniqueN(time_from_baseline)>=2,by=.(cohort,id)]$V1) &&
      all(panel[ever_incident_cvd==1, time_rel_cvd==time_from_baseline-follow_years &
               pre_cvd_time==pmin(0,time_rel_cvd) & post_cvd_time==pmax(0,time_rel_cvd) &
               acute_cvd_jump==(time_rel_cvd>=0)]),"Repeated measures and event-time definitions")

# Index and units verified by independent raw ID lookup.
read_raw <- function(co,key) fread(file.path("data_raw",co,"extract.csv"),colClasses=list(character=key))
aligned <- function(raw,key,ids) {
  i <- match(ids,sub("[.]0+$","",trimws(raw[[key]])))
  stopifnot(!anyNA(i),!anyDuplicated(raw[[key]]))
  raw[i]
}
# Reconstruct late-wave components for the full extracts before restricting to
# analytic participants. Negative and unresolved responses remain distinct.
audit_late_waves <- function(co,raw,d,panel) {
  uk <- co=="ELSA"
  sup <- read_raw(if(uk) "ELSA_supp" else "CHARLS_supp2","merge_id")
  clean <- function(x) sub("[.]0+$","",trimws(x))
  main <- clean(raw$merge_id)
  key <- clean(sup$merge_id)
  stopifnot(!anyNA(main),!anyDuplicated(main),!anyNA(key),!anyDuplicated(key))
  if(uk) stopifnot(all(key %chin% main))
  add <- sup[match(main,key)]
  ix <- match(d$id,main)
  stopifnot(!anyNA(ix))
  if(uk) {
    valid <- add$hediiam9 %in% c(-1,0) & add$hediiam10 %in% c(-1,0)
    component <- function(name,k) {
      prior <- add[[paste0("hediac",name)]]
      item <- add[[paste0("hediia",k)]]
      reviewed <- add[[paste0("hediiam",if(k==95) 9 else k)]]
      # Reviewed answers supersede initial codes. Other heart disease
      # contributes an initial code only when no review was administered.
      positive <- prior %in% 1 | (reviewed %in% -1 & item %in% 1) |
        (k!=95 & reviewed %in% 1)
      negative <- valid & prior %in% c(-1,2) & (reviewed %in% 0 | (reviewed %in% -1 & item %in% 0))
      ifelse(positive,1,ifelse(negative,0,NA_real_))
    }
    cardiac <- Map(component,c("an","mi","hf","hm","ah","oh"),c(2:6,95))
    h <- Reduce("|",cardiac)
    s <- component("st",7)
    hf <- cardiac[[3L]]
    cvd <- as.numeric(h | s)
    stopifnot(identical(cvd,as.numeric(raw$CVD_w11)))
    year <- ifelse(add$iintdaty>0 & !is.na(add$iintdaty),add$iintdaty,add$intdaty)
    year[is.na(year) | year<=0] <- NA_real_
    year[is.na(year) & (!is.na(cvd) | between(raw$htpef_w11*60,40,1100))] <- 2023
    stopifnot(setequal(na.omit(year),2023:2024),!anyNA(year[!is.na(cvd)]))
    z <- panel[cohort=="ELSA" & wave==11L]
    stopifnot(nrow(z)>0L,all(z$year==year[match(z$id,main)]),
              same(z$age_wave,z$age+z$year-z$baseline_year))
  } else {
    component <- function(w,k) {
      suffix <- if(w==5L) paste0("_",k) else paste0("_",k,"_w6_",2015+w)
      status <- add[[paste0(if(w==5L) "da003" else "da011",suffix)]]
      history <- add[[paste0(if(w==5L) "da002" else "da012",suffix)]]
      ans <- as.numeric(status==1)
      ans[!status %in% 1:2] <- NA_real_
      ans[history %in% 1:3] <- 1
      ans
    }
    h <- vapply(5:8,component,numeric(nrow(raw)),k=7)
    s <- vapply(5:8,component,numeric(nrow(raw)),k=8)
    cvd <- h | s
    for(j in 1:4) {
      field <- if(j==1L) "CVD_w5" else paste0("CVD_w6_",2019+j)
      stopifnot(identical(as.numeric(cvd[,j]),as.numeric(raw[[field]])))
    }
    year <- add$iyear
    year[(is.na(year) | year<=0) & !is.na(cvd[,1])] <- 2020L
    stopifnot(all(year[!is.na(cvd[,1])]==2020L))
  }
  # Work in calendar years, cutting off interviews after a documented death.
  harmonized <- if(uk) 3:10 else 2:4
  death <- d$death_year
  entry <- d$baseline_year
  get_harm <- function(field) {
    cols <- paste0(if(uk) "r" else "R",harmonized,if(uk) field else toupper(field))
    mat <- as.matrix(raw[ix,..cols])
    mat[mat<0] <- NA_real_
    mat
  }
  dates <- get_harm("iwy")
  heart <- get_harm("hearte")
  stroke <- get_harm("stroke")
  if(uk) {
    failure <- get_harm("conhrtfe")
    stopifnot(same(d$baseline_hf,raw$r2conhrtfe[ix]))
    heart[which(failure==1)] <- 1
  }
  y <- heart | stroke
  cols <- paste0("CVD_w",harmonized)
  preset <- as.matrix(raw[ix,..cols])
  y[is.na(y)] <- preset[is.na(y)]
  y[which(preset==1)] <- 1
  if(uk) {
    unknown <- which(get_harm("iwstat")==9)
    y[unknown] <- heart[unknown] <- stroke[unknown] <- failure[unknown] <- NA_real_
  }
  endpoint <- function(values,dates,composite=FALSE) {
    ok <- !is.na(dates) & !is.na(values) & dates>entry & (is.na(death) | dates<=death)
    visits <- dates
    visits[!ok] <- NA_real_
    last <- do.call(pmax,c(as.list(as.data.table(visits)),list(na.rm=TRUE)))
    visits[which(values==0)] <- NA_real_
    first <- do.call(pmin,c(as.list(as.data.table(visits)),list(na.rm=TRUE)))
    end <- if(composite) ifelse(is.na(death) | death<=entry,last,death) else last
    list(follow=ifelse(is.na(first),end,first)-entry,event=as.integer(!is.na(first)),last=last-entry)
  }
  early <- endpoint(y,dates,TRUE)
  if(uk) {
    dates <- cbind(dates,year[ix])
    y <- cbind(y,cvd[ix])
    heart <- cbind(heart,h[ix])
    stroke <- cbind(stroke,s[ix])
    hf_ep <- endpoint(cbind(failure,hf[ix]),dates)
    hf_ep$event[is.na(hf_ep$follow)] <- NA_integer_
    stopifnot(same(d$follow_hf,hf_ep$follow),same(d$event_hf,hf_ep$event))
  } else {
    dates <- cbind(dates,year[ix],2021,2022,2023)
    y <- cbind(y,cvd[ix,])
    heart <- cbind(heart,h[ix,])
    stroke <- cbind(stroke,s[ix,])
    late <- cvd[ix,2:4]
    nobs <- rowSums(!is.na(late))
    npos <- rowSums(late,na.rm=TRUE)
    w6 <- fread("internal_audit/charls_wave6_subrounds.csv")[order(assessed_subyears)]
    initial <- late[cbind(seq_along(nobs),max.col(!is.na(late),ties.method="first"))]
    stable <- nobs>1 & (npos==0 | npos==nobs)
    converted <- nobs>1 & npos>0 & !initial
    by_visits <- function(test) tabulate(nobs[test]+1,4L)
    stopifnot(identical(w6$assessed_subyears,0:3),all(w6$n==tabulate(nobs+1,4L)),
              all(w6$concordant==by_visits(stable)),all(w6$newly_positive==by_visits(converted)),
              all(w6$other_discordant==by_visits(nobs>1 & !stable & !converted)))
    merged <- ifelse(nobs>0,as.integer(npos>0),NA_integer_)
    date6 <- add$iyear_w6_2023[ix]
    fallback <- ifelse(npos>0,2020+max.col(matrix(late %in% TRUE,ncol=3),ties.method="first"),
                       2020+max.col(!is.na(late),ties.method="last"))
    date6[is.na(date6) | date6<=0] <- fallback[is.na(date6) | date6<=0]
    collapsed <- endpoint(cbind(y[,1:4],merged),cbind(dates[,1:4],date6),TRUE)
    stopifnot(same(d$follow_years_w6_collapsed,collapsed$follow),
              same(d$event_cvd_w6_collapsed,collapsed$event))
  }
  full <- endpoint(y,dates,TRUE)
  heart_ep <- endpoint(heart,dates)
  stroke_ep <- endpoint(stroke,dates)
  stopifnot(same(full$event,d$event_cvd),same(full$follow,d$follow_years),
            same(full$last,d$last_cvd_assessment),same(heart_ep$follow,d$follow_heart),
            same(heart_ep$event,d$event_heart),same(stroke_ep$follow,d$follow_stroke),
            same(stroke_ep$event,d$event_stroke),same(early$follow,d$follow_years_harm_waves),
            identical(is.na(early$follow),is.na(d$event_cvd_harm_waves)),
            all(early$event[!is.na(early$follow)]==d$event_cvd_harm_waves[!is.na(early$follow)]))
  TRUE
}
# Build an independent wide HRS history, indexed by the first admissible PEF.
# Checking the full extract here covers the reference sample before follow-up exclusions.
audit_hrs <- function(raw,d) {
  sup <- read_raw("HRS_supp","hrs_person_id")
  normalize <- function(x) sub("[.]0+$","",trimws(x))
  ids <- normalize(raw$hrs_person_id)
  other <- normalize(sup$hrs_person_id)
  pos <- match(ids,other)
  link <- fread(file.path(out,"hrs_supp_linkage.csv"))
  stopifnot(length(ids)==45169L,length(other)==45165L,!anyNA(ids),!anyNA(other),
    !anyDuplicated(ids),!anyDuplicated(other),sum(is.na(pos))==4L,nrow(link)==1L,
    link$main==length(ids),link$supplement==length(other),link$matched==sum(!is.na(pos)),
    link$unmatched==4L,link$unmatched_with_valid_pef==0L,link$order_preserved,nrow(d)==17548L)
  joined <- cbind(raw,sup[pos,-1L])
  field <- function(suffix,waves=8:14) {
    cols <- paste0("r",waves,suffix)
    v <- as.matrix(joined[,..cols])
    v[v<0] <- NA_real_
    v
  }
  pef <- field("puff")
  pef[pef<40 | pef>1100] <- NA_real_
  stopifnot(all(is.na(pef[is.na(pos),])))
  entry <- max.col(!is.na(pef),ties.method="first")
  entry[rowSums(!is.na(pef))==0L] <- NA_integer_
  first <- function(x) x[cbind(seq_along(entry),entry)]
  prior <- function(x) {
    x[col(x)>entry] <- NA_real_
    x[cbind(seq_along(entry),max.col(!is.na(x),ties.method="last"))]
  }
  ever <- prior(field("smokev"))
  now <- first(field("smoken"))
  smoke <- ifelse(now %in% 1,"2_Current",ifelse(ever %in% 0,"0_Never",
                  ifelse(now %in% 0 & ever %in% 1,"1_Former",NA_character_)))
  height <- field("mheight")
  height[which(height<3)] <- 100*height[which(height<3)]
  height[height<115 | height>220] <- NA_real_
  ht <- prior(height)
  fallback <- height[cbind(seq_along(entry),max.col(!is.na(height),ties.method="first"))]
  ht_all <- ifelse(is.na(ht),fallback,ht)
  i <- match(d$id,ids)
  stopifnot(!anyNA(i),all(entry[i]+7L==d$w0),!anyNA(d$htn_num),!anyNA(d$dm_num),
            same(d$htn_num,prior(field("hibpe"))[i]),same(d$dm_num,prior(field("diabe"))[i]),
            identical(d$smoke_cat,smoke[i]),same(d$height_cm_nola,ht[i]),same(d$height_cm,ht_all[i]))
  sex <- match(raw$rasex,c(2,1))-1L
  age <- first(field("agey_e"))
  value <- first(pef)
  hf <- cbind(NA_real_,NA_real_,field("conhrtfe",10:15),NA_real_)
  heart <- field("hearte",8:16)
  cvd <- field("stroke") | heart[,1:7]
  cvd[which(hf[,1:7]==1)] <- TRUE
  no_history <- function(x) first(x)==0 & rowSums(x==1 & col(x)<entry,na.rm=TRUE)==0
  healthy <- no_history(cvd) & no_history(field("lunge")) & between(age,40,85) & smoke=="0_Never"
  for(s in 0:1) for(strict in c(FALSE,TRUE)) {
    h <- if(strict) ht else ht_all
    k <- which(healthy & sex==s & complete.cases(h,value))
    f <- lm(value~age+I(age^2)+h,data=data.frame(value,age,h)[k,])
    refset <- if(strict) ref_nola else ref
    r <- refset[cohort=="HRS" & sex_num==s]
    stopifnot(nobs(f)==r$n,same(c(coef(f),sigma(f)),r[,c(intercept,b_age,b_age2,b_height,resid_sd)]))
  }
  a <- as.matrix(joined[i,paste0(letters[11:19],"c048"),with=FALSE])
  b <- cbind(NA_real_,NA_real_,as.matrix(joined[i,paste0(letters[13:19],"c263"),with=FALSE]))
  year <- field("iwendy",8:16)[i,]
  hf <- hf[i,]
  heart <- heart[i,]
  wave <- col(year)+7L
  elapsed <- year-d$baseline_year
  elapsed[which(elapsed==0 & wave>d$w0)] <- .5
  at <- wave>=d$w0 & (is.na(year) | is.na(d$death_year) | d$baseline_year+elapsed<=d$death_year)
  full <- fread(file.path(out,"hrs_hf_routing_audit.csv"))
  tab <- full[record=="wave"]
  reported <- read_result("hrs_hf_verification_summary")
  stopifnot(identical(tab$wave,8:16),identical(reported$wave,8:15),
            same(tab[wave<16L,names(reported),with=FALSE],reported))
  for(w in 8:16) {
    j <- w-7L
    ix <- which(at[,j])
    y <- hf[ix,j]
    z <- tab[wave==w]
    x <- a[ix,j]
    v <- b[ix,j]
    skip <- heart[ix,j] %in% 0 & is.na(x) & is.na(v)
    no <- x %in% 5 | v %in% 5
    dk <- (x %in% 8:9 | v %in% 8:9) & !no
    stopifnot(z$n_at_wave==length(ix),z$n_interviews==sum(!is.na(year[ix,j])),
      z$n_entry==sum(d$w0==w),z$htn_missing_entry==0,z$dm_missing_entry==0,
      z$conhrtfe_1==sum(y %in% 1),z$conhrtfe_0==sum(y %in% 0),z$conhrtfe_na==sum(is.na(y)),
      z$conhrtfe_0_hearte_0_skip==sum(y %in% 0 & skip),z$conhrtfe_0_explicit_no==sum(y %in% 0 & no),
      z$conhrtfe_0_dk_rf==sum(y %in% 0 & dk),z$conhrtfe_0_other==sum(y %in% 0 & !skip & !dk & !no),
      z$raw_c048_1==sum(x %in% 1),z$raw_c263_1==sum(v %in% 1),
      z$raw_c048_minus8==sum(x %in% -8),z$raw_c263_minus8==sum(v %in% -8))
  }
  k <- a[,1] %in% 1
  l <- a[,2] %in% 1 & at[,2]
  excluded <- d$w0<=9 & (k | (d$w0==9 & l))
  first10 <- d$w0<=9 & at[,3] & hf[,3] %in% 1
  breakdown <- data.table(w0=d$w0,kc048=a[,1],lc048=a[,2],mc048=a[,3],mc263=b[,3])[
    first10,.(n=.N),by=.(w0,kc048,lc048,mc048,mc263)]
  stopifnot(fsetequal(breakdown,full[record=="first_positive_w10",names(breakdown),with=FALSE]),
    all(tab[wave<=9,entrants_kc048_1]==tabulate(d$w0[k]-7L,2L)),
    all(tab[wave<=9,entrants_raw_positive_by_entry]==tabulate(d$w0[excluded]-7L,2L)),
    tab[wave==9,w8_entrants_lc048_1]==sum(d$w0==8 & l),
    tab[wave==9,w8_entrants_lc048_1_without_prior]==sum(d$w0==8 & l & !k),
    tab[wave==10,w8_9_entrants_first_conhrtfe_1_w10]==sum(first10),
    tab[wave==10,first10_lc048_1]==sum(first10 & l),tab[wave==10,first10_mc048_1]==sum(first10 & a[,3] %in% 1),
    tab[wave==10,first10_mc263_1]==sum(first10 & b[,3] %in% 1))
  # For each endpoint use the first positive or the final negative, never a missing visit.
  endpoint <- function(y,suffix,origin=rep(0,nrow(y)),start=d$w0) {
    dt <- elapsed-origin
    valid <- at & wave>start & dt>0 & !is.na(y)
    dt[!valid | is.na(valid)] <- NA_real_
    end <- do.call(pmax,c(as.list(as.data.table(dt)),list(na.rm=TRUE)))
    dt[which(y==0)] <- NA_real_
    first_event <- do.call(pmin,c(as.list(as.data.table(dt)),list(na.rm=TRUE)))
    event <- ifelse(is.na(end),NA_integer_,as.integer(!is.na(first_event)))
    stopifnot(same(d[[paste0("event_hf",suffix)]],event),
              same(d[[paste0("follow_hf",suffix)]],ifelse(event==1,first_event,end)))
  }
  endpoint(hf,"")
  corrected <- hf
  corrected[which(hf==0 & (b==8 | b==9) & !(a %in% 5))] <- NA_real_
  corrected[d$w0==8 & l,2] <- 1
  corrected[excluded,] <- NA_real_
  endpoint(corrected,"_rawclean")
  started <- rep(NA_integer_,nrow(d))
  prior_yes <- k | l
  for(j in 3:8) {
    verified <- hf[,j] %in% 0 & (heart[,j] %in% 0 | b[,j] %in% 5)
    ready <- ifelse(d$w0<=9,elapsed[,j]>0,d$w0==j+7L)
    started[which(is.na(started) & verified & !prior_yes & at[,j] & ready)] <- j
    prior_yes <- prior_yes | (at[,j] & hf[,j] %in% 1)
  }
  endpoint(hf,"_first_neg",elapsed[cbind(seq_len(nrow(d)),started)],started+7L)
  TRUE
}
for (co in c("CHARLS","HRS","SHARE","ELSA")) {
  key <- if(co=="HRS") "hrs_person_id" else "merge_id"
  raw <- read_raw(co,key)
  d <- inc[cohort==co]
  r <- aligned(raw,key,d$id)
  if(co %in% c("HRS","SHARE")) {
    expected <- rep(NA_integer_,nrow(d))
    for (j in if(co=="HRS") 8:14 else c(2,4)) {
      eligible <- between(r[[paste0("r",j,"puff")]],40,1100)
      if(co=="SHARE") eligible <- eligible & r[[paste0("inw",j)]]==1
      expected[which(is.na(expected) & eligible)] <- j
    }
    stopifnot(all(d$w0==expected))
  }
  for(j in sort(unique(panel[cohort==co,wave]))) {
    z <- panel[cohort==co & wave==j]
    a <- aligned(raw,key,z$id)
    pef <- if(co=="CHARLS") a[[paste0("R",j,"PUFF")]] else a[[paste0("r",j,"puff")]]
    if(co=="ELSA") {
      if(j %in% c(2,4)) {
        other <- if(j==2) a$htpf else a$htpf_w4
        ix <- which(is.na(pef) | pef<40 | pef>1100)
        pef[ix] <- other[ix]
      } else pef <- 60*if(j==6) a$HTPEF else a$htpef_w11
    }
    stopifnot(same(z$pef_lmin,pef))
  }
  if(co %in% c("ELSA","CHARLS")) check(audit_late_waves(co,raw,d,panel),
    paste(co,"late-wave raw composite parity, interview years, individual components and follow-up"))
  if(co=="HRS") {
    baseline <- rep(NA_real_,nrow(d))
    for(w in 10:14) {
      selected <- d$w0==w
      baseline[selected] <- r[[paste0("r",w,"conhrtfe")]][selected]
    }
    stopifnot(same(d$baseline_hf,baseline))
    check(audit_hrs(raw,d),"HRS linkage, entry covariates, both PEF references, raw CHF routing and three HF timelines")
  }
  if(co=="SHARE") {
    codes <- c("AT","DE","SE","NL","ES","IT","FR","DK","GR","CH","BE","IL","CZ","PL","IE","HU","PT","SI","EE")
    country <- codes[match(r$country,c(11:20,23,25,28:30,32:35))]
    prefixes <- sub("-.*$","",d$id)
    check(nrow(d)==41595L && all(d$country_code==country) && uniqueN(country)==19L &&
          uniqueN(prefixes)==uniqueN(paste(prefixes,country)) &&
          all(land[cohort=="SHARE",country_code==country[match(id,d$id)]]),
          "SHARE country strata verified against raw country and respondent prefixes")
  }
}
for(co in c("LASI","KNHANES","NHANES","UKHLS")) {
  d <- cal[cohort==co]
  key <- switch(co,LASI="merge_id",KNHANES="ID",NHANES="SEQN",UKHLS="pidp")
  raw <- if(co=="UKHLS") fread("data_raw/UKHLS/SN7251_01_xindresp_ns.csv",colClasses=c(pidp="character")) else
    read_raw(co,key)
  r <- aligned(raw,key,d$id)
  pef <- switch(co,LASI=r$pef*60,KNHANES=r$HE_pef*60,NHANES=r$SPXNPEF*.06,UKHLS=r$htpef*60)
  ratio <- switch(co,LASI=r$fev1fvc/100,KNHANES=r$HE_fev1fvc,NHANES=r$SPXNFEV1/r$SPXNFVC,
                 UKHLS=ifelse(r$htfevfvc>1.5,r$htfevfvc/100,r$htfevfvc))
  stopifnot(same(d$pef_lmin,pef),same(d$fev1_fvc,ratio))
  if(co=="NHANES") {
    u <- aligned(raw,key,mort$id)
    spi <- read_raw("NHANES_supp",key)
    exam <- read_raw("NHANES_supp2",key)
    keys <- c("SEQN","NHANES__CYCLE")
    for(src in list(raw,spi,exam)) stopifnot(nrow(src)==30442L,!anyDuplicated(src,by=keys),
      fsetequal(raw[,..keys],src[,..keys]))
    qfvc <- spi[raw,on=keys,SPXNQFVC]
    mec <- exam[raw,on=keys,PERMTH_EXM]
    # Reconstruct eligibility from individual questionnaire items before applying either grade.
    a <- trimws(raw$SPXNQFV1)
    b <- trimws(qfvc)
    ab <- a %in% LETTERS[1:2] & b %in% LETTERS[1:2]
    ac <- a %in% LETTERS[1:3] & b %in% LETTERS[1:3]
    ff <- a %in% "F" | b %in% "F"
    dd <- (a %in% "D" | b %in% "D") & !ff
    positive <- with(raw,(SPXNFEV1>0 & SPXNFVC>0) %in% TRUE)
    lungfree <- with(raw,MCQ010 %in% 2 & MCQ160G %in% 2 & MCQ160K %in% 2)
    heart_items <- as.matrix(raw[,.(MCQ160B,MCQ160C,MCQ160D,MCQ160E,MCQ160F)])
    clear <- rowSums(heart_items==2,na.rm=TRUE)==5L
    positive_cvd <- rowSums(heart_items==1,na.rm=TRUE)>0L
    pef <- bound(raw$SPXNPEF*.06,40,1100)
    ht <- bound(raw$BMXHT,115,220)
    eligible <- which(raw$RIDAGEYR>=40 & lungfree & complete.cases(pef,ht) & (clear | positive_cvd))
    qc <- read_result("nhanes_spirometry_quality_by_cycle")
    stopifnot(nrow(qc)==8L)
    for(label in c("all_positive_volumes","eligible_age40_lungfree_valid_pef")) {
      pool <- if(label=="all_positive_volumes") seq_len(nrow(raw)) else eligible
      for(cycle in c(unique(raw$NHANES__CYCLE),"Total")) {
        i <- pool[cycle=="Total" | raw$NHANES__CYCLE[pool]==cycle]
        j <- i[positive[i]]
        q <- qc[scope==label & NHANES__CYCLE==cycle]
        stopifnot(nrow(q)==1L,q$n_total_with_pef==sum(!is.na(raw$SPXNPEF[i])),
          q$n_valid_pef==sum(!is.na(pef[i])),
          q$n_positive_fev1_fvc==length(j),q$both_AB==sum(ab[j]),q$both_AC==sum(ac[j]),
          q$any_C_within_AC==sum(ac[j] & !ab[j]),q$any_D_no_F==sum(dd[j]),
          q$any_F_with_positive_volumes==sum(ff[j]),q$any_F_missing_volumes==sum(ff[i] & !positive[i]),
          q$missing_or_other_grade==sum(!ac[j] & !ff[j] & !dd[j]))
      }
    }
    ratio_all <- with(raw,SPXNFEV1/SPXNFVC)
    ratio_all[!positive | ratio_all>1] <- NA_real_
    ratio_ac <- replace(ratio_all,!ac,NA_real_)
    person <- sub("[.]0+$","",trimws(raw$SEQN))
    mi <- match(mort$id,person)
    ci <- match(d$id,person)
    stopifnot(nrow(d)==6634L,nrow(mort)==6288L,all(ac[ci]),!anyNA(mec[mi]),min(mec[mi])==1,
      same(mort$fev1_fvc_all_grades,ratio_all[mi]),same(mort$fev1_fvc,ratio_ac[mi]),
      same(mort$non_obstructive_gold_all_grades,as.integer(ratio_all[mi]>=.7)),
      same(d$prevalent_cvd,as.integer(positive_cvd[ci])))
    age <- raw$RIDAGEYR
    sex <- match(raw$RIAGENDR,c(2,1))-1L
    pct <- rep(NA_real_,length(person))
    for(s in 0:1) {
      ix <- which(sex==s & raw$SMQ020==2 & between(age,40,85) & lungfree & clear & complete.cases(pef,ht))
      z <- data.frame(age=age,ht=ht,pef=pef,ratio=ratio_ac)
      m1 <- lm(pef~age+I(age^2)+ht,data=z[ix,])
      m2 <- lm(ratio~age+I(age^2)+ht,data=z[ix,])
      target <- which(sex==s)
      pct[target] <- bound(100*pef[target]/predict(m1,z[target,]),10,220)
      r1 <- ref[cohort=="NHANES" & sex_num==s]
      r2 <- fread(file.path(out,"fev1_fvc_lln_equations.csv"))[cohort=="NHANES" & sex_num==s]
      stopifnot(nobs(m1)==r1$n,nobs(m2)==r2$n,
        same(r1[,c(intercept,b_age,b_age2,b_height,resid_sd)],c(coef(m1),sigma(m1))),
        same(r2[,c(intercept,b_age,b_age2,b_height,resid_sd)],c(coef(m2),sigma(m2))))
    }
    analytic <- eligible[!is.na(pct[eligible])]
    stopifnot(setequal(ci,analytic[!is.na(ratio_ac[analytic])]),
      setequal(mi,analytic[clear[analytic] & raw$MORTSTAT[analytic] %in% 0:1]),
      same(mort$pef_pct_pred,pct[mi]),same(d$pef_pct_pred,pct[ci]))
    grade <- function(x) {
      q <- trimws(as.character(x))
      q[!q %chin% c("A","B","C","D","F")] <- NA_character_
      q
    }
    for(z in list(mort,d)) {
      a <- aligned(raw,key,z$id)
      b <- aligned(spi,key,z$id)
      stopifnot(identical(a$NHANES__CYCLE,b$NHANES__CYCLE),
                identical(z$fev1_grade,grade(a$SPXNQFV1)),identical(z$fvc_grade,grade(b$SPXNQFVC)))
    }
    check(all(cal[cohort!="NHANES",is.na(fev1_grade) & is.na(fvc_grade)]),
          "NHANES triple linkage, dual A-C gates, cycle counts, independent reference fits and eligible IDs")
    stopifnot(same(mort$follow_years,mec[mi]/12),same(mort$follow_years_int,u$PERMTH_INT/12),
              all(mort$event_all_mort==u$MORTSTAT),
              all(mort$event_cvd_mort==(u$MORTSTAT==1 & u$UCOD_LEADING %in% c(1,5))),
              all(mort$competing_mort==ifelse(u$MORTSTAT==0,0,ifelse(u$UCOD_LEADING %in% c(1,5),1,2))),
              all(mort$psu_uid==paste0(u$SDMVSTRA,"_",u$SDMVPSU)))
  }
}
check(TRUE,"Raw PEF conversions, survey ratios, staggered entry, NHANES exam and interview mortality times")
# All supplemental IDs match. The main file has additional records without a baseline.
cr <- read_raw("CHARLS","merge_id")
cs <- fread("data_raw/CHARLS_supp/extract.csv",colClasses=list(character=1L))
for(x in list(cr,cs)) x[,merge_id:=sub("[.]0+$","",trimws(merge_id))]
outside <- cr[!merge_id %chin% cs$merge_id]
a <- inc[cohort=="CHARLS"]
extra <- readRDS("internal_audit/charls_lunge_only_extra.rds")
primary <- aligned(cs,"merge_id",a$id)
check(!anyDuplicated(cr$merge_id) && !anyDuplicated(cs$merge_id) &&
    all(cs$merge_id %in% cr$merge_id) && nrow(outside)==nrow(cr)-nrow(cs) &&
    all(is.na(outside[,.(R1AGEY,R1PUFF,R2PUFF,R3PUFF,R1LUNGE,R2LUNGE,R3LUNGE,R4LUNGE)])) &&
    all(primary$R1ASTHMAE==0) && all(aligned(cr,"merge_id",a$id)$R1LUNGE==0) &&
    all(a$lung_lunge_only==0) && all(a$asthma==0) && !any(extra$id %in% a$id) &&
    all(aligned(cr,"merge_id",extra$id)$R1LUNGE==0) &&
    all(!(aligned(cs,"merge_id",extra$id)$R1ASTHMAE %in% 0)),
    "CHARLS one-to-one linkage covers all assessed records and both eligibility rules")
if(nrow(outside)>0L) message("DATA LIMIT  ",nrow(outside)," unassessed main IDs not in asthma supplement")
for(j in 1:2) {
  z <- aligned(cs,"merge_id",land[cohort=="CHARLS",id])
  stopifnot(all(z[[paste0("R",j,"ASTHMAE")]]==0))
}
check(setequal(cc(inc)$cohort,allco[1:5]) && nrow(cc(inc[cohort=="UKHLS"]))>0 &&
      audit_ukhls(inc,cal),"Five complete-case cohorts, UKHLS raw covariates and wave 3-16 component endpoints")
u <- cal[cohort=="UKHLS"]
proteins <- fread("data_raw/UKHLS/SN7251_04_xproteo_ns.csv",colClasses=c(pidp="character"))
ix <- match(u$id,sub("[.]0+$","",trimws(proteins$pidp)))
fields <- intersect(names(u),names(proteins))
qc_olink <- read_result("ukhls_olink_qc_summary")
stopifnot(length(fields)==15L,nrow(proteins)==6180L,!anyDuplicated(proteins$pidp),
          nrow(qc_olink)==15L,setequal(qc_olink$protein,fields),
          all(qc_olink$specimen=="serum" & qc_olink$panel_total_proteins==184L &
              qc_olink$raw_rows==nrow(proteins)))
sentinels <- c(-43,-42,-41,-34,-33,-32,-31,-22,-21,-9,-8,-2,-1)
gold_sample <- u[fev1_fvc>=.7]
for (m in fields) {
  z <- proteins[[m]]
  retained <- replace(z,z %in% sentinels,NA_real_)
  q <- qc_olink[protein==m]
  guide <- switch(m,ltbp2=98.734,pltp=66.750,NA_real_)
  stopifnot(same(retained,replace(z,z< -5 | z %in% c(-2,-1),NA_real_)),
    all(z[which(z<0)]== -34),min(retained,na.rm=TRUE)>=.04,same(u[[m]],retained[ix]),
    q$n_sample_failed_minus34==sum(z %in% -34),q$n_assay_failed_minus33==sum(z %in% -33),
    q$n_below_lod_code_minus31==sum(z %in% -31),
    q$n_other_sentinel==sum(z %in% setdiff(sentinels,c(-34,-33,-31))),
    q$n_valid_raw==sum(!is.na(retained)),q$n_valid_gold_ge070==sum(!is.na(gold_sample[[m]])),
    q$n_analytic_gold_ge070==sum(!is.na(cc(gold_sample)[[m]])),
    same(q[,c(min_npx,median_npx,max_npx)],quantile(retained,c(0,.5,1),na.rm=TRUE)),
    same(guide,q$guide_full_sample_pct_below_lod),q$high_lod_excluded_in_sensitivity==!is.na(guide))
}
check(TRUE,"UKHLS years, nurse ratio, interval reports, entry smoking and 15 serum protein QC records")

lln <- fread(file.path(out,"fev1_fvc_lln_equations.csv"))
ext <- fread(file.path(out,"external_pooled_pef_eq.csv"))
l <- lln[cal,on=.(cohort,sex_num)]
x <- ext[inc,on="sex_num"]
check(nrow(lln)==10L && nrow(ext)==2L && sum(ext$n)==sum(ref$n) &&
    same(l$fev1_fvc_z,with(l,(fev1_fvc-intercept-b_age*age-b_age2*age^2-b_height*height_cm)/resid_sd)) &&
    all(l$non_obstructive_lln==(l$fev1_fvc_z>= -1.645)) &&
    same(x$pef_pred_external,with(x,intercept+b_age*age+b_age2*age^2+b_height*height_cm)),
    "Healthy reference predictions, spirometric z scores and LLN classifications")
s1dict <- read_result("table_s1_variable_provenance_8cohorts")
check(nrow(s1dict)==96L && all(complete.cases(s1dict)) && setequal(s1dict$cohort,allco) &&
    all(s1dict[,uniqueN(domain),by=cohort]$V1==12L),"Provenance for all 12 domains in all eight cohorts")
lung_rule <- s1dict[cohort=="CHARLS" & domain=="Baseline Respiratory Exclusion",missing_and_coding_rules]
spirometry <- s1dict[cohort=="NHANES" & domain=="FEV1 & FVC"]
stopifnot(grepl("DA007_5_",lung_rule),grepl("DA007_14_",lung_rule),
          setequal(strsplit(spirometry$source_file,", ")[[1]],c("spx_e","spx_f","spx_g")),
          all(c("SPXNQFV1","SPXNQFVC") %chin% strsplit(spirometry$extract_columns,", ")[[1]]),
          grepl("NHANES_supp",spirometry$extract_file))
for(co in c("ELSA","CHARLS","UKHLS")) {
  detail <- s1dict[cohort==co & startsWith(domain,"CVD Endpoints")]
  folder <- switch(co,ELSA="ELSA_supp",CHARLS="CHARLS_supp2",UKHLS="UKHLS_supp3")
  items <- if(co=="UKHLS") as.vector(outer(c("j_hcond","j_hcondcode","j_hcondever","j_hcondncode"),
    c(3:7,96),paste0)) else names(fread(file.path("data_raw",folder,"extract.csv"),nrows=0))[-1L]
  stopifnot(nrow(detail)==1L,grepl(folder,detail$extract_file),
            all(items %chin% strsplit(detail$extract_columns,", ")[[1L]]))
}
verify_fields <- function(co,domain_label,items,folder) {
  z <- s1dict[cohort==co & startsWith(domain,domain_label)]
  stopifnot(nrow(z)==1L,all(items %chin% strsplit(z$extract_columns,", ")[[1]]),
            grepl(folder,z$extract_file,fixed=TRUE))
  invisible(z)
}
verify_fields("HRS","Smoking",paste0("r",8:14,"smokev"),"HRS_supp")
verify_fields("HRS","Hypertension",as.vector(outer(paste0("r",8:14),c("hibpe","diabe"),paste0)),"HRS_supp")
verify_fields("HRS","CVD Endpoints",c(paste0(letters[11:19],"c048"),paste0(letters[13:19],"c263"),
              paste0("r",10:15,"conhrtfe")),"HRS_supp")
verify_fields("UKHLS","FEV1",c("htfev","htfevfvc","htfvc","htfvc_sc"),"UKHLS_supp4")
verify_fields("UKHLS","CVD Endpoints",c("j_hcondnheart","j_hcondnstroke"),"UKHLS_supp4")
serum <- verify_fields("UKHLS","Systolic BP",qc_olink$protein,"xproteo_ns")
mec <- verify_fields("NHANES","CVD Endpoints",c("PERMTH_EXM","PERMTH_INT"),"NHANES_supp2")
check(grepl("serum",serum$missing_and_coding_rules,ignore.case=TRUE) &&
      grepl("mort_2019_public",mec$source_file,fixed=TRUE) &&
      grepl("A-C",spirometry$missing_and_coding_rules,fixed=TRUE),
      "All supplemental fields mapped in S1, including HRS CHF, UKHLS serum, nurse FVC and NHANES MEC")
flow <- read_result("cohort_flow")
for (nm in c("inc","land","mort","panel","cal")) {
  counts <- get(nm)[,.(N=uniqueN(id)),by=cohort]
  stopifnot(all(counts$N==flow[[nm]][match(counts$cohort,flow$cohort)]),
            sum(flow[[nm]],na.rm=TRUE)==sum(counts$N))
}
check(all(with(flow,raw_people>=n_index & n_index>=age40 & age40>=valid_exposure &
  valid_exposure>=lung_free & lung_free>=also_cvd_free & also_cvd_free>=also_cvd_free_core_cc)),
  "Monotone baseline attrition and exact final person counts")
audit_descriptives(inc,mort,cal,land,panel,check)
mi_diag <- read_result("mice_diagnostics_summary")
samples <- mi_samples(inc,land)
hf_group <- inc[cohort %chin% c("HRS","UKHLS","ELSA") & follow_hf>0 & event_hf %in% 0:1]
stopifnot(identical(samples$inc_hf$id,hf_group$id),identical(samples$land_compat$id,land$id))
for(s in names(samples)) for(co in unique(samples[[s]]$cohort)) {
  z <- samples[[s]][cohort==co][order(id)]
  cached <- readRDS(mi_file(s,co))
  m <- cached$fit
  a <- mi_frame(z,s)
  stopifnot(identical(cached$ids,sort(z$id)),identical(cached$key,mi_key(a,cached$ids)),
            same(a,m$data),m$m==20L,m$seed==20261230L,m$iteration==10L,is.null(m$loggedEvents))
  use <- names(which(colSums(is.na(a))>0))
  ep <- if(s=="inc_hf") "hf" else "cvd"
  follow <- if(s=="inc_hf") z$follow_hf else if(s=="inc") z$follow_years else z$follow_years_post_landmark
  event <- z[[paste0("event_",ep)]]
  hazard <- basehaz(coxph(Surv(follow,event)~1))
  pred_names <- c("age","sex_num","height_cm","pef_pct_pred",paste0(c("event_","H0_"),ep),
                  if(s=="land_compat") c("pef_pct_pred_landmark","landmark_lag","pef_traj4"))
  stopifnot(all(use %chin% names(mi_methods)),all(m$method[use]==mi_methods[use]),
            all(m$method[setdiff(names(a),use)]==""),
            setequal(names(a),c(pred_names,names(mi_methods))),
            all(m$predictorMatrix[use,pred_names]==1),same(a[[paste0("event_",ep)]],event),
            same(a[[paste0("H0_",ep)]],hazard$hazard[match(follow,hazard$time)]))
  if(s=="land_compat") stopifnot(identical(a$pef_traj4,factor(z$pef_traj4)),
                                same(a$pef_pct_pred_landmark,z$pef_pct_pred_landmark),
                                same(a$landmark_lag,z$landmark_lag))
  for (v in use) {
    target <- mi_diag[design==s & cohort==co & variable==v]
    stopifnot(nrow(target)>0,all(target$imputed_n==sum(is.na(a[[v]]))),
              ncol(m$imp[[v]])==20L,!anyNA(m$imp[[v]]),
              nrow(m$imp[[v]])==sum(is.na(a[[v]])))
  }
}
s6 <- read_result("table_s6_imputation")
check(uniqueN(mi_diag,by=c("design","cohort"))==16L && all(mi_diag$m==20) &&
      setequal(s6$design,names(samples)) && nrow(s6)==nrow(mi_diag) &&
      identical(s6$imputed_n,mi_diag$imputed_n) &&
      all(mi_diag$iterations==10) && same(mi_diag$T_var,mi_diag$U_bar+1.05*mi_diag$B) &&
      same(mi_diag$RIV,1.05*mi_diag$B/mi_diag$U_bar) && all(between(mi_diag$FMI,0,1)),
      "Sixteen within-cohort MICE fits, target-specific outcome predictors and Rubin diagnostics")

chain_summary <- list()
for(s in names(samples)) for(co in sort(unique(samples[[s]]$cohort))) {
  fit <- readRDS(mi_file(s,co))$fit
  target <- names(fit$method)[nzchar(fit$method)]
  a <- as.data.table(mice::convergence(fit))[vrb %in% target]
  a[,':='(design=s,cohort=co)]
  chain_summary[[paste(s,co)]] <- a
}
chains <- rbindlist(chain_summary)
setnames(chains,c(".it","vrb"),c("iteration","variable"))
setcolorder(chains,c("design","cohort","variable","iteration","ac","psrf"))
stopifnot(all(chains[, .N,by=.(design,cohort,variable)]$N==10L))
fwrite(chains,file.path(out,"mice_chain_diagnostics.csv"))

check(uniqueN(chains,by=c("design","cohort","variable"))==nrow(unique(
      mi_diag[imputed_n>0,.(design,cohort,variable)])) &&
      all(is.finite(chains[iteration==10,psrf])),
      "Iteration diagnostics for every imputed target in each fitted cohort")
p1 <- read_result("pillar1_survival_meta")
p2 <- read_result("pillar2_landmark_evolution")
p3 <- read_result("pillar3_discontinuous_trajectory")
p4 <- read_result("pillar4_gformula_and_proteomics")
for (nm in c("table2_incident_cvd","table3_landmark_cvd")) {
  land_table <- nm=="table3_landmark_cvd"
  displayed <- read_result(nm)
  expected <- main_table(if(land_table) p2 else p1,land_table)
  cols <- as.vector(outer(c("REML_MICE","REML_CC","REML_MICE_modKH","REML_CC_modKH"),
                           c("_HR_95_CI","_P"),paste0))
  stopifnot(same(displayed,expected),!anyNA(displayed$M2_MICE_HR_95_CI),
            !anyNA(displayed$M2_CC_HR_95_CI),nrow(displayed)==if(land_table) 4L else 24L,
            all(vapply(displayed[,..cols],is.character,logical(1))),!anyNA(displayed[,..cols]))
}
check(TRUE,"Tables 2 and 3 align IPD Cox and both types of REML intervals across contrasts")
for (z in list(p1[term!="spline_LRT"],p2,p3,p4[analysis %chin% c("olink","biomarker")])) {
  stopifnot(all(is.finite(z$beta)),all(is.finite(z$se) & z$se>0),
            all(is.finite(z$lower)),all(is.finite(z$upper)),all(between(z$p,0,1)),all(z$n>0))
  if("estimate" %in% names(z)) {
    stopifnot(same(z$estimate,exp(z$beta)),all(z$lower<=z$estimate & z$estimate<=z$upper),
              all(z$events>0 & z$events<=z$n))
    metas <- z[analysis=="REML"]
    stopifnot(all(metas$k>=2),all(is.finite(metas$prediction_lower)),
              all(is.finite(metas$prediction_upper)),all(abs(metas$tau2-metas$profile_tau2)<1e-6),
              all(between(metas$I2,0,100)),all(between(metas$Q_p,0,1)))
  }
}
for(s in c("inc","land")) {
  tab <- if(s=="inc") p1 else p2
  raw <- fread(paste0("internal_audit/cox_imputations_",s,".csv"))
  pooled <- raw[,.(draws=uniqueN(imputation),bar=mean(beta),within=mean(se^2),between_var=var(beta)),
                 by=.(cohort,endpoint,exposure,term)]
  est <- tab[population=="all" & track=="MICE_m20" & analysis %chin% c("Cox","stratified Cox")]
  q <- pooled[est,on=.(cohort,endpoint,exposure,term)]
  stopifnot(nrow(q)==nrow(pooled),all(q$draws==20L),all(q$m==20L),same(q$beta,q$bar),
      same(q$U_bar,q$within),same(q$B,q$between_var),same(q$Q_bar,q$beta),
      same(q$T_var,q$within+1.05*q$between_var),same(q$se^2,q$T_var),
      same(q$FMI,(q$RIV+2/(q$df+3))/(q$RIV+1)),all(between(q$FMI,0,1)))
  for(e in if(s=="land") "landmark" else c("cvd","heart","stroke","hf")) {
    d <- get(s)
    if(e=="hf") d <- d[cohort %chin% c("HRS","ELSA","UKHLS")]
    time <- switch(e,cvd="follow_years",landmark="follow_years_post_landmark",paste0("follow_",e))
    y <- if(e=="landmark") "event_cvd" else paste0("event_",e)
    d <- d[!is.na(get(time)) & !is.na(get(y))]
    for(tk in c("Full_sample","MICE_m20","Complete_Case")) {
      dd <- if(tk=="Complete_Case") cc(d) else d
      part <- tab[endpoint==e & track==tk & population=="all" & measure=="HR" &
                  analysis %chin% c("Cox","stratified Cox","REML")]
      k <- uniqueN(dd$cohort)
      st <- part[analysis=="stratified Cox"]
      re <- part[analysis=="REML" & inference=="z"]
      each <- part[analysis=="Cox"]
      stopifnot(nrow(st)==if(e=="landmark") 4L else 6L,nrow(re)==nrow(st),nrow(each)==k*nrow(st),
                all(st$k==k & st$n==nrow(dd) & st$events==sum(dd[[y]])),
                all(re$k==k & re$n==nrow(dd) & re$events==sum(dd[[y]])))
      for(co in unique(dd$cohort)) {
        z <- dd[cohort==co]
        study <- each[cohort==co]
        stopifnot(nrow(study)==nrow(st),all(study$n==nrow(z)),all(study$events==sum(z[[y]])))
      }
      if(tk=="MICE_m20") stopifnot(setequal(part[analysis=="REML",inference],c("z","knha","adhoc")))
      if(tk=="Complete_Case") stopifnot(setequal(part[analysis=="REML",inference],c("z","adhoc")))
    }
  }
}
check(all(p1[model=="M2" & population=="all" & endpoint=="cvd" & analysis!="restricted cubic spline",
             adjustment=="age+sex_num+bmi+smoke_cat+educ_cat+htn_num+dm_num+pa_cat"]) &&
      p2[population=="all" & term=="Recovered_vs_Persistent_Impaired",.N]==21L &&
      all(p2[term=="Recovered_vs_Persistent_Impaired",reference=="3_Persistent_Impaired"]),
      "Rubin pooling reproduced from all draws, M1, both M2 tracks and post-landmark contrasts")
for (s in c("inc","land")) {
  d <- get(s)
  for(i in c(0L,1L,20L)) {
    z <- if(i==0L) cc(d) else imputed_data(d,s,i)
    t <- if(s=="inc") "follow_years" else "follow_years_post_landmark"
    f <- reformulate(c(if(s=="inc") "pef_dec10" else "pef_traj4",core,"strata(cohort)"),
                     paste0("Surv(",t,",event_cvd)"))
    fit <- coxph(f,z)
    L <- numeric(length(coef(fit)))
    L[1] <- 1
    if(s=="land") L[3] <- -1
    term_name <- if(s=="inc") "pef_dec10" else "Recovered_vs_Persistent_Impaired"
    row <- if(i==0L) get(if(s=="inc") "p1" else "p2")[population=="all" & cohort=="Pooled_core_CC" & term==term_name &
      endpoint==if(s=="inc") "cvd" else "landmark"] else
      fread(paste0("internal_audit/cox_imputations_",s,".csv"))[cohort=="Pooled_MICE" &
        term==term_name & imputation==i & endpoint==if(s=="inc") "cvd" else "landmark"]
    stopifnot(nrow(row)==1L,same(row$beta,sum(L*coef(fit))),same(row$se,sqrt(drop(L%*%vcov(fit)%*%L))))
  }
}
check(TRUE,"Independent formula-based Cox refits on CC and imputation 1 and 20")
# Recompute the REML weighted mean and both standard errors from study effects.
# The modified statistic uses k-1 degrees of freedom and a residual floor of one.
for(tab in list(p1[population=="all" & endpoint %chin% c("cvd","heart","stroke","hf")],p2)) {
  groups <- split(tab[model=="M2" & analysis %chin% c("Cox","REML")],
                  by=c("endpoint","population","track","term"))
  for(group in groups) {
    each <- group[analysis=="Cox"]
    re <- group[analysis=="REML" & inference=="z"]
    mod <- group[analysis=="REML" & inference=="adhoc"]
    stopifnot(nrow(mod)==1L,nrow(re)==1L,nrow(each)==re$k,same(mod$tau2,re$tau2))
    weights <- 1/(each$se^2+re$tau2)
    mu <- weighted.mean(each$beta,weights)
    df <- re$k-1L
    scale <- max(1,sum(weights*(each$beta-mu)^2)/df)
    se <- sqrt(1/sum(weights))
    adjusted <- sqrt(scale)*se
    stopifnot(same(re$beta,mu),same(mod$beta,mu),same(re$se,se),same(mod$se,adjusted),
              same(c(re$lower,re$upper),exp(mu+c(-1,1)*qnorm(.975)*se)),
              same(c(mod$lower,mod$upper),exp(mu+c(-1,1)*qt(.975,df)*adjusted)),
              same(mod$p,2*pt(-abs(mu/adjusted),df)),same(re$p,2*pnorm(-abs(mu/se))))
  }
}
check(TRUE,"Conventional and variance-floored modified Knapp-Hartung estimates from study variances")
recovery <- "Recovered_vs_Persistent_Impaired"
expected_n <- c(all=84L,baseline_spline_lag=84L,initially_impaired_spline_lag=14L,
                country_strata_spline_lag=4L,target_compatible_mice=28L)
stopifnot(nrow(p2)==214L,setequal(p2$population,names(expected_n)),
          all(vapply(names(expected_n),function(pop) p2[population==pop,.N],integer(1))==expected_n),
          all(p2[population=="initially_impaired_spline_lag",term==recovery]),
          all(p2[population=="target_compatible_mice",track=="MICE_compat_m20"]),
          all(p2[endsWith(population,"_spline_lag"),grepl("landmark_lag",adjustment) &
              grepl("ns(pef_pct_pred, df = 3)",adjustment,fixed=TRUE)]))
draws <- fread("internal_audit/cox_imputations_land_sensitivity.csv")
pooled <- draws[,.(m_draws=uniqueN(imputation),avg=mean(beta),var_total=mean(se^2)+1.05*var(beta)),
                  by=.(population,track,cohort,term)]
expected <- p2[population!="all" & startsWith(track,"MICE") & analysis %chin% c("Cox","stratified Cox")]
q <- pooled[expected,on=.(population,track,cohort,term)]
stopifnot(nrow(q)==nrow(pooled),all(q$m_draws==20),same(q$var_total,q$se^2),same(q$avg,q$beta))
for(pop in setdiff(names(expected_n),"all")) {
  for(tk in unique(p2[population==pop,track])) {
    label <- switch(tk,MICE_m20="Pooled_MICE",MICE_compat_m20="Pooled_MICE_compat",Complete_Case="Pooled_core_CC")
    for(i in if(tk=="Complete_Case") 0L else c(1L,20L)) {
      d <- if(i==0L) cc(land) else imputed_data(land,if(tk=="MICE_m20") "land" else "land_compat",i)
      if(pop=="initially_impaired_spline_lag") d <- d[pef_pct_pred<80]
      d[,pef_traj4:=relevel(factor(pef_traj4),"3_Persistent_Impaired")]
      d[,stratum:=cohort]
      if(pop=="country_strata_spline_lag") d[cohort=="SHARE",stratum:=paste0(cohort,country_code)]
      adj <- c(core,"strata(stratum)",if(pop!="target_compatible_mice")
                c("landmark_lag","splines::ns(pef_pct_pred,df=3)"))
      fit <- coxph(reformulate(c("pef_traj4",adj),"Surv(follow_years_post_landmark,event_cvd)"),data=d)
      row <- if(i==0L) p2[population==pop & track==tk & term==recovery & cohort==label] else
        draws[population==pop & track==tk & imputation==i & term==recovery & cohort==label]
      coefficient <- "pef_traj41_Recovered_to_Normal"
      stopifnot(nrow(row)==1L,row$n==nrow(d),row$events==sum(d$event_cvd),
                abs(row$beta-coef(fit)[coefficient])<1e-7,
                abs(row$se-sqrt(vcov(fit)[coefficient,coefficient]))<1e-7)
    }
  }
}
check(TRUE,"Landmark recovery contrasts, baseline spline and lag, country strata and compatible imputations")
check(setequal(p1[analysis=="Fine-Gray",cohort],c("CHARLS","HRS","SHARE","NHANES")) &&
      setequal(p1[analysis=="logistic",cohort],c("KNHANES","LASI")) &&
      all(p1[cohort %chin% c("NHANES","KNHANES"),weighted & clusters>1]) &&
      p1[cohort=="REML_six" & k==6,.N]==12L,"Competing risk, survey weights and six-study sensitivity")
for(pop in c("gold","lln","ratio_adjusted")) {
  tab <- p1[population==pop & model=="M2" & exposure=="pef_dec10" & analysis!="REML"]
  stopifnot(nrow(tab)==13L,all(tab$n>0),setequal(tab[cohort=="Pooled_spirometry",endpoint],c("cvd","hf","stroke")),
            setequal(tab[cohort=="NHANES",endpoint],c("cvd_mort","all_mort")),
            setequal(tab[endpoint=="prevalence",cohort],c("LASI","KNHANES")))
  if (pop=="ratio_adjusted") stopifnot(all(grepl("fev1_fvc",tab$adjustment)))
}
check(TRUE,"Fixed cutoff, LLN and continuous FEV1/FVC models for all planned endpoints")
sens <- read_result("sensitivity_analyses_suite")
sg <- read_result("subgroup_and_interaction_suite")
s10 <- cbind(sens[,.(sensitivity,description)],display_ratios(sens))
cli <- read_result("clinical_prediction_and_evalues")
check(setequal(sens$sensitivity,paste0("S",1:17)) && all(sens$lower<=sens$estimate & sens$estimate<=sens$upper) &&
    same(read_result("table_s10_sensitivity"),s10) &&
    setequal(sens[sensitivity=="S11",omitted],unique(inc$cohort)) && all(sens[sensitivity=="S11",k==4]) &&
    sens[sensitivity=="S1" & exposure=="pef_dec10",.N]==4L &&
    sens[sensitivity=="S2" & exposure=="pef_dec10",.N]==3L &&
    sens[sensitivity=="S3" & exposure=="pef_dec10",n]==nrow(cc(inc[follow_years>2])) &&
    sens[sensitivity=="S4" & exposure=="pef_dec10",n]==nrow(cc(inc[smoke_cat=="0_Never"])) &&
    sens[population=="R1LUNGE_0" & exposure=="pef_dec10",n]==nrow(cc(inc[cohort=="CHARLS"]))+nrow(cc(extra)) &&
    sens[population=="W9" & exposure=="pef_dec10",events]==sum(cc(inc[cohort=="UKHLS"])$event_cvd_w9,na.rm=TRUE) &&
    sens[population=="W16" & exposure=="pef_dec10",events]==sum(cc(inc[cohort=="UKHLS"])$event_cvd),
    "All 17 sensitivity families, CHARLS alternative eligibility and UKHLS follow-up horizons")
stopifnot(sens[sensitivity=="S12",.N]==42L,sens[sensitivity=="S13",.N]==18L,
          sens[sensitivity=="S14",.N]==30L,sens[sensitivity=="S15",.N]==60L,
          sens[sensitivity=="S16",.N]==11L,sens[sensitivity=="S17",.N]==4L)
for(pop in c("W16","W10_confirmed_new","W10_excl_everonly","W10_strict","W16_matched","W9",
             "Pooled_without_UKHLS","harm_waves","w6_collapsed","omit_CHARLS_ELSA")) {
  d <- cc(switch(pop,omit_CHARLS_ELSA=inc[!cohort %chin% c("CHARLS","ELSA")],
                 Pooled_without_UKHLS=inc[cohort!="UKHLS"],if(startsWith(pop,"W")) inc[cohort=="UKHLS"] else inc))
  if(pop=="W10_excl_everonly") d <- d[uk_w10_everonly_flag==0L]
  if(pop=="W16_matched") d <- d[!is.na(follow_years_w9)]
  suffix <- if(pop %chin% c("W9","W10_confirmed_new","W10_strict","harm_waves","w6_collapsed"))
    paste0("_",tolower(pop)) else ""
  d[,':='(response=get(paste0("event_cvd",suffix)),duration=get(paste0("follow_years",suffix)))]
  d <- d[duration>0]
  f <- reformulate(c("pef_dec10",core,if(uniqueN(d$cohort)>1L) "strata(cohort)"),
                   "Surv(duration,response)")
  fit <- coxph(f,data=d)
  row <- sens[population==pop & term=="pef_dec10"]
  stopifnot(nrow(row)==1L,row$n==nrow(d),row$events==sum(d$response),
            abs(row$beta-coef(fit)[1])<1e-8,abs(row$se-sqrt(vcov(fit)[1,1]))<1e-8)
}
for(pop in c("gold","gold_fev1_AB","gold_both_AB","gold_permth_int","gold_all_grades_AF")) {
  d <- cc(mort[fev1_fvc>=.7 & analysis_weight>0])
  if(pop=="gold_all_grades_AF") d <- cc(mort[fev1_fvc_all_grades>=.7 & analysis_weight>0])
  if(pop=="gold_permth_int") d[,follow_years:=follow_years_int]
  if(endsWith(pop,"_AB")) d <- d[fev1_grade %chin% c("A","B")]
  if(pop=="gold_both_AB") d <- d[fvc_grade %chin% c("A","B")]
  row <- sens[sensitivity=="S14" & population==pop & term=="pef_dec10"]
  f <- reformulate(c("pef_dec10",core),"Surv(follow_years,event_cvd_mort)")
  fit <- coxph(f,data=d,weights=analysis_weight/mean(analysis_weight),cluster=psu_uid,robust=TRUE)
  stopifnot(nrow(row)==1L,row$n==nrow(d),row$events==sum(d$event_cvd_mort),row$weighted,
            abs(row$beta-coef(fit)[1])<1e-8,abs(row$se-sqrt(vcov(fit)[1,1]))<1e-8)
}
check(TRUE,"Independent refits of all S12-S14 populations, grade gates and mortality time origins")
hf_cells <- read_result("hf_cell_counts")
screened <- hf_group[cohort!="HRS" | (w0>=10L & baseline_hf==0L)]
domains <- list(primary=hf_group,explicit_HF_free=screened,
                UK_GOLD_ge070=hf_group[cohort %chin% c("ELSA","UKHLS") & fev1_fvc>=.7])
stopifnot(nrow(hf_cells)==88L,!anyDuplicated(hf_cells,by=c("scope","cohort","track_sample","pef_cat4")),
          same(hf_cells$rate_per_1000_py,1000*hf_cells$events/hf_cells$person_years))
for(pop in names(domains)) for(tk in c("Full_sample","Complete_Case")) {
  d <- if(tk=="Complete_Case") cc(domains[[pop]]) else domains[[pop]]
  pooled_name <- switch(pop,primary="Pooled_3cohorts",explicit_HF_free="Pooled_explicit_HF_free",
                        UK_GOLD_ge070="Pooled_UK_GOLD_ge070")
  for(co in c(unique(d$cohort),pooled_name)) for(cat4 in unique(d$pef_cat4)) {
    part <- d[pef_cat4==cat4 & (co==pooled_name | cohort==co)]
    row <- hf_cells[scope==pop & cohort==co & track_sample==tk & pef_cat4==cat4]
    stopifnot(nrow(row)==1L,row$n==nrow(part),row$events==sum(part$event_hf),
              same(row$person_years,sum(part$follow_hf)))
  }
}
draws <- fread("internal_audit/cox_imputations_hf_sensitivity.csv")
pooled <- draws[,.(draws_n=uniqueN(imputation),avg=mean(beta),var_total=mean(se^2)+1.05*var(beta)),
                 by=.(population,track,cohort,term)]
target <- sens[sensitivity=="S15" & population!="all" & startsWith(track,"MICE")]
q <- pooled[target,on=.(population,track,cohort,term)]
stopifnot(nrow(q)==24L,nrow(q)==nrow(pooled),all(q$draws_n==20L),same(q$avg,q$beta),
          same(q$var_total,q$se^2))
for(pop in c("explicit_HF_free","HF_lag_2y","explicit_HF_free_lag_2y","HF_imputation")) {
  z <- if(startsWith(pop,"explicit")) screened else hf_group
  if(endsWith(pop,"lag_2y")) z <- z[follow_hf>2]
  for(i in if(pop=="HF_imputation") c(1L,20L) else c(0L,1L,20L)) {
    d <- if(i==0L) cc(z) else imputed_data(z,if(pop=="HF_imputation") "inc_hf" else "inc",i)
    row <- if(i==0L) sens[sensitivity=="S15" & population==pop & track=="Complete_Case" & term=="pef_dec10"] else
      draws[population==pop & imputation==i & term=="pef_dec10"]
    fit <- coxph(reformulate(c("pef_dec10",core,"strata(cohort)"),"Surv(follow_hf,event_hf)"),d)
    stopifnot(nrow(row)==1L,row$n==nrow(d),row$events==sum(d$event_hf),
              abs(row$beta-coef(fit)[1])<1e-8,abs(row$se-sqrt(vcov(fit)[1,1]))<1e-8)
  }
}
for(suffix in c("rawclean","first_neg")) {
  pop <- if(suffix=="rawclean") "HRS_rawclean" else "HRS_first_confirmed_HF_neg"
  d <- cc(inc[cohort %chin% c("HRS","ELSA","UKHLS")])
  d[,':='(duration=get(paste0("follow_hf_",suffix)),response=get(paste0("event_hf_",suffix)))]
  d <- d[duration>0 & response %in% 0:1]
  fit <- coxph(reformulate(c("pef_dec10",core,"strata(cohort)"),"Surv(duration,response)"),d)
  z <- sens[sensitivity=="S15" & population==pop & track=="Complete_Case"]
  stopifnot(nrow(z)==6L,all(z$n==nrow(d)),all(z$events==sum(d$response)),all(z$k==3L),
            abs(z[term=="pef_dec10",beta]-coef(fit)[1])<1e-8,
            abs(z[term=="pef_dec10",se]-sqrt(vcov(fit)[1,1]))<1e-8)
}
cols <- c("population","track","cohort","term","n","events","beta","se","lower","upper","p")
check(fsetequal(sens[sensitivity=="S16",..cols],
      p2[model=="M2" & term==recovery & ((analysis=="stratified Cox" &
        (population!="all" | track=="MICE_m20")) | (analysis=="REML" & inference=="adhoc" &
        startsWith(track,"MICE") & population %chin% c("baseline_spline_lag","initially_impaired_spline_lag"))),..cols]),
      "HF counts, verified and delayed entry fits, stratified and modified Knapp-Hartung recovery estimates")
nola_core <- sub("^smoke_cat$","smoke_cat_nola",core)
zero <- cc(inc,c(nola_core,"pef_pct_pred_nola"))
stopifnot(uniqueN(zero$cohort)==5L,!anyNA(zero$pef_cat4_nola),!anyNA(zero$pef_dec10_nola))
for(x in c("pef_dec10_nola","pef_cat4_nola")) {
  terms <- c(x,sub("^sex_cat$","sex_num",nola_core),"strata(cohort)")
  fit <- coxph(reformulate(terms,"Surv(follow_years,event_cvd)"),zero)
  z <- sens[sensitivity=="S17" & exposure==x]
  keys <- if(x=="pef_dec10_nola") x else paste0(x,z$term)
  stopifnot(nrow(z)==if(x=="pef_dec10_nola") 1L else 3L,all(z$n==nrow(zero)),
    all(z$events==sum(zero$event_cvd)),all(z$k==5L),all(grepl("smoke_cat_nola",z$adjustment)),
    max(abs(z$beta-coef(fit)[keys]))<1e-8,max(abs(z$se-sqrt(diag(vcov(fit)))[keys]))<1e-8)
}
check(TRUE,"S17 five-cohort entry-only continuous and categorical stratified Cox refits")
sub <- sg[analysis=="subgroup"]
add <- sg[analysis=="additive_interaction"]
check(nrow(sub)==34L && nrow(add)==9L && all(sub$ESS==sub$n) &&
    setequal(sub[subgroup=="Region",level],c("East Asia (CHARLS)","Europe/Israel & North America")) &&
    identical(read_result("table_s11_interaction")[subgroup=="Region",level],sg[subgroup=="Region",level]) &&
    all(sub[subgroup=="Region" & level=="East Asia (CHARLS)",n==nrow(cc(inc[cohort=="CHARLS"]))]) &&
    all(sub[,sum(n),by=.(subgroup,exposure)]$V1==nrow(cc(inc))) &&
    same(sub$p_interaction,pchisq(sub$wald_interaction,sub$interaction_df,lower.tail=FALSE)) &&
    same(add[measure=="RERI",estimate],add[measure=="RERI",HR11-HR10-HR01+1]) &&
    same(add[measure=="AP",estimate],add[measure=="AP",(HR11-HR10-HR01+1)/HR11]) &&
    same(add[measure=="SI",estimate],add[measure=="SI",(HR11-1)/(HR10+HR01-2)]) &&
    same(add$lower,add$estimate-qnorm(.975)*add$se),"Eight subgroups, Wald interactions and delta-method RERI, AP and SI")
pred <- cli[analysis=="prediction"]
ev <- cli[analysis=="E_value"]
comparisons <- c("cvd","landmark","landmark_beyond_latest","cvd_no_lookahead")
check(nrow(pred)==4L && setequal(pred$endpoint,comparisons) &&
    pred[endpoint=="cvd",n]==nrow(cc(inc)) && all(pred[startsWith(endpoint,"landmark"),n==nrow(cc(land))]) &&
    pred[endpoint=="cvd_no_lookahead",n==nrow(zero) & events==sum(zero$event_cvd) &
         exposure=="pef_pct_pred_nola" & grepl("smoke_cat_nola",base_terms)] &&
    all(pred$bootstrap_reps==200L & pred$horizon_years==10) &&
    same(pred$C_plus_pef-pred$C_base,pred$delta_C) && same(pred$delta_AIC,2*pred$LR_df-pred$LR_chisq) &&
    all(between(pred$cNRI_p,0,1) & between(pred$IDI_p,0,1) & grepl("Wald",pred$reclassification)) &&
    all(ev$E_value_point>=ev$E_value_ci_limit & ev$E_value_ci_limit>=1) &&
    all(ev[lower<=1 & upper>=1,E_value_ci_limit]==1) && any(ev$cohort=="Pooled_MICE"),
    "Paired discrimination, bootstrap IPCW reclassification, AIC and E-value limits")
boot <- fread(file.path(out,"clinical_bootstrap_draws.csv"))
stopifnot(nrow(boot)==800L,!anyNA(boot),setequal(boot$endpoint,comparisons))
for(s in comparisons) {
  b <- boot[endpoint==s]
  a <- pred[endpoint==s]
  stopifnot(identical(sort(b$replicate),1:200),sum(b$IDI>0)==a$IDI_positive_draws)
  for(metric in c("cNRI","IDI")) {
    values <- b[[metric]]
    point <- a[[metric]]
    se <- sd(values)
    p <- 2*pnorm(-abs(point/se))
    tail_p <- min(1,2*min(sum(values<=0),sum(values>=0))/length(values))
    interval_names <- paste0(metric,c("_lower","_upper"))
    stopifnot(same(se,a[[paste0(metric,"_se")]]),same(p,a[[paste0(metric,"_p")]]),
      same(tail_p,a[[paste0(metric,"_boot_p")]]),
      same(quantile(values,c(.025,.975)),unlist(a[,..interval_names])))
  }
}
check(TRUE,"All 800 prediction refits reproduce percentile limits, SEs, Wald and sign-tail P values and positive IDI counts")
s12 <- read_result("table_s12_prediction_evalues")
display_pred <- pred[,.(endpoint,cohort,track,exposure,n,events,C_base=round(C_base,5),C_plus=round(C_plus_pef,5),
                   delta_C_95_CI=interval(delta_C,delta_C_lower,delta_C_upper,5),
                   LR_chisq=round(LR_chisq,2),LR_df,delta_AIC=round(delta_AIC,2),
                   cNRI_95_CI=interval(cNRI,cNRI_lower,cNRI_upper,4),IDI_95_CI=interval(IDI,IDI_lower,IDI_upper,5))]
stopifnot(same(s12[!is.na(LR_chisq),names(display_pred),with=FALSE],display_pred))
meta_rows <- c("REML_MICE_modified_knha","REML_CC_modified_knha")
lookup <- ev[population=="all" & cohort %chin% meta_rows]
published <- s12[cohort %chin% meta_rows]
joined <- lookup[published,on=.(endpoint,track,cohort,term,exposure)]
check(s12[!is.na(LR_chisq),.N]==4L && setequal(s12[!is.na(LR_chisq),endpoint],comparisons) &&
      nrow(lookup)==48L && nrow(joined)==nrow(lookup) &&
      setequal(joined$cohort,meta_rows) && same(joined$i.E_value_point,round(joined$E_value_point,3)) &&
      same(joined$i.E_value_ci_limit,round(joined$E_value_ci_limit,3)) &&
      all(joined[lower<=1 & upper>=1,i.E_value_ci_limit]==1),
      "Prediction and modified Knapp-Hartung E-values, including intervals spanning the null")
# Reproduce the fast likelihood and weighting calculations via high-level survival calls.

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

ipcw <- rbindlist(lapply(comparisons,function(s) {
  d <- switch(s,cvd=cc(inc),cvd_no_lookahead=zero,cc(land))
  is_land <- startsWith(s,"landmark")
  a <- pred[endpoint==s]
  adjust <- if(s=="cvd_no_lookahead") nola_core else core
  if(s=="landmark") adjust <- c(adjust,"pef_pct_pred")
  if(s=="landmark_beyond_latest") adjust <- c(adjust,"landmark_lag","splines::ns(pef_pct_pred_landmark,df=3)")
  tname <- if(is_land) "follow_years_post_landmark" else "follow_years"
  exposure <- switch(s,cvd="pef_pct_pred",cvd_no_lookahead="pef_pct_pred_nola","pef_traj4")
  refit <- function(extra=NULL) coxph(reformulate(c(adjust,"strata(cohort)",extra),
    paste0("Surv(",tname,",event_cvd)")),data=d,model=TRUE,x=TRUE,y=TRUE)
  base_fit <- refit()
  extended_fit <- refit(exposure)
  both <- concordance(base_fit,extended_fit,ymax=10,timewt="n")
  contrast <- c(-1,1)
  risk10 <- function(fit) {
    curve <- as.data.table(basehaz(fit))
    h <- curve[time<=10,.(last=max(hazard)),by=strata]
    baseline <- h$last[match(as.character(fit$strata),as.character(h$strata))]
    1-exp(-baseline*exp(fit$linear.predictors))
  }
  delta <- risk10(extended_fit)-risk10(base_fit)
  w <- clinical_weights(cbind(d[[tname]],d$event_cvd),d$cohort,10)
  net <- function(x) weighted.mean(x[w>0],w[w>0])-weighted.mean(x[w<0],-w[w<0])
  stopifnot(a$exposure==exposure,a$LR_df==if(is_land) 3L else 1L,
    a$n==nrow(d),a$events==sum(d$event_cvd),a$cases_by_horizon==sum(w>0),
    a$controls_at_horizon==sum(w<0),abs(net(delta)-a$IDI)<1e-9,abs(net(sign(delta))-a$cNRI)<1e-9,
    same(a$LR_chisq,as.numeric(2*(logLik(extended_fit)-logLik(base_fit)))),
    same(a$delta_AIC,AIC(extended_fit)-AIC(base_fit)),
    same(c(a$C_base,a$C_plus_pef),as.numeric(both$concordance)),
    same(a$delta_C_se,sqrt(drop(contrast%*%both$var%*%contrast))))
  d[,{
    t <- get(tname)
    fit <- survfit(Surv(t,event_cvd)~1)
    w <- clinical_weights(cbind(t,event_cvd),rep(1L,.N),10)
    .(endpoint=s,n=.N,
      km_survival_10y=summary(fit,times=10)$surv,ipcw_controls=sum(-w[w<0])/.N,
      ipcw_cases=sum(w[w>0])/.N)
  },by=cohort]
}))
check(nrow(ipcw)==18L && same(ipcw,fread(file.path(out,"clinical_ipcw_check.csv"))) &&
      same(ipcw$km_survival_10y,ipcw$ipcw_controls) &&
      same(1-ipcw$km_survival_10y,ipcw$ipcw_cases),
      "All four independent prediction refits, paired concordance, reclassification and 10-year IPCW masses")
scenarios <- c("0_Natural","1_PEF_ge80","2_PEF_ge90","3_Active_quit_only","4_PEF_ge80_active_quit")
standard <- fread("internal_audit/pillar4_standardization_check.csv")
stopifnot(nrow(standard)==35L,all(standard$absolute_difference<1e-8))
refits <- list()
for(gold in c(FALSE,TRUE)) for(co in if(gold) c("ELSA","UKHLS") else unique(inc$cohort)) {
  pop <- if(gold) "FEV1_FVC_ge070_2" else "all_lung_disease_free_5"
  d <- cc(inc[cohort==co])
  if(gold) d <- d[non_obstructive_gold==1L]
  f <- reformulate(c("pef_dec10",core,if(gold) "fev1_fvc"),"Surv(follow_years,event_cvd)")
  fit <- survreg(f,d,dist="weibull")
  risk <- function(z) mean(pweibull(10,shape=1/fit$scale,scale=exp(predict(fit,z,type="lp"))))
  nat <- risk(d)
  floor90 <- risk(copy(d)[,pef_dec10:=pmin(pef_dec10,1)])
  floor80 <- risk(copy(d)[,pef_dec10:=pmin(pef_dec10,2)])
  d[smoke_cat=="2_Current",smoke_cat:="1_Former"]
  d[,pa_cat:="0_Active"]
  lifestyle <- risk(d)
  d[,pef_dec10:=pmin(pef_dec10,2)]
  computed <- c(nat,floor80,floor90,lifestyle,risk(d))
  z <- standard[population==pop & cohort==co][order(scenario)]
  stopifnot(identical(z$scenario,scenarios),all(abs(z$matrix_fit-computed)<1e-8),
            all(abs(z$high_level-computed)<1e-8))
  refits[[length(refits)+1L]] <- z[,.(population,cohort,scenario,n=nrow(d),risk=computed)]
}
observed <- rbindlist(refits)
screened <- observed[(population=="FEV1_FVC_ge070_2")== (cohort %in% c("ELSA","UKHLS"))]
screened[,population:="confirmed_where_measured_5"]
weighted_risks <- rbind(observed,screened)[,.(risk=weighted.mean(risk,n)),by=.(population,scenario)]
target <- p4[analysis=="gformula" & track=="Complete_Case"]
comparison <- weighted_risks[target,on=.(population,scenario)]
check(nrow(comparison)==15L && all(abs(comparison$risk*100-comparison$risk_pct)<1e-6),
      "Independent survreg verification of 35 cohort-level risks and all standardized complete-case risks")
g <- p4[analysis=="gformula"]
ol <- p4[analysis=="olink"]
med <- p4[analysis=="exploratory_mediation"]
avail <- fread("internal_audit/pillar4_availability.csv")
for(tk in c("Complete_Case","MICE_m20")) for(pop in unique(g$population)) {
  z <- g[population==pop & track==tk]
  stopifnot(nrow(z)==5L,setequal(z$scenario,scenarios),
        same(z$rd_per_1000,10*(z$risk_pct-z[scenario=="0_Natural",risk_pct])))
  if(tk=="Complete_Case") stopifnot(same(z$ppf_pct,100*(1-z$rr)))
  if(pop=="all_lung_disease_free_5") stopifnot(all(z$n==if(tk=="MICE_m20") nrow(inc) else nrow(cc(inc))))
}
retained <- !ol$marker %chin% c("ltbp2","pltp")
q13 <- rep(NA_real_,nrow(ol))
q13[retained] <- p.adjust(ol$p[retained],"BH")
qc <- qc_olink[match(ol$marker,protein)]
check(nrow(ol)==15L && uniqueN(ol$marker)==15L && same(ol$q,p.adjust(ol$p,"BH")) &&
      sum(retained)==13L && same(ol$q_excl_high_lod,q13) && same(ol$p_bonferroni_184,pmin(1,184*ol$p)) &&
      same(qc$q,ol$q) && same(qc$q_excl_high_lod,q13) && same(qc$p_bonferroni_184,ol$p_bonferroni_184) &&
      all(qc$n_analytic_gold_ge070==ol$n) &&
      setequal(med$marker,c("cysc","log_crp")) && all(med$bootstrap_reps==200) &&
      same(med$total_rd_1000,med$indirect_rd_1000+med$direct_rd_1000) &&
      setequal(p4[analysis=="biomarker" & marker=="log_crp",cohort],c(unique(inc$cohort),"NHANES")) &&
      nrow(g)==30L && nrow(read_result("table_s8_standardized_risks"))==30L && all(g$bootstrap_reps==200) && all(between(g$risk_pct,0,100)) && all(g$rr>0) &&
      avail[analysis=="gformula_MICE_m20",sum(bootstrap_refits_completed)]==28000L &&
      avail[analysis=="gformula_CC",sum(bootstrap_refits_completed)]==1400L &&
      same(g[rd_per_1000<0,nni],g[rd_per_1000<0,-1000/rd_per_1000]),
      "Standardized risks, bootstrap counts, mediation identity and serum 15/13-protein BH and 184-test Bonferroni corrections")

rcs <- read_result("figure_rcs_curve")
tests <- read_result("rcs_tests")
km <- read_result("figure_km_curves_and_risktable")
check(nrow(tests)==7L && nrow(rcs)==7L*136L &&
      all(tests[,knot05<knot35 & knot35<knot65 & knot65<knot95 & between(p_nonlinear,0,1)]) &&
      all(rcs[pef_pct_pred==100,estimate==1 & lower==1 & upper==1]) &&
      all(rcs$lower<=rcs$estimate & rcs$upper>=rcs$estimate) &&
      all(km[,all(diff(survival)<=1e-10) && all(diff(n_at_risk)<=0) &&
          sum(n_event+n_censor)==n_at_risk[1],by=.(exposure,category)]$V1) &&
      km[exposure=="pef_cat4",sum(n_event)]==sum(inc$event_cvd) &&
      km[exposure=="pef_traj4",sum(n_event)]==sum(land$event_cvd),
      "Spline reference and intervals, Kaplan-Meier monotonicity, events and risk tables")

path <- "results/Source_Results.json"
doc <- readLines(path,encoding="UTF-8",warn=FALSE)
check(file.size(path)<7.5*1024^2 && length(doc)==1L && validUTF8(doc) &&
      jsonlite::validate(doc) && !grepl("\\b(NaN|[-+]?Inf|Infinity)\\b",doc),
      "Compact valid UTF-8 JSON without NaN or infinity")
obj <- jsonlite::fromJSON(path)
identifier_fields <- c("pidp","id","pid","merge_id","psu_uid","hrs_person_id","seqn")
check(!grepl(paste0('"(',paste(identifier_fields,collapse="|"),')"\\s*:'),doc,ignore.case=TRUE) &&
      all(c("country_and_denominator_summary","hf_cell_counts","trajectory_support_counts",
            "hrs_hf_verification_summary","ukhls_wave10_four_way_audit","ukhls_olink_qc_summary",
            "nhanes_spirometry_quality_by_cycle","trajectory_yearly_support") %chin% stage_sections),
      "No participant identifier fields in the result bundle or its metadata")
check(setequal(names(obj),c("metadata",stage_sections)) &&
    setequal(list.files("results",pattern="[.](csv|json)$"),c("Source_Results.json",paste0(stage_sections,".csv"))) &&
    length(obj$metadata$tables)==15L && length(obj$metadata$figures)==11L &&
    identical(obj$metadata$figures,expected_figures) &&
    all(unlist(obj$metadata$figures) %in% stage_sections) && all(unlist(obj$metadata$tables) %in% stage_sections),
    "Exactly one results JSON, 15 numbered tables and all 11 figure mappings")
for(s in stage_sections) {
  tab <- obj[[s]]
  csv <- read_result(s)
  stopifnot(nrow(csv)>0L,nrow(tab)==nrow(csv),setequal(names(tab),names(csv)),
            !any(tolower(names(csv)) %chin% identifier_fields))
  for(nm in names(csv)) {
    val <- tab[[nm]]
    other <- csv[[nm]]
    if(is.numeric(other)) {
      if(any(is.infinite(val)|is.nan(val)) || !same(as.numeric(val),as.numeric(other)))
        stop("Numeric mismatch ",s," ",nm)
    } else if(!identical(ifelse(is.na(val),"",as.character(val)),ifelse(is.na(other),"",as.character(other))))
      stop("Field mismatch ",s," ",nm)
  }
}
check(TRUE,"All aggregate sections agree field-by-field with CSVs and contain no participant identifiers")
check(same(pre,input_manifest()),"Read-only input hashes verified again at audit completion")
paths <- sort(c(list.files("data_clean",full.names=TRUE,pattern="[.]csv$"),
                list.files("results",full.names=TRUE,pattern="[.](csv|json)$")))
manifest <- data.table(file=paths,bytes=file.size(paths),md5=unname(tools::md5sum(paths)))
check(!anyNA(manifest$md5) && nrow(manifest)==length(stage_sections)+9L,"Complete deterministic MD5 manifest")
fwrite(manifest,file.path(out,"output_manifest.csv"))
writeLines(c(paste("PASS",passed),sprintf("DATA LIMIT  %d of %d CHARLS main IDs not in supplement. All lack W1 age and W1-3 PEF.",
           nrow(outside),nrow(cr))),file.path(out,"audit_checks.txt"))
message("Stage 2 audit passed.")
