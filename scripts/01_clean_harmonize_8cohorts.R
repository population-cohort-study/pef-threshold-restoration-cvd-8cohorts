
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

# ---- Import longitudinal ----
# Fixed W1 (CHARLS) and W2 (ELSA). Staggered entry for HRS and SHARE.
# All returns are wave-level records. Preserve pre-index history for exclusions.
import_longitudinal <- function(co) {
  raw <- fread(file.path("data_raw", co, "extract.csv"), colClasses=list(character=1L))
  setnames(raw, tolower(names(raw)))
  stopifnot(!anyDuplicated(raw[[1]]))
  n <- nrow(raw)
  blank <- rep(NA_real_, n)
  charls <- co=="CHARLS"; hrs <- co=="HRS"; elsa <- co=="ELSA"; share <- co=="SHARE"
  if (hrs) {
    sup <- fread("data_raw/HRS_supp/extract.csv",colClasses=c(hrs_person_id="character"))
    setnames(sup,tolower(names(sup)))
    for (a in list(raw,sup)) {
      a[,hrs_person_id:=sub("[.]0+$","",trimws(hrs_person_id))]
      stopifnot(!anyNA(a$hrs_person_id),all(nzchar(a$hrs_person_id)),!anyDuplicated(a$hrs_person_id))
    }
    ids <- raw$hrs_person_id
    linked <- ids %chin% sup$hrs_person_id
    puffs <- paste0("r",8:14,"puff")
    unmatched_pef <- raw[!linked,sum(Reduce("|",lapply(.SD,function(p) !is.na(bound(p,40,1100))))),
                         .SDcols=puffs]
    stopifnot(n==45169L,nrow(sup)==45165L,sum(!linked)==4L,unmatched_pef==0L,
              all(sup$hrs_person_id %chin% ids))
    raw <- merge(raw,sup,by="hrs_person_id",all.x=TRUE,sort=FALSE)
    stopifnot(nrow(raw)==n,identical(ids,raw$hrs_person_id))
    fwrite(data.table(main=n,supplement=nrow(sup),matched=sum(linked),unmatched=sum(!linked),
      unmatched_with_valid_pef=unmatched_pef,order_preserved=identical(ids,raw$hrs_person_id)),
      "internal_audit/hrs_supp_linkage.csv")
  }
  if (charls) {
    sup <- fread("data_raw/CHARLS_supp/extract.csv",colClasses=list(character=1L))
    setnames(sup,tolower(names(sup)))
    for (a in list(raw,sup)) {
      a[,merge_id:=sub("[.]0+$","",trimws(merge_id))]
      stopifnot(!anyNA(a$merge_id),all(nzchar(a$merge_id)),!anyDuplicated(a$merge_id))
    }
    linked <- raw$merge_id %chin% sup$merge_id
    eligible_fields <- grep("^r[1-4](agey|puff|lunge)$",names(raw),value=TRUE)
    # The main extract includes 376 extra IDs with no W1 age, PEF or lung assessments.
    stopifnot(all(sup$merge_id %chin% raw$merge_id),all(is.na(raw[!linked,..eligible_fields])))
    fwrite(data.table(main=n,supplement=nrow(sup),matched=sum(linked),unmatched=sum(!linked),
                      full_match_pct=mean(linked)*100,unmatched_with_assessments=0L),
           "internal_audit/charls_linkage.csv")
    raw <- merge(raw,sup,by="merge_id",all.x=TRUE,sort=FALSE)
    stopifnot(nrow(raw)==n)
  }
  if (elsa || charls) {
    src <- if (elsa) "ELSA_supp" else "CHARLS_supp2"
    late <- fread(file.path("data_raw",src,"extract.csv"),colClasses=list(character=1L))
    setnames(late,tolower(names(late)))
    if (charls) setnames(late,"iyear","iyear_w5_2020")
    for (d in list(raw,late)) {
      d[,merge_id:=sub("[.]0+$","",trimws(merge_id))]
      stopifnot(!anyNA(d$merge_id),all(nzchar(d$merge_id)),!anyDuplicated(d$merge_id))
    }
    linked <- late$merge_id %chin% raw$merge_id
    if (elsa) stopifnot(all(linked))
    fwrite(data.table(main=n,supplement=nrow(late),matched=sum(linked),
                      supplement_only=sum(!linked),main_only=n-sum(linked)),
           file.path("internal_audit",paste0(tolower(co),"_late_linkage.csv")))
    raw <- merge(raw,late,by="merge_id",all.x=TRUE,sort=FALSE)
    stopifnot(nrow(raw)==n)
  }
  v <- function(name) {
    a <- raw[[name]]
    if (is.null(a)) return(blank)
    replace(as.numeric(a), a<0, NA_real_)
  }
  rn <- function(w,s) paste0("r",w,s)
  r <- function(w,s) v(rn(w,s))
  positive_year <- function(name) {
    year <- v(name)
    replace(year,year<=0,NA_real_)
  }
  # In Wave 11, the merged diagnosis supersedes the unedited response.
  # A confirmed prior diagnosis suffices even when a new report is unclassifiable.
  if (elsa) {
    valid <- raw[,hediiam9 %in% c(-1,0) & hediiam10 %in% c(-1,0)]
    elsa_condition <- function(code,k) {
      previous <- raw[[paste0("hediac",code)]]
      reported <- raw[[paste0("hediia",k)]]
      merged <- raw[[paste0("hediiam",if(k==95) 9 else k)]]
      new <- valid & ((merged %in% -1 & reported %in% 1) | (k!=95 & merged %in% 1))
      fcase(previous %in% 1 | new,1,
            valid & previous %in% c(-1,2) & reported %in% 0:1,0,default=NA_real_)
    }
  }
  # Prior observed values only for intermittent HRS covariates.
  history <- function(w,s) {
    waves <- rev(8:w)
    fcoalesce(lapply(waves,function(j) r(j,s)))
  }
  puff <- function(w) {
    x <- bound(r(w,"puff"),40,1100)
    if (elsa) {
      if (w %in% c(2,4)) x <- fcoalesce(x,bound(v(if(w==2) "htpf" else "htpf_w4"),40,1100))
      if (w %in% c(6,11)) x <- bound(v(if(w==6) "htpef" else "htpef_w11")*60,40,1100)
    }
    if (share) x[!(v(paste0("inw",w)) %in% 1)] <- NA_real_
    x
  }
  waves <- switch(co,CHARLS=1:8,ELSA=2:11,HRS=8:16,SHARE=c(2L,4:9))
  index <- rep(switch(co,CHARLS=1L,ELSA=2L,NA_integer_),n)
  if (hrs || share) {
    for (j in if (hrs) 8:14 else c(2L,4L)) {
      index[is.na(index) & !is.na(puff(j))] <- j
    }
  }
  edu <- if (hrs) c(2L,1L,1L,1L,0L)[match(v("raeduc"),1:5)] else
    3L-match(v("raeducl"),1:3)
  sex <- 2L-match(v(if(hrs) "rasex" else "ragender"),1:2)
  death <- v("radyear")
  if (charls) {
    # Missing year for some documented interval deaths. Use reporting wave year.
    for(j in 2:4) death[is.na(death) & r(j,"iwstat") %in% 5] <- c(2011,2013,2015,2018)[j]
  }
  z <- rbindlist(lapply(waves,function(w) {
    g <- function(s) r(w,s)
    yr <- g(if (hrs) "iwendy" else "iwy")
    age <- g(if (hrs) "agey_e" else "agey")
    h <- g(if (share) "height" else "mheight")
    h <- bound(ifelse(h<3,h*100,h),115,220)
    ratio <- blank
    prior <- function(s) if (hrs) history(w,s) else g(s)
    now <- g("smoken"); ever <- prior("smokev")
    sm <- fcase(now==1,2L,ever==0,0L,now==0 & ever==1,1L,default=NA_integer_)
    act <- function(type) {
      val <- g(paste0(type,switch(co,CHARLS="act_c",ELSA="actx_e","actx")))
      if (charls) val==1 else val<=3
    }
    pa <- as.integer(!(act("vg") | act("md")))
    hf <- g("conhrtfe")
    heart <- g("hearte"); stroke <- g("stroke")
    heart[hf %in% 1] <- 1
    if (elsa && w==11L) {
      hf <- elsa_condition("hf",4)
      heart <- as.numeric(Reduce("|",list(elsa_condition("an",2),elsa_condition("mi",3),
        hf,elsa_condition("hm",5),elsa_condition("ah",6),elsa_condition("oh",95))))
      stroke <- elsa_condition("st",7)
      stopifnot(identical(as.numeric(heart==1 | stroke==1),v("cvd_w11")))
    }
    if (charls && w>=5L) {
      yr_tag <- 2015L+w
      component <- function(k) {
        items <- if (w==5L) paste0(c("da003_","da002_"),k) else
          paste0(c("da011_","da012_"),k,"_w6_",yr_tag)
        diagnosed <- raw[[items[1]]]
        compared <- raw[[items[2]]] %in% 1:3
        fcase(diagnosed %in% 1 | compared,1,diagnosed %in% 2 & !compared,0,default=NA_real_)
      }
      heart <- component(7)
      stroke <- component(8)
      expected <- if(w==5L) v("cvd_w5") else v(paste0("cvd_w6_",yr_tag))
      stopifnot(identical(as.numeric(heart==1 | stroke==1),expected))
    }
    cvd <- as.numeric(heart==1 | stroke==1)
    if (elsa || charls) {
      nm <- if(charls && w>5) paste0("cvd_w6_",2015+w) else paste0("cvd_w",w)
      preset <- v(nm)
      cvd <- fcoalesce(cvd,preset)
      cvd[preset %in% 1] <- 1
    }
    crp <- cys <- blank
    if (charls) {
      if(w==1) {crp <- v("newcrp"); cys <- v("cystatinc")}
      if(w==3) {crp <- v("bl_crp"); cys <- v("bl_cysc")}
      if(w==5L) yr <- positive_year("iyear_w5_2020")
      if(w>=5L) yr[is.na(yr) & !is.na(cvd)] <- yr_tag
    }
    if (hrs) {
      if (w<=13) crp <- v(paste0(letters[3+w],"xcrp_adj"))
      if (w==13) cys <- v("pcysc")
    }
    if (share && w==6) {crp <- v("crp_x4"); cys <- v("cyc_raw")}
    if (elsa) {
      if(w %in% c(2,4,6,11)) {
        suffix <- if(w==2) "" else paste0("_w",w)
        a <- v(paste0("htfev",suffix)); b <- v(paste0("htfvc",suffix))
        ratio <- a/b
        crp <- v(paste0("hscrp",suffix))
      }
      if(w==11) {
        yr <- fcoalesce(positive_year("iintdaty"),positive_year("intdaty"))
        yr[is.na(yr) & (!is.na(cvd) | !is.na(puff(w)))] <- 2023
        age <- r(2,"agey")+(yr-r(2,"iwy"))
        for (j in c(8,6,4,2)) {
          hj <- r(j,"mheight")
          h <- fcoalesce(h,bound(ifelse(hj<3,hj*100,hj),115,220))
        }
      }
      unknown <- g("iwstat") %in% 9
      cvd[unknown] <- heart[unknown] <- hf[unknown] <- stroke[unknown] <- NA_real_
    }
    chronic <- g("lunge")
    asthma <- if(charls) g("asthmae") else blank
    respiratory <- if(charls) fcase(chronic==1 | asthma==1,1,
      chronic==0 & (w>4L | asthma==0),0,default=NA_real_) else chronic
    dt <- data.table(id=raw[[1]], cohort=co, wave=w, w0=index, year=yr, age=age, sex_num=sex,
       pef_lmin=puff(w), height_cm=h, bmi=g(if(share) "bmi" else "mbmi"),
       fev1_fvc=ratio, smoke=sm, educ=edu, pa=pa, htn_num=prior("hibpe"),
       dm_num=prior("diabe"), sbp=g(if(hrs) "systo1" else "systo"),
       log_crp=log(replace(crp,crp<=0,NA_real_)), cysc=cys,
       lung=respiratory,lung_chronic_only=if(charls) chronic else blank,asthma=asthma,
       cvd=cvd, heart=heart, stroke=stroke, hf=hf,
       death_year=death, iwstat=g("iwstat"),
       year_w6_recorded=if(charls && w>=6L) positive_year("iyear_w6_2023") else blank)
    if (hrs) {
      # Preserve original responses, including skips, uncertainty and nonstandard negative codes.
      item <- function(s) as.numeric(raw[[paste0(letters[3L+w],s)]])
      dt[,':='(c048=item("c048"),c263=if(w>=10L) item("c263") else blank,
                kc048=raw$kc048,hearte=g("hearte"))]
    }
    dt[!is.na(w0)]
  }))
  setorder(z,id,wave)
  z[,height_cm_nola:=if(hrs) nafill(height_cm,"locf") else height_cm,by=id]
  if (hrs) z[,height_cm:=nafill(nafill(height_cm,"locf"),"nocb"),by=id]
  # An earlier positive disease history disqualifies an otherwise negative entry.
  if (hrs || share) {
    z[wave==w0 & id %chin% z[wave<w0 & lung==1,id],lung:=1]
    z[wave==w0 & id %chin% z[wave<w0 & cvd==1,id],cvd:=1]
  }
  z[wave>=w0]
}



# ---- Import ukhls ----
# UKHLS SN 7251 nurse measures linked by public pidp to SN 6614 interviews.
# Requires data.table. All missingness and routing checks below use this export.
import_ukhls <- function() {
  raw <- file.path("data_raw", "UKHLS")
  audit <- "internal_audit"
  dir.create(audit, showWarnings = FALSE, recursive = TRUE)
  dict <- jsonlite::fromJSON(file.path(raw, "dictionary.json"))
  recodes <- readLines(file.path(raw, "read_data.R"), encoding = "UTF-8", warn = FALSE)
  pef_label <- dict$label[dict$name == "htpef"]
  stopifnot(length(pef_label) == 1L, grepl("l/sec", tolower(pef_label), fixed = TRUE),
            any(grepl("htpef", recodes) & grepl("c(-9,-8,-2,-1)", recodes, fixed = TRUE)),
            grepl("cm", dict$label[dict$name == "htval"], fixed = TRUE),
            grepl("ratio", dict$label[dict$name == "htfevfvc"], fixed = TRUE))

  # Select by study, file family and letter, since extraction numbers vary by export.
  dirs <- file.path("data_raw", c("UKHLS", "UKHLS_supp", "UKHLS_supp2", "UKHLS_supp3", "UKHLS_supp4"))
  interview_years <- vector("list", 16L)
  read_sn <- function(suffix, fields, source_no = 1L) {
    f <- list.files(dirs[source_no], pattern = paste0("^SN[0-9]+_[0-9]+_", suffix, "[.]csv$"),
                    full.names = TRUE)
    stopifnot(length(f) == 1L)
    z <- fread(f, select = c("pidp", fields), colClasses = c(pidp = "character"))
    z[, pidp := sub("[.]0+$", "", trimws(pidp))]
    stopifnot(!anyNA(z$pidp), all(grepl("^[0-9]+$", z$pidp)), !anyDuplicated(z$pidp))
    z
  }
  read_wave <- function(w) {
    prefix <- paste0(letters[w], "_")
    suffix <- paste0(prefix, "indresp")
    sources <- if(w == 1L) 1:2 else if(w <= 9L) 1:3 else if(w == 10L) 2:5 else 2:3
    parts <- lapply(sources, function(k) {
      f <- list.files(dirs[k], pattern=paste0("_",suffix,"[.]csv$"),full.names=TRUE)
      stopifnot(length(f)==1L)
      fields <- grep(paste0("^",prefix,"(hcond|intdaty_dv|hiqual_dv|sm|evrsmo|sport|wlk10m)"),
                     names(fread(f,nrows=0)),value=TRUE)
      read_sn(suffix, fields, k)
    })
    stopifnot(all(vapply(parts, function(z) setequal(parts[[1]]$pidp, z$pidp), logical(1))))
    d <- Reduce(function(y,z) merge(y,z,by="pidp",sort=FALSE), parts)
    yr <- paste0(prefix,"intdaty_dv")
    # W1 has no interview year in either supplied file. Keep its denominator.
    stopifnot(w == 1L || yr %in% names(d))
    interview_years[[w]] <<- if(yr %in% names(d))
      d[,.(wave=w,n=.N,year_field_available=TRUE),by=.(intdaty_dv=get(yr))] else
      data.table(intdaty_dv=NA_integer_,wave=w,n=nrow(d),year_field_available=FALSE)
    d
  }
  positive <- function(x) fifelse(x > 0, as.numeric(x), NA_real_)
  any_yes <- function(...) as.integer(Reduce("|", list(...)))
  # A positive always dominates. A negative requires affirmative evidence.
  flag <- function(yes,no) fcase(yes,1L,no,0L,default=NA_integer_)
  any_one <- function(d, cols) Reduce("|",lapply(d[,..cols], function(v) v %in% 1L))
  all_zero <- function(d, cols) Reduce("&",lapply(d[,..cols], function(v) v %in% 0L))
  x <- read_sn("xindresp_ns", c("wave","htpef","htfev","htfevfvc","htval","bmival",
                       "omsysval","confage","nsex"))
  stopifnot(all(x$wave %in% 2:3))
  setnames(x, "wave", "w0")
  volumes <- read_sn("xindresp_ns",c("wave","htfvc","htfvc_sc"),5L)
  stopifnot(setequal(x$pidp,volumes$pidp),all(x$w0==volumes$wave[match(x$pidp,volumes$pidp)]))
  x[volumes,on="pidp",`:=`(htfvc=i.htfvc,htfvc_sc=i.htfvc_sc)]
  ratio_check <- x[, {
    recomputed <- positive(htfev)/fcoalesce(positive(htfvc),positive(htfvc_sc))
    paired <- !is.na(recomputed) & !is.na(positive(htfevfvc))
    err <- abs(htfevfvc[paired]-recomputed[paired])
    .(n_linked=.N,n_compared=sum(paired),n_fallback_sc=sum(paired & is.na(positive(htfvc))),
      max_abs_difference=max(err),n_discordant=sum(err>1e-7))
  }]
  fwrite(ratio_check,file.path(audit,"ukhls_spirometry_ratio_check.csv"))
  stopifnot(ratio_check$n_compared>0L,ratio_check$n_discordant==0L)
  school <- read_sn("xindresp_ns",c("wave","hiqual_dv"),2L)
  stopifnot(setequal(x$pidp,school$pidp), all(x$w0 == school$wave[match(x$pidp,school$pidp)]))
  school[,wave:=NULL]
  nurse <- read_sn("b_indresp_ns",c("b_smever","b_smnow"))
  setnames(nurse,c("b_smever","b_smnow"),c("n_smever","n_smnow"))
  labs <- c("hscrp", "chol", "hdl", "hba1c")
  proteins <- c("cst3", "icam1", "vcam1", "eng", "ltbp2", "ccl5", "ccl14", "f11",
                "sell", "pltp", "nep", "gdf_8", "msr1", "siglec1", "proc")
  blood <- read_sn("xlabblood_ns", c("wave", labs))
  olink <- read_sn("xproteo_ns", c("wave", proteins))
  for (d in list(blood, olink)) {
    m <- match(d$pidp, x$pidp)
    stopifnot(all(is.na(m) | x$w0[m] == d$wave))
  }
  n_unlinked <- c(sum(!blood$pidp %in% x$pidp), sum(!olink$pidp %in% x$pidp))
  blood[, (labs) := lapply(.SD, positive), .SDcols = labs]
  blood[, wave := NULL]

  olink_sentinels <- c(-43,-42,-41,-34,-33,-32,-31,-22,-21,-9,-8,-2,-1)
  clean_npx <- function(v) fifelse(v %in% olink_sentinels, NA_real_, as.numeric(v))
  stopifnot(nrow(olink)==6180L,length(proteins)==15L)
  protein_qc <- rbindlist(lapply(proteins, function(nm) {
    v <- olink[[nm]]
    valid <- clean_npx(v)
    stopifnot(identical(valid,fifelse(v < -5 | v %in% c(-2,-1),NA_real_,as.numeric(v))),
              all(v[which(v<0)] == -34),min(valid,na.rm=TRUE)>=0.04)
    data.table(protein = nm, n_rows = length(v), n_failed_minus34 = sum(v == -34, na.rm = TRUE),
               n_negative_retained = sum(valid < 0, na.rm = TRUE), n_valid = sum(!is.na(valid)),
               n_assay_failed_minus33=sum(v %in% -33), n_below_lod_code_minus31=sum(v %in% -31),
               n_other_sentinel=sum(v %in% setdiff(olink_sentinels,c(-34,-33,-31))),
               median_npx=median(valid,na.rm=TRUE),
               min_npx = min(valid, na.rm = TRUE), max_npx = max(valid, na.rm = TRUE))
  }))
  fwrite(protein_qc, file.path(audit, "ukhls_proteins.csv"))
  olink[, (proteins) := lapply(.SD, clean_npx), .SDcols = proteins]
  olink[, wave := NULL]

  a <- read_wave(1L)
  b <- read_wave(2L)
  c3 <- read_wave(3L)
  e <- read_wave(5L)
  for (d in list(school,nurse,blood,olink,a,b,c3,e[,.(pidp,e_smever,e_smnow)])) {
    x <- merge(x, d, by = "pidp", all.x = TRUE, sort = FALSE)
  }
  history <- function(items) {
    vars <- function(p) paste0(p,items)
    yes <- any_one(x,c(vars("a_hcond"),vars("b_hcondn"))) |
       (x$w0 == 3L & any_one(x,c(vars("c_hcond"),vars("c_hcondn"))))
    no <- all_zero(x,vars("a_hcond")) | (x$w0 == 3L & all_zero(x,vars("c_hcond")))
    flag(yes,no)
  }
  education <- function(v) fcase(v %in% 1:2,0L,v %in% 3:4,1L,v %in% c(5,9),2L)
  smoking <- function(ever,now) fcase(ever==2,0L,ever==1 & now==2,1L,ever==1 & now==1,2L)
  x[, `:=`(year=positive(fifelse(w0==2L,b_intdaty_dv,c_intdaty_dv)),
           lung=history(c(1,8,11)),heart=history(3:6),stroke=history(7),hf=history(3),
           htn_num=history(16),dm_num=history(14),
           educ=fifelse(w0==2L,
                  fcoalesce(education(b_hiqual_dv),education(hiqual_dv),education(a_hiqual_dv)),
                  fcoalesce(education(c_hiqual_dv),education(hiqual_dv),education(b_hiqual_dv),
                            education(a_hiqual_dv))),
           smoke=fcoalesce(smoking(b_smever,b_smnow),smoking(n_smever,n_smnow)))]
  x[, smoke_nola:=smoke]
  x[w0==3L & is.na(smoke_nola) & c_evrsmo==2, smoke_nola:=0L]
  # Wave 5 contributes only a never-smoking report if W2/W3 smoking was missing.
  x[w0==3L & is.na(smoke) & (c_evrsmo==2 | e_smever==2), smoke:=0L]
  activity <- c("b_sportsfreq","b_sportact","b_sports3freq","b_wlk10m")
  x[, (activity):=lapply(.SD,function(v) replace(v,v<0,NA)),.SDcols=activity]
  x[,pa:=fcase(b_sportsfreq %in% 1:2 | b_sportact>=3 |
                 (b_sports3freq %in% 1:2 & b_wlk10m==1),0L,
               b_sportsfreq %in% 3:7 | b_sportact %in% 0:2 | b_wlk10m %in% 2:3,1L)]
  x[, cvd := any_yes(heart, stroke)]
  x[, `:=`(age = positive(confage), sex_num = fcase(nsex == 1L, 1L, nsex == 2L, 0L),
           pef_lmin = 60 * positive(htpef), height_cm = positive(htval), bmi = positive(bmival),
           fev1_fvc = positive(htfevfvc) / fifelse(htfevfvc > 1.5, 100, 1),
           sbp = positive(omsysval), log_crp = log(hscrp), cysc = NA_real_)]
  x[!between(pef_lmin, 40, 1100), pef_lmin := NA_real_]
  x[!between(height_cm, 115, 220), height_cm := NA_real_]
  x[!between(bmi, 12, 70), bmi := NA_real_]
  x[!between(fev1_fvc, 0, 1), fev1_fvc := NA_real_]
  fields <- c("pidp", "w0", "year", "age", "sex_num", "pef_lmin", "height_cm", "bmi",
              "fev1_fvc", "smoke", "smoke_nola", "educ", "pa", "htn_num", "dm_num", "sbp", "log_crp",
              "cysc", "lung", "cvd", "heart", "stroke", "hf", labs, proteins)
  baseline <- x[, ..fields]
  baseline[, wave := w0]
  follow <- lapply(3:16, function(w) {
    prefix <- paste0(letters[w], "_")
    d <- if(w==3L) copy(c3) else if(w==5L) copy(e) else read_wave(w)
    setnames(d,sub(paste0("^",prefix),"",names(d)))
    d <- merge(x[w0<w,.(pidp,w0,index_year=year)],d,by="pidp",sort=FALSE)
    stems <- if(w<=9L) "hcondn" else if(w==10L)
      c("hcondncode","hcondever","hcondcode","hcond") else c("hcondnew","hcondcode")
    endpoint <- function(items, routes=stems) {
      none <- any_one(d,paste0(routes,96))
      groups <- lapply(routes, function(p) paste0(p,items))
      flag(any_one(d,unlist(groups)),none | Reduce("|",lapply(groups,function(v) all_zero(d,v))))
    }
    d[, `:=`(heart=endpoint(3:6),hf=endpoint(3),stroke=endpoint(7),year=positive(intdaty_dv))]
    d[, cvd := any_yes(heart,stroke)]
    d[year == index_year,year:=year+0.5]
    if(w==10L) {
      old <- c("hcondcode","hcond")
      continuing <- c("hcondncode","hcondever")
      d[, cvd_unrouted := any_yes(endpoint(3:6,old),endpoint(7,old))]
      d[, cvd_continuing := any_yes(endpoint(3:6,continuing),endpoint(7,continuing))]
      d[, w10_acute_pos := hcondnheart %in% 1L | hcondnstroke %in% 1L]
      d[, `:=`(w10_acute_neg=!w10_acute_pos & (hcondnheart %in% 2L | hcondnstroke %in% 2L),
               w10_new_entrant_pos=cvd_unrouted %in% 1L,
               w10_other_heart=any_one(d,paste0("hcondever",3:5)) &
                 hcondnheart %in% -8L & hcondnstroke %in% -8L)]
      stopifnot(d[w10_acute_pos & !cvd %in% 1L,.N]==0L)
    } else d[,cvd_unrouted:=cvd]
    keep <- c("pidp","w0","wave","year","cvd","heart","hf","stroke","cvd_unrouted",
              if(w==10L) c("cvd_continuing","w10_acute_pos","w10_acute_neg",
                           "w10_new_entrant_pos","w10_other_heart"))
    d[,wave:=w]
    d[!is.na(year),..keep]
  })
  years <- rbindlist(interview_years,use.names=TRUE)[order(wave,intdaty_dv)]
  setcolorder(years,c("wave","intdaty_dv"))
  stopifnot(identical(unique(years$wave),1:16),all(2024:2026 %in% years[wave==16L,intdaty_dv]))
  fwrite(years,file.path(audit,"ukhls_interview_years_by_wave.csv"))
  out <- rbindlist(c(list(baseline), follow), use.names = TRUE, fill = TRUE)
  setnames(out, "pidp", "id")
  out[, cohort := "UKHLS"]
  setorder(out, id, wave)
  stopifnot(!anyDuplicated(out, by = c("id", "wave")),
            all(out$wave >= out$w0),
            out[wave == w0, .N] == nrow(x))
  # Record distributions before any analytic exclusions. No participant IDs.
  routing <- function(d) {
    h <- paste0("c_hcond",3:7)
    n <- paste0("c_hcondn",3:7)
    data.table(total=nrow(d),history_assessed=sum(any_one(d,h)|all_zero(d,h)),
               history_positive=sum(any_one(d,h)),
               new_assessed=sum(any_one(d,n)|all_zero(d,n)|d$c_hcondn96 %in% 1),
               new_positive=sum(any_one(d,n)),
               both_assessed=sum(d$c_hcond3 %in% 0:1 & d$c_hcondn3 %in% 0:1))
  }
  route <- rbindlist(list(routing(c3), routing(x[w0 == 2]), routing(x[w0 == 3])))
  route[, sample := c("Wave 3 interview file", "Wave 2 nurse", "Wave 3 nurse")]
  fwrite(route, file.path(audit, "ukhls_wave3_routing.csv"))
  fwrite(out[, .(n = .N, assessed = sum(!is.na(cvd)), positives = sum(cvd == 1, na.rm = TRUE),
                 new_hf = sum(wave > w0 & hf == 1, na.rm = TRUE)), by = .(w0, wave)][order(w0, wave)],
         file.path(audit, "ukhls_endpoints.csv"))
  writeLines(c(
    paste("dictionary.json htpef label", pef_label),
    "read_data.R sets -9, -8, -2, -1 to missing. Keep positive htpef times 60 for L/min.",
    sprintf("Positive htpef median %.3f L/sec. Mean after conversion and bounds %.3f L/min.",
            median(x$htpef[x$htpef > 0], na.rm = TRUE), mean(x$pef_lmin, na.rm = TRUE)),
    "Link by unique pidp. Wave A or A/C history plus B or B/C incident positives through the nurse visit.",
    sprintf("Unmatched records excluded from nurse sample: %d blood, %d proteomic.",
            n_unlinked[1], n_unlinked[2]),
    "Same-year later interviews use a half-year interval. Unknown histories do not qualify as disease-free.",
    "Prospective items 3/4/5/6/7 include angina. W3-9 hcondn, W10 hcondncode/hcondever and hcondcode/hcond, W11-16 hcondnew/hcondcode.",
    "Any positive overrides item 96. Otherwise item 96 or an all-zero component set documents a negative.",
    "Smoking uses B interview then nurse, with never only from C/E for remaining W3 gaps. Activity uses B.",
    "Education uses B/nurse/A at W2 and C/nurse/B/A at W3. Respiratory history covers items 1, 8 and 11.",
    "Preserve SBP and HbA1c (mmol/mol) as measured. log_crp uses positive hsCRP in mg/L.",
    "Cystatin C concentration unavailable. Olink CST3 relative NPX is kept separately.",
    "See ukhls_proteins.csv and ukhls_wave3_routing.csv for sentinel counts and interview routes."
  ), file.path(audit, "ukhls_decisions.txt"))
  out[]
}



# ---- Import surveys ----
nhanes_quality <- function(d) {
  # Count failed tests without volumes separately, before restricting volume-based grades.
  summarize <- function(z) {
    a <- z$fev1_grade
    b <- z$fvc_grade
    pos <- z$positive_volumes
    ab <- a %chin% c("A","B") & b %chin% c("A","B")
    ac <- a %chin% c("A","B","C") & b %chin% c("A","B","C")
    fail <- a %in% "F" | b %in% "F"
    poor <- (a %in% "D" | b %in% "D") & !fail
    list(n_total_with_pef=sum(z$pef_recorded),n_valid_pef=sum(!is.na(z$pef_lmin)),
         n_positive_fev1_fvc=sum(pos),
         both_AB=sum(pos & ab),both_AC=sum(pos & ac),any_C_within_AC=sum(pos & ac & !ab),
         any_D_no_F=sum(pos & poor),any_F_with_positive_volumes=sum(pos & fail),
         any_F_missing_volumes=sum(!pos & fail),missing_or_other_grade=sum(pos & !ac & !poor & !fail))
  }
  by_cycle <- function(z,scope_name) {
    out <- rbind(z[,summarize(.SD),by=NHANES__CYCLE][order(NHANES__CYCLE)],
                 as.data.table(c(list(NHANES__CYCLE="Total"),summarize(z))))
    out[,scope:=scope_name]
    setcolorder(out,c("scope","NHANES__CYCLE"))
    out
  }
  eligible <- d[age>=40 & lung==0 & !is.na(pef_lmin) & !is.na(height_cm) & !is.na(cvd)]
  qual <- rbind(by_cycle(d,"all_positive_volumes"),by_cycle(eligible,"eligible_age40_lungfree_valid_pef"))
  stopifnot(nrow(qual)==8L,qual[,all(n_positive_fev1_fvc==both_AC+any_D_no_F+
       any_F_with_positive_volumes+missing_or_other_grade)],qual[,all(both_AB+any_C_within_AC==both_AC)])
  write_result(qual,"nhanes_spirometry_quality_by_cycle")
}

# Baseline data from the two examination surveys and LASI. Numeric flags are
# 0/1/NA. With multiple items, a positive item establishes disease, but all
# components must be observed negative to establish disease-free status.
import_surveys <- function() {
  yes12 <- function(x) fcase(x == 1, 1L, x == 2, 0L, default = NA_integer_)
  yes01 <- function(x) fcase(x == 1, 1L, x == 0, 0L, default = NA_integer_)
  any_yes <- function(...) as.integer(Reduce(`|`, list(...)))
  as_male <- function(x) yes12(x)
  clean_id <- function(x) sub("[.]0+$", "", trimws(as.character(x)))
  # Numeric codes 8 (out of universe) and 9 (unknown) are not diagnoses.
  # No adult in these extracts has 8 on the diagnosis questions.
  kd <- jsonlite::fromJSON("data_raw/KNHANES/column_dictionary.json")
  kd_fields <- c("DJ4_dg", "HE_PFTdr", "DI1_dg", "DE1_dg",
                 "DI3_dg", "DI5_dg", "DI6_dg", "BS3_1")
  stopifnot(all(kd_fields %in% kd$output_column),
            any(grepl("COPD", kd$label_zh[kd$output_column %in% "HE_PFTdr"],
                      fixed = TRUE, useBytes = TRUE)))
  k <- fread("data_raw/KNHANES/extract.csv", colClasses = list(character = c("ID", "psu")))
  n <- fread("data_raw/NHANES/extract.csv", colClasses = list(character = "SEQN"))
  keys <- c("SEQN","NHANES__CYCLE")
  q <- fread("data_raw/NHANES_supp/extract.csv",select=c(keys,"SPXNQFVC"),
             colClasses=list(character="SEQN"))
  exam <- fread("data_raw/NHANES_supp2/extract.csv",select=c(keys,"PERMTH_EXM"),
                colClasses=list(character="SEQN"))
  for (a in list(n,q,exam)) {
    stopifnot(nrow(a)==30442L,!anyNA(a[,..keys]),!anyDuplicated(a,by=keys))
  }
  n <- merge(n,q,by=keys,sort=FALSE)
  n <- merge(n,exam,by=keys,sort=FALSE)
  stopifnot(nrow(n)==30442L)
  grade <- function(x) {
    x <- trimws(as.character(x))
    fifelse(x %in% c("A","B","C","D","F"),x,NA_character_)
  }
  l <- fread("data_raw/LASI/extract.csv", colClasses = list(character = "merge_id"))
  stopifnot(setequal(k$year, 2014:2019), !anyDuplicated(k$ID), !anyDuplicated(l$merge_id),
            setequal(n$NHANES__CYCLE, c("2007-2008","2009-2010","2011-2012")),
            !anyDuplicated(n$SEQN), all(l$merge_scope == "person"),
            all(abs(n$analysis_weight - n$WTMEC2YR / 3) < 1e-6),
            all(!is.na(n[MORTSTAT == 1, UCOD_LEADING])),
            all(k$HE_PFTdr %in% c(0, 1, NA)), all(k$BS3_1 %in% c(1, 2, 3, 8, 9, NA)))
  for (j in setdiff(kd_fields, c("HE_PFTdr", "BS3_1"))) {
    stopifnot(all(k[[j]] %in% c(0, 1, 8, 9, NA)), !any(k$age >= 20 & k[[j]] == 8, na.rm = TRUE))
  }
  # Exact label provenance and raw counts are retained independently of the
  # study files, with no web or account dependency when rerunning this code.
  dir.create("internal_audit", showWarnings = FALSE)
  fwrite(rbindlist(lapply(kd_fields, function(j)
    k[, .(variable = j, n = .N, n_age40plus = sum(age >= 40, na.rm = TRUE)),
      by = .(year, code = get(j))])), "internal_audit/surveys_knhanes_codes.csv")
  fwrite(k[age >= 40 & !is.na(HE_pef),
           .(n = .N, missing_lung_test_weight = sum(is.na(wt_pft)),
             missing_COPD_item = sum(is.na(HE_PFTdr)),
             n_COPD = sum(HE_PFTdr == 1, na.rm = TRUE)),
           by = year], "internal_audit/surveys_knhanes_weights.csv")
  fwrite(n[, .(n = .N, n_crp = sum(!is.na(LBXCRP)), n_pef = sum(!is.na(SPXNPEF)),
                n_linked = sum(!is.na(MORTSTAT))),
           by = NHANES__CYCLE], "internal_audit/surveys_nhanes_by_cycle.csv")
  # NHANES interview cycle start year is descriptive only. Survival follow-up
  # comes exclusively from linked mortality person-months.
  us <- n[, .(
    id = clean_id(SEQN), cohort = "NHANES", year = as.integer(substr(NHANES__CYCLE, 1, 4)),
    age = RIDAGEYR, sex_num = as_male(RIAGENDR), pef_lmin = SPXNPEF * 0.06,
    height_cm = BMXHT, bmi = BMXBMI,
    NHANES__CYCLE, positive_volumes = (SPXNFEV1 > 0 & SPXNFVC > 0) %in% TRUE,
    fev1_fvc_all_grades = bound(fifelse(SPXNFEV1 > 0 & SPXNFVC > 0,
      SPXNFEV1 / SPXNFVC, NA_real_),.Machine$double.eps,1),
    fev1_grade = grade(SPXNQFV1), fvc_grade = grade(SPXNQFVC),
    smoke = fcase(SMQ020 == 2, 0L, SMQ020 == 1 & SMQ040 == 3, 1L,
                  SMQ020 == 1 & SMQ040 %in% 1:2, 2L, default = NA_integer_),
    educ = fcase(DMDEDUC2 %in% 4:5, 0L, DMDEDUC2 == 3, 1L,
                 DMDEDUC2 %in% 1:2, 2L, default = NA_integer_),
    pa = 1L - any_yes(yes12(PAQ650), yes12(PAQ665)),
    htn_num = yes12(BPQ020),
    dm_num = fcase(DIQ010 == 1, 1L, DIQ010 %in% 2:3, 0L, default = NA_integer_),
    sbp = rowMeans(cbind(BPXSY1, BPXSY2), na.rm = TRUE),
    log_crp = log(fifelse(LBXCRP > 0, 10 * LBXCRP, NA_real_)), cysc = NA_real_,
    chol_mg_dl = LBXTC, hdl_mg_dl = LBDHDD, hba1c_pct = LBXGH, creatinine_mg_dl = LBXSCR,
    lung = any_yes(yes12(MCQ010), yes12(MCQ160G), yes12(MCQ160K)),
    heart = any_yes(yes12(MCQ160B), yes12(MCQ160C), yes12(MCQ160D), yes12(MCQ160E)),
    stroke = yes12(MCQ160F), hf = yes12(MCQ160B), analysis_weight,
    SDMVSTRA, SDMVPSU = as.character(SDMVPSU), psu_uid = paste0(SDMVSTRA, "_", SDMVPSU),
    follow_years = PERMTH_EXM / 12, follow_years_int = PERMTH_INT / 12, event_all_mort = yes01(MORTSTAT),
    event_cvd_mort = fifelse(is.na(MORTSTAT), NA_integer_,
                             as.integer(MORTSTAT == 1 & UCOD_LEADING %in% c(1, 5))),
    competing_mort = fcase(MORTSTAT == 0, 0L, MORTSTAT == 1 & UCOD_LEADING %in% c(1, 5),
                           1L, MORTSTAT == 1, 2L, default = NA_integer_))]
  us[!is.finite(sbp), sbp := NA_real_]
  us[,':='(pef_recorded=!is.na(pef_lmin),pef_lmin=bound(pef_lmin,40,1100),height_cm=bound(height_cm,115,220),
            cvd=any_yes(heart,stroke))]
  nhanes_quality(us)
  us[,':='(non_obstructive_gold_all_grades=as.integer(fev1_fvc_all_grades>=0.70),
            fev1_fvc=fifelse(fev1_grade %chin% c("A","B","C") & fvc_grade %chin% c("A","B","C"),
                             fev1_fvc_all_grades,NA_real_))]
  us[,c("NHANES__CYCLE","positive_volumes","pef_recorded"):=NULL]
  # BS3_1=8 is a skip for never smokers or minors. In adults the first
  # condition applies. Missing pulmonary weights remain missing.
  kr <- k[, .(
    id = clean_id(ID), cohort = "KNHANES", year, age, sex_num = as_male(sex),
    pef_lmin = HE_pef * 60, height_cm = HE_ht, bmi = HE_BMI, fev1_fvc = HE_fev1fvc,
    smoke = fcase(age >= 19 & BS3_1 == 8, 0L, BS3_1 == 3, 1L, BS3_1 %in% 1:2, 2L,
                  default = NA_integer_),
    educ = fcase(edu == 4, 0L, edu == 3, 1L, edu %in% 1:2, 2L, default = NA_integer_),
    pa = NA_integer_, htn_num = yes01(DI1_dg), dm_num = yes01(DE1_dg), sbp = HE_sbp,
    chol_mg_dl = HE_chol, hdl_mg_dl = HE_HDL_st2, hba1c_pct = HE_HbA1c, creatinine_mg_dl = HE_crea,
    lung = any_yes(yes01(DJ4_dg), yes01(HE_PFTdr)),
    heart = any_yes(yes01(DI5_dg), yes01(DI6_dg)), stroke = yes01(DI3_dg),
    analysis_weight = wt_pft / 6, SDMVSTRA = kstrata,
    SDMVPSU = psu, psu_uid = paste0(kstrata, "_", psu))]
  # LASI frequency 1 to 3 indicates at least weekly participation. The
  # harmonized file has no individual year of interview in this extraction.
  india <- l[, .(
    id = clean_id(merge_id), cohort = "LASI", year = NA_integer_, age = r1agey,
    sex_num = as_male(ragender), pef_lmin = pef * 60, height_cm = r1mheight * 100,
    bmi = r1mbmi, fev1_fvc = fev1fvc / 100,
    smoke = fcase(r1smoken == 1, 2L, r1smokev == 0, 0L, r1smokev == 1 & r1smoken == 0,
                  1L, default = NA_integer_),
    educ = fcase(raeducl == 3, 0L, raeducl == 2, 1L, raeducl == 1, 2L,
                 default = NA_integer_),
    pa = fcase(r1vgactx %in% 1:3 | r1mdactx %in% 1:3, 0L,
               r1vgactx %in% 4:5 & r1mdactx %in% 4:5, 1L, default = NA_integer_),
    htn_num = yes01(r1hibpe), dm_num = yes01(r1diabe), sbp = r1systo,
    lung = yes01(r1lunge), heart = yes01(r1hearte), stroke = yes01(r1stroke),
    analysis_weight = r1wtresp)]
  d <- rbindlist(list(us, kr, india), use.names = TRUE, fill = TRUE)
  d[, `:=`(wave = 1L, w0 = 1L, cvd = any_yes(heart, stroke))]
  d[!is.finite(fev1_fvc) | fev1_fvc <= 0 | fev1_fvc > 1, fev1_fvc := NA_real_]
  d[!between(pef_lmin, 40, 1100), pef_lmin := NA_real_]
  d[!between(height_cm, 115, 220), height_cm := NA_real_]
  d[!between(bmi, 12, 70), bmi := NA_real_]
  stopifnot(!anyNA(d$id), all(nzchar(d$id)), !anyDuplicated(d, by = c("cohort","id")))
  d[]
}


fwrite(input_manifest(),"internal_audit/read_only_inputs.csv")
long_cohorts <- c("CHARLS","HRS","ELSA","SHARE")
long <- rbindlist(lapply(long_cohorts,import_longitudinal),use.names=TRUE,fill=TRUE)
uk <- import_ukhls()
surveys <- import_surveys()
x <- rbindlist(list(long,uk,surveys),use.names=TRUE,fill=TRUE)
rm(long,uk,surveys)
x[,id:=sub("\\.0+$","",trimws(as.character(id)))]
stopifnot(!anyDuplicated(x,by=c("cohort","id","wave")),all(nzchar(x$id)),!anyNA(x$id))
x[, ':='(pef_lmin=bound(pef_lmin,40,1100),height_cm=bound(height_cm,115,220),
         bmi=bound(bmi,12,70),fev1_fvc=bound(fev1_fvc,.Machine$double.eps,1),sbp=bound(sbp,50,300))]
x[cohort!="HRS",height_cm_nola:=height_cm]
x[,height_cm_nola:=bound(height_cm_nola,115,220)]
x[cohort!="UKHLS",smoke_nola:=smoke]
x[, ':='(sex_cat=c("0_Female","1_Male")[1+sex_num],
         smoke_cat=c("0_Never","1_Former","2_Current")[1+smoke],
         smoke_cat_nola=c("0_Never","1_Former","2_Current")[1+smoke_nola],
         educ_cat=c("0_High","1_Middle","2_Low")[1+educ],
         pa_cat=c("0_Active","1_Inactive")[1+pa],
         htn_cat=c("0_No","1_Yes")[1+htn_num],dm_cat=c("0_No","1_Yes")[1+dm_num],
         non_obstructive_gold=as.integer(fev1_fvc>=0.70))]
reference_stats <- function(m,sex_code) {
  b <- unname(coef(m))
  list(sex=c("Female","Male")[1+sex_code],n=nobs(m),intercept=b[1],b_age=b[2],b_age2=b[3],
    b_height=b[4],resid_sd=sigma(m),r_squared=summary(m)$r.squared,
    age_slope_50=b[2]+100*b[3],age_slope_85=b[2]+170*b[3])
}
ref <- x[wave==w0 & between(age,40,85) & smoke==0 & lung==0 & cvd==0 &
         complete.cases(pef_lmin,sex_num,height_cm),
         reference_stats(lm(pef_lmin ~ age + I(age^2) + height_cm),sex_num),by=.(cohort,sex_num)]
ref_nola <- x[wave==w0 & between(age,40,85) & smoke_nola==0 & lung==0 & cvd==0 &
         complete.cases(pef_lmin,sex_num,height_cm_nola),
         reference_stats(lm(pef_lmin ~ age + I(age^2) + height_cm_nola),sex_num),by=.(cohort,sex_num)]
for (z in list(ref,ref_nola)) {
  z[,':='(height_positive=b_height>0,age_negative_50_85=pmax(age_slope_50,age_slope_85)<0)]
  setorder(z,cohort,sex_num)
  stopifnot(nrow(z)==16L,all(is.finite(z$r_squared)),all(z$resid_sd>0),
            all(z$height_positive),all(z$age_negative_50_85))
}
fwrite(ref_nola,"internal_audit/pef_reference_equations_no_lookahead.csv")
print(ref)
write_result(ref,"pef_reference_equations_8cohorts")
healthy <- x[wave==w0 & between(age,40,85) & smoke==0 & lung==0 & cvd==0 &
               complete.cases(pef_lmin,sex_num,height_cm)]
eq <- function(y,ag,h) {
  fit <- lm(y~ag+I(ag^2)+h)
  b <- unname(coef(fit))
  list(n=length(y),intercept=b[1],b_age=b[2],b_age2=b[3],b_height=b[4],resid_sd=sigma(fit))
}
ext <- healthy[,eq(pef_lmin,age,height_cm),by=sex_num][order(sex_num)]
lln <- healthy[!is.na(fev1_fvc),eq(fev1_fvc,age,height_cm),by=.(cohort,sex_num)][order(cohort,sex_num)]
stopifnot(nrow(ext)==2L,nrow(lln)==10L,all(lln$resid_sd>0))
fwrite(ext,"internal_audit/external_pooled_pef_eq.csv")
fwrite(lln,"internal_audit/fev1_fvc_lln_equations.csv")
x[ext,on="sex_num",pef_pred_external:=i.intercept+i.b_age*age+i.b_age2*age^2+i.b_height*height_cm]
x[lln,on=.(cohort,sex_num),fev1_fvc_z:=(fev1_fvc-i.intercept-i.b_age*age-i.b_age2*age^2-
                                          i.b_height*height_cm)/i.resid_sd]
x[,non_obstructive_lln:=as.integer(fev1_fvc_z>= -1.645)]
rm(healthy)
x[ref,on=.(cohort,sex_num),':='(pef_pred=i.intercept+i.b_age*age+i.b_age2*age^2+i.b_height*height_cm,
                                resid_sd=i.resid_sd)]
x[pef_pred<=0,pef_pred:=NA_real_]
x[,pef_pct_pred:=bound(100*pef_lmin/pef_pred,10,220)]
x[ref_nola,on=.(cohort,sex_num),pef_pct_pred_nola:={
  pred <- i.intercept+i.b_age*age+i.b_age2*age^2+i.b_height*height_cm_nola
  bound(100*pef_lmin/pred,10,220)
}]
x[!is.na(pef_pct_pred),':='(pef_dec10=(100-pef_pct_pred)/10,pef_z=(pef_lmin-pef_pred)/resid_sd)]
pef_groups <- function(p) fcase(p>=100,"0_Preserved_100plus",p>=80,"1_Mild_80_99",
                                p>=60,"2_Moderate_60_79",p<60,"3_Reduced_lt60")
x[,':='(pef_dec1sd=-pef_z,
  pef_cat4=pef_groups(pef_pct_pred),pef_cat4_nola=pef_groups(pef_pct_pred_nola),
  pef_dec10_nola=(100-pef_pct_pred_nola)/10,
  pef_lt80=fifelse(pef_pct_pred>=80,"0_Normal_ge80","1_Impaired_lt80"))]
setorder(x,cohort,id,wave)
x[,pid:=.GRP,by=.(cohort,id)]
x[,baseline_year:=year[match(pid,pid)]]
x[,t:=year-baseline_year]
# Later interviews coincident with entry in calendar-year data are ordered
# after baseline. Use the same half-year convention as in UKHLS.
x[wave>w0 & t==0 & cohort=="HRS",':='(t=0.5,year=year+0.5)]
baseline <- x[wave==w0]
stopifnot(nrow(baseline)==uniqueN(x$pid))
flow <- baseline[,{
  valid <- age>=40 & !is.na(pef_pct_pred)
  free <- valid & lung==0
  .(n_index=.N,age40=sum(age>=40,na.rm=TRUE),valid_exposure=sum(valid,na.rm=TRUE),
    lung_free=sum(free,na.rm=TRUE),also_cvd_free=sum(free & cvd==0,na.rm=TRUE),
    also_cvd_free_core_cc=sum(free & cvd==0 & complete.cases(.SD),na.rm=TRUE))
},by=cohort,.SDcols=unique(c("age","pef_pct_pred","lung","cvd",core))]
# Store supplementary younger baseline participants internally (ignored RDS).
saveRDS(baseline[cohort %chin% c("NHANES","KNHANES","UKHLS") & age>=20 & age<40 &
                   lung==0 & !is.na(pef_pct_pred)],"internal_audit/supplement_20_39.rds")
baseline[,lung_lunge_only:=lung_chronic_only]
alt <- baseline[cohort=="CHARLS" & age>=40 & lung_chronic_only==0 & !is.na(pef_pct_pred) &
                  !(lung %in% 0) & cvd==0 & !is.na(year)]
base <- baseline[age>=40 & lung==0 & !is.na(pef_pct_pred)]
base[,prevalent_cvd:=cvd]
main <- c("id","cohort","w0","baseline_year","age","sex_num","sex_cat","height_cm","bmi",
          "smoke_cat","educ_cat","pa_cat","htn_num","htn_cat","dm_num","dm_cat","sbp",
          "log_crp","cysc","pef_lmin","pef_pred","pef_pct_pred","pef_dec10","pef_z","pef_dec1sd",
          "pef_cat4","pef_lt80","fev1_fvc","non_obstructive_gold","fev1_fvc_z",
          "non_obstructive_lln","pef_pred_external","lung_lunge_only","asthma")
design <- c("analysis_weight","SDMVSTRA","SDMVPSU","psu_uid")
proteins <- c("cst3","icam1","vcam1","eng","ltbp2","ccl5","ccl14","f11","sell","pltp","nep",
              "gdf_8","msr1","siglec1","proc")
calcols <- c(main,"fev1_grade","fvc_grade","prevalent_cvd",design,proteins,"chol","hdl","hba1c",
             "chol_mg_dl","hdl_mg_dl","hba1c_pct","creatinine_mg_dl")
cal <- base[cohort %chin% c("NHANES","KNHANES","ELSA","UKHLS","LASI") &
            !is.na(fev1_fvc) & !is.na(cvd),..calcols]
mortcols <- c(main,"fev1_grade","fvc_grade","fev1_fvc_all_grades","non_obstructive_gold_all_grades",
              design,"follow_years","follow_years_int","event_all_mort","event_cvd_mort","competing_mort")
mort <- base[cohort=="NHANES" & cvd==0 & !is.na(event_all_mort),..mortcols]
stopifnot(nrow(mort)==6288L,!anyNA(mort$follow_years),min(mort$follow_years)==1/12,
          all(mort$follow_years_int>0),cal[cohort=="NHANES",.N]==6634L)
write_upload(cal,outputs["cal"])
uk_gold <- cal[cohort=="UKHLS" & non_obstructive_gold==1L]
uk_gold_cc <- cc(uk_gold)
olink_qc <- fread("internal_audit/ukhls_proteins.csv")
stopifnot(identical(olink_qc$protein,proteins))
write_result(olink_qc[,.(protein,specimen="serum",panel_total_proteins=184L,raw_rows=n_rows,
  n_sample_failed_minus34=n_failed_minus34,n_assay_failed_minus33,n_below_lod_code_minus31,
  n_other_sentinel,n_valid_raw=n_valid,
  n_valid_gold_ge070=vapply(protein,function(k) sum(!is.na(uk_gold[[k]])),integer(1)),
  n_analytic_gold_ge070=vapply(protein,function(k) sum(!is.na(uk_gold_cc[[k]])),integer(1)),
  min_npx,median_npx,max_npx,
  guide_full_sample_pct_below_lod=fcase(protein=="ltbp2",98.734,protein=="pltp",66.750,default=NA_real_),
  high_lod_excluded_in_sensitivity=protein %chin% c("ltbp2","pltp"))],"ukhls_olink_qc_summary")
write_upload(mort,outputs["mort"],TRUE)

# Build each endpoint's own first event and last assessment. Death without a
# previous diagnosis is an all-cause competing event when cause is unavailable.
nola <- c("height_cm_nola","smoke_nola","smoke_cat_nola","pef_pct_pred_nola","pef_dec10_nola","pef_cat4_nola")
idcols <- c("pid",main,nola,"death_year","hf")
inc <- base[cohort %chin% c(long_cohorts,"UKHLS") & cvd==0 & !is.na(baseline_year),..idcols]
inc <- rbindlist(list(inc,alt[,..idcols]))
setnames(inc,"hf","baseline_hf")
w <- x[pid %in% inc$pid & (is.na(death_year) | is.na(year) | year<=death_year)]
rm(x,baseline)
inc[,dtime:=death_year-baseline_year]
inc[dtime<=0,dtime:=NA_real_]
for (ep in c("cvd","heart","stroke","hf")) {
  v <- w[wave>w0 & t>0 & !is.na(get(ep)),.(pid,wave,t,y=get(ep))]
  end <- v[,.(last=max(t)),by=pid]
  first <- v[y==1,.(at=min(t),event_wave=wave[which.min(t)]),by=pid]
  inc[,':='(last=end$last[match(pid,end$pid)],at=first$at[match(pid,first$pid)])]
  inc[,':='(event=as.integer(!is.na(at)),fu=fcoalesce(at,dtime,last))]
  if (ep=="cvd") {
    inc[,event_wave:=first$event_wave[match(pid,first$pid)]]
    inc[,competing_cvd_death:=fcase(cohort %chin% c("ELSA","UKHLS"),NA_integer_,
       event==1,1L,!is.na(dtime),2L,default=0L)]
    inc[,last_cvd_assessment:=last]
  } else {
    # A flag of 0 means no documented component event. Exclude unassessed
    # components from risk sets via a missing endpoint-specific follow-up.
    inc[,fu:=fcoalesce(at,last)]
    if(ep=="hf") inc[is.na(last),event:=NA_integer_]
  }
  setnames(inc,c("event","fu"),c(paste0("event_",ep),if(ep=="cvd") "follow_years" else paste0("follow_",ep)))
  inc[,c("last","at"):=NULL]
}
inc <- inc[follow_years>0]
inc[,dtime:=NULL]
# Sensitivity uses the same healthy reference and endpoint algorithm, varying only eligibility.
saveRDS(inc[cohort=="CHARLS" & pid %in% alt$pid],"internal_audit/charls_lunge_only_extra.rds")
fwrite(inc[cohort=="CHARLS",.(n=.N,events=sum(event_cvd),core_cc=sum(complete.cases(.SD))),
           by=.(lung_lunge_only,asthma),.SDcols=core],"internal_audit/charls_lunge_only_incident.csv")
inc <- inc[!pid %in% alt$pid]

# The HRS routing audit uses all incident participants from entry through W15.
# Retain unobserved waves as missing, and report interview counts separately.
verify_hrs <- function(z) {
  setorder(z,pid,wave)
  z[,zero_route:=fcase(c263 %in% 5 | c048 %in% 5,"explicit_no",
       c263 %in% 8:9 | c048 %in% 8:9,"dk_rf",
       hearte %in% 0 & is.na(c263) & is.na(c048),"skip",default="other")]
  by_wave <- z[,.(n_at_wave=.N,n_interviews=sum(!is.na(year)),
    conhrtfe_1=sum(hf %in% 1),conhrtfe_0=sum(hf %in% 0),
    conhrtfe_0_hearte_0_skip=sum(hf %in% 0 & zero_route=="skip"),
    conhrtfe_0_explicit_no=sum(hf %in% 0 & zero_route=="explicit_no"),
    conhrtfe_0_dk_rf=sum(hf %in% 0 & zero_route=="dk_rf"),
    conhrtfe_0_other=sum(hf %in% 0 & zero_route=="other"),conhrtfe_na=sum(is.na(hf)),
    raw_c048_1=sum(c048 %in% 1),raw_c263_1=sum(c263 %in% 1),
    raw_c048_minus8=sum(c048 %in% -8),raw_c263_minus8=sum(c263 %in% -8),
    n_entry=sum(w0==wave),htn_missing_entry=sum(w0==wave & is.na(htn_num)),
    dm_missing_entry=sum(w0==wave & is.na(dm_num))),by=wave][order(wave)]
  stopifnot(identical(by_wave$wave,8:16),sum(by_wave$n_entry)==17548L,
    sum(by_wave$htn_missing_entry+by_wave$dm_missing_entry)==0L,
    by_wave[,all(n_at_wave==conhrtfe_1+conhrtfe_0+conhrtfe_na)],
    by_wave[,all(conhrtfe_0==conhrtfe_0_hearte_0_skip+conhrtfe_0_explicit_no+conhrtfe_0_dk_rf+conhrtfe_0_other)])
  early <- z[wave==w0 & w0<=9L,.(pid,w0,kc048)]
  early[z[wave==9L],on="pid",lc048:=i.c048]
  early[z[wave==10L],on="pid",':='(mc048=i.c048,mc263=i.c263,r10conhrtfe=i.hf)]
  early[,prior:=kc048 %in% 1 | (w0==9L & lc048 %in% 1)]
  by_wave[early[,.(n_k=sum(kc048 %in% 1),n_prior=sum(prior)),by=w0],on=.(wave=w0),
    ':='(entrants_kc048_1=i.n_k,entrants_raw_positive_by_entry=i.n_prior)]
  by_wave[wave==9L,':='(w8_entrants_lc048_1=early[w0==8L & lc048 %in% 1,.N],
    w8_entrants_lc048_1_without_prior=early[w0==8L & !prior & lc048 %in% 1,.N])]
  first10 <- early[r10conhrtfe %in% 1]
  by_wave[wave==10L,':='(w8_9_entrants_first_conhrtfe_1_w10=nrow(first10),
    first10_lc048_1=first10[lc048 %in% 1,.N],first10_mc048_1=first10[mc048 %in% 1,.N],
    first10_mc263_1=first10[mc263 %in% 1,.N])]
  detail <- first10[,.(n=.N),by=.(w0,kc048,lc048,mc048,mc263)][order(w0,kc048,lc048,mc048,mc263)]
  # W16 raw items are available for routing checks only. Lifetime HF ends at W15.
  fwrite(rbindlist(list(wave=by_wave,first_positive_w10=detail),fill=TRUE,idcol="record"),
         "internal_audit/hrs_hf_routing_audit.csv")
  write_result(by_wave[wave<=15L],"hrs_hf_verification_summary")

  collapse_hf <- function(d) d[,.(event=as.integer(any(y==1)),
    years=if(any(y==1)) min(dt[y==1]) else max(dt)),by=pid]
  z[,rawclean:=hf]
  z[hf %in% 0 & c263 %in% 8:9 & !(c048 %in% 5),rawclean:=NA_real_]
  z[wave==9L & w0==8L & c048 %in% 1,rawclean:=1]
  excluded <- early[prior==TRUE,pid]
  raw <- collapse_hf(z[!pid %in% excluded & wave>w0 & t>0 & !is.na(rawclean),
                       .(pid,y=rawclean,dt=t)])
  # Separate timing sensitivity. A new time origin requires a documented negative.
  z[,prior_yes:=cummax(hf %in% 1 | (wave==9L & c048 %in% 1) | kc048 %in% 1)>0,by=pid]
  start <- z[wave>=10L & !prior_yes & hf %in% 0 & (hearte %in% 0 | c263 %in% 5) &
             ((w0<=9L & t>0) | (w0>=10L & wave==w0)),
             .(w_start=wave[1L],t_start=t[1L]),by=pid]
  z[start,on="pid",':='(w_start=i.w_start,t_start=i.t_start)]
  confirmed <- collapse_hf(z[wave>w_start & t>t_start & !is.na(hf),.(pid,y=hf,dt=t-t_start)])
  stopifnot(all(raw$years>0),all(confirmed$years>0))
  list(raw=raw,confirmed=confirmed)
}
hrs_hf <- verify_hrs(w[cohort=="HRS" & pid %in% inc$pid,
   .(pid,wave,w0,year,t,htn_num,dm_num,kc048,c048,c263,hearte,hf)])
inc[cohort %chin% c("ELSA","UKHLS"),':='(event_hf_rawclean=event_hf,follow_hf_rawclean=follow_hf,
    event_hf_first_neg=event_hf,follow_hf_first_neg=follow_hf)]
inc[hrs_hf$raw,on="pid",':='(event_hf_rawclean=i.event,follow_hf_rawclean=i.years)]
inc[hrs_hf$confirmed,on="pid",':='(event_hf_first_neg=i.event,follow_hf_first_neg=i.years)]

w9 <- w[cohort=="UKHLS" & wave>w0 & wave<=9 & t>0 & !is.na(cvd),
        .(event_cvd_w9=as.integer(any(cvd==1)),follow_years_w9=if(any(cvd==1)) min(t[cvd==1]) else max(t)),
        by=pid]
inc[w9,on="pid",':='(event_cvd_w9=i.event_cvd_w9,follow_years_w9=i.follow_years_w9)]
fwrite(inc[cohort=="UKHLS",.(n=.N),by=.(w0,event_cvd_w9,follow_years_w9,event_cvd,follow_years)],
       "internal_audit/ukhls_w9_vs_w16_check.csv")
w <- w[pid %in% inc$pid]
# Compare routing rules within a fixed population. An unconfirmed first
# lifetime report does not document a negative visit under strict ascertainment.
uk_fu <- w[cohort=="UKHLS" & wave>w0 & t>0,.(pid,wave,t,cvd,cvd_unrouted,cvd_continuing,
           w10_acute_pos,w10_acute_neg,w10_new_entrant_pos,w10_other_heart)]
uk_fu[,earlier:=shift(cummax(cvd %in% 1),fill=0L)>0,by=pid]
uk_fu[,confirmed_w9:=pid %in% uk_fu[wave==9 & cvd==0,pid]]
categories <- c("Confirmed_new_since_last_interview","Wave10_lifetime_only_positive",
                "Prior_positive_Waves_3_to_9","Negative_at_Wave_10","Undetermined_at_Wave_10")
uk_fu[wave==10L,category:=fcase(!earlier & cvd %in% 1L & (w10_acute_pos | w10_new_entrant_pos),categories[1],
  !earlier & cvd %in% 1L,categories[2], earlier & cvd %in% 1L,categories[3],
  cvd %in% 0L,categories[4],is.na(cvd),categories[5])]
w10 <- uk_fu[wave==10L]
stopifnot(nrow(w10)==4555L,!anyDuplicated(w10$pid),!anyNA(w10$category),
          w10[category==categories[2],all(xor(w10_acute_neg,w10_other_heart))])
four_way <- w10[,.(n=.N,without_earlier_positive=sum(!earlier),with_earlier_positive=sum(earlier),
  w9_confirmed_negative=if(category==categories[2]) sum(confirmed_w9) else NA_integer_,
  w9_unassessed=if(category==categories[2]) sum(!confirmed_w9) else NA_integer_,
  mi_stroke_answered_not_recent=if(category==categories[2]) sum(w10_acute_neg) else NA_integer_,
  chd_angina_hf_no_recent_prompt=if(category==categories[2]) sum(w10_other_heart) else NA_integer_),
  by=category][order(match(category,categories))]
stopifnot(identical(four_way$category,categories),sum(four_way$n)==4555L,four_way$n[2]==60L)
write_result(four_way,"ukhls_wave10_four_way_audit")
inc[,uk_w10_everonly_flag:=as.integer(pid %in% w10[category==categories[2],pid])]
# Remove only the unconfirmed visit. Subsequent interviews remain eligible.
confirmed <- uk_fu[!is.na(cvd) & !(category %in% categories[2]),
  .(event=as.integer(any(cvd==1)),years=if(any(cvd==1)) min(t[cvd==1]) else max(t)),by=pid]
inc[confirmed,on="pid",':='(event_cvd_w10_confirmed_new=i.event,follow_years_w10_confirmed_new=i.years)]
uk_fu[,strict:=cvd]
uk_fu[wave==10 & !earlier & !confirmed_w9 & cvd_continuing==1 &
        !cvd_unrouted %in% 1,strict:=NA_real_]
assessment <- uk_fu[,.(linked_positive_interview_year=.N,CVD_assessable=sum(!is.na(cvd)),
  positive_any=sum(cvd %in% 1),first_CVD=sum(!earlier & cvd %in% 1),
  no_earlier_recorded_CVD=sum(!earlier),assessable_no_earlier_CVD=sum(!earlier & !is.na(cvd)),
  previous_routing_assessable=sum(!is.na(cvd_unrouted)),
  continuing_items_assessable=if(wave==10) sum(!is.na(cvd_continuing)) else NA_integer_),
  by=wave][order(wave)]
stopifnot(identical(assessment$wave,3:16),
          assessment[wave==10,linked_positive_interview_year==4555L & CVD_assessable>=4500L &
                       continuing_items_assessable==4528L & previous_routing_assessable==3L])
fwrite(assessment,"internal_audit/ukhls_wave_assessment.csv")
strict <- uk_fu[!is.na(strict),.(event=as.integer(any(strict==1)),
                years=if(any(strict==1)) min(t[strict==1]) else max(t)),by=pid]
inc[strict,on="pid",':='(event_cvd_w10_strict=i.event,follow_years_w10_strict=i.years)]
old <- uk_fu[!is.na(cvd_unrouted),.(old_wave=if(any(cvd_unrouted==1))
             min(wave[cvd_unrouted==1]) else 0L),by=pid]
positives <- uk_fu[wave==10L & cvd==1]
positives[old,on="pid",old_wave:=i.old_wave]
positives[,prior_status:=fcase(earlier,"Positive at Waves 3-9",
  confirmed_w9,"Negative at Wave 9",default="Last negative before Wave 9, Wave 9 unassessed")]
fwrite(positives[,.(n_positive=.N,first_CVD=sum(!earlier),
  old_event_before_w10=sum(old_wave %in% 3:9),old_event_at_w10=sum(old_wave %in% 10),
  old_event_after_w10=sum(old_wave %in% 11:16),old_no_event=sum(old_wave %in% 0),
  old_no_follow_up=sum(is.na(old_wave)),strict_first_CVD=sum(!earlier & strict %in% 1)),
  by=prior_status][order(prior_status)],"internal_audit/ukhls_wave10_reconciliation.csv")

# Restrict late follow-up without changing entry or the risk sets elsewhere.
# Keep interval deaths ascertained by the last harmonized wave.
early <- w[cohort %chin% c("ELSA","CHARLS") & wave>w0 & t>0 & !is.na(cvd) &
             wave<=ifelse(cohort=="CHARLS",4L,10L),.(pid,t,cvd)]
cvd_time <- function(d) d[,.(event=as.integer(any(cvd==1)),
     years=if(any(cvd==1)) min(t[cvd==1]) else max(t)),by=pid]
harm <- cvd_time(early)
inc[,':='(event_cvd_harm_waves=event_cvd,follow_years_harm_waves=follow_years)]
inc[cohort %chin% c("ELSA","CHARLS") & !is.na(last_cvd_assessment),
    ':='(event_cvd_harm_waves=NA_integer_,follow_years_harm_waves=NA_real_)]
inc[harm,on="pid",':='(event_cvd_harm_waves=i.event,follow_years_harm_waves=i.years)]
inc[cohort=="CHARLS" & event_cvd_harm_waves==0 & death_year>baseline_year & death_year<=2018,
    follow_years_harm_waves:=death_year-baseline_year]

subrounds <- w[cohort=="CHARLS" & wave %in% 6:8 & t>0 & !is.na(cvd),
               .(pid,cvd,t,baseline_year,year_w6_recorded)]
visits6 <- subrounds[,.(assessed_subyears=.N,concordant=.N>=2L && all(cvd==cvd[1]),
    newly_positive=.N>=2L && cvd[1]==0 && any(cvd==1),
    cvd=as.numeric(any(cvd==1)),
    t=if(!is.na(year_w6_recorded[1])) year_w6_recorded[1]-baseline_year[1] else
      if(any(cvd==1)) min(t[cvd==1]) else max(t)),by=pid]
support <- visits6[,.(n=.N,concordant=sum(concordant),newly_positive=sum(newly_positive),
  other_discordant=sum(assessed_subyears>=2 & !concordant & !newly_positive)),by=assessed_subyears]
support <- support[data.table(assessed_subyears=0:3),on="assessed_subyears"]
setnafill(support,fill=0L)
support[assessed_subyears==0,n:=inc[cohort=="CHARLS",.N]-nrow(visits6)]
fwrite(support,"internal_audit/charls_wave6_subrounds.csv")
collapsed <- cvd_time(rbindlist(list(w[cohort=="CHARLS" & wave>w0 & wave<=5 & t>0 &
      !is.na(cvd),.(pid,t,cvd)],visits6[,.(pid,t,cvd)])))
inc[,':='(event_cvd_w6_collapsed=event_cvd,follow_years_w6_collapsed=follow_years)]
inc[collapsed,on="pid",':='(event_cvd_w6_collapsed=i.event,follow_years_w6_collapsed=i.years)]
inc[cohort=="CHARLS" & event_cvd_w6_collapsed==0 & death_year>baseline_year,
    follow_years_w6_collapsed:=death_year-baseline_year]

# Several SHARE prefixes encode interview language or sample. Check the
# country mapping against the independent numeric field from the source.
share_raw <- fread("data_raw/SHARE/extract.csv",select=c("merge_id","country"))
share_codes <- c("11"="AT","12"="DE","13"="SE","14"="NL","15"="ES","16"="IT",
                 "17"="FR","18"="DK","19"="GR","20"="CH","23"="BE","25"="IL",
                 "28"="CZ","29"="PL","30"="IE","32"="HU","33"="PT","34"="SI","35"="EE")
country_map <- c(CHARLS="CN",ELSA="GB",UKHLS="GB",HRS="US",NHANES="US",KNHANES="KR",LASI="IN")
inc[,country_code:=unname(country_map[cohort])]
inc[cohort=="SHARE",country_code:={
  prefix <- sub("-.*$","",id)
  code <- fcase(prefix %chin% c("Bf","Bn"),"BE",prefix %chin% c("Cf","Cg","Ci"),"CH",
                prefix %chin% c("Ia","Ih","Ir"),"IL",prefix=="F1","FR",default=prefix)
  official <- share_raw$country[match(id,share_raw$merge_id)]
  stopifnot(.N==41595L,uniqueN(code)==19L,all(code==share_codes[as.character(official)]))
  code
}]
primary <- rbindlist(list(inc[,.(cohort,id,country_code)],mort[,.(cohort,id,country_code="US")],
   cal[cohort %chin% c("KNHANES","LASI"),.(cohort,id,country_code=unname(country_map[cohort]))]))
total_distinct_countries <- uniqueN(primary$country_code)
stopifnot(!anyNA(primary),total_distinct_countries==24L,!anyDuplicated(primary,by=c("cohort","id")),
          !anyDuplicated(cal,by=c("cohort","id")))
country_labels <- c(AT="Austria",BE="Belgium",CH="Switzerland",CN="China",CZ="Czechia",DE="Germany",
  DK="Denmark",EE="Estonia",ES="Spain",FR="France",GB="United Kingdom",GR="Greece",HU="Hungary",
  IE="Ireland",IL="Israel",IN="India",IT="Italy",KR="South Korea",NL="Netherlands",PL="Poland",
  PT="Portugal",SE="Sweden",SI="Slovenia",US="United States")
stopifnot(setequal(names(country_labels),primary$country_code),uniqueN(country_labels)==24L)
denom <- primary[,.(country_codes=paste(sort(unique(country_code)),collapse=", "),
  country_names=paste(country_labels[sort(unique(country_code))],collapse=", "),
  n_countries=uniqueN(country_code),total_distinct_countries=total_distinct_countries,
  primary_sample_n=.N,calibration_n=0L,overlap_primary_and_calibration_n=0L),by=cohort]
denom[cal[, .N,by=cohort],on="cohort",calibration_n:=i.N]
denom[cal[primary,on=.(cohort,id),nomatch=NULL,.N,by=cohort],on="cohort",
      overlap_primary_and_calibration_n:=i.N]
denom[,calibration_only_extra_n:=calibration_n-overlap_primary_and_calibration_n]
denom[,unique_union_n:=primary_sample_n+calibration_only_extra_n]
stopifnot(sum(denom$calibration_n)==92163L,
          sum(denom$unique_union_n)==uniqueN(rbind(primary[,.(cohort,id)],cal[,.(cohort,id)])))
write_result(denom[order(cohort)],"country_and_denominator_summary")
w[,prior_lung:=as.integer(cumsum(lung %in% 1)>0),by=pid]
later <- w[(cohort=="CHARLS" & wave==3 | cohort=="HRS" & wave==13 |
            cohort=="ELSA" & wave==4 | cohort=="SHARE" & wave==6) & t>0,
          .(pid,log_crp_later=log_crp,cysc_later=cysc,biomarker_time=t,age_later=age,
            pef_pct_pred_later=pef_pct_pred,healthy=lung==0 & prior_lung==0 & cvd==0)]
inc <- merge(inc,later,by="pid",all.x=TRUE)
inc[,eligible_later:=as.integer(healthy %in% TRUE & !is.na(biomarker_time) & follow_years>biomarker_time)]
inc[,healthy:=NULL]
without_pid <- function(d) d[,setdiff(names(d),"pid"),with=FALSE]
write_upload(without_pid(inc),outputs["inc"],TRUE)

# Landmark exclusions include all interim positives, not just the two visits.
lm_w <- w[cohort!="UKHLS" & wave==w0+ifelse(cohort=="CHARLS",1L,2L) &
          t>0 & lung==0 & prior_lung==0 & cvd==0 & !is.na(pef_pct_pred),
          .(pid,landmark_wave=wave,T_landmark=year,landmark_lag=t,
            pef_pct_pred_landmark=pef_pct_pred,pef_lmin_landmark=pef_lmin)]
land <- merge(inc[,c("pid",main,nola,"country_code","follow_years","event_cvd","competing_cvd_death"),with=FALSE],
              lm_w,by="pid")[follow_years>landmark_lag]
land[,':='(follow_years_post_landmark=follow_years-landmark_lag,
    pef_traj4=c("0_Persistent_Normal","1_Recovered_to_Normal","2_Incident_Decline",
                "3_Persistent_Impaired")[1L+(pef_pct_pred<80)+2L*(pef_pct_pred_landmark<80)])]
write_upload(without_pid(land),outputs["lm"],TRUE)
# Baseline covariates remain fixed. The exposure columns refer to the current visit.
pvars <- c("pid","id","cohort","w0","baseline_year","age","sex_num","sex_cat","bmi",
           "smoke_cat","educ_cat","pa_cat","htn_num","htn_cat","dm_num","dm_cat","event_cvd",
           "follow_years","last_cvd_assessment","event_wave")
visits <- w[cohort!="UKHLS" & !is.na(pef_pct_pred) & !is.na(t) & (t>0 | wave==w0),
  .(pid,wave,year,age_wave=age,height_cm,pef_lmin,pef_pred,pef_pct_pred,pef_dec10,pef_z,
    pef_dec1sd,pef_cat4,pef_lt80,fev1_fvc,non_obstructive_gold,time_from_baseline=t)]
panel <- merge(inc[,..pvars],visits,by="pid")
panel <- panel[event_cvd==1 | time_from_baseline<=last_cvd_assessment]
panel[,n_pef:=.N,by=pid]
panel <- panel[n_pef>=2]
setnames(panel,"event_cvd","ever_incident_cvd")
panel[ever_incident_cvd==1,time_rel_cvd:=time_from_baseline-follow_years]
panel[,':='(pre_cvd_time=pmin(time_rel_cvd,0),acute_cvd_jump=as.integer(time_rel_cvd>=0),
           post_cvd_time=pmax(0,time_rel_cvd))]
write_upload(without_pid(panel),outputs["panel"])
for (nm in c("inc","mort","land","panel","cal")) {
  entry <- get(nm)[,.(count=uniqueN(id)),by=cohort]
  flow[entry,on="cohort",(nm):=i.count]
}
flow[,raw_people:=vapply(cohort,function(co) {
  path <- if(co=="UKHLS") "data_raw/UKHLS/SN7251_01_xindresp_ns.csv" else
    file.path("data_raw",co,"extract.csv")
  nrow(fread(path,select=1L))
},integer(1))]
setcolorder(flow,c("cohort","raw_people"))
write_result(flow,"cohort_flow")
fwrite(inc[,.(n=.N,complete=sum(complete.cases(.SD)),events=sum(event_cvd),
             deaths_without_cvd=sum(competing_cvd_death==2,na.rm=TRUE)),
             by=.(cohort,w0),.SDcols=core],
       "internal_audit/index_wave_counts.csv")
message("Finished harmonization.")
