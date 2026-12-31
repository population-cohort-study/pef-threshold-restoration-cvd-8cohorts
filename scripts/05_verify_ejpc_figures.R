# Independent checks of the actual publication files. Run from the project root.
# Use a Windows UTF-8 locale for consistent Arial glyph metrics and ordering.
if (.Platform$OS.type=="windows") {
  for(category in c("LC_CTYPE","LC_COLLATE","LC_TIME","LC_MONETARY"))
    stopifnot(nzchar(Sys.setlocale(category,"English_United States.utf8")))
}
options(stringsAsFactors=FALSE, OutDec=".")
ids <- c("Graphical_Abstract",paste0("Fig",1:3),paste0("FigS",1:7))
width <- c(180,rep(183,10))
height <- c(125,185,198,190,178,130,200,198,205,185,185)
panels <- c(0,3,3,5,0,2,3,3,3,2,3)
expected <- c(paste0(ids,".pdf"),paste0(ids,".jpg"))
root <- normalizePath("figures",mustWork=TRUE)
check <- function(ok,...) {
  if(!length(ok) || !isTRUE(all(ok))) stop(...,call.=FALSE)
}
files <- list.files(root,all.files=TRUE,no..=TRUE)
check(setequal(expected,files),"Unexpected or missing files: ",
      paste(c(setdiff(expected,files),setdiff(files,expected)),collapse=", "))
scripts <- list.files("scripts",pattern="^0[1-5]_.*\\.R$",full.names=TRUE)
local_path <- "(?i)(?:\\b[a-z]:[/\\\\]|file:/{2}|\\\\\\\\[a-z0-9][a-z0-9._-]*\\\\|/(?:users|home|mnt|tmp)/)"
screen <- function(s,id,publication=FALSE) {
  check(!grepl(local_path,s,perl=TRUE),id," contains a local filesystem path")
  if(publication) check(!grepl("_|>=|<=|->|\\x60|1 *- *KM",s,perl=TRUE),id," contains an unformatted code token")
}
for(f in scripts) {
  parse(file=f,encoding="UTF-8")
  screen(readLines(f,encoding="UTF-8",warn=FALSE),f)
}

# Expected artwork bounds in millimetres measured from the top-left corner.
ga_bounds <- rbind(anchor=c(2.5,2.5,48.5,122.5),incident=c(51.5,2.5,113,67.5),
                   landmark=c(116,2.5,177.5,67.5),trajectory=c(51.5,70,177.5,122.5))
# Paired corner samples, inset below each accent strip and away from the rules.
card_samples <- function(dpi) {
  x <- rep(c(ga_bounds[,1]+1.1,ga_bounds[,3]-1.1),2)
  y <- c(rep(ga_bounds[,2]+3.3,2),rep(ga_bounds[,4]-1.1,2))
  list(x=round(x*dpi/25.4+.5),y=round(y*dpi/25.4+.5))
}

# Check APP/COM segments through the start of scan. The image data itself
# is decoded separately for dimensions and the four corner samples.
verify_jpeg <- function(file,mm) {
  check(file.size(file)>150*1024,file," is undersized")
  raw <- readBin(file,"raw",n=file.size(file))
  check(identical(raw[1:2],as.raw(c(255,216))) &&
        identical(tail(raw,2),as.raw(c(255,217))),file," is not a complete JPEG")
  pos <- 3L
  exif <- 0L
  repeat {
    check(raw[pos]==as.raw(255),file," invalid JPEG marker")
    mark <- as.integer(raw[pos+1L])
    if(mark==218L) break
    len <- 256*as.integer(raw[pos+2L])+as.integer(raw[pos+3L])
    check(len>=2L && pos+len+1L<=length(raw),file," invalid JPEG segment")
    if(mark %in% c(224:239,254)) {
      if(mark==225L) {
        exif <- exif+1L
        check(pos==3L && len==74L,file," unexpected EXIF contents")
      }
      z <- raw[(pos+4L):(pos+len+1L)]
      z[as.integer(z)<32 | as.integer(z)>126] <- as.raw(32)
      screen(rawToChar(z),file,publication=TRUE)
    }
    pos <- pos+2L+len
  }
  check(exif==1L,file," missing resolution metadata")
  pix <- jpeg::readJPEG(file,native=TRUE)
  dims <- rev(dim(pix))
  check(abs(dims-mm/25.4*400)<1,file," incorrect pixel dimensions")
  # Native raster pixels are stored in row-major order.
  check_white <- function(x,y) {
    samples <- as.integer(pix[as.vector(outer(x,(y-1L)*ncol(pix),"+"))])
    check(bitwAnd(samples,0xFFFFFF)==0xFFFFFF,file," non-white background sample")
  }
  check_white(c(1,ncol(pix)),c(1,nrow(pix)))
  if(basename(file)=="Graphical_Abstract.jpg") {
    check_white(seq_len(ncol(pix)),c(1,nrow(pix)))
    check_white(c(1,ncol(pix)),seq_len(nrow(pix)))
    card <- card_samples(400)
    samples <- as.integer(pix[card$x+(card$y-1L)*ncol(pix)])
    check(bitwAnd(samples,0xFFFFFF)==0xFFFFFF,file," non-white abstract interior")
  }
  dims
}
qpdf <- unname(Sys.which("qpdf"))
check(nzchar(qpdf),"Missing qpdf executable")
verify_pdf <- function(id,file,mm,n) {
  check(file.size(file)>15*1024,file," is undersized")
  info <- pdftools::pdf_info(file)
  check(info$pages==1 && !info$encrypted,file," must have one readable page")
  check(!length(info$keys) && !nzchar(info$metadata),file," unexpected document metadata")
  # Inspect all object dictionaries, excluding the binary font and page streams.
  obj <- system2(qpdf,c("--json","--json-key=qpdf","--json-stream-data=none",shQuote(file)),stdout=TRUE)
  check(is.null(attr(obj,"status")),file," dictionary extraction failed")
  screen(obj,file,publication=TRUE)
  objects <- jsonlite::fromJSON(paste(obj,collapse="\n"),simplifyVector=FALSE)$qpdf[[2]]
  check(!any(vapply(objects,function(o) identical(o$stream$dict[["/Subtype"]],"/Image"),logical(1))),
        file," contains an embedded raster image")
  pages <- Filter(function(o) identical(o$value[["/Type"]],"/Page"),objects)
  check(length(pages)==1L,file," unexpected page count")
  box <- unlist(pages[[1]]$value[["/MediaBox"]])
  check(length(box)==4L && max(abs(box-c(0,0,mm)*72/25.4))<.0001,file," incorrect MediaBox")
  fonts <- pdftools::pdf_fonts(file)
  check(nrow(fonts)>0 && all(fonts$embedded & grepl("Arial",fonts$name)),file," unexpected typeface")
  words <- pdftools::pdf_data(file,font_info=TRUE)[[1]]
  check(nrow(words)>20 && min(words$font_size)>=4.99,file," text is missing or too small")
  if(id=="Graphical_Abstract") {
    check(all(mm==c(180,125)) && min(words$font_size)>=8 && max(words$font_size)<=9.6,
          file," abstract size or type outside specification")
    check(!any(words$text %in% paste0(1:4,".")),file," unexpected numbered heading")
    # Check the printed word positions independently of the layout record.
    x <- (words$x+words$width/2)*25.4/72
    y <- (words$y+words$height/2)*25.4/72
    inside <- apply(ga_bounds,1,function(b) x>b[1] & y>b[2] & x<b[3] & y<b[4])
    check(rowSums(inside)==1L,file," abstract word outside the four frames")
    check(colSums(inside)>0L,file," empty abstract frame")
  }
  check(words$x>=0 & words$y>=0 & words$x+words$width<=mm[1]*72/25.4+1 &
        words$y+words$height<=mm[2]*72/25.4+1,file," text extends beyond page")
  tag <- words[words$text %in% LETTERS[1:5],]
  check(identical(sort(tag$text),LETTERS[seq_len(n)]),file," incorrect panel letters")
  if(n>0) check(grepl("Bold",tag$font_name) & abs(tag$font_size-10)<.02,file," incorrect panel typography")
  italic <- grepl("Italic",words$font_name)
  check(italic==(words$text=="P"),file," unexpected italic type")
  s <- pdftools::pdf_text(file)[1]
  screen(s,file,publication=TRUE)
  check(!grepl("Note:|\\([A-E]\\)|\\b[A-E]\\.\\s|\\x{fffd}|\\x{25a1}",s,perl=TRUE),
        file," contains an unformatted code token, unwanted token or missing glyph")
  words
}

archive <- jsonlite::fromJSON(file.path("results","Source_Results.json"))
check(setequal(names(archive$metadata$figures),ids),"Figure inventory differs from the results archive")
check(sum(grepl("^Table[0-9]+$",names(archive$metadata$tables)))==3L &&
        sum(grepl("^Fig[0-9]+$",ids))==3L,"Incorrect main display count")
layouts <- jsonlite::read_json(file.path("internal_audit","ejpc_figures","layouts.json"))
check(setequal(names(layouts),setdiff(ids,"FigS1")),"Layout inventory mismatch")
pdf_words <- list()
pdf_text <- list()
for(i in seq_along(ids)) {
  id <- ids[i]
  mm <- c(width[i],height[i])
  if(id!="FigS1") {
    layout <- layouts[[id]]
    check(abs(unlist(layout$figure)-mm*72/25.4)<.001,id," incorrect layout size")
    n_frames <- if(id=="Graphical_Abstract") 4L else panels[i]
    check(length(layout$panels)==n_frames,id," incorrect frame count")
  }
  file <- file.path(root,paste0(id,".pdf"))
  pdf_words[[id]] <- verify_pdf(id,file,mm,panels[i])
  pdf_text[[id]] <- gsub("[[:space:]]+"," ",pdftools::pdf_text(file))
  pixels <- verify_jpeg(file.path(root,paste0(id,".jpg")),mm)
  cat(sprintf("%-20s  1 page    %d x %d px    min %.2f pt    white corners    PASS\n",
              id,pixels[1],pixels[2],min(pdf_words[[id]]$font_size)))
}

# Compare the CSV-driven artwork against the separate JSON result records.
has_counts <- function(id,x) {
  vals <- unique(formatC(as.numeric(x),digits=0,format="f",big.mark=","))
  present <- vapply(vals,function(v) grepl(paste0("(?<![0-9,.])",v,"(?![0-9]|[,.][0-9])"),
                                             pdf_text[[id]],perl=TRUE),logical(1))
  check(present,id," missing source counts: ",paste(vals[!present],collapse=", "))
}
has_text <- function(id,values,times=1L) {
  for(val in values) {
    at <- gregexpr(val,pdf_text[[id]],fixed=TRUE)[[1]]
    check(sum(at>0)>=times,id," missing or incomplete text: ",val)
  }
}
number <- function(v,k=2) sub("^-","−",sprintf("%.*f",k,v))
interval <- function(estimate,lower,upper,k) {
  paste0(number(estimate,k)," (",number(lower,k),ifelse(lower<0," to ","–"),number(upper,k),")")
}
ratio_ci <- function(d) interval(d$estimate,d$lower,d$upper,3)
overview <- archive$table_s3_cohort_overview_8cohorts
flow <- archive$cohort_flow
denom <- archive$country_and_denominator_summary
country_n <- unique(denom$total_distinct_countries)
incident <- subset(archive$table2_incident_cvd,startsWith(contrast,"<60%"))
landmark <- subset(archive$table3_landmark_cvd,contrast=="Recovered vs persistently impaired")
matched <- subset(archive$pillar3_discontinuous_trajectory,analysis=="matched_segmented" &
                    cohort=="Pooled" & track=="Full_Minimal" & grepl("acute_cvd_jump$",term))
diff_rows <- subset(matched,term=="case_minus_control_acute_cvd_jump")
landmark_hr <- subset(archive$pillar2_landmark_evolution,model=="M2" & track=="MICE_m20" &
                        population=="all" & exposure=="pef_traj4" &
                        term=="Recovered_vs_Persistent_Impaired" &
                        cohort %in% c("Pooled_MICE","REML_MICE_modified_knha"))
check(nrow(landmark_hr)==2L && !anyDuplicated(landmark_hr$cohort),"Missing landmark hazard ratios")
pr_all <- subset(archive$clinical_prediction_and_evalues,analysis=="prediction" & track=="Complete_Case")
check(nrow(pr_all)==4L && setequal(pr_all$endpoint,c("cvd","cvd_no_lookahead","landmark","landmark_beyond_latest")),
      "Prediction comparison mismatch")
pr <- subset(pr_all,endpoint!="cvd_no_lookahead")
latest <- subset(pr,endpoint=="landmark_beyond_latest")
t_latest <- subset(archive$table_s12_prediction_evalues,endpoint=="landmark_beyond_latest" &
                     track=="Complete_Case" & !is.na(C_base))
check(nrow(t_latest)==1L && number(latest$delta_C_p,3)==t_latest$P_delta_C &&
        sprintf("%+.5f",latest$delta_C)=="+0.00006","Latest-PEF prediction mismatch")
check(length(country_n)==1 && country_n==24 && sum(denom$primary_sample_n)==sum(overview$n) &&
        sum(denom$unique_union_n)==sum(overview$n)+sum(denom$calibration_only_extra_n),
      "Country or participant union mismatch")
check(nrow(matched)==6 && nrow(diff_rows)==2 && all(matched$n==2*matched$n_cases),
      "Incomplete matched results")
ga <- "Graphical_Abstract"
for(id in c(ga,"Fig3"))
  check(!grepl(r"(\bacute\b)",pdf_text[[id]],ignore.case=TRUE),id," unexpected timing claim")
cal <- subset(archive$spirometry_calibration_summary,exposure=="pef_lt80" & category=="1_Impaired_lt80")
check(nrow(cal)==5L && setequal(cal$cohort,flow$cohort[!is.na(flow$cal)]) && !anyDuplicated(cal$cohort),
      "Incomplete impaired spirometry groups")
preserved <- paste0(number(range(cal$gold_ge70_pct),1),"%",collapse="–")
check(preserved=="53.7%–74.7%" && nrow(incident)==4L && nrow(landmark)==1L &&
      landmark$n==sum(flow$land,na.rm=TRUE),"Unexpected abstract source population")
has_counts(ga,c(sum(overview$n),country_n,sum(flow$cal,na.rm=TRUE),
                incident$n[incident$outcome=="Incident CVD"],incident$events[incident$outcome=="Incident CVD"],
                landmark$n,landmark$events,diff_rows$n,diff_rows$n_cases,diff_rows$n_obs))
has_text(ga,c(paste(nrow(overview),"Cohorts"),paste(country_n,"Countries"),"Adults aged ≥40 years",
              paste0("Spirometry (",nrow(cal)," cohorts)"),preserved,"FEV1/FVC ≥0.70","in PEF <80%",
              "Incident CVD","PEF <60% vs ≥100%","Heart failure","Stroke","Heart disease","Composite CVD",
              "≥80→≥80","<80→≥80","≥80→<80","<80→<80",
              "Stratified Cox","Modified KH",ratio_ci(landmark_hr),
              paste0("ΔC = ",sprintf("%+.5f",latest$delta_C)),paste0("P = ",t_latest$P_delta_C,")"),
              "first CVD report","Never-CVD","Excess drop at first report",
              paste0(number(diff_rows$beta),ifelse(diff_rows$outcome_scale=="pef_lmin"," L/min","% pred")),
              ifelse(diff_rows$p<.001,"P < 0.001",paste("P =",number(diff_rows$p,3))),
              paste("95% CI",number(diff_rows$lower,2),"to",number(diff_rows$upper,2)),
              number(as.numeric(sub(" .*","",incident$M2_MICE_HR_95_CI)))))
frames <- layouts[[ga]]$panels
check(identical(vapply(frames,function(p) p$id,character(1)),rownames(ga_bounds)),
      "Incorrect abstract frame names")
check(identical(lapply(layouts[[ga]]$row_groups,unlist),list(c("incident","landmark"))),
      "Incorrect abstract row group")
for(j in seq_along(frames)) {
  box <- unlist(frames[[j]]$bbox_pt)*25.4/72
  # Convert the PDF's lower-left origin to the drawing's upper-left origin.
  check(length(box)==4L && all(abs(c(box[1],125-box[4],box[3],125-box[2])-ga_bounds[j,])<.001),
        "Incorrect abstract frame: ",frames[[j]]$id)
}
has_counts("Fig1",c(sum(flow$cal,na.rm=TRUE),subset(archive$spirometry_calibration_summary,exposure=="pef_cat4")$n))
for(is_land in c(FALSE,TRUE)) {
  km <- archive$figure_km_curves_and_risktable
  expid <- if(is_land) "pef_traj4" else "pef_cat4"
  times <- seq(0,if(is_land) 12 else 15,3)
  km <- km[km$exposure==expid & km$year %in% times,]
  check(nrow(km)==4*length(times) && !anyDuplicated(km[c("category","year")]),"Incomplete risk table")
  id <- if(is_land) "Fig2" else "Fig1"
  # Compare every category and time cell in reading order, including repeated counts.
  w <- pdf_words[[id]]
  x <- (w$x+w$width/2)*25.4/72
  y <- (w$y+w$height/2)*25.4/72
  cells <- w[grepl("^[0-9,]+$",w$text) & (if(is_land) x>32 & x<103 & y>69 & y<86 else
                                                       x>110 & y>165 & y<183),]
  observed <- cells$text[order(cells$y,cells$x)]
  needed <- formatC(km$n_at_risk[order(km$category,km$year)],format="f",digits=0,big.mark=",")
  check(identical(observed,needed),id," risk table mismatch")
}
has_counts("Fig2",unlist(landmark[c("n","events","n_CC","events_CC")]))
sensitivity <- subset(archive$pillar2_landmark_evolution,model=="M2" & exposure=="pef_traj4" &
                       term=="Recovered_vs_Persistent_Impaired" &
                       ((population=="all" & cohort %in% c("REML_MICE_modified_knha","REML_CC_modified_knha")) |
                        (population=="baseline_spline_lag" & cohort %in% c("Pooled_MICE","Pooled_core_CC"))))
check(nrow(sensitivity)==4,"Missing landmark sensitivity results")
has_text("Fig2",c("Reassessment ≥80%","Reassessment <80%","Modified Knapp–Hartung","Baseline spline + lag",
                  paste(ratio_ci(sensitivity),number(sensitivity$p,3))))
has_counts("Fig3",c(matched$n,matched$n_obs))
has_text("Fig3",c("Time relative to first CVD report or matched index (years)",
                  "matched participants","Case − control"),2)
has_text("Fig3",paste0(number(matched$beta)," (",number(matched$lower)," to ",number(matched$upper),
                       ") ",ifelse(matched$p<.001,"<0.001",number(matched$p,3))))
has_text("Fig3",c("PEF change at first CVD report (L/min)","Slope change, cases − controls (L/min/yr)"))
tracks <- c("Full_Minimal","MICE_m20","Complete_Case")
slopes <- subset(archive$pillar3_discontinuous_trajectory,analysis=="matched_segmented" &
                   cohort=="Pooled" & outcome_scale=="pef_lmin" & track %in% tracks &
                   term=="case_minus_control_post_minus_pre_slope")
check(nrow(slopes)==3L && setequal(slopes$track,tracks),"Missing differential slope changes")
# Read the last three estimates in panel E's right-hand column in row order.
w <- pdf_words[["Fig3"]]
x <- (w$x+w$width/2)*25.4/72
y <- (w$y+w$height/2)*25.4/72
cells <- w[x>171 & y>166 & y<180,]
check(identical(cells$text[order(cells$y)],number(slopes$beta[match(tracks,slopes$track)])),
      "Fig3 panel E differential slope estimates do not match the source rows")
has_counts("FigS1",c(flow$raw_people,flow$n_index,colSums(flow[c("raw_people","n_index","age40",
               "valid_exposure","lung_free")]),overview$all_deaths[overview$cohort=="NHANES"],
               overview$cvd_deaths[overview$cohort=="NHANES"],sum(denom$primary_sample_n),
               sum(denom$unique_union_n),sum(denom$calibration_only_extra_n),country_n,
               matched$n,matched$n_obs,matched$n_cases))
eq <- archive$pef_reference_equations_8cohorts
has_counts("FigS2",c(eq$n,tapply(eq$n,eq$sex,sum)))
s10 <- archive$table_s10_sensitivity
sw <- subset(s10,sensitivity=="S13" & population %in% c("harm_waves","w6_collapsed") &
               outcome=="Incident CVD" & contrast=="Per 10 percentage points lower")
check(nrow(sw)==2L,"Missing wave restrictions")
has_counts("FigS5",c(sw$n,sw$events,subset(s10,sensitivity %in% c("S1","S2") &
                              outcome=="Incident CVD" & method=="Stratified Cox")$n))
has_text("FigS5",c("CHARLS W4 & ELSA W10 cap","Single-visit CHARLS Wave 6","Waves 3–16","Waves 3–9"))
has_counts("FigS6",unique(subset(archive$subgroup_and_interaction_suite,analysis=="subgroup")$n))
has_text("FigS6",c("Europe/Israel","(CHARLS)"))
has_counts("FigS7",c(pr$n,pr$events))
check(sum(gregexpr("ΔC = ",pdf_text[["FigS7"]],fixed=TRUE)[[1]]>0)==nrow(pr),
      "FigS7 should show exactly three primary prediction comparisons")
has_text("FigS7",c("Post-landmark CVD (latest-PEF base)","Base + reassessment PEF spline + lag",
                  number(pr$C_base,5),number(pr$C_plus_pef,5),
                  paste0("ΔC = +",interval(pr$delta_C,pr$delta_C_lower,pr$delta_C_upper,5)),
                  interval(pr$cNRI,pr$cNRI_lower,pr$cNRI_upper,4),
                  interval(100*pr$IDI,100*pr$IDI_lower,100*pr$IDI_upper,3),
                  paste("LR χ² =",number(pr$LR_chisq)),
                  paste("P =",number(c(pr$delta_C_p,pr$LR_p)[c(pr$delta_C_p,pr$LR_p)>=.001],3))))
has_counts("FigS3",c(incident$n,incident$events))
kh <- subset(archive$pillar1_survival_meta,endpoint=="cvd" & model=="M2" & exposure=="pef_dec10" &
               population=="all" & cohort %in% c("REML_MICE_modified_knha","REML_CC_modified_knha"))
check(nrow(kh)==2L,"Missing modified intervals")
has_text("FigS3",ratio_ci(kh))
risks <- subset(archive$table_s8_standardized_risks,population %in%
                 c("all_lung_disease_free_5","confirmed_where_measured_5") & scenario!="0_Natural")
check(nrow(risks)==16L,"Missing standardized risks")
has_counts("FigS4",c(risks$n,range(subset(archive$pillar4_gformula_and_proteomics,analysis=="olink")$n)))
has_text("FigS4",c("UKHLS serum Olink","Olink serum protein NPX"))
check(!grepl("plasma",pdf_text[["FigS4"]],ignore.case=TRUE),"FigS4 incorrect specimen matrix")
has_text("FigS4",c("Shift PEF ≥80%","Shift PEF ≥90%","Lifestyle only (active + quit)",
                  "Joint PEF ≥80% + lifestyle"),4)
has_text("FigS4",c("Exploratory 10-year log(hsCRP) decomposition",chartr("-","−",risks$RD_per_1000_95_CI)))

indirect <- subset(archive$table_s9_biomarkers_mediation_olink,analysis=="exploratory_mediation" &
                   marker=="log_crp" & horizon_years==10 & cohort %in% c("CHARLS+HRS+ELSA+UKHLS","ELSA+UKHLS"))
check(nrow(indirect)==2,"Incomplete indirect risk differences")
has_text("FigS4",gsub(" to ","–",indirect$indirect_RD_per_1000_95_CI,fixed=TRUE))

# Test native JPEG density, PDF page dimensions and the full publication palette.
palette <- c("#1F242B","#525A65","#C5BFB5","#F7F4EF","#16263A","#FFFFFF",
             "#0072B5","#E18727","#6F99AD","#BC3C29","#20854E","#7876B1")
colours <- col2rgb(palette)
seen <- rep(FALSE, length(palette))
for (i in seq_along(ids)) {
  jpg <- file.path(root,paste0(ids[i],".jpg"))
  h <- as.integer(readBin(jpg,"raw",n=128))
  check(h[7:10]==c(69,120,105,102) & h[13:14]==77,jpg," unexpected EXIF encoding")
  u <- function(i,k) sum(h[i+seq_len(k)-1]*256^rev(seq_len(k)-1))
  tags <- 23+12*(seq_len(u(21,2))-1L)
  check(identical(vapply(tags,u,numeric(1),k=2L),c(282,283,296)),jpg," unexpected EXIF tags")
  loc <- function(code) tags[match(code,vapply(tags,u,numeric(1),k=2L))]
  check(u(loc(296)+8,2)==2,jpg," incorrect resolution unit")
  for (t in c(282,283)) {
    i0 <- 13+u(loc(t)+8,4)
    check(u(i0,4)/u(i0+4,4)==400,jpg," incorrect density")
  }
  pdf <- file.path(root,paste0(ids[i],".pdf"))
  box <- pdftools::pdf_pagesize(pdf)
  check(abs(c(box$width,box$height)-c(width[i],height[i])*72/25.4)<1.01,pdf," incorrect page size")
  img <- pdftools::pdf_render_page(pdf, dpi=120)
  check(img[1:3,c(1,dim(img)[2]),c(1,dim(img)[3])]==as.raw(255),pdf," non-white PDF corner")
  if(ids[i]==ga) {
    check(img[1:3,c(1,dim(img)[2]),]==as.raw(255),pdf," non-white left or right edge")
    check(img[1:3,,c(1,dim(img)[3])]==as.raw(255),pdf," non-white top or bottom edge")
    card <- card_samples(120)
    check(img[cbind(rep(1:3,length(card$x)),rep(card$x,each=3),rep(card$y,each=3))]==as.raw(255),pdf," non-white abstract card")
    rgb <- matrix(as.integer(img),nrow=4L)[1:3,,drop=FALSE]
    check(sum(colSums(abs(rgb-col2rgb("#F7F4EF")[,1]))<6)<30,pdf," unexpected tinted subsection")
  }
  ix <- c(1L,which(as.vector(img[1,,]) != as.raw(255)))
  rgb <- matrix(as.integer(img),nrow=4L)[1:3,ix,drop=FALSE]
  for(k in seq_along(seen)) seen[k] <- seen[k] || any(colSums(abs(rgb-colours[,k]))<6)
}
check(all(seen),"Missing palette colour(s) in the rendered set: ",paste(palette[!seen],collapse=", "))
cat("All 22 files passed size, density, source and colour checks.\n")
