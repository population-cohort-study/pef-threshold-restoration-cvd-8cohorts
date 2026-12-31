# Stage 2 | Publication graphics from archived estimates.
# Run from the project root with R 4.5.1, ragg, jsonlite and Rtools qpdf. All drawing coordinates are in mm
# measured from the top left. Text and line sizes are in typographic points.
# Use a Windows UTF-8 locale for consistent Arial glyph metrics and ordering.
if (.Platform$OS.type=="windows") {
  for(category in c("LC_CTYPE","LC_COLLATE","LC_TIME","LC_MONETARY"))
    stopifnot(nzchar(Sys.setlocale(category,"English_United States.utf8")))
}
library(grid)
options(stringsAsFactors = FALSE, scipen = 99, OutDec = ".")
ink <- "#1F242B"
muted <- "#525A65"
rule <- "#C5BFB5"
tint <- "#F7F4EF"
navy <- "#16263A"
white <- "#FFFFFF"
blue <- "#0072B5"
slate <- "#6F99AD"
ochre <- "#E18727"
red <- "#BC3C29"
green <- "#20854E"
violet <- "#7876B1"
alpha <- function(col, a) adjustcolor(col, alpha.f = a)

readres <- function(name) {
  stopifnot(grepl("^[a-zA-Z0-9_]+$", name))
  read.csv(file.path("results", paste0(name, ".csv")), check.names = FALSE,
           na.strings = c("", "NA"), fileEncoding = "UTF-8-BOM")
}
one <- function(d) {
  if (nrow(d) != 1L) stop("Expected one result in ", deparse(substitute(d)), ", got ", nrow(d))
  d
}
num <- function(x,k=2) sub("^-", "−", sprintf("%.*f", k, x + 0))
count <- function(x) formatC(x, format="f", digits=0, big.mark=",")
ci <- function(est,lo,hi,k=2) paste0(num(est,k), " (", num(lo,k),
  ifelse(lo < 0," to ","–"), num(hi,k), ")")
pv <- function(p,k=3) ifelse(p < 0.001, "<0.001", num(p,k))
map <- function(lim,range,log=FALSE) {
  force(lim); force(range)
  if(log) stopifnot(all(lim>0))
  trans <- if (log) base::log else identity
  z <- trans(lim)
  f <- function(x) range[1] + diff(range) * (trans(x)-z[1])/diff(z)
  attr(f,"domain") <- lim
  f
}
mm <- function(x) unit(x, "mm")
yy <- function(y) unit(1,"npc") - mm(y)
pen <- function(col,lw,lt=1,fill=NA)
  gpar(col=col,lwd=lw*96/72,lty=lt,fill=fill,lineend="butt",linejoin="round")
txt <- function(x,y,s,size=7,col=ink,align="left",bold=FALSE,maxw=Inf,rot=0,italic=FALSE) {
  if(length(s)!=1L || isTRUE(is.na(s))) stop("Missing or ambiguous label at ",x,", ",y)
  if(grepl("\n",s,fixed=TRUE)) {
    lines <- strsplit(s,"\n",fixed=TRUE)[[1]]
    offsets <- (seq_along(lines)-(1+length(lines))/2)*size*25.4/72*1.16
    for(i in seq_along(lines))
      txt(x,y+offsets[i],lines[i],size,col,align,bold,maxw,rot,italic)
    return(invisible(NULL))
  }
  face <- 1L + as.integer(bold) + 2L*as.integer(italic)
  g <- textGrob(s,mm(x),yy(y),just=c(align,"centre"),rot=rot,
                gp=gpar(col=col,fontfamily="Arial",fontsize=size,fontface=face,lineheight=1.10))
  if(is.finite(maxw)) {
    w <- if(abs(rot)==90) convertHeight(grobHeight(g),"mm",TRUE) else
      convertWidth(grobWidth(g),"mm",TRUE)
    if(w > maxw) {
      if(qa$id=="Graphical_Abstract" && size*maxw/w < 8)
        stop("Abstract label exceeds available width: ",s)
      g$gp$fontsize <- size * maxw / w
    }
  }
  if(qa$id == "Graphical_Abstract")
    stopifnot(g$gp$fontsize>=8,g$gp$fontsize<=9.6,g$gp$fontfamily=="Arial",italic==identical(s,"P"))
  # Record the device's final glyph extents for a second, raster-aware check.
  dx <- convertWidth(grobWidth(g),"mm",TRUE)
  dy <- convertHeight(grobHeight(g),"mm",TRUE)
  x0 <- x - if(rot!=0 || align=="center") dx/2 else if(align=="right") dx else 0
  stopifnot(g$gp$fontsize>=5, x0>=0, y-dy/2>=0, x0+dx<=qa$width, y+dy/2<=qa$height)
  qa$labels[[length(qa$labels)+1L]] <- data.frame(x=x0,y=y-dy/2,r=x0+dx,b=y+dy/2,text=s,fontsize=g$gp$fontsize)
  # Keep independently positioned labels separate even when their styles match.
  if (names(dev.cur()) == "cairo_pdf") grid.group(g, coords=FALSE) else grid.draw(g)
}
panel <- function(label,x,y) {
  qa$anchors[[label]] <- c(x,y)
  txt(x+1.5,y+2,label,10,ink,"center",TRUE)
}
seg <- function(x,y,x2,y2,col=rule,lw=.6,lt=1)
  grid.segments(mm(x),yy(y),mm(x2),yy(y2),gp=pen(col,lw,lt))
path <- function(x,y,col=ink,lw=1,lt=1)
  grid.lines(mm(x),yy(y),gp=pen(col,lw,lt))
rect <- function(x,y,w,h,fill=tint,col=NA,lw=.6)
  grid.rect(mm(x),yy(y),mm(w),mm(h),just=c("left","top"),gp=pen(col,lw,fill=fill))
dot <- function(x,y,col=ink,r=.85,shape=16,fill=col,lw=.8) {
  # Match symbol diameters across devices, including open and filled markers.
  grid.points(mm(x),yy(y),pch=shape,size=mm(2*r/.75),gp=pen(col,lw,fill=fill))
}
axisx <- function(f,y,ticks,labels=num(ticks,0),title=NULL,size=6.5,
                  lim=range(ticks),title_size=7) {
  seg(f(lim[1]),y,f(lim[2]),y,ink,.65)
  seg(f(ticks),y,f(ticks),y+1,ink,.55)
  for(i in seq_along(ticks)) txt(f(ticks[i]),y+3,labels[i],size,muted,"center")
  if(!is.null(title)) txt(mean(f(lim)),y+7.3,title,title_size,ink,"center")
}
axisy <- function(f,x,ticks,labels=num(ticks,0),title=NULL,size=6.5,
                  lim=range(ticks),title_size=7,offset=9) {
  seg(x,f(lim[1]),x,f(lim[2]),ink,.65)
  seg(x-1,f(ticks),x,f(ticks),ink,.55)
  for(i in seq_along(ticks)) txt(x-1.8,f(ticks[i]),labels[i],size,muted,"right")
  if(!is.null(title)) txt(x-offset,mean(f(lim)),title,title_size,ink,"center",rot=90)
}
whisk <- function(f,y,est,lo,hi,col=red,shape=22,r=.85,fill=col,lw=.8) {
  dom <- attr(f,"domain")
  stopifnot(is.finite(c(est,lo,hi)), lo <= est, est <= hi,
            lo >= dom[1]-1e-8, hi <= dom[2]+1e-8)
  seg(f(lo),y,f(hi),y,col,lw)
  seg(f(c(lo,hi)),y-.68*r,f(c(lo,hi)),y+.68*r,col,lw)
  dot(f(est),y,col,r,shape,fill,lw)
}



# The spline, incidence and trajectory panels use separate archived grids.
# Draw only defined intervals. At half a year two zero-event strata have
# a saved zero incidence and missing interval, so no interval is drawn there.
band <- function(x,y1,y2,col) {
  ok <- is.finite(y1)&is.finite(y2)
  for(idx in split(which(ok),cumsum(!ok)[ok])) if(length(idx)>1)
    grid.polygon(mm(c(x[idx],rev(x[idx]))), yy(c(y1[idx],rev(y2[idx]))),
                 gp=gpar(fill=col,col=NA))
}
linekey <- function(x,y,label,col,lt=1,size=7,maxw=Inf,lw=1.3) {
  seg(x,y,x+5.5,y,col,lw,lt)
  txt(x+7,y,label,size,ink,maxw=maxw)
}
# An italic P with upright operators, qualifiers and values.
ptext <- function(x,y,p,qualifier="",size=7,k=3) {
  suffix <- if(startsWith(as.character(p),"<")) sub("<"," < ",p) else
    if(as.numeric(p)<.001) " < 0.001" else paste0(" = ",num(as.numeric(p),k))
  txt(x,y,"P",size,ink,italic=TRUE)
  txt(x+size*.36,y,paste0(qualifier,suffix),size)
}
pef_levels <- c("≥100%","80–99%","60–79%","<60%")
states4 <- c("Persistently normal","Recovered to normal","Newly declined","Persistently impaired")
transitions <- c("≥80% → ≥80%","<80% → ≥80%","≥80% → <80%","<80% → <80%")
state_cols <- c(blue,green,ochre,red)
km_grid <- function(land) {
  d <- readres("figure_km_curves_and_risktable")
  d <- if(land) subset(d,design=="land" & exposure=="pef_traj4" & year<=12) else
    subset(d,design=="inc" & exposure=="pef_cat4" & year<=15)
  cats <- if(land) c("0_Persistent_Normal","1_Recovered_to_Normal","2_Incident_Decline",
                     "3_Persistent_Impaired") else c("0_Preserved_100plus","1_Mild_80_99",
                                                        "2_Moderate_60_79","3_Reduced_lt60")
  stopifnot(setequal(d$category,cats),!anyDuplicated(d[c("category","year")]))
  lapply(cats,function(g) {
    z <- d[d$category==g,]
    z[order(z$year),]
  })
}
incidence_plot <- function(land,x1,x2,y1,y2,risk_left=NULL,mini=FALSE) {
  km <- km_grid(land)
  cols <- if(land) state_cols else c(blue,slate,ochre,red)
  years <- seq(0,if(land) 12 else 15,3)
  fx <- map(range(years),c(x1,x2))
  fy <- map(c(0,40),c(y2,y1))
  # A stairstep at each saved follow-up time, without smoothing event times.
  for(i in 1:4) {
    z <- km[[i]]
    j <- rep(seq_len(nrow(z)),each=2)
    xi <- fx(z$year[j[-1]])
    j <- j[-length(j)]
    band(xi,fy(100*z$incidence_lower[j]),fy(100*z$incidence_upper[j]),alpha(cols[i],.12))
  }
  styles <- c("solid","42","62","solid")
  for(i in 1:4) {
    z <- km[[i]]
    j <- rep(seq_len(nrow(z)),each=2)
    path(fx(z$year[j[-1]]),fy(100*z$incidence[j[-length(j)]]),cols[i],if(mini) .94 else 1.18,styles[i])
    dot(x2,fy(tail(z$incidence,1)*100),cols[i],if(mini) .45 else .62,c(21,23,24,22)[i])
  }
  axisx(fx,y2,if(mini) c(0,6,12) else years,
        title=if(land) "Time after landmark (years)" else "Follow-up time (years)",
        size=if(mini) 8 else 6.8,title_size=if(mini) 8 else 7.3)
  axisy(fy,x1,seq(0,40,if(mini) 20 else 10),
        title=if(mini) "CVD incidence (%)" else "Cumulative incidence of CVD (%)",
        size=if(mini) 8 else 6.8,title_size=if(mini) 8 else if(land) 6.85 else 7.3,offset=if(mini) 8.4 else 7.5)
  if(!is.null(risk_left)) {
    txt(risk_left,y2+12.6,"Number at risk",7,bold=TRUE)
    seg(risk_left,y2+15,x2+4,y2+15)
    for(i in 1:4) {
      y <- y2+18.3+(i-1)*4.4
      z <- km[[i]]
      at <- z$n_at_risk[match(years,z$year)]
      stopifnot(all(is.finite(at)))
      dot(risk_left+1,y,cols[i],.67,c(21,23,24,22)[i])
      txt(risk_left+3.4,y,if(land) states4[i] else pef_levels[i],6.65)
      for(j in seq_along(years)) txt(fx(years[j]),y,count(at[j]),6.6,muted,"center")
    }
  }
}
calibration <- function() {
  d <- subset(readres("spirometry_calibration_summary"), exposure=="pef_cat4")
  cohorts <- c("ELSA","UKHLS","NHANES","KNHANES","LASI")
  d <- d[order(match(d$cohort,cohorts),d$category),]
  stopifnot(nrow(d)==20, all(table(d$cohort)==4),all(d$gold_ge70_n+d$gold_lt70_n==d$n),
            all(d$lln_ge_n+d$lln_lt_n==d$n),all(abs(d$gold_ge70_pct+d$gold_lt70_pct-100)<1e-7),
            all(d$lln_ge_pct>=0 & d$lln_ge_pct<=100))
  # The fixed-ratio and LLN cutoffs are independent indicators.
  panel("A",3,2)
  txt(4,10,"Cohort",6.9,bold=TRUE)
  txt(26,10,"PEF",6.9,bold=TRUE)
  fx <- map(c(0,100),c(43,132))
  txt(44,5,paste0("N = ",count(sum(d$n))),7,muted,bold=TRUE)
  for(i in 1:3) {
    x <- c(69,106,145)[i]
    if(i==3) dot(x,5,green,.89,23) else rect(x-1.2,4,2.7,2,c(blue,violet)[i])
    txt(x+2.8,5,c("FEV1/FVC ≥ 0.70","FEV1/FVC < 0.70","FEV1/FVC ≥ LLN")[i],7)
    txt(c(144,161,179)[i],10,c("n","≥0.70 (%)","≥LLN (%)")[i],6.8,ink,"right",TRUE)
  }
  seg(3,12.3,180,12.3)
  for(h in 1:5) {
    y0 <- 14.15+(h-1)*12.13
    if(h%%2==0) rect(3,y0-1.5,177,12.12)
    txt(4,y0+4.45,cohorts[h],7,bold=TRUE)
    for(j in 1:4) {
      y <- y0+(j-1)*2.98
      a <- d[(h-1)*4+j,]
      txt(26,y,pef_levels[j],6.45)
      rect(fx(0),y-.95,fx(a$gold_ge70_pct)-fx(0),1.9,blue)
      rect(fx(a$gold_ge70_pct),y-.95,fx(100)-fx(a$gold_ge70_pct),1.9,violet)
      dot(fx(a$lln_ge_pct),y,white,.92,23,green,.60)
      vals <- c(count(a$n),num(a$gold_ge70_pct,1),num(a$lln_ge_pct,1))
      for(k in 1:3) txt(c(144,161,179)[k],y,vals[k],6.55,ink,"right")
    }
  }
  axisx(fx,74,seq(0,100,20),title="Proportion of participants without diagnosed lung disease (%)")
}
spline_plot <- function(mini=FALSE,x1=14,x2=87,y1=104,y2=147) {
  xmax <- if(mini) 140 else 155
  d <- subset(readres("figure_rcs_curve"),pef_pct_pred>=40 & pef_pct_pred<=xmax)
  t <- readres("rcs_tests")
  m <- subset(d,cohort=="Pooled_MICE")
  cc <- subset(d,cohort=="Pooled_core_CC")
  t1 <- one(subset(t,cohort=="Pooled_MICE"))
  t2 <- one(subset(t,cohort=="Pooled_core_CC"))
  xr <- c(40,xmax)
  yr <- if(mini) c(.87,1.32) else c(.82,1.22)
  fx <- map(xr,c(x1,x2))
  fy <- map(yr,c(y2,y1))
  stopifnot(all(diff(m$pef_pct_pred)>0),all(m$upper<=yr[2]),all(m$lower>=yr[1]))
  seg(x1,fy(1),x2,fy(1),rule,.65,2)
  band(fx(m$pef_pct_pred),fy(m$lower),fy(m$upper),alpha(red,.16))
  path(fx(m$pef_pct_pred),fy(m$estimate),red,if(mini) 1.35 else 1.9)
  if(!mini) path(fx(cc$pef_pct_pred),fy(cc$estimate),blue,1.1,"53")
  ref <- one(subset(m,pef_pct_pred==reference))
  dot(fx(ref$reference),fy(ref$estimate),white,1.12,21,red,.7)
  if(mini) {
    axisx(fx,y2,c(40,80,100,140),title="PEF (% predicted)",size=8,lim=xr,title_size=8)
    yt <- c(.9,1.1,1.3)
    axisy(fy,x1,yt,num(yt,1),"HR (95% CI)",8,yr,8,9)
  } else {
    linekey(5,92,paste0("Pooled MICE (N = ",count(m$n[1]),")"),red,size=6.7,lw=1.8)
    linekey(46,92,paste0("Complete-case (N = ",count(cc$n[1]),")"),blue,"53",6.7)
    ptext(9,98,t1$p_overall,"overall",6.75)
    ptext(35,98,t1$p_nonlinear,"non-linear",6.75,2)
    txt(59,98,paste0("(MICE) / ",num(t2$p_nonlinear,2)," (CC)"),6.75)
    yt <- seq(.9,1.2,.1)
    axisy(fy,x1,yt,num(yt),"Adjusted hazard ratio for incident CVD (95% CI)",6.6,yr,6.7,9.6)
    knots <- unlist(t1[c("knot05","knot35","knot65","knot95")])
    seg(fx(knots),y2,fx(knots),y2-2.1,ink,.75)
    seg(x1,y2,x2,y2,ink,.65)
    txt(x1,151,"Cohort-specific complete-case curves",6.65,muted,bold=TRUE)
    gy <- map(c(.82,1.62),c(173,158))
    seg(x1,gy(1),x2,gy(1),rule,.6,2)
    sites <- c("CHARLS","ELSA","HRS","SHARE","UKHLS")
    for(i in 1:5) {
      a <- d[d$cohort==sites[i],]
      col <- c(slate,muted,slate,muted,slate)[i]
      lt <- c(1,2,3,1,4)[i]
      kx <- x1+c(0,16.5,30,43,58.5)[i]
      seg(kx,154.8,kx+4,154.8,col,.7,lt)
      txt(kx+5,154.8,sites[i],6,muted)
      path(fx(a$pef_pct_pred),gy(a$estimate),col,.55,lt)
    }
    axisy(gy,x1,c(1,1.5),c("1.0","1.5"),"HR",lim=attr(gy,"domain"),offset=9.6)
    axisx(fx,173,c(40,60,80,100,120,140,155),title="Baseline PEF (% predicted)",title_size=7.3)
  }
}
Fig1 <- function() {
  calibration()
  panel("B",3,84)
  panel("C",94,84)
  spline_plot()
  for(i in 1:4) linekey(c(97,138)[1+(i-1)%%2],if(i<3) 92 else 98,
                         paste(pef_levels[i],"predicted"),c(blue,slate,ochre,red)[i],
                         c("solid","42","62","solid")[i],6.8)
  incidence_plot(FALSE,114,175,104,149,95)
}


# Two-wave transitions and their corresponding absolute and relative risks.
transition_panel <- function() {
  km <- km_grid(TRUE)
  n <- vapply(km,function(z) one(subset(z,year==0))$n_at_risk,numeric(1))
  d <- do.call(rbind,lapply(km,function(z) one(subset(z,year==10))))
  txt(110,10,"Baseline PEF",7,bold=TRUE)
  txt(129,10,"Reassessment ≥80%",6.7,muted,"left",TRUE,maxw=24)
  txt(178,10,"Reassessment <80%",6.7,muted,"right",TRUE,maxw=24)
  for(i in 1:2) {
    j <- c(i,i+2)
    pct <- 100*n[j]/sum(n[j])
    y <- 16+(i-1)*12.7
    txt(110,y,if(i==1) "≥80%" else "<80%",7,bold=TRUE)
    txt(110,y+4.4,paste0("n = ",count(sum(n[j]))),6.5,muted)
    x <- c(129,129+49*pct[1]/100,178)
    for(k in 1:2) {
      rect(x[k],y-1.4,diff(x)[k],2.8,state_cols[j[k]])
      txt(if(k==1) 129 else 178,y+4.4,paste0(count(n[j[k]])," (",num(pct[k],1),"%)"),
          6.75,ink,if(k==1) "left" else "right")
    }
  }
  seg(110,39,179,39)
  txt(110,44,"Phenotype",6.8,bold=TRUE)
  txt(179,44,"10-year CVD incidence, % (95% CI)",6.8,ink,"right",TRUE)
  fx <- map(c(20,30),c(136,158))
  for(i in 1:4) {
    y <- 50+7*(i-1)
    a <- 100*unlist(d[i,c("incidence","incidence_lower","incidence_upper")])
    if(i%%2==0) rect(109.8,y-3.3,70,6.6)
    txt(110,y,states4[i],6.5,maxw=24.5)
    whisk(fx,y,a[1],a[2],a[3],state_cols[i],c(21,23,24,22)[i],.9)
    txt(179,y,ci(a[1],a[2],a[3],1),6.35,ink,"right",maxw=20.7)
  }
  axisx(fx,76,c(20,25,30),title="Incidence (%)",size=6.35)
}
landmark_forest <- function() {
  d <- subset(readres("pillar2_landmark_evolution"), model=="M2" & exposure=="pef_traj4")
  pooled <- one(subset(readres("table3_landmark_cvd"),contrast=="Recovered vs persistently impaired"))
  stopifnot(pooled$n==sum(vapply(km_grid(TRUE),function(x) x$n_at_risk[1],numeric(1))))
  terms <- c("1_Recovered_to_Normal","2_Incident_Decline","3_Persistent_Impaired",
             rep("Recovered_vs_Persistent_Impaired",8))
  sites <- c("CHARLS","ELSA","HRS","SHARE")
  get_track <- function(mult) {
    stratified <- if(mult) "Pooled_MICE" else "Pooled_core_CC"
    cohorts <- c(rep(stratified,3),sites,stratified,
                 if(mult) "REML_MICE_landmark" else "REML_core_CC",
                 if(mult) "REML_MICE_modified_knha" else "REML_CC_modified_knha",
                 stratified)
    primary <- subset(d, population=="all")
    spline_lag <- subset(d, population=="baseline_spline_lag")
    method <- if(mult) "MICE_m20" else "Complete_Case"
    do.call(rbind,lapply(seq_along(terms),function(i) {
      z <- if(i==11) spline_lag else primary
      one(z[z$term==terms[i] & z$cohort==cohorts[i] & z$track==method,])
    }))
  }
  m <- get_track(TRUE)
  cc <- get_track(FALSE)
  stopifnot(all(m$n[8]==pooled$n),cc$n[8]==pooled$n_CC,
            all(c(m$lower,cc$lower)>.5),all(c(m$upper,cc$upper)<1.3))
  labs <- c(states4[-1],sites,"Pooled stratified Cox",paste0("REML (I² = ",num(m$I2[9],1),"%)"),
            "Modified Knapp–Hartung","Baseline spline + lag")
  panel("C",3,88)
  txt(4,96,"Phenotype / cohort",7,bold=TRUE)
  txt(55,96,"n / events",7,ink,"right",TRUE)
  dot(61,96,red,.79,22)
  dot(63.9,96,green,.79,23)
  txt(66.2,96,paste0("MICE (m = ",m$m[1],")"),6.7)
  dot(87,96,blue,.79,21,white)
  txt(89,96,"Complete-case",6.7)
  for(j in 1:2) {
    x <- c(133,170)[j]
    txt(x,96,if(j==1) "MICE HR (95% CI)" else "CC HR (95% CI)",7,ink,"right",TRUE)
    txt(x+9.8,96,"P",7,ink,"right",TRUE,italic=TRUE)
  }
  seg(3,99,180,99)
  txt(4,102.6,"Pooled stratified Cox model",7.2,bold=TRUE)
  totals <- function(n,e) paste(count(n),count(e),sep=" / ")
  txt(179.8,102.6,paste0("MICE   ",totals(pooled$n,pooled$events),
                           "      Complete-case   ",totals(pooled$n_CC,pooled$events_CC)),6.8,muted,"right")
  fx <- map(c(.5,1.30),c(60,108),TRUE)
  full <- subset(readres("figure_km_curves_and_risktable"),design=="land" & exposure=="pef_traj4")
  strata <- vapply(km_grid(TRUE),function(x) x$category[1],character(1))
  at <- full$n_at_risk[match(strata,ifelse(full$year==0,full$category,NA))]
  events <- vapply(strata,function(g) sum(full$n_event[full$category==g]),numeric(1))
  stopifnot(sum(at)==pooled$n,sum(events)==pooled$events)
  txt(4,108,states4[1],7)
  txt(55,108,totals(at[1],events[1]),6.6,muted,"right")
  for(x in c(133,170)) txt(x,108,"Reference",6.9,muted,"right")
  dot(fx(1),108,blue,.8,23)
  seg(3,130.6,180,130.6)
  txt(4,134.2,"Recovered to normal vs persistently impaired",7.25,bold=TRUE)
  yrow <- c(114,120,126,seq(140,182,6))
  stopifnot(length(yrow)==length(labs),nrow(m)==length(yrow),nrow(cc)==length(yrow))
  for(i in seq(1,length(yrow),2)) rect(3,yrow[i]-3,177,6)
  for(ys in list(c(110,129),c(137,186))) seg(fx(1),ys[1],fx(1),ys[2],rule,.65,2)
  for(i in seq_along(yrow)) {
    y <- yrow[i]
    txt(4,y,labs[i],6.95,bold=i>=8,maxw=28)
    if(i>=4) {
      txt(55,y-1.31,totals(m$n[i],m$events[i]),6.2,ink,"right")
      txt(55,y+1.31,totals(cc$n[i],cc$events[i]),6.2,blue,"right")
    } else txt(55,y,totals(at[i+1],events[i+1]),6.6,muted,"right")
    for(j in 1:2) {
      a <- if(j==1) m[i,] else cc[i,]
      col <- if(j==2) blue else if(i==1 || i>=8) green else red
      whisk(fx,y+c(-1,1)[j],a$estimate,a$lower,a$upper,col,if(col==green) 23 else c(22,21)[j],
            if(i>=8) .84 else .73,if(j==1) col else white)
      x <- c(133,170)[j]
      txt(x,y,ci(a$estimate,a$lower,a$upper,3),6.6,ink,"right",i>=8,maxw=24.5)
      txt(x+9.8,y,pv(a$p),6.5,ink,"right")
    }
  }
  axisx(fx,186,c(.5,.6,.7,.8,1,1.3),num(c(.5,.6,.7,.8,1,1.3),1),title="Adjusted hazard ratio (95% CI)")
}
Fig2 <- function() {
  panel("A",3,2)
  panel("B",109.8,2)
  for(i in 1:4)
    linekey(c(4,54)[1+(i-1)%%2],if(i<3) 9 else 13.6,
            paste0(states4[i]," (",transitions[i],")"),state_cols[i],c("solid","42","62","solid")[i],6.45,41)
  incidence_plot(TRUE,36,99,18,52.6,4)
  transition_panel()
  landmark_forest()
}


# Graphical abstract. The overview gives one primary population per cohort.
# Do not add the overlapping calibration and landmark samples to this total.
# The four cards share one set of top-left coordinates and dimensions (mm).
abstract_zones <- list(anchor=c(2.5,2.5,46,120),incident=c(51.5,2.5,61.5,65),
                       landmark=c(116,2.5,61.5,65),trajectory=c(51.5,70,126,52.5))

# Sample smooth cubic contours as vector paths on both drawing devices.
cardiopulmonary <- function() {
  curve <- function(points,col=blue,lw=1,fill=NA) {
    p <- matrix(points,ncol=2,byrow=TRUE)
    stopifnot((nrow(p)-1)%%3==0)
    u <- seq(0,1,length.out=19)
    b <- cbind((1-u)^3,3*(1-u)^2*u,3*(1-u)*u^2,u^3)
    v <- do.call(rbind,lapply(seq(1,nrow(p)-1,3),function(i) b %*% p[i:(i+3),]))
    if(is.na(fill)) path(v[,1],v[,2],col,lw) else
      grid.polygon(mm(v[,1]),yy(v[,2]),gp=pen(col,lw,fill=fill))
  }
  # Trachea and cartilaginous rings.
  rect(21.4,7.2,2.2,7.6,alpha(blue,.12))
  for(y in seq(7.5,13.5,1.2)) seg(21.4,y,23.6,y,slate,.55)
  path(c(21.4,21.4,18.5),c(7.1,13.9,17.1),blue,.95)
  path(c(23.6,23.6,26.5),c(7.1,13.9,17.1),blue,.95)
  path(c(19.2,22.5,25.8),c(18,15.2,18),blue,.93)
  # Apices, curved diaphragmatic margins and the cardiac notch.
  curve(c(19.3,16.9, 19.5,14.8,19.7,10.5,17.7,10.5,
          14.3,10.5,10.7,17.9,10.7,24.6, 10.7,29.5,12.3,29.4,15.4,28,
          18.6,26.5,20.9,27.4,20.6,23.2, 20.3,21.1,18.9,19.9,19.3,16.9),
        fill=alpha(blue,.12))
  curve(c(25.7,16.9, 25.5,14.8,25.3,10.5,27.3,10.5,
          30.9,10.5,34.3,18,34.3,24.6, 34.3,29.4,32.7,29.5,29.6,28,
          27.5,27,27.9,26.1,28.3,24.6, 29.3,21,26,20.1,25.7,16.9),
        fill=alpha(blue,.12))
  for(side in c(-1,1)) {
    branch <- function(dx,y,lw) path(22.5+side*dx,y,blue,lw)
    curve(c(22.5+side*3.6,17.2,22.5+side*6.1,19,
            22.5+side*5.9,19.2,22.5+side*7.2,23.5),blue,.95)
    branch(c(5.6,6.3,6.5),c(19,16.5,14.3),.7)
    branch(c(6.3,7.8),c(16.5,15.7),.6)
    branch(c(5.6,8,9.3),c(19,18.7,17.7),.68)
    branch(c(6.6,8.6,9.8),c(21.8,21.7,20.2),.62)
    branch(c(7.2,9.5),c(23.5,25.6),.66)
    branch(c(7.2,6.7),c(23.5,25.8),.62)
  }
  path(c(16.9,17.3,18.6),c(18.9,21.8,24.4),blue,.72)
  path(c(17.3,16.2),c(21.8,23.6),blue,.6)
  # Heart and outflow tract, anterior to the lower airways.
  curve(c(22.6,21.7,21.8,17,25.9,16.6,25.7,20.5),red,1)
  seg(c(23.2,24.1,25.1),c(18.6,18.2,18.6),c(23,24.1,25.3),c(17.5,17.1,17.6),red,.85)
  heart <- c(23.6,21.4,22.2,18.7,18.7,19.5,19.4,22.7,
             20,25.4,23.6,27,26.4,27.6,27.9,25.5,28.8,21.5,26.7,20.3,
             25.8,19.7,24.4,20.2,23.6,21.4)
  curve(heart,NA,1,white)
  curve(heart,red,1,alpha(red,.16))
  curve(c(23.6,21.4,23.4,23.4,25.3,23.6,25.1,25.5),red,.65)
  # A rapid rise and slower fall in expiratory flow.
  curve(c(25.1,9.1,29,9.1,29.6,9.3,31,8,
          33.8,5.4,34.6,12.4,40.5,12.4,41.7,12.4,42.5,12.4,43.7,12.4),blue,1.15)
  path(c(42.1,44,42.1),c(11,12.4,13.8),blue,1.1)
  curve(c(32.7,11.1,34,13.2,36,14.9,39.7,14.9),slate,.8)
}

graph_anchor <- function(f,incident,landmark,matched) {
  o <- readres("table_s3_cohort_overview_8cohorts")
  countries <- readres("country_and_denominator_summary")
  stopifnot(nrow(o)==8L,!anyDuplicated(o$cohort),setequal(o$cohort,f$cohort),
            sum(o$n)==sum(countries$primary_sample_n),
            length(unique(countries$total_distinct_countries))==1L,
            incident$n==sum(f$inc,na.rm=TRUE),landmark$n==sum(f$land,na.rm=TRUE))
  cardiopulmonary()
  mid <- 25.5
  txt(mid,34.7,paste(nrow(o),"Cohorts ·",countries$total_distinct_countries[1],"Countries"),8.3,navy,"center",TRUE)
  txt(mid,41.4,paste("N =",count(sum(o$n))),9.4,ink,"center",TRUE)
  txt(mid,48.3,"Adults aged ≥40 years",8,muted,"center")
  seg(5.5,55.5,45.5,55.5,rule,.55)

  data <- subset(readres("spirometry_calibration_summary"),exposure=="pef_lt80" & category=="1_Impaired_lt80")
  stopifnot(!anyDuplicated(data$cohort),setequal(data$cohort,f$cohort[which(f$cal>0)]))
  limits <- range(data$gold_ge70_pct)
  stopifnot(all(is.finite(limits)),min(limits)>0,max(limits)<100)
  txt(mid,60.4,paste0("Spirometry (",nrow(data)," cohorts)"),8.1,ink,"center",TRUE)
  txt(mid,65.5,paste("N =",count(sum(f$cal,na.rm=TRUE))),8,muted,"center")
  # The bar depicts the midpoint of the cohort range, not a pooled proportion.
  span <- 39*mean(limits)/100
  rect(6,70,span,3.2,blue)
  rect(6+span,70,39-span,3.2,alpha(slate,.28))
  txt(mid,77.2,paste(paste0(num(limits,1),"%"),collapse="–"),8.6,blue,"center",TRUE)
  txt(mid,81.9,"FEV1/FVC ≥0.70",8,ink,"center")
  txt(mid,86,"in PEF <80%",8,muted,"center")
  seg(5.5,89.5,45.5,89.5,rule,.55)
  sizes <- c(incident$n,landmark$n,matched$n)
  for(i in 1:3) {
    y <- c(96.6,105.9,115.2)[i]
    dot(9,y,c(red,green,blue)[i],1.13,c(22,23,21)[i])
    txt(13,y,paste(c("Incident:","2-Wave:","Matched:")[i],"N =",count(sizes[i])),8)
  }
  for(y in c(35,96.25)) {
    seg(48.5,y,51.25,y,navy,.85)
    path(c(50.2,51.3,50.2),y+c(-.94,0,.94),navy,.85)
  }
}

# Both scales and the plotted discontinuities refer to the same matched pairs.
matched_changes <- function(scale_id) {
  terms <- c("case_acute_cvd_jump","control_acute_cvd_jump","case_minus_control_acute_cvd_jump")
  rows <- function(name) {
    z <- subset(readres(name),analysis=="matched_segmented" & track=="Full_Minimal" &
                  cohort=="Pooled" & outcome_scale==scale_id & term %in% terms)
    stopifnot(nrow(z)==3L,setequal(z$term,terms),all(z$n==2*z$n_cases))
    z[match(terms,z$term),]
  }
  a <- rows("pillar3_discontinuous_trajectory")
  tab <- rows("table_s7_trajectories")
  estimates <- t(vapply(strsplit(gsub("[()]| to","",tab$change_95_CI)," "),as.numeric,numeric(3)))
  stopifnot(length(unique(a$n))==1L,length(unique(a$n_obs))==1L,
            all(tab$n==a$n),all(tab$n_obs==a$n_obs),
            all(abs(estimates-as.matrix(a[c("beta","lower","upper")]))<=.00051),
            all(as.character(tab$P)==pv(a$p)),abs(a$beta[1]-a$beta[2]-a$beta[3])<1e-8)
  a
}

graph_risk <- function(d,a,n_cohorts) {
  outcomes <- c("Heart failure","Stroke","Heart disease","Incident CVD")
  txt(54,8.2,paste("Incident CVD ·",n_cohorts,"cohorts"),8.2,ink,bold=TRUE)
  txt(110.5,8.2,paste(count(a$events),"events"),8,muted,"right")
  spline_plot(TRUE,63.7,109.2,13.7,30.6)
  seg(54,41,110.5,41,rule,.55)
  txt(54,44.4,"PEF <60% vs ≥100%",8,ink,bold=TRUE)
  txt(110.5,44.4,"HR (95% CI)",8,ink,"right",TRUE)
  fx <- map(c(.9,2.1),c(77.1,101.3),TRUE)
  seg(fx(1),46.7,fx(1),62.1,rule,.65,2)
  for(i in 1:4) {
    z <- one(d[d$outcome==outcomes[i],])
    est <- as.numeric(strsplit(gsub("[()]| to","",z$M2_MICE_HR_95_CI)," ")[[1]])
    y <- 48.5+3.8*(i-1)
    txt(54,y,if(i==4) "Composite CVD" else outcomes[i],8)
    whisk(fx,y,est[1],est[2],est[3],red,22,.74)
    txt(110.5,y,num(est[1]),8,ink,"right",TRUE)
  }
  axisx(fx,62.1,c(1,1.5,2),c("1.0","1.5","2.0"),size=8,lim=attr(fx,"domain"))
}
graph_landmark <- function(a) {
  for(i in 1:4) {
    x <- c(124,151)[1+(i-1)%%2]
    y <- if(i<3) 7.3 else 11.35
    seg(x,y,x+5.7,y,state_cols[i],1.35,c("solid","42","62","solid")[i])
    txt(x+7,y,c("≥80→≥80","<80→≥80","≥80→<80","<80→<80")[i],8,state_cols[i],bold=TRUE)
  }
  incidence_plot(TRUE,128.2,173.7,15.1,30.6,mini=TRUE)
  seg(118.5,41,175,41,rule,.55)
  d <- subset(readres("pillar2_landmark_evolution"),model=="M2" & track=="MICE_m20" &
                population=="all" & exposure=="pef_traj4" & term=="Recovered_vs_Persistent_Impaired")
  m <- one(subset(d,cohort=="Pooled_MICE"))
  r <- one(subset(d,cohort=="REML_MICE_modified_knha"))
  intervals <- c(a$M2_MICE_HR_95_CI,a$REML_MICE_modKH_HR_95_CI)
  txt(118.5,44.4,"<80→≥80 vs <80→<80",8,ink,bold=TRUE)
  txt(175,44.4,paste(count(a$events),"events"),8,muted,"right")
  fx <- map(c(.72,1.05),c(118.6,137.8))
  seg(fx(1),46.9,fx(1),60.7,rule,.7,2)
  for(i in 1:2) {
    z <- if(i==1) m else r
    y <- c(50.3,58.1)[i]
    whisk(fx,y,z$estimate,z$lower,z$upper,green,c(22,23)[i],.97)
    hr <- ci(z$estimate,z$lower,z$upper,3)
    stopifnot(hr==sub(" to ","–",intervals[i],fixed=TRUE))
    txt(140.1,y-1.72,c("Stratified Cox","Modified KH")[i],8,ink,bold=TRUE)
    txt(140.1,y+1.69,paste("HR",hr),8,maxw=35.5)
  }
  axisx(fx,60.7,c(.8,.9,1),c("0.8","0.9","1.0"),size=8,lim=attr(fx,"domain"))
  latest <- one(subset(readres("clinical_prediction_and_evalues"),analysis=="prediction" &
                         track=="Complete_Case" & endpoint=="landmark_beyond_latest"))
  t_latest <- one(subset(readres("table_s12_prediction_evalues"),!is.na(C_base) &
                           track=="Complete_Case" & endpoint=="landmark_beyond_latest"))
  stopifnot(pv(latest$delta_C_p)==t_latest$P_delta_C)
  txt(159.7,64.25,paste0("ΔC = ",sprintf("%+.5f",latest$delta_C)," ("),8,ink,"right")
  txt(160,64.25,"P",8,italic=TRUE)
  txt(162,64.25,paste0(" = ",t_latest$P_delta_C,")"),8)
}
graph_trajectory <- function(d) {
  trajectory_chart(51.5,74.8,76,45.8,mini=TRUE)
  seg(128.5,74,128.5,119.5,rule,.55)
  txt(153,76.6,"Excess drop at first report",8.2,ink,"center",TRUE)
  txt(153,82,paste(count(d$n_cases[1]),"pairs ·",count(d$n_obs[1]),"visits"),8,muted,"center")
  for(i in 1:2) {
    y <- c(92.1,108.1)[i]
    txt(154,y,paste0(num(d$beta[i]),c(" L/min","% pred")[i]),c(9.2,9)[i],red,"right",TRUE)
    ptext(157,y,d$p[i],size=8)
    txt(153,y+5.6,paste0("95% CI ",num(d$lower[i],2)," to ",num(d$upper[i],2)),8,muted,"center")
  }
}
Graphical_Abstract <- function() {
  for(i in seq_along(abstract_zones)) {
    z <- abstract_zones[[i]]
    rect(z[1],z[2],z[3],z[4],white,rule,.6)
    rect(z[1],z[2],z[3],if(i==1) 2 else 1.4,c(navy,red,green,blue)[i])
  }
  f <- readres("cohort_flow")
  extreme <- subset(readres("table2_incident_cvd"),startsWith(contrast,"<60%"))
  inc <- one(subset(extreme,outcome=="Incident CVD"))
  land <- one(subset(readres("table3_landmark_cvd"),contrast=="Recovered vs persistently impaired"))
  diff <- rbind(matched_changes("pef_lmin")[3,],matched_changes("pef_pct_pred")[3,])
  stopifnot(diff$n[1]==diff$n[2],diff$n_obs[1]==diff$n_obs[2])
  graph_anchor(f,inc,land,diff[1,])
  graph_risk(extreme,inc,sum(f$inc>0,na.rm=TRUE))
  graph_landmark(land)
  graph_trajectory(diff)
}

# Cohort estimates, endpoint contrasts and spirometric checks.
FigS3 <- function() {
  meta <- subset(readres("pillar1_survival_meta"),
                 endpoint == "cvd" & model == "M2" & exposure == "pef_dec10" & population == "all")
  sens <- readres("table_s10_sensitivity")
  pool <- subset(sens, sensitivity %in% c("S1","S2") & outcome == "Incident CVD" &
                   contrast == "Per 10 percentage points lower" & model == "M2" & population == "all")
  tab <- readres("table2_incident_cvd")
  # Tables 2 and S10 store each effect and its limits as a single cell.
  triple <- function(s) {
    v <- as.numeric(strsplit(gsub("[()]", "", s), " (to )?")[[1]])
    stopifnot(length(v) == 3L, all(is.finite(v)), v[2] <= v[1], v[3] >= v[1])
    v
  }
  shortci <- function(v) {
    z <- floor(v * 100 + 0.50000001) / 100
    ci(z[1], z[2], z[3])
  }
  key <- function(x,y,lab,col,open=FALSE) {
    dot(x,y,col,.84,if (open) 21 else 22,if (open) white else col)
    txt(x+2.4,y,lab,6.8)
  }
  ph <- function(x,y) txt(x,y,"P",7,ink,"right",italic=TRUE)
  top <- 18
  bottom <- 90
  panel("A",3,3)
  key(5,9.4,paste0("MICE (m = ",unique(meta$m[meta$track=="MICE_m20" & !is.na(meta$m)]),")"),red)
  key(34,9.4,"Complete-case",blue,TRUE)
  txt(4,14.7,"Cohort / model",6.8,bold=TRUE)
  txt(76.5,14.7,"HR (95% CI)",6.8,align="right",bold=TRUE)
  ph(93.5,14.7)
  seg(3,17,94,17)
  ids <- c("CHARLS","ELSA","HRS","SHARE","UKHLS")
  tracks <- list(c(ids,"Pooled_MICE","REML_MICE_incident","REML_MICE_modified_knha"),
                 c(ids,"Pooled_core_CC","REML_core_CC","REML_CC_modified_knha"))
  i2 <- one(subset(pool, cohort == "REML_MICE_incident"))$I2_pct
  x <- map(c(.97,1.09),c(28,54))
  for (i in seq(2,8,2)) rect(3,top+9*(i-1),91,9)
  seg(x(1),top,x(1),bottom,rule,.6,2)
  seg(3,top+5*9,94,top+5*9)
  for (i in 1:8) {
    y <- top+9*(i-.5)
    if (i<=5) {
      txt(4,y,ids[i],7)
    } else {
      txt(4,y-1.55,c("Pooled","REML","REML, modified")[i-5],6.8,bold=TRUE)
      txt(4,y+1.55,c("Stratified Cox",paste0("Random effects, I² = ",num(i2,1),"%"),
                        "Knapp–Hartung")[i-5],6.2,muted,maxw=25.6)
    }
    for (j in 1:2) {
      id <- tracks[[j]][i]
      d <- one(meta[meta$cohort == id & meta$track == c("MICE_m20","Complete_Case")[j],])
      at <- y + c(-1.48,1.48)[j]
      primary <- j==1
      col <- if (primary) red else blue
      whisk(x,at,d$estimate,d$lower,d$upper,col,if (primary) 22 else 21,
            .77,if (primary) col else white)
      p <- if (i<=5) pv(d$p) else one(pool[pool$cohort==id,])$P
      txt(76.5,at,ci(d$estimate,d$lower,d$upper,3),6.3,if(primary) ink else muted,
          "right",maxw=21.8)
      txt(93.5,at,p,6.3,if(primary) ink else muted,"right")
    }
  }
  ta <- c(.97,1,1.04,1.08)
  axisx(x,bottom,ta,num(ta,2),size=6.1,lim=attr(x,"domain"))
  txt(48.5,97.6,"Hazard ratio per 10 percentage points lower PEF (% predicted)",7,
      align="center",bold=TRUE)

  panel("B",98,3)
  key(100,9.4,"MICE, stratified Cox",ink)
  key(137,9.4,"MICE, REML",ink,TRUE)
  txt(99,14.7,"PEF",6.8,bold=TRUE)
  txt(167.5,14.7,"HR (95% CI)",6.8,align="right",bold=TRUE)
  ph(179.5,14.7)
  seg(98,17,180,17)
  endpoint <- c("Heart failure","Stroke","Heart disease","Incident CVD")
  groups <- c("80 to <100% vs >=100%","60 to <80% vs >=100%","<60% vs >=100%")
  xb <- map(c(.92,2.5),c(113,146),TRUE)
  for (i in 1:4) {
    d <- tab[tab$outcome==endpoint[i] & tab$contrast %in% groups,]
    stopifnot(nrow(d)==3L, length(unique(d$n))==1L, length(unique(d$events))==1L)
    y <- top + (i-1)*18
    if (!(i%%2)) rect(98,y,82,18)
    txt(99,y+1.9,if (i==4) "Composite CVD" else endpoint[i],6.8,bold=TRUE)
    txt(179.5,y+1.9,paste0("N = ",count(d$n[1]),"  ·  ",count(d$events[1])," events"),
        6.45,muted,"right")
    seg(xb(1),y+3.7,xb(1),y+17.9,rule,.6,2)
    for (j in 1:3) {
      z <- one(d[d$contrast==groups[j],])
      col <- c(slate,ochre,red)[j]
      at <- y+6.0+(j-1)*4.75
      txt(99,at,c("80–99%","60–79%","<60%")[j],6.45)
      for (k in 1:2) {
        loc <- at+c(-1.18,1.18)[k]
        v <- triple(c(z$M2_MICE_HR_95_CI,z$REML_MICE_HR_95_CI)[k])
        p <- c(z$M2_MICE_P,z$REML_MICE_P)[k]
        tc <- if (k==1) ink else muted
        whisk(xb,loc,v[1],v[2],v[3],col,if (k==1) 22 else 21,.68,
              if (k==1) col else white,.72)
        txt(167.5,loc,shortci(v),6.1,tc,"right",maxw=19.5)
        txt(179.5,loc,p,6.1,tc,"right")
      }
    }
  }
  tb <- c(1,1.3,1.7,2.5)
  axisx(xb,bottom,tb,num(tb,1),size=6.1,lim=c(.92,2.5))
  txt(139,97.6,"Adjusted hazard ratio vs ≥100% predicted",7,align="center",bold=TRUE)

  panel("C",3,102)
  txt(4,109,"Cohort & endpoint",6.9,bold=TRUE)
  txt(43,109,"Spirometric specification",6.9,bold=TRUE)
  txt(95,109,"n / events",6.9,align="right",bold=TRUE)
  txt(167.5,109,"Effect (95% CI)",6.9,align="right",bold=TRUE)
  ph(179.5,109)
  seg(3,111.5,180,111.5)
  spec <- subset(sens,sensitivity=="S8" & model=="M2")
  src <- c("Pooled_spirometry","NHANES","NHANES","LASI","KNHANES","Pooled_spirometry")
  region <- c("UK, ELSA + UKHLS","US, NHANES","US, NHANES","India, LASI","Korea, KNHANES","UK, ELSA + UKHLS")
  outcomes <- c("Heart failure","Cardiovascular mortality","All-cause mortality",
                "Prevalent CVD","Prevalent CVD","Incident CVD")
  display <- outcomes
  display[c(1,6)] <- c("Incident heart failure","Composite incident CVD")
  pops <- c("gold","lln","ratio_adjusted")
  xc <- map(c(.7,5.5),c(99,141),TRUE)
  h <- 4.23
  y0 <- 112
  end <- y0+18*h
  for (i in seq(2,6,2)) rect(3,y0+(i-1)*3*h,177,3*h)
  seg(xc(1),y0,xc(1),end,rule,.6,2)
  for (i in 1:6) {
    sdcontrast <- i %in% c(2,3,6)
    target <- if (sdcontrast) "Per 1 SD lower" else "<60% vs >=100%"
    pool <- spec[spec$cohort==src[i] & spec$outcome==outcomes[i] & spec$contrast==target,]
    y <- y0+(3*i-1.5)*h
    txt(4,y-3.45,region[i],6.45,muted)
    txt(4,y,display[i],7,bold=TRUE,maxw=37.5)
    txt(4,y+3.45,if (sdcontrast) "Per 1 SD lower PEF" else "PEF <60% vs ≥100%",6.45,muted)
    for (j in 1:3) {
      z <- one(pool[pool$population==pops[j],])
      v <- triple(z$estimate_95_CI)
      at <- y+(j-2)*h
      col <- c(blue,green,ochre)[j]
      txt(43,at,c("FEV1/FVC ≥0.70","FEV1/FVC ≥LLN","Continuous FEV1/FVC adjustment")[j],
          6.5,maxw=32.8)
      txt(95,at,paste0(count(z$n)," / ",count(z$events)),6.6,muted,"right")
      whisk(xc,at,v[1],v[2],v[3],col,c(22,23,21)[j],.85)
      txt(167.5,at,paste(z$measure,shortci(v)),6.7,align="right",maxw=24.8)
      txt(179.5,at,z$P,6.7,align="right")
    }
  }
  axisx(xc,end,c(.7,1,1.5,2,3,5),c("0.7","1","1.5","2","3","5"),
        "Adjusted HR or OR",lim=attr(xc,"domain"))
}


# Eligibility flow. Counts shown in parallel branches are overlapping samples.
FigS1 <- function() {
  flow <- readres("cohort_flow")
  overview <- readres("table_s3_cohort_overview_8cohorts")
  denom <- readres("country_and_denominator_summary")
  cohorts <- c("CHARLS","ELSA","HRS","SHARE","UKHLS","NHANES","KNHANES","LASI")
  stopifnot(nrow(flow)==8L,setequal(flow$cohort,cohorts),
            nrow(denom)==8L,setequal(denom$cohort,cohorts),
            length(unique(denom$total_distinct_countries))==1L)
  flow <- flow[match(cohorts,flow$cohort),]
  denom <- denom[match(cohorts,denom$cohort),]
  extra <- denom$cohort[denom$calibration_only_extra_n>0]
  stopifnot(identical(extra,c("ELSA","UKHLS","NHANES")),
            all(denom$primary_sample_n==overview$n[match(cohorts,overview$cohort)]),
            all(denom$primary_sample_n+denom$calibration_only_extra_n==denom$unique_union_n),
            all(denom$unique_union_n<=flow$lung_free))
  mortality <- one(subset(overview,cohort=="NHANES" & population=="mortality"))
  incident <- one(subset(readres("table2_incident_cvd"),
                         outcome=="Incident CVD" & contrast=="Per 10 percentage points lower"))
  landmark <- one(subset(readres("table3_landmark_cvd"),
                         contrast=="Recovered vs persistently impaired"))
  trajectories <- subset(readres("table_s7_trajectories"),cohort=="Pooled" &
                           track=="Full_Minimal" & outcome_scale=="pef_lmin")
  trajectory <- one(subset(trajectories,analysis=="case_control_all_visits" &
                            term=="case_minus_control_slope"))
  matched <- one(subset(trajectories,analysis=="matched_segmented" &
                         term=="case_minus_control_acute_cvd_jump"))
  stopifnot(matched$n==2*matched$n_cases,matched$n_cases==trajectory$n_cases)
  sums <- colSums(flow[-1],na.rm=TRUE)
  norm <- function(key) unname(sums[[key]])
  stopifnot(norm("inc")==incident$n,norm("land")==landmark$n,
            norm("cal")==sum(overview$calibration_n,na.rm=TRUE),
            norm("panel")==trajectory$n,norm("mort")==mortality$n,
            sum(overview$incident_cvd,na.rm=TRUE)==incident$events)
  arrowline <- function(x,y) {
    grid.lines(mm(x),yy(y),gp=pen(muted,.72,fill=muted),
               arrow=grid::arrow(type="closed",length=mm(1.45),angle=24))
  }
  # Every cohort feeds the same index-wave eligibility sequence.
  gap <- 1.5
  w <- (177-7*gap)/8
  mid <- 3+w/2+(0:7)*(w+gap)
  for (i in 1:8) {
    x <- mid[i]
    rect(x-w/2,3,w,19,navy)
    txt(x,7.3,flow$cohort[i],7.5,white,"center",TRUE)
    txt(x,13,paste("Raw",count(flow$raw_people[i])),6.85,white,"center")
    txt(x,17.6,paste("Index",count(flow$n_index[i])),6.85,white,"center")
    seg(x,22,x,25.5,muted,.7)
  }
  seg(mid[1],25.5,mid[8],25.5,muted,.7)
  arrowline(c(91.5,91.5),c(25.5,30))
  rect(3,30,177,12,white,rule)
  txt(6,36,"Eight international cohorts",8.6,bold=TRUE)
  txt(89,36,paste0("Raw sample    N = ",count(norm("raw_people"))),8,
      align="center")
  txt(177,36,paste0("Index wave    N = ",count(norm("n_index"))),8,align="right",bold=TRUE)
  keep <- c("Aged ≥40 years","Valid PEF and standing height","Free of diagnosed chronic lung disease")
  exclude <- c("Aged <40 years","Missing valid PEF or standing height","Diagnosed chronic lung disease or asthma")
  # Subtraction uses the archived sequential eligibility counts.
  ns <- sums[c("n_index","age40","valid_exposure","lung_free")]
  excluded <- -diff(ns)
  stopifnot(all(excluded>=0))
  for (i in 1:3) {
    y <- 50+19*(i-1)
    arrowline(c(46.5,46.5),c(y-8,y))
    arrowline(c(46.5,96,96,101),c(y-4,y-4,y+5.5,y+5.5))
    rect(3,y,87,11,white,if(i==3) blue else rule,if(i==3) .9 else .6)
    txt(6,y+5.5,keep[i],7.7,bold=i==3,maxw=54)
    txt(87,y+5.5,paste0("n = ",count(ns[i+1])),7.7,if(i==3) blue else ink,"right",TRUE)
    rect(101,y,79,11,tint,rule)
    txt(103.5,y+5.5,exclude[i],7,muted,maxw=50)
    txt(177.5,y+5.5,paste0("n = ",count(excluded[i])),7.1,muted,"right",TRUE)
  }
  w <- (177-4*2)/5
  centers <- 3+w/2+(0:4)*(w+2)
  # Eligibility precedes the overlapping analytic samples and their distinct union.
  arrowline(c(46.5,46.5),c(99,102))
  rect(3,102,177,10,tint,rule)
  txt(38,105,paste("Primary analytic populations across",nrow(denom),"cohorts"),
      7.5,navy,"center",TRUE,maxw=65)
  txt(38,109,paste0("(",denom$total_distinct_countries[1]," countries): N = ",
                   count(sum(denom$primary_sample_n))),7.5,navy,"center",TRUE)
  seg(73,103.8,73,110.2,rule,.7)
  txt(126.5,105,paste0("Unique participant union (adding ",count(sum(denom$calibration_only_extra_n)),
                       " spirometry-only participants"),7.5,navy,"center",maxw=101)
  txt(126.5,109,paste0("in ",extra[1],", ",extra[2]," & ",extra[3],"): N = ",
                      count(sum(denom$unique_union_n))),7.5,navy,"center",TRUE)
  seg(91.5,112,91.5,115,muted,.7)
  seg(centers[1],115,centers[5],115,muted,.7)
  branch <- function(i,title1,title2,list1,list2,N,rows,emphasis) {
    x <- centers[i]
    arrowline(c(x,x),c(115,119))
    rect(x-w/2,119,w,56,white,rule)
    label <- function(y,s,size=7,col=ink,bold=FALSE) txt(x,y,s,size,col,"center",bold,maxw=w-2.7)
    label(123.7,title1,7.45,bold=TRUE)
    label(127.6,title2,7.45,bold=TRUE)
    label(133.1,list1,6.75,muted)
    label(136.7,list2,6.75,muted)
    seg(x-w/2+2.4,141,x+w/2-2.4,141)
    label(146.4,N,7.65,emphasis,TRUE)
    for (j in seq_along(rows)) label(c(151,159,163.5,170)[j],rows[j],if(j==2) 7.4 else 6.9,
                                    if(j==2 && i %in% c(2,4)) blue else ink,j==2)
  }
  study <- function(v) cohorts[which(!is.na(v) & v>0)]
  studies <- function(v) {
    z <- study(v)
    c(paste0(paste(head(z,2),collapse=", "),","),
      paste(tail(z,-2),collapse=", "))
  }
  branch(1,"Spirometry","calibration",studies(flow$cal)[1],studies(flow$cal)[2],
         paste("N =", count(norm("cal"))),
         c("with spirometry","PEF (% predicted)","and FEV1/FVC","Fixed ratio and LLN"),blue)
  trackrows <- function(d,cohort_n) c(paste(count(d$events),"events"),
                             paste("CC   N =",count(d$n_CC)),paste(count(d$events_CC),"events"),
                             paste(length(study(cohort_n)),"cohorts"))
  branch(2,"Pillar 1","Incident CVD survival",studies(flow$inc)[1],studies(flow$inc)[2],
         paste("MICE   N =",count(incident$n)),trackrows(incident,flow$inc),red)
  branch(3,"US NHANES","Mortality cohort","Linked mortality","follow-up",
         paste("N =",count(mortality$n)),
         c("participants",paste(count(mortality$all_deaths),"all-cause deaths"),
           "including",paste(count(mortality$cvd_deaths),"CVD deaths")),blue)
  branch(4,"Pillar 2","Two-wave landmark",studies(flow$land)[1],studies(flow$land)[2],
         paste("MICE   N =",count(landmark$n)),trackrows(landmark,flow$land),red)
  branch(5,paste("Pillar 3  · ",length(study(flow$panel)),"cohorts"),"PEF around first CVD report",
         studies(flow$panel)[1],studies(flow$panel)[2],paste("Full N =",count(trajectory$n)),
         c(paste(count(trajectory$n_obs),"PEF visits"),paste(count(matched$n_cases),"matched pairs"),
           paste(count(matched$n),"participants"),paste(count(matched$n_obs),"PEF visits")),blue)
}


# Sex-specific reference curves use only the archived polynomial coefficients.
FigS2 <- function() {
  eq <- readres("pef_reference_equations_8cohorts")
  groups <- c("CHARLS","ELSA","HRS","KNHANES","LASI","NHANES","SHARE","UKHLS")
  cols <- c(red,green,ochre,violet,blue,blue,slate,red)
  lt <- c("solid","solid","42","solid","53","solid","32","6422")
  ages <- 40:85
  # Separate only the labels, leaving every curve at its calculated endpoint.
  separate <- function(y,gap=3.55) {
    idx <- order(y)
    z <- y[idx]
    for (i in 2:length(z)) z[i] <- max(z[i],z[i-1]+gap)
    for (i in rev(seq_along(z))) {
      z[i] <- if(i==length(z)) min(z[i],84.2) else min(z[i],z[i+1]-gap)
    }
    y[idx] <- z
    y
  }
  for (k in 1:2) {
    sexname <- c("Female","Male")[k]
    d <- eq[eq$sex==sexname,]
    stopifnot(nrow(d)==length(groups),setequal(groups,d$cohort))
    d <- d[match(groups,d$cohort),]
    h <- c(160,172)[k]
    curves <- vapply(1:8,function(i)
      d$intercept[i]+d$b_age[i]*ages+d$b_age2[i]*ages^2+d$b_height[i]*h,
      numeric(length(ages)))
    base <- c(3,94)[k]
    panel(LETTERS[k],base,3)
    title <- paste("Healthy never-smoking",c("women","men")[k])
    txt(base+1,10,title,7.4,bold=TRUE)
    txt(base+85,10,paste0("Height ",h," cm   ·   N = ",count(sum(d$n))),7,muted,"right")
    x <- map(c(40,85),base+c(11.8,66))
    y <- map(c(150,600),c(86,15))
    stopifnot(min(curves)>=150,max(curves)<=600)
    axisx(x,86,c(40,50,60,70,80,85),title="Age (years)",size=6.8,title_size=7.3)
    axisy(y,x(40),seq(150,600,50),title="Predicted PEF (L/min)",size=6.8,
          title_size=7.3,offset=9)
    ends <- y(curves[length(ages),])
    positions <- separate(ends)
    for (i in order(lt!="solid")) {
      path(x(ages),y(curves[,i]),cols[i],1.14,lt[i])
      seg(x(85)+.3,ends[i],base+71,positions[i],cols[i],.53)
      txt(base+72,positions[i],groups[i],6.5,ink,bold=TRUE)
    }
    for (j in 0:1) {
      x0 <- base+1+44*j
      txt(x0,99,"Cohort",6.85,bold=TRUE)
      txt(x0+29.5,99,"n",6.85,align="right",bold=TRUE)
      txt(x0+40,99,"R²",6.85,align="right",bold=TRUE)
      seg(x0,101.6,x0+40,101.6)
      for (r in 1:4) {
        i <- 4*j+r
        pos <- 99.15+r*5.9
        seg(x0,pos,x0+6.5,pos,cols[i],1.12,lt[i])
        txt(x0+7.7,pos,groups[i],6.65)
        txt(x0+29.5,pos,count(d$n[i]),6.7,muted,"right")
        txt(x0+40,pos,num(d$r_squared[i],3),6.7,muted,"right")
      }
    }
  }
}


# Matched trajectories from the two saved segments. The two predictions at zero
# are distinct. Only the post-index row carries the empirical year-zero mean.
trajectory_chart <- function(x, y, w, h, pct = FALSE, mini = FALSE) {
  scale_id <- if (pct) "pef_pct_pred" else "pef_lmin"
  d <- subset(readres("figure_trajectory_curve_data"),
              track == "Full_Minimal" & outcome_scale == scale_id)
  stopifnot(nrow(d) == 44L)
  left <- x + if (mini) 12 else 12.8
  right <- x + w - if (mini) 4 else 2.8
  top <- y + if (mini) 9.6 else 6.2
  base <- y + h - if (mini) 8.9 else 9.3
  ticks <- if (pct) seq(88, 112, 4) else if (mini) c(290,330,370) else seq(280, 400, 20)
  fx <- map(if(mini) c(-10,10) else c(-10.38, 10.38), c(left, right))
  yr <- if(mini) c(280,380) else range(ticks)
  fy <- map(yr, c(base, top))
  vals <- c(d$lower, d$upper, if (!mini) d$empirical_mean)
  stopifnot(min(vals, na.rm = TRUE) > min(yr), max(vals, na.rm = TRUE) < max(yr))
  fs <- if (mini) 8 else 6.8
  xt <- seq(-10, 10, if(mini) 10 else 5)
  axisx(fx, base, xt, labels = ifelse(xt > 0, paste0("+", xt), num(xt, 0)),
        title = if (!mini) "Time relative to first CVD report or matched index (years)",
        size = fs, lim = attr(fx,"domain"), title_size = 7.2)
  if(mini) txt(x+w/2,base+7.3,"Years from first CVD report or matched index",8,ink,"center")
  axisy(fy, left, ticks, title = if (mini) "PEF (L/min)" else if (pct)
        "Adjusted PEF (% predicted)" else "Adjusted PEF (L/min)",
        size = fs, lim=yr, title_size = if (mini) 8 else 7.2, offset = if (mini) 9 else 10.5)
  seg(fx(0), top, fx(0), base, rule, .65, 2)
  changes <- matched_changes(scale_id)
  if(mini) {
    txt(fx(0),top-1.9,"First CVD report",8,muted,"center")
    txt(x+w-3,y+1.5,"1:1 matched",8,muted,"right")
  }
  for (i in 1:2) {
    grp <- c("Incident CVD", "Matched never-CVD")[i]
    co <- c(red, blue)[i]
    g <- d[d$group == grp, ]
    lty <- if (i == 1L) 1 else "43"
    kx <- x + w * (if (mini) c(.048, .412) else c(.032, .328))[i]
    seg(kx, y + 1.5, kx + 5.7, y + 1.5, co, 1.2, lty)
    txt(kx + 7, y + 1.5, if(mini && i==2L) "Never-CVD" else grp, fs)
    for (part in c("pre", "post")) {
      u <- g[g$segment == part, ]
      u <- u[order(u$time_rel_cvd), ]
      xx <- fx(u$time_rel_cvd)
      yy <- fy(c(u$lower, rev(u$upper)))
      grid.polygon(unit(c(xx, rev(xx)), "mm"), unit(1, "npc") - unit(yy, "mm"),
                   gp = gpar(col = NA, fill = alpha(co, .17)))
      path(xx, fy(u$predicted), co, if (mini) .96 else 1.2, lty)
    }
    if (!mini) {
      # Open empirical markers allow annual means to remain distinct from fits.
      z <- g[is.finite(g$empirical_mean), ]
      for (j in seq_len(nrow(z))) {
        dot(fx(z$time_rel_cvd[j]), fy(z$empirical_mean[j]), co, .66,
            if (i == 1L) 21 else 22, white, .72)
      }
    }
    jump <- subset(g, time_rel_cvd == 0)
    at_report <- jump$predicted[match(c("pre", "post"), jump$segment)]
    stopifnot(length(at_report)==2L,abs(diff(at_report)-changes$beta[i])<1e-7)
    p0 <- fy(at_report)
    seg(fx(0), p0[1], fx(0), p0[2], co, if (i == 1L) 1.12 else .7)
    if (i == 1L) {
      a <- if (mini) .75 else .86
      path(fx(0) + c(-a, 0, a), p0[2] + c(-1.3 * a, 0, -1.3 * a), co, .95)
    }
  }
  if (!mini) {
    kx <- x + w * .699
    dot(kx, y + 1.5, red, .66, 21, white, .72)
    dot(kx + 2.4, y + 1.5, blue, .66, 22, white, .72)
    txt(kx + 4.4, y + 1.5, "Annual means", fs)
  }
}

Fig3 <- function() {
  effects <- readres("pillar3_discontinuous_trajectory")
  for (i in 1:2) {
    x <- c(3, 94)[i]
    panel(LETTERS[i], x, 3)
    trajectory_chart(x, 8, 86, 65, pct = i == 2L)
    v <- matched_changes(c("pef_lmin","pef_pct_pred")[i])
    labels <- c("Incident CVD", "Matched never-CVD", "Case − control")
    txt(x + 1, 76.8, paste0("Change at first CVD report (",
          c("L/min","percentage points")[i],")"), 6.65, bold=TRUE,maxw=52)
    txt(x + 71.2, 76.8, "β (95% CI)", 6.65, align="right", bold=TRUE)
    txt(x + 85, 76.8, "P", 7, align="right", italic=TRUE)
    seg(x,79.3,x+86,79.3)
    for(j in 1:3) {
      yy <- 81.8+(j-1)*4.45
      key <- j==3L
      if(key) rect(x,yy-2.18,86,4.36)
      txt(x+1,yy,labels[j],6.75,bold=key)
      txt(x+71.2,yy,ci(v$beta[j],v$lower[j],v$upper[j]),
          6.75,if(key) red else ink,"right",key,36)
      txt(x+85,yy,pv(v$p[j]),6.75,align="right")
    }
    txt(x+1,95.35,paste0(count(v$n[1])," matched participants  ·  ",
                          count(v$n_obs[1])," visits"),6.55,muted)
  }

  # Identical widths for the two cohort plots and the three matched contrasts.
  z <- subset(effects, outcome_scale == "pef_lmin")
  xs <- c(3, 63.5, 124)
  for (i in 1:3) panel(LETTERS[i + 2], xs[i], 100)
  for (i in 1:2) {
    x <- xs[i]
    mod <- c("case_control_all_visits", "case_segmented")[i]
    what <- c("case_minus_control_slope", "acute_cvd_jump")[i]
    g <- subset(z, analysis == mod & term == what)
    cohorts <- c("CHARLS", "ELSA", "HRS", "SHARE", "Pooled", "REML")
    lim <- if (i == 1L) c(-3, 1.8) else c(-20, 18)
    ticks <- if (i == 1L) -3:1 else seq(-20, 10, 10)
    f <- map(lim, x + c(12.8, 36.6))
    dot(x + 1.2, 107.7, red, .78, 22)
    txt(x + 3.3, 107.7, "Full longitudinal", 6.55)
    dot(x + 28.3, 107.7, blue, .78, 21, white)
    txt(x + 30.4, 107.7, "Complete-case", 6.55)
    txt(x + .65, 113.2, "Cohort", 6.7, bold = TRUE)
    txt(x + 24.7, 113.2, "95% CI", 6.7, align = "center", bold = TRUE)
    txt(x + 45, 113.2, "β", 6.7, align = "right", bold = TRUE)
    txt(x + 55.4, 113.2, "P", 6.7, align = "right", italic = TRUE)
    for (j in c(2, 4, 6)) rect(x, 116 + (j - 1) * 10, 56, 10)
    seg(x, 116, x + 56, 116)
    seg(x, 156, x + 56, 156)
    seg(f(0), 116, f(0), 176, rule, .6, 2)
    for (j in seq_along(cohorts)) {
      yy <- 121 + (j - 1) * 10
      txt(x + .65, yy, cohorts[j], 6.45, bold = j > 4, maxw = 11.1)
      for (k in 1:2) {
        id <- c("Full_Minimal", "Complete_Case")[k]
        r <- one(g[g$cohort == cohorts[j] & g$track == id, ])
        stopifnot(r$lower > min(lim), r$upper < max(lim))
        y <- yy + c(-1.93, 1.93)[k]
        whisk(f, y, r$beta, r$lower, r$upper, c(red, blue)[k],
              c(22, 21)[k], .78, c(red, white)[k])
        txt(x + 45, y, num(r$beta), 6.3, ink, "right", j > 4, 7.8)
        txt(x + 55.4, y, pv(r$p), 6.25, ink, "right", maxw = 9.2)
      }
    }
    axisx(f, 176, ticks, lim = lim, size = 6.3, title_size = 6.65)
    txt(x + 28, 183.5, if (i == 1L) "PEF slope, cases − controls (L/min/yr)" else
        "PEF change at first CVD report (L/min)", 6.8, align = "center", maxw = 55)
  }

  x <- xs[3]
  txt(x + .65, 107.7, "Matched model", 6.7, bold = TRUE)
  txt(x + 34, 107.7, "95% CI", 6.7, align = "center", bold = TRUE)
  txt(x + 55.4, 107.7, "β", 6.7, align = "right", bold = TRUE)
  seg(x, 110.3, x + 56, 110.3)
  terms <- c("case_minus_control_pre_cvd_slope", "case_minus_control_acute_cvd_jump",
             "case_minus_control_post_minus_pre_slope")
  titles <- c("Pre-CVD slope, cases − controls (L/min/yr)",
              "First-report change, cases − controls (L/min)",
              "Slope change, cases − controls (L/min/yr)")
  for (j in 1:3) {
    yy <- 113.7 + (j - 1) * 25
    txt(x + .65, yy, titles[j], 6.5, bold = TRUE, maxw = 55)
    ticks <- list(c(-1.5, -1, -.5, 0), c(-10, -5, 0), c(-1, 0, 1, 2))[[j]]
    lim <- list(c(-1.5, .1), c(-11, 1.5), c(-1.25, 2))[[j]]
    f <- map(lim, x + c(22.1, 45.9))
    seg(f(0), yy + 2.4, f(0), yy + 16.8, rule, .6, 2)
    for (k in 1:3) {
      id <- c("Full_Minimal", "MICE_m20", "Complete_Case")[k]
      r <- one(subset(z, analysis == "matched_segmented" & cohort == "Pooled" &
                        term == terms[j] & track == id))
      stopifnot(r$lower > min(lim), r$upper < max(lim))
      y <- yy + 4.8 + (k - 1) * 4.6
      lab <- c("Full longitudinal", paste0("MICE (m = ", r$m, ")"), "Complete-case")[k]
      txt(x + .65, y, lab, 6.35, maxw = 20)
      whisk(f, y, r$beta, r$lower, r$upper, c(ochre, red, blue)[k],
            c(23, 22, 21)[k], .79, c(ochre, red, white)[k])
      txt(x + 55.4, y, num(r$beta), 6.4, align = "right")
    }
    axisx(f, yy + 16.8, ticks, labels = num(ticks, as.integer(j == 1)),
          lim = lim, size = 6.15)
  }
}


# Standardized ten-year risks, circulating biomarkers, and protein associations.
FigS4 <- function() {
  z <- readres("pillar4_gformula_and_proteomics")
  panel("A", 3, 3)
  txt(9, 5, "10-year parametric G-formula", 7.25, bold = TRUE)
  # The archived analysis label is "gformula". Natural-course rows are the
  # reference for each displayed risk difference and preventable fraction.
  populations <- c("all_lung_disease_free_5", "confirmed_where_measured_5")
  scenarios <- c("1_PEF_ge80", "2_PEF_ge90", "3_Active_quit_only", "4_PEF_ge80_active_quit")
  labels <- c("Shift PEF ≥80%", "Shift PEF ≥90%", "Lifestyle only (active + quit)", "Joint PEF ≥80% + lifestyle")
  tracks <- c("MICE_m20", "Complete_Case")
  g <- subset(z, analysis == "gformula" & population %in% populations &
               scenario %in% scenarios & track %in% tracks)
  stopifnot(nrow(g) == 16L, !anyDuplicated(g[c("population","track","scenario")]),
            all(g$horizon_years == 10), all(g$nni_status == "finite"))
  txt(4, 10, "Analysis population", 6.9, bold = TRUE)
  txt(38, 10, "Scenario", 6.9, bold = TRUE)
  txt(88, 10, "10-year CVD risk difference", 6.9, align = "center", bold = TRUE)
  txt(118, 10, "10-year\nrisk (%)", 6.65, align = "right", bold = TRUE)
  txt(151.4, 10, "RD per 1,000 (95% CI)", 6.85, align = "right", bold = TRUE)
  txt(168.5, 10, "Preventable\nfraction (%)", 6.65, align = "right", bold = TRUE)
  txt(179, 10, "NNI", 6.85, align = "right", bold = TRUE)
  lim <- c(-17, .65)
  f <- map(lim, c(71, 105))
  stopifnot(all(g$rd_lower > min(lim)), all(g$rd_upper < max(lim)))
  block <- 17.5
  for (i in c(2, 4)) rect(3, 14 + block * (i - 1), 177, block)
  seg(3, 14, 180, 14)
  seg(3, 49, 180, 49)
  seg(f(0), 14, f(0), 84, rule, .6, 2)
  for (i in 1:4) {
    a <- (i + 1) %/% 2
    b <- if (i %% 2 == 1) 1 else 2
    u <- g[g$population == populations[a] & g$track == tracks[b], ]
    u <- u[match(scenarios, u$scenario), ]
    yy <- 14 + block * (i - .5)
    txt(4, yy - 4.05, c("No diagnosed lung disease", "FEV1/FVC ≥0.70 if measured")[a],
        6.7, bold = TRUE, maxw = 32)
    txt(4, yy, if (b == 1) paste0("MICE (m = ", unique(u$imputations), ")") else
          "Complete-case", 6.6)
    txt(4, yy + 4.05, paste0("n = ", count(unique(u$n))), 6.55, muted)
    for (k in seq_along(scenarios)) {
      y <- yy + block / 4 * (k - 2.5)
      co <- c(slate, ochre, blue, green)[k]
      joint <- k == 4
      txt(38, y, labels[k], 6.8, if (joint) green else ink, bold = joint, maxw = 31)
      whisk(f, y, u$rd_per_1000[k], u$rd_lower[k], u$rd_upper[k], co,
            if (b == 1) 22 else 21, .88, if (b == 1) co else white, .95)
      txt(118, y, num(u$risk_pct[k]), 6.85, align = "right", bold = joint)
      txt(151.4, y, ci(u$rd_per_1000[k], u$rd_lower[k], u$rd_upper[k]),
          6.85, ink, "right", joint, 31.4)
      txt(168.5, y, num(u$ppf_pct[k]), 6.85, align = "right", bold = joint)
      txt(179, y, count(ceiling(u$nni[k])), 6.85, align = "right", bold = joint)
    }
  }
  axisx(f, 84, seq(-16, 0, 4), lim = lim, title = "RD per 1,000 adults")
  txt(4, 87.2, "Lifestyle scenario", 6.8, blue, bold = TRUE)
  txt(4, 91.3, "Physical activity + smoking cessation", 6.65)
  txt(179, 87.2, "Reference", 6.8, align = "right", bold = TRUE)
  txt(179, 91.3, "Natural course in each analysis population", 6.65, align = "right")

  panel("B", 3, 96)
  m <- subset(z, analysis == "biomarker")
  txt(4, 103.2, "Cohort", 6.9, bold = TRUE)
  txt(25.5, 103.2, "n", 6.9, align = "right", bold = TRUE)
  txt(40, 103.2, "95% CI", 6.9, align = "center", bold = TRUE)
  txt(77.5, 103.2, "ΔPEF% (95% CI)", 6.9, align = "right", bold = TRUE)
  txt(88.5, 103.2, "P", 6.9, align = "right", italic = TRUE)
  seg(3, 105.7, 89, 105.7)
  lim <- c(-4.65, 1.45)
  f <- map(lim, c(28.1, 51.9))
  stopifnot(nrow(m) == 9L, all(m$lower > min(lim)), all(m$upper < max(lim)))
  for (i in 1:3) {
    yy <- 108.3 + 20 * (i - 1)
    title <- c("log(hsCRP), FEV1/FVC ≥0.70", "log(hsCRP), spirometric ratio unavailable",
               "Cystatin C, spirometric ratio unavailable")[i]
    txt(4, yy, title, 6.7, bold = TRUE)
    rect(3, yy + 7.5, 86, 5)
    seg(f(0), yy + 2.5, f(0), yy + 17.2, rule, .6, 2)
    cohorts <- if (i == 1) c("ELSA", "UKHLS", "NHANES") else c("HRS", "SHARE", "CHARLS")
    for (k in 1:3) {
      r <- one(subset(m, cohort == cohorts[k] & marker == c("log_crp", "log_crp", "cysc")[i]))
      y <- yy + 5 * k
      txt(4, y, r$cohort, 6.55)
      txt(25.5, y, count(r$n), 6.45, muted, "right")
      whisk(f, y, r$beta, r$lower, r$upper, c(red, blue, ochre)[i], 21, .78)
      txt(77.5, y, ci(r$beta, r$lower, r$upper), 6.5, align = "right", maxw = 24.8)
      txt(88.5, y, pv(r$p), 6.45, align = "right")
    }
  }
  axisx(f, 165.8, c(-4, -2, 0, 1), lim = lim, size = 6.4)
  txt(46, 173, "Adjusted PEF (% predicted) difference per 1 SD higher marker",
      6.85, align = "center", maxw = 85)
  seg(3, 176, 89, 176)
  txt(4, 178.6, "Exploratory 10-year log(hsCRP) decomposition", 6.8, bold = TRUE, maxw = 84)
  txt(4, 181.9, "Cohorts", 6.6, bold = TRUE)
  txt(42.2, 181.9, "n", 6.6, align = "right", bold = TRUE)
  txt(88.5, 181.9, "Indirect RD per 1,000 (95% CI)", 6.6, align = "right", bold = TRUE)
  f <- map(c(0, .75), c(44, 62.5))
  seg(f(0), 183.4, f(0), 192, rule, .6, 2)
  for (i in 1:2) {
    r <- one(subset(z, analysis == "exploratory_mediation" & marker == "log_crp" &
                     horizon_years == 10 & cohort == c("CHARLS+HRS+ELSA+UKHLS", "ELSA+UKHLS")[i]))
    y <- 185.1 + (i - 1) * 4.5
    label <- if (i == 1) "Pooled, 4 cohorts" else "ELSA + UKHLS\nFEV1/FVC ≥0.70"
    txt(4, y, label, 6.25, maxw = 30)
    txt(42.2, y, count(r$n), 6.3, muted, "right")
    whisk(f, y, r$indirect_rd_1000, r$indirect_lower, r$indirect_upper, violet, 23, .78)
    txt(88.5, y, ci(r$indirect_rd_1000, r$indirect_lower, r$indirect_upper, 3),
        6.55, align = "right", maxw = 25)
  }
  axisx(f, 192, c(0, .25, .5, .75), labels = c("0", "0.25", "0.50", "0.75"), size = 6.15)

  panel("C", 94, 96)
  p <- subset(z, analysis == "olink")
  p <- p[order(p$beta), ]
  stopifnot(nrow(p) == 15L, all(p$cohort == "UKHLS"),
            all(p$population == "FEV1_FVC_ge070_calibration"))
  txt(95, 103.2, "UKHLS serum Olink  ·  FEV1/FVC ≥0.70", 6.95, bold = TRUE)
  txt(179.3, 103.2, paste0("n = ", paste(count(range(p$n)), collapse = "–")), 6.8, muted, "right")
  txt(95, 108.3, "Protein", 6.65, bold = TRUE)
  txt(119.1, 108.3, "95% CI", 6.65, align = "center", bold = TRUE)
  txt(157, 108.3, "ΔPEF% (95% CI)", 6.65, align = "right", bold = TRUE)
  txt(167.3, 108.3, "P", 6.65, align = "right", italic = TRUE)
  txt(179.3, 108.3, "FDR q", 6.65, align = "right", bold = TRUE)
  lim <- c(-2.6, 2.25)
  f <- map(lim, c(107.2, 131))
  stopifnot(all(p$lower > min(lim)), all(p$upper < max(lim)))
  for (j in seq(2, 14, 2)) rect(94, 110.8 + (j - 1) * 5, 86, 5)
  seg(94, 110.8, 180, 110.8)
  seg(f(0), 110.8, f(0), 185.8, rule, .6, 2)
  for (j in seq_len(nrow(p))) {
    y <- 108.3 + j * 5
    co <- if (p$p[j] >= .05) slate else if (p$beta[j] > 0) green else red
    txt(95, y, sub("GDF_8", "GDF-8", toupper(p$marker[j])),
        6.5, if (p$p[j] < .05) co else ink, bold = p$p[j] < .05, maxw = 11.5)
    whisk(f, y, p$beta[j], p$lower[j], p$upper[j], co, if(co==green) 23 else if(co==red) 22 else 21, .79)
    txt(157, y, ci(p$beta[j], p$lower[j], p$upper[j]), 6.45, align = "right", maxw = 24.8)
    txt(167.3, y, pv(p$p[j]), 6.45, align = "right")
    txt(179.3, y, num(p$q[j], 3), 6.45, muted, "right")
  }
  axisx(f, 185.8, -2:2, lim = lim, size = 6.4)
  txt(137, 193, "PEF (% predicted) difference per 1 SD higher Olink serum protein NPX",
      6.85, align = "center", maxw = 85)
}

# Sensitivity, heterogeneity and prediction displays.
# Numeric intervals in Table S10 are stored in publication format.
sensitivity_rows <- function() {
  z <- readres("table_s10_sensitivity")
  z <- z[z$contrast %in% c("Per 10 percentage points lower",
                            "Pooled reference, per 10 points lower", "<60% vs >=100%") &
           (z$sensitivity %in% paste0("S",c(1:7,9:12)) |
              (z$sensitivity=="S13" & z$population %in% c("harm_waves","w6_collapsed"))), ]
  m <- do.call(rbind, strsplit(gsub("[()]| to", "", z$estimate_95_CI), " "))
  storage.mode(m) <- "double"
  stopifnot(ncol(m) == 3, all(is.finite(m)), all(m[, 2] <= m[, 1] & m[, 3] >= m[, 1]))
  z$estimate <- m[, 1]
  z$lower <- m[, 2]
  z$upper <- m[, 3]
  z$severe <- startsWith(z$contrast, "<60")
  z
}

FigS5 <- function() {
  d <- sensitivity_rows()
  panel("A", 3, 3)
  panel("B", 3, 105)
  panel("C", 94, 105)
  d$key <- ifelse(d$sensitivity %in% c("S1", "S2"), d$cohort, d$population)
  keys <- c("Pooled_MICE", "REML_MICE_incident", "REML_MICE_modified_knha",
            "Pooled_core_CC", "lag_2y", "never_smokers", "measured_sbp", "measured_sbp_crp",
            "pooled_reference", "censor_last_assessed", "years_0_to_5", "after_year_5",
            "harm_waves", "w6_collapsed")
  labels <- c("MICE (m = 20)", "REML", "Modified Knapp–Hartung", "Complete-case",
              "2-year lag", "Never-smokers", "+ Measured SBP", "+ Measured SBP + log(hsCRP)",
              "Pooled 8-cohort reference", "Censor at last CVD assessment",
              "Follow-up years 0–5", "Follow-up after year 5",
              "CHARLS W4 & ELSA W10 cap", "Single-visit CHARLS Wave 6")
  source_id <- paste0("S",c(1,1,1,2,3,4,5,5,7,10,10,10,13,13))
  a <- d[paste(d$sensitivity,d$key) %in% paste(source_id,keys) & d$outcome=="Incident CVD", ]
  stopifnot(nrow(a) == 2 * length(keys) - 1, !anyDuplicated(a[c("key", "severe")]))
  step <- 5.4
  yy <- 20 + step * (seq_along(keys) - 1)
  for (i in seq(2, length(keys), 2)) rect(3, yy[i] - step/2, 177, step)
  txt(4, 12, "Model / restriction", 7.4, bold=TRUE)
  txt(60, 12, "n / events", 7.2, align="right", bold=TRUE)
  seg(3, 16.5, 180, 16.5)
  for (i in seq_along(keys)) {
    z <- one(a[a$key == keys[i] & !a$severe, ])
    txt(4, yy[i], labels[i], 7.1, bold=i == 1, maxw=37)
    txt(60, yy[i], paste(count(z$n), count(z$events), sep=" / "), 6.8, muted, "right", maxw=18)
  }
  for (k in 1:2) {
    left <- c(64, 124)[k]
    col <- c(blue, red)[k]
    right <- left + 55
    lim <- list(c(.997, 1.037), c(.965, 1.375))[[k]]
    ticks <- list(c(1, 1.01, 1.02, 1.03), c(1, 1.1, 1.2, 1.3))[[k]]
    f <- map(lim, c(left, left + 29))
    txt((left + right)/2, 9.2, c("Per 10 percentage points lower PEF", "PEF <60% vs ≥100% predicted")[k],
        7.6, col, "center", TRUE)
    seg(left, 11.55, right, 11.55)
    txt(left + 14.5, 14, "Hazard ratio", 6.8, muted, "center")
    txt(right, 14, "HR (95% CI)", 7, align="right", bold=TRUE)
    seg(f(1), 16.5, f(1), 94.4, lt=2)
    for (i in seq_along(keys)) {
      z <- a[a$key == keys[i] & a$severe == (k == 2), ]
      if (k == 2 && keys[i] == "pooled_reference") {
        # Table S10 gives only a continuous result for this reference.
        stopifnot(nrow(z) == 0)
        txt(right, yy[i], "Not reported", 6.9, muted, "right")
      } else {
        stopifnot(nrow(z) == 1, z$lower >= lim[1], z$upper <= lim[2])
        whisk(f, yy[i], z$estimate, z$lower, z$upper, col, c(21,22)[k], .81)
        txt(right, yy[i], ci(z$estimate, z$lower, z$upper, 3), 6.9,
            align="right", bold=i == 1, maxw=24)
      }
    }
    axisx(f, 94.4, ticks, num(ticks, c(2,1)[k]), lim=lim)
  }
  seg(3, 101.5, 180, 101.5)

  # Paired REML analyses and competing-risk / protocol checks.
  base <- d[d$contrast=="Per 10 percentage points lower", ]
  reml <- subset(base,outcome=="Incident CVD" & population=="all" & method=="Random effects, REML")
  omits <- c("CHARLS","ELSA","HRS","SHARE","UKHLS")
  y <- seq(131, 184, length.out=6)
  for (i in c(2,4,6)) {
    rect(3, y[i]-5.3, 86, 10.6)
    rect(94, y[i]-5.3, 86, 10.6)
  }
  dot(5, 114.2, red, .8, 22)
  txt(7.5, 114.2, "MICE (m = 20)", 7, bold=TRUE)
  dot(37, 114.2, blue, .8, 21, white)
  txt(39.5, 114.2, "Complete-case", 7, bold=TRUE)
  txt(4, 121.1, "REML analysis", 7.1, bold=TRUE)
  txt(88, 121.1, "HR (95% CI)", 7.1, align="right", bold=TRUE)
  seg(3, 124.4, 89, 124.4)
  fb <- map(c(.998, 1.031), c(25, 60))
  seg(fb(1), 124.4, fb(1), 190.4, lt=2)
  for (i in 1:6) {
    txt(4, y[i], c("All 5 cohorts", paste("Omit", omits))[i], 7.1, bold=i == 1, maxw=19)
    for (j in 1:2) {
      cohort_id <- if(i==1) c("REML_MICE_incident","REML_core_CC")[j] else
        paste0("REML_without_",omits[i-1])
      sid <- if(i==1) c("S1","S2")[j] else "S11"
      z <- one(reml[reml$cohort==cohort_id & reml$sensitivity==sid &
                      reml$sample==c("Multiple imputation","Complete cases")[j], ])
      yy <- y[i] + c(-2,2)[j]
      whisk(fb, yy, z$estimate, z$lower, z$upper, c(red,blue)[j], c(22,21)[j], .85, c(red,white)[j])
      txt(88, yy, ci(z$estimate,z$lower,z$upper,3), 7, align="right", bold=i == 1, maxw=25)
    }
  }
  axisx(fb, 190.4, c(1,1.01,1.02,1.03), num(c(1,1.01,1.02,1.03),2), lim=c(.998, 1.031))
  txt(46, 199, "Hazard ratio per 10 percentage points lower PEF", 7.3, align="center")
  dot(96,114.2,blue,.8,21,white)
  txt(98.5,114.2,"Cause-specific Cox HR",7,bold=TRUE)
  dot(135,114.2,violet,.8,22)
  txt(137.5,114.2,"Fine–Gray sHR",7,bold=TRUE)
  txt(95,121.1,"Cohort",7.1,bold=TRUE)
  txt(109,121.1,"Model / criterion",7.1,bold=TRUE,maxw=19)
  txt(179,121.1,"Effect (95% CI)",7.1,align="right",bold=TRUE)
  seg(94,124.4,180,124.4)
  fc <- map(c(.955,1.165), c(129,153.5))
  seg(fc(1),124.4,fc(1),190.4,lt=2)
  cohorts <- c("CHARLS","HRS","SHARE","NHANES","CHARLS","UKHLS")
  for (i in 1:6) {
    txt(95,y[i] - if(i>=4) 2 else 0,cohorts[i],6.9,bold=TRUE,maxw=13)
    if(i >= 4) txt(95,y[i]+2,c("CVD death","Exclusion","Follow-up")[i-3],6.5,muted,maxw=13)
    for(j in 1:2) {
      if(i <= 4) {
        z <- one(base[base$sensitivity=="S9" & base$cohort==cohorts[i] &
                        base$method==c("Cox","Fine-Gray")[j],])
        lab <- c("Cox","Fine–Gray")[j]
      } else if(i==5) {
        z <- one(base[base$sensitivity=="S6" & base$population==c("R1LUNGE_0_R1ASTHMAE_0","R1LUNGE_0")[j],])
        lab <- c("Lung + asthma","Lung only")[j]
      } else {
        z <- one(base[base$sensitivity=="S12" & base$cohort=="UKHLS" &
                        base$population==c("W16","W9")[j],])
        lab <- c("Waves 3–16","Waves 3–9")[j]
      }
      yy <- y[i] + c(-2,2)[j]
      txt(109,yy,lab,6.9,maxw=18.8)
      col <- if(i<=4) c(blue,violet)[j] else c(blue,slate)[j]
      whisk(fc,yy,z$estimate,z$lower,z$upper,col,c(21,22)[j],.54,if(j==1) white else col)
      txt(179,yy,ci(z$estimate,z$lower,z$upper,3),6.9,align="right",maxw=24)
    }
  }
  seg(94, y[4]+5.3, 180, y[4]+5.3)
  axisx(fc,190.4,c(1,1.1),num(c(1,1.1),1),lim=c(.955,1.165))
  txt(137,199,"HR or sHR per 10 percentage points lower PEF",7.3,align="center")
}


FigS6 <- function() {
  d <- readres("subgroup_and_interaction_suite")
  a <- d[d$analysis=="subgroup" & d$exposure=="pef_dec10",]
  b <- d[d$analysis=="subgroup" & d$exposure=="pef_lt80",]
  subgroups <- c("Age","Sex","Smoking","Hypertension","Diabetes","BMI","Physical_activity","Region")
  labels <- c("Age (years)","Sex","Smoking","Hypertension","Diabetes","BMI (kg/m²)","Physical activity","Region")
  levels <- c("<65",">=65","Female","Male","Never","Ever","No","Yes","No","Yes","<25","25-29.9",">=30",
              "Active","Inactive","Europe/Israel & North America","East Asia (CHARLS)")
  names_shown <- c("<65","≥65","Female","Male","Never","Ever","No","Yes","No","Yes","<25","25–29.9","≥30",
                   "Active","Inactive","Europe/Israel &\nN. America","East Asia\n(CHARLS)")
  order_id <- paste(rep(subgroups, c(2,2,2,2,2,3,2,2)), levels)
  bygroup <- function(z) {
    z <- z[match(order_id, paste(z$subgroup, z$level)),]
    stopifnot(!anyNA(z$estimate), all(is.finite(z$p_interaction)))
    z
  }
  a <- bygroup(a)
  b <- bygroup(b)
  stopifnot(all(a$n==b$n & a$events==b$events & a$ESS==b$ESS))
  panel("A",3,3)
  panel("B",3,129)
  step <- 6.0
  y <- 20 + step * (seq_along(levels)-1)
  txt(4,12.3,"Subgroup",7.1,bold=TRUE)
  txt(23,12.3,"Stratum",7.1,bold=TRUE)
  txt(55.5,12.3,"n / events",7,align="right",bold=TRUE)
  txt(64.4,12.3,"ESS",7,align="right",bold=TRUE)
  seg(3,17,180,17)
  for (j in seq_along(subgroups)) {
    rows <- which(a$subgroup==subgroups[j])
    mid <- mean(y[rows])
    if(j%%2==0) rect(3,min(y[rows])-step/2,177,length(rows)*step)
    txt(4,mid,labels[j],6.9,bold=TRUE,maxw=17.8)
    for (k in 1:2) {
      z <- list(a,b)[[k]][rows,]
      stopifnot(length(unique(z$p_interaction)) == 1)
      txt(c(121.5,179.2)[k],mid,pv(z$p_interaction[1]),6.8,align="right",maxw=8.4)
    }
  }
  for (i in seq_along(levels)) {
    txt(23,y[i],names_shown[i],if(a$subgroup[i]=="Region") 6.3 else 6.8,maxw=15.6)
    txt(55.5,y[i],paste(count(a$n[i]),count(a$events[i]),sep=" / "),6.5,muted,"right",maxw=16)
    txt(64.4,y[i],count(a$ESS[i]),6.5,muted,"right",maxw=7.6)
  }
  for(k in 1:2) {
    z <- list(a,b)[[k]]
    x <- c(67.5,125.2)[k]
    col <- c(blue,red)[k]
    txt(x+26.5,8.5,c("Per 10 percentage points lower PEF","PEF <80% vs ≥80% predicted")[k],
        7.5,col,"center",TRUE)
    seg(x,10.8,x+54,10.8)
    txt(x+9.5,14,"Hazard ratio",6.6,muted,"center")
    txt(x+44,14,"HR (95% CI)",6.8,align="right",bold=TRUE)
    txt(x+50,12.65,"P",6.7,align="center",bold=TRUE,italic=TRUE)
    txt(x+50,15.3,"interaction",6.1,muted,"center",maxw=11)
    lim <- list(c(.994,1.046),c(.92,1.26))[[k]]
    ticks <- list(c(1,1.02,1.04),c(1,1.1,1.2))[[k]]
    f <- map(lim,c(x,x+19))
    seg(f(1),17,f(1),120.2,lt=2)
    stopifnot(all(z$lower>=lim[1]), all(z$upper<=lim[2]))
    for (i in seq_along(y)) {
      whisk(f,y[i],z$estimate[i],z$lower[i],z$upper[i],col,c(21,22)[k],.74)
      txt(x+44,y[i],ci(z$estimate[i],z$lower[i],z$upper[i],3),6.7,align="right",maxw=23.2)
    }
    axisx(f,120.2,ticks,num(ticks,c(2,1)[k]),lim=lim)
  }
  seg(3,127,180,127)

  # Shared zero reference for RERI and AP and separate unit reference for SI.
  add <- d[d$analysis=="additive_interaction" & d$exposure=="pef_lt80",]
  txt(4,138.6,"PEF <80% ×",7.2,bold=TRUE)
  dot(37,138.6,red,.85,22)
  txt(39.6,138.6,"RERI",7.2,bold=TRUE)
  dot(55,138.6,blue,.85,21,white)
  txt(57.6,138.6,"AP",7.2,bold=TRUE)
  txt(103,138.6,"Estimate (95% CI)",7.1,align="right",bold=TRUE)
  dot(118.5,138.6,violet,.9,23)
  txt(121,138.6,"Synergy index",7.2,bold=TRUE)
  txt(179,138.6,"SI (95% CI)",7.1,align="right",bold=TRUE)
  seg(3,142,180,142)
  rect(3,153,177,11)
  f0 <- map(c(-.12,.18),c(33,71))
  f1 <- map(c(.62,1.93),c(109,147))
  seg(f0(0),142,f0(0),175.5,lt=2)
  seg(f1(1),142,f1(1),175.5,lt=2)
  for(i in 1:3) {
    y <- 147.5+11*(i-1)
    txt(4,y,c("Physical inactivity","Hypertension","Ever smoking")[i],7.1,bold=TRUE)
    for(k in 1:3) {
      z <- one(add[add$subgroup==c("Physical_activity","Hypertension","Smoking")[i] &
                     add$measure==c("RERI","AP","SI")[k],])
      yy <- y + c(-2.1,2.1,0)[k]
      whisk(if(k==3) f1 else f0,yy,z$estimate,z$lower,z$upper,c(red,blue,violet)[k],
            c(22,21,23)[k],.85,c(red,white,violet)[k])
      txt(if(k==3) 179 else 103,yy,ci(z$estimate,z$lower,z$upper,3),6.9,align="right",maxw=29)
    }
  }
  ticks <- c(-.1,0,.1)
  axisx(f0,175.5,ticks,num(ticks,2),lim=c(-.12,.18))
  ticks <- c(.75,1,1.25,1.5,1.75)
  axisx(f1,175.5,ticks,num(ticks,2),lim=c(.62,1.93))
}


FigS7 <- function() {
  d <- readres("clinical_prediction_and_evalues")
  s <- readres("table_s12_prediction_evalues")
  endpoints <- c("cvd","landmark","landmark_beyond_latest")
  preds <- subset(d,analysis=="prediction" & cohort=="Pooled_core_CC" & track=="Complete_Case")
  pred_sum <- subset(s,!is.na(C_base) & cohort=="Pooled_core_CC" & track=="Complete_Case")
  stopifnot(nrow(preds)==4L, nrow(pred_sum)==4L,
            setequal(preds$endpoint,c(endpoints,"cvd_no_lookahead")),
            setequal(pred_sum$endpoint,c(endpoints,"cvd_no_lookahead")))
  preds <- preds[preds$endpoint %in% endpoints, ]
  pred_sum <- pred_sum[pred_sum$endpoint %in% endpoints, ]
  ptext <- function(x,y,p) {
    txt(x,y,"P",7,italic=TRUE)
    txt(x+2.3,y,if(p < .001) "< 0.001" else paste("=",pv(p)),7)
  }
  panel("A",3,3)
  panel("B",94,3)
  panel("C",3,102)
  txt(4,10.2,"Pooled complete cases",7.3,bold=TRUE)
  dot(40,10.2,blue,.85,21,white)
  txt(42.3,10.2,"Base model",7,bold=TRUE)
  dot(63.6,10.2,red,.85,22)
  txt(65.9,10.2,"+ PEF predictor",7,bold=TRUE)
  seg(3,14.1,89,14.1)
  seg(94,14.1,180,14.1)
  txt(115,10.2,"10-year cNRI (95% CI)",7.3,align="center",bold=TRUE)
  txt(159,10.2,"10-year IDI × 100 (95% CI)",7.3,align="center",bold=TRUE)
  rect(3,38.6,86,24.4)
  rect(94,38.6,86,24.4)
  limits <- list(c(.655,.692),c(-.07,.13),c(-.055,.19))
  c_index <- c(preds$C_base,preds$C_plus_pef)
  stopifnot(min(c_index)>limits[[1]][1], max(c_index)<limits[[1]][2])
  f <- map(limits[[1]],c(5,87))
  g <- list(map(limits[[2]],c(97,133)),map(limits[[3]],c(141,177)))
  for (i in seq_along(endpoints)) {
    endpoint <- endpoints[i]
    z <- one(preds[preds$endpoint==endpoint,])
    t <- one(pred_sum[pred_sum$endpoint==endpoint,])
    stopifnot(z$n==t$n, z$events==t$events, z$horizon_years==10, round(z$C_base,5)==t$C_base,
              round(z$C_plus_pef,5)==t$C_plus, round(z$LR_chisq,2)==t$LR_chisq,
              round(z$delta_AIC,2)==t$delta_AIC,pv(z$delta_C_p)==t$P_delta_C,pv(z$LR_p)==t$P_LR,
              z$exposure==c("pef_pct_pred","pef_traj4","pef_traj4")[i],
              grepl("landmark_lag",z$base_terms,fixed=TRUE)==(i==3),
              grepl("ns(pef_pct_pred_landmark",z$base_terms,fixed=TRUE)==(i==3),
              grepl("+pef_pct_pred",z$base_terms,fixed=TRUE)==(i==2))
    y <- 24.9 + 24.4*(i-1)
    name <- c("Incident CVD","Post-landmark CVD","Post-landmark CVD (latest-PEF base)")[i]
    base <- c("Base covariates","Base + baseline PEF","Base + reassessment PEF spline + lag")[i]
    predictor <- if(i==1) "+ Baseline PEF (% predicted)" else "+ Two-wave PEF phenotype"
    txt(4,y-7.3,name,7.4,bold=TRUE,maxw=44)
    txt(88,y-7.3,paste0(length(strsplit(z$studies,"+",fixed=TRUE)[[1]]),
                        " cohorts, n = ",count(z$n),", ",count(z$events)," events"),6.8,muted,"right",maxw=38.5)
    txt(95,y-7.3,base,7.1,bold=TRUE,maxw=42)
    txt(179,y-7.3,predictor,7,muted,"right",maxw=40)
    x0 <- f(z$C_base)
    x1 <- f(z$C_plus_pef)
    seg(f(limits[[1]][1]),y,f(limits[[1]][2]),y,rule,.5)
    seg(x0,y+1.65,x1,y-1.65,muted,1.1)
    dot(x0,y+1.65,blue,.9,21,white)
    dot(x1,y-1.65,red,.9,22)
    txt(x0-2.1,y+1.65,num(z$C_base,5),7.5,blue,"right",TRUE)
    txt(x1+2.1,y-1.65,num(z$C_plus_pef,5),7.5,red,bold=TRUE)
    txt(4,y+6,paste0("ΔC = ",if(z$delta_C>0) "+" else "",
                     ci(z$delta_C,z$delta_C_lower,z$delta_C_upper,5)),7.2,bold=TRUE,maxw=50)
    ptext(57,y+6,z$delta_C_p)
    txt(4,y+10.3,paste("LR χ² =", num(t$LR_chisq)),7.1)
    ptext(24,y+10.3,z$LR_p)
    txt(57,y+10.3,paste("ΔAIC =", num(t$delta_AIC)),7.1)
    for(k in 1:2) {
      mult <- c(1,100)[k]
      var <- c("cNRI","IDI")[k]
      val <- function(suffix) mult*z[[paste0(var,suffix)]]
      x <- c(115,159)[k]
      col <- c(blue,red)[k]
      seg(g[[k]](0),y-4.1,g[[k]](0),y+4.1,lt=2)
      whisk(g[[k]],y,val(""),val("_lower"),val("_upper"),col,c(21,22)[k],.95)
      txt(x,y+6,ci(val(""),val("_lower"),val("_upper"),c(4,3)[k]),
          7.2,ink,"center",TRUE,maxw=38)
      ptext(x-4.9,y+10.3,z[[paste0(var,"_p")]])
    }
  }
  ticks <- seq(.66,.69,.01)
  axisx(f,87.5,ticks,num(ticks,2),"Harrell’s C-index",lim=limits[[1]])
  for(k in 1:2) {
    ticks <- list(seq(-.05,.10,.05),seq(-.05,.15,.05))[[k]]
    axisx(g[[k]],87.5,ticks,num(ticks,2),c("cNRI","IDI (%)")[k],lim=limits[[k+1]])
  }
  seg(3,99.5,180,99.5)

  # Use the non-rare-outcome approximation and the corresponding E-values.
  primary <- function(x) {
    z <- x[x$cohort=="Pooled_MICE" &
             x$term %in% c("3_Reduced_lt60","Recovered_vs_Persistent_Impaired"),]
    stopifnot(nrow(z)==5,!anyDuplicated(z$endpoint))
    z[match(c("hf","stroke","heart","cvd","landmark"),z$endpoint),]
  }
  e <- primary(subset(d,analysis=="E_value" & population=="all"))
  summary <- primary(s)
  stopifnot(all(round(e$E_value_point,3)==summary$E_value_point),
            all(round(e$E_value_ci_limit,3)==summary$E_value_ci_limit))
  txt(4,111,"Endpoint / contrast",7.3,bold=TRUE)
  dot(67.8,111,red,.8,22)
  txt(76.5,111,"Point",7,align="right",bold=TRUE)
  dot(80,111,blue,.8,21,white)
  txt(98,111,"95% CI limit",7,align="right",bold=TRUE)
  seg(3,114.5,99,114.5)
  txt(4,118.5,"PEF <60% vs ≥100% predicted",7.2,bold=TRUE)
  h <- map(c(1,2.2),c(32,64))
  labels <- c("Heart failure","Stroke","Heart disease","Composite CVD","Post-landmark CVD")
  rows <- c(125,133,141,149,166)
  for(i in 1:5) {
    y <- rows[i]
    if(i%%2==0) rect(3,y-4,96,8)
    if(i==5) {
      seg(3,153,99,153)
      txt(4,158,"Recovered vs persistently impaired",7.2,bold=TRUE)
    }
    txt(6,y,labels[i],7.1,maxw=25)
    l <- h(e$E_value_ci_limit[i])
    u <- h(e$E_value_point[i])
    seg(l,y,u,y,muted,.9)
    dot(l,y,blue,.9,21,white)
    dot(u,y,red,.9,22)
    txt(76.5,y,num(e$E_value_point[i],3),7.3,align="right",bold=TRUE)
    txt(98,y,num(e$E_value_ci_limit[i],3),7.3,align="right")
  }
  axisx(h,172,seq(1,2.2,.3),num(seq(1,2.2,.3),1),"E-value")
  txt(147,111,"Confounding strength at the observed risk ratio",7.3,align="center",bold=TRUE,maxw=63)
  x <- map(c(1,4),c(116,178))
  y <- map(c(1,4),c(172,116))
  for(i in 1:2) {
    # Solve EU * UD / (EU + UD - 1) = RR for UD, within the visible domain.
    rr <- e$RR_approx[i]
    eu <- seq(rr * 3/(4-rr),4,length.out=320)
    ud <- rr * (eu-1)/(eu-rr)
    col <- c(red,violet)[i]
    v <- e$E_value_point[i]
    stopifnot(abs(v^2 / (2*v - 1) - rr) < 1e-9)
    seg(x(v),y(1),x(v),y(v),rule,.55,2)
    seg(x(1),y(v),x(v),y(v),rule,.55,2)
    path(x(eu),y(ud),col,1.25,c(1,2)[i])
    dot(x(v),y(v),col,.95,c(22,23)[i])
    txt(if(i==1) x(v)+4 else 151,if(i==1) y(v)-3.3 else 163.3,paste0(labels[i],"  ",num(v,2)),7.4,col,bold=TRUE)
  }
  axisx(x,172,seq(1,4,.5),num(seq(1,4,.5),1),"Exposure–confounder risk ratio")
  axisy(y,116,seq(1,4,.5),num(seq(1,4,.5),1),"Confounder–outcome risk ratio",offset=10)
}

# ragg encodes RGB JPEGs without physical-resolution fields. Add only
# TIFF XResolution, YResolution and ResolutionUnit in a JPEG EXIF segment.
jpeg_density <- function(file,dpi=400L) {
  jpg <- readBin(file,"raw",n=file.size(file))
  stopifnot(identical(jpg[1:2],as.raw(c(255,216))))
  uint <- function(x,size=4L) writeBin(as.integer(x),raw(),size=size,endian="big")
  tag <- function(id,kind,value) c(uint(c(id,kind),2),uint(1),value)
  tiff <- c(charToRaw("MM"),uint(42,2),uint(8),uint(3,2),
            tag(282,5,uint(50)),tag(283,5,uint(58)),tag(296,3,uint(c(2,0),2)),
            uint(0),uint(c(dpi,1,dpi,1)))
  exif <- c(charToRaw("Exif"),raw(2),tiff)
  segment <- c(as.raw(c(255,225)),uint(2+length(exif),2),exif)
  writeBin(c(jpg[1:2],segment,jpg[-(1:2)]),file)
}


# Device-level preflight. The manual grid has publication panels containing
# axes, statistical columns and legends, plus four graphical abstract cards.
qa <- new.env(parent=emptyenv())
frames <- list(
  Fig1=cbind(c(177,86,86), c(80,98,98)),
  Fig2=cbind(c(101.2,70.2,177), c(83.5,83.5,108)),
  Fig3=cbind(c(86,86,56,56,56), c(94,94,86,86,86)),
  FigS2=cbind(c(86,86), c(123,123)),
  FigS3=cbind(c(91,82,177), c(96,96,96)),
  FigS4=cbind(c(177,86,86), c(91,100,100)),
  FigS5=cbind(c(177,86,86), c(99,97,97)),
  FigS6=cbind(c(177,177), c(124,53)),
  FigS7=cbind(c(86,86,177), c(94,94,80))
)
check_frames <- function(id) {
  if(id=="FigS1") return(NULL)
  cards <- id=="Graphical_Abstract"
  sizes <- if(cards) do.call(rbind,abstract_zones)[,3:4] else frames[[id]]
  origins <- if(cards) lapply(abstract_zones,function(z) z[1:2]) else qa$anchors
  stopifnot(length(origins)==nrow(sizes))
  if(!cards) stopifnot(identical(names(origins),LETTERS[seq_along(origins)]))
  pt <- function(v) convertWidth(mm(v),"bigpts",TRUE)
  boxes <- lapply(seq_along(origins),function(i) {
    a <- origins[[i]]
    b <- a+sizes[i,]
    stopifnot(all(a>=0),all(b<=c(qa$width,qa$height)))
    p <- list(id=names(origins)[i],bbox_pt=pt(c(a[1],qa$height-b[2],b[1],qa$height-a[2])))
    if(!cards) p$panel_label_anchor_pt <- pt(c(a[1]+1.5,qa$height-a[2]-2))
    p
  })
  groups <- function(k) {
    v <- split(names(origins),vapply(origins,function(a) a[k],numeric(1)))
    unname(Filter(function(a) length(a)>1,v))
  }
  rows <- if(cards) list(c("incident","landmark")) else groups(2)
  if(cards) {
    stopifnot(identical(names(origins),c("anchor","incident","landmark","trajectory")))
    for(i in 1:3) for(j in (i+1):4) {
      a <- abstract_zones[[i]]
      b <- abstract_zones[[j]]
      stopifnot(a[1]+a[3]<b[1] || b[1]+b[3]<a[1] || a[2]+a[4]<b[2] || b[2]+b[4]<a[2])
    }
  }
  for(ids in rows) {
    ii <- match(ids,names(origins))
    h <- sizes[ii,2]
    w <- sizes[ii,1]
    gaps <- diff(vapply(origins[ii],function(a) a[1],numeric(1)))-head(w,-1)
    stopifnot(diff(range(pt(h)))<=1.5,all(gaps>0),diff(range(pt(gaps)))<=1.5)
    if(!id %in% c("Fig2","FigS3")) stopifnot(diff(range(pt(w)))<=1.5)
  }
  out <- list(schema_version=1L,figure=list(width_pt=pt(qa$width),height_pt=pt(qa$height)),panels=boxes,
              row_groups=rows,column_groups=if(id=="FigS6") groups(1) else list())
  if(id %in% c("Fig2","FigS3")) out$exemptions <- list(list(panels=c("A","B"),checks=list("panel-width"),
      reason="Unequal width allocation for the upper pair of panels"))
  out
}
check_labels <- function(id) {
  t <- do.call(rbind,qa$labels)
  if(id=="Graphical_Abstract") {
    inside <- vapply(abstract_zones,function(z)
      t$x>z[1] & t$y>z[2] & t$r<z[1]+z[3] & t$b<z[2]+z[4],logical(nrow(t)))
    stopifnot(all(rowSums(inside)==1L),all(colSums(inside)>0L),all(t$fontsize>=8 & t$fontsize<=9.6))
    stopifnot(sum((t$r-t$x)*(t$b-t$y))<.22*qa$width*qa$height)
  }
  stopifnot(!any(grepl("_|>=|<=|->|\x60|1 - KM|Note:|^[(][A-E][)]$|^[A-E][.]$",t$text)))
  for(i in seq_len(nrow(t))) {
    hit <- which(seq_len(nrow(t))>i & t$r>t$x[i] & t$x<t$r[i] & t$y<t$b[i] & t$b>t$y[i])
    if(length(hit)) stop(id," overlapping labels: ",t$text[i]," / ",t$text[hit[1]])
  }
  t$text
}

# Keep the single vector page, discarding the document dictionary (including
# the wall-clock timestamp). The deterministic file ID depends on page content.
clean_pdf <- function(file) {
  tmp <- tempfile(fileext=".pdf")
  exact <- tempfile(fileext=".pdf")
  patch <- tempfile(fileext=".json")
  on.exit(unlink(c(tmp,exact,patch)))
  status <- system2(qpdf,c("--empty","--deterministic-id","--pages",shQuote(file),"--",shQuote(tmp)))
  stopifnot(status==0, file.size(tmp)>15360)
  # Cairo truncates the page to integral points. Enlarge the page box by
  # the missing fraction of a point without scaling any marks or type.
  pages <- system2(qpdf,c("--show-pages",shQuote(tmp)),stdout=TRUE)
  page <- grep("^page [0-9]+:",pages,value=TRUE)
  stopifnot(length(page)==1L)
  ref <- sub("^page 1: ([0-9]+) .*","\\1",page)
  obj <- system2(qpdf,c("--json-output",paste0("--json-object=",ref),shQuote(tmp)),stdout=TRUE)
  data <- jsonlite::fromJSON(paste(obj,collapse="\n"),simplifyVector=FALSE)
  v <- data$qpdf[[2]][[1]]$value
  stopifnot(v[["/Type"]]=="/Page")
  box <- c(0,0,qa$width,qa$height)*72/25.4
  stopifnot(max(abs(unlist(v[["/MediaBox"]])-box))<1)
  data$qpdf[[2]][[1]]$value[["/MediaBox"]] <- box
  jsonlite::write_json(data,patch,auto_unbox=TRUE,digits=10)
  status <- system2(qpdf,c("--deterministic-id",shQuote(paste0("--update-from-json=",patch)),
                           shQuote(tmp),shQuote(exact)))
  stopifnot(status==0,file.size(exact)>15360)
  writeBin(readBin(exact,"raw",n=file.size(exact)),file)
}
render <- function(id,w,h,format) {
  file <- file.path(staging,paste0(id,".",format))
  if(format=="pdf") {
    grDevices::cairo_pdf(file,width=w/25.4,height=h/25.4,family="Arial",bg="white",onefile=TRUE)
  } else {
    ragg::agg_jpeg(file,width=w,height=h,units="mm",res=400,quality=98,background="white")
  }
  qa$id <- id
  qa$labels <- list()
  qa$anchors <- list()
  qa$width <- w
  qa$height <- h
  tryCatch({
    grid.newpage()
    get(id,mode="function")()
    frame <- check_frames(id)
    labels <- check_labels(id)
  },finally=dev.off())
  if(format=="pdf") clean_pdf(file) else jpeg_density(file)
  list(frame=frame,labels=labels)
}

spec <- list(Graphical_Abstract=c(180,125),Fig1=c(183,185),Fig2=c(183,198),
             Fig3=c(183,190),FigS1=c(183,178),FigS2=c(183,130),FigS3=c(183,200),
             FigS4=c(183,198),FigS5=c(183,205),FigS6=c(183,185),FigS7=c(183,185))
metadata <- jsonlite::fromJSON(file.path("results","Source_Results.json"))$metadata
stopifnot(setequal(names(spec),names(metadata$figures)),metadata$m==20,
          metadata$confidence_level==.95,capabilities("cairo"),requireNamespace("ragg",quietly=TRUE))
qpdf <- unname(Sys.which("qpdf"))
if(!nzchar(qpdf)) stop("Install the qpdf executable or put the Rtools usr/bin directory on PATH.")
dir.create("figures",showWarnings=FALSE)
# Keep the last complete set intact until both devices pass every layout check.
staging <- tempfile("figures-")
stopifnot(dir.create(staging))
layouts <- list()
for(id in names(spec)) {
  message("Rendering ",id)
  size <- spec[[id]]
  pdf <- render(id,size[1],size[2],"pdf")
  jpg <- render(id,size[1],size[2],"jpg")
  stopifnot(identical(pdf$labels,jpg$labels))
  layouts[[id]] <- pdf$frame
}
ready <- list.files(staging,full.names=TRUE)
stopifnot(length(ready)==2L*length(spec))
# Leave byte-identical figures in place, including their modification times.
changed <- vapply(ready,function(src) {
  dst <- file.path("figures",basename(src))
  !file.exists(dst) || file.size(dst)!=file.size(src) ||
    !identical(readBin(src,"raw",file.size(src)),readBin(dst,"raw",file.size(dst)))
},logical(1))
if(any(changed)) stopifnot(all(file.copy(ready[changed],"figures",overwrite=TRUE)))
audit_dir <- file.path("internal_audit","ejpc_figures")
dir.create(audit_dir,recursive=TRUE,showWarnings=FALSE)
jsonlite::write_json(layouts,file.path(audit_dir,"layouts.json"),pretty=TRUE,auto_unbox=TRUE,digits=8)
obsolete <- file.path("figures",c("Fig4.pdf","Fig4.jpg","Fig5.pdf","Fig5.jpg"))
stopifnot(all(file.remove(obsolete[file.exists(obsolete)])))
message("Exported ",length(spec)," PDF/JPEG pairs.")
