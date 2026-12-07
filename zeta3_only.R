# Common-trend sensitivity: perturb zeta3 (M1 -> Y2) only.
# All other structural coefficients remain at their common-trend baseline values.
# No unrestricted/ignorability grid is rerun. Requires data.table; ggplot2 for plots.
library(data.table)
setDTthreads(as.integer(Sys.getenv("R_THREADS","1")))
N_POINTS <- as.integer(Sys.getenv("N_POINTS","7"))
stopifnot(N_POINTS %in% c(3L,7L,9L))
TOL <- 1e-10
p_m2_x <- p_y2_x <- .2
hs <- sort(unique(c(0,as.numeric(strsplit(Sys.getenv("CT_DEPARTURES",
 "-0.2,-0.1,-0.05,0,0.05,0.1,0.2"),",",fixed=TRUE)[[1]]))))
stopifnot(all(is.finite(hs)))
ng <- if(N_POINTS==3L) c(-.1,0,.1) else {
 positive <- .1^(1/2^(0:((N_POINTS-3L)/2L)))
 c(-positive,0,rev(positive))
}
out <- Sys.getenv("OUTPUT_DIR","common_trend_zeta3_results")
checkpoint <- file.path(out,"checkpoint.rds")
if(dir.exists(out) && !file.exists(checkpoint)) stop("Existing output folder has no checkpoint; choose a new OUTPUT_DIR.")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
bias_names <- c("bias_naive","bias_ancova","bias_change","bias_change_1")
calculate_chunk <- function(grid1) {
grid1[, var_eps_u2 := 1 - p_u2_u1^2]
grid1[, var_eps_m1 := 1 - p_m1_u1^2]
grid1[, var_eps_y1 := 1 - p_y1_u1^2 - p_y1_m1^2 - 2 * p_y1_u1 * p_m1_u1 * p_y1_m1]
grid1[, var_eps_m2 := (1 - p_m2_m1^2 - p_m2_u2^2 - p_m2_x^2 - p_m2_y1^2 + (1 - p_m2_m1^2 - p_m2_u2^2 - p_m2_x^2 - p_m2_y1^2 - 
    p_m2_m1 * (2 * p_m2_u2 * p_u2_u1 * p_m1_u1 + 2 * p_m2_y1 * p_y1_m1 + 2 * p_m2_y1 * p_y1_u1 * p_m1_u1) - 
    p_m2_u2 * (2 * p_m2_m1 * p_m1_u1 * p_u2_u1 + 2 * p_m2_y1 * p_y1_m1 * p_m1_u1 * p_u2_u1 + 2 * p_m2_y1 * 
        p_y1_u1 * p_u2_u1) - p_m2_y1 * (2 * p_m2_m1 * p_y1_m1 + 2 * p_m2_m1 * p_m1_u1 * p_y1_u1 + 2 * 
    p_m2_u2 * p_u2_u1 * p_m1_u1 * p_y1_m1 + 2 * p_m2_u2 * p_u2_u1 * p_y1_u1)))/2]
grid1[, var_eps_y2 := (1 - p_y2_y1^2 - p_y2_m2^2 - p_y2_u2^2 - p_y2_x^2 - p_y2_m1^2 + (1 - p_y2_y1^2 - p_y2_m2^2 - p_y2_u2^2 - 
    p_y2_x^2 - p_y2_m1^2 - p_y2_m2 * (2 * p_y2_m1 * p_m2_m1 + 2 * p_y2_m1 * p_y1_m1 * p_m2_y1 + 2 * p_y2_m1 * 
    p_m1_u1 * p_u2_u1 * p_m2_u2 + 2 * p_y2_m1 * p_m1_u1 * p_y1_u1 * p_m2_y1 + 2 * p_y2_u2 * p_u2_u1 * 
    p_m1_u1 * p_m2_m1 + 2 * p_y2_u2 * p_u2_u1 * p_m1_u1 * p_y1_m1 * p_m2_y1 + 2 * p_y2_u2 * p_m2_u2 + 
    2 * p_y2_u2 * p_u2_u1 * p_y1_u1 * p_m2_y1 + 2 * p_y2_x * p_m2_x + 2 * p_y2_y1 * p_m2_y1 + 2 * p_y2_y1 * 
    p_y1_m1 * p_m2_m1 + 2 * p_y2_y1 * p_y1_m1 * p_m1_u1 * p_u2_u1 * p_m2_u2 + 2 * p_y2_y1 * p_y1_u1 * 
    p_m1_u1 * p_m2_m1 + 2 * p_y2_y1 * p_y1_u1 * p_u2_u1 * p_m2_u2) - p_y2_m1 * (2 * p_y2_m2 * p_m2_m1 + 
    2 * p_y2_m2 * p_m2_u2 * p_u2_u1 * p_m1_u1 + 2 * p_y2_m2 * p_m2_y1 * p_y1_m1 + 2 * p_y2_m2 * p_m2_y1 * 
    p_y1_u1 * p_m1_u1 + 2 * p_y2_u2 * p_u2_u1 * p_m1_u1 + 2 * p_y2_y1 * p_y1_m1 + 2 * p_y2_y1 * p_y1_u1 * 
    p_m1_u1) - p_y2_y1 * (2 * p_y2_m1 * p_y1_m1 + 2 * p_y2_m1 * p_m1_u1 * p_y1_u1 + 2 * p_y2_m2 * p_m2_m1 * 
    p_y1_m1 + 2 * p_y2_m2 * p_m2_m1 * p_m1_u1 * p_y1_u1 + 2 * p_y2_m2 * p_m2_u2 * p_u2_u1 * p_m1_u1 * 
    p_y1_m1 + 2 * p_y2_m2 * p_m2_u2 * p_u2_u1 * p_y1_u1 + 2 * p_y2_m2 * p_m2_y1 + 2 * p_y2_u2 * p_u2_u1 * 
    p_m1_u1 * p_y1_m1 + 2 * p_y2_u2 * p_u2_u1 * p_y1_u1) - p_y2_u2 * (2 * p_y2_m1 * p_m1_u1 * p_u2_u1 + 
    2 * p_y2_m2 * p_m2_m1 * p_m1_u1 * p_u2_u1 + 2 * p_y2_m2 * p_m2_u2 + 2 * p_y2_m2 * p_m2_y1 * p_y1_m1 * 
    p_m1_u1 * p_u2_u1 + 2 * p_y2_m2 * p_m2_y1 * p_y1_u1 * p_u2_u1 + 2 * p_y2_y1 * p_y1_m1 * p_m1_u1 * 
    p_u2_u1 + 2 * p_y2_y1 * p_y1_u1 * p_u2_u1) - 2 * p_y2_m2 * p_m2_x * p_y2_x))/2]


grid1 <- grid1[var_eps_u2 > TOL & var_eps_m1 > 1e-10 & var_eps_y1 > 1e-10 & var_eps_m2 > 1e-10 & var_eps_y2 > 1e-10]
for (v in c("m1","y1","m2","y2")) grid1[, (paste0("eps_",v)) := sqrt(get(paste0("var_eps_",v)))]

grid1[, rm2y2 := p_y2_m2 + p_m2_m1 * p_y1_m1 * p_y2_y1 + p_m2_m1 * p_y2_m1 + p_m2_m1 * p_m1_u1 * p_u2_u1 * p_y2_u2 + p_m2_m1 * 
    p_m1_u1 * p_y1_u1 * p_y2_y1 + p_m2_u2 * p_y2_u2 + p_m2_u2 * p_u2_u1 * p_m1_u1 * p_y1_m1 * p_y2_y1 + 
    p_m2_u2 * p_u2_u1 * p_m1_u1 * p_y2_m1 + p_m2_u2 * p_u2_u1 * p_y1_u1 * p_y2_y1 + p_m2_x * p_y2_x + 
    p_m2_y1 * p_y2_y1 + p_m2_y1 * p_y1_m1 * p_y2_m1 + p_m2_y1 * p_y1_m1 * p_m1_u1 * p_u2_u1 * p_y2_u2 + 
    p_m2_y1 * p_y1_u1 * p_m1_u1 * p_y2_m1 + p_m2_y1 * p_y1_u1 * p_u2_u1 * p_y2_u2]
grid1[, rm1m2 := p_m2_m1 + p_m1_u1 * p_u2_u1 * p_m2_u2 + p_y1_m1 * p_m2_y1 + p_m1_u1 * p_y1_u1 * p_m2_y1]
grid1[, rm1y2 := p_m2_m1 * p_y2_m2 + p_m1_u1 * p_u2_u1 * p_y2_u2 + p_y1_m1 * p_y2_y1 + p_m1_u1 * p_y1_u1 * p_y2_y1 + p_m1_u1 * 
    p_u2_u1 * p_m2_u2 * p_y2_m2 + p_y1_m1 * p_m2_y1 * p_y2_m2 + p_y2_m1 + p_m1_u1 * p_y1_u1 * p_m2_y1 * 
    p_y2_m2]
grid1[, ry1m2 := p_m2_m1 * p_y1_m1 + p_m2_m1 * p_m1_u1 * p_y1_u1 + p_y1_m1 * p_m1_u1 * p_u2_u1 * p_m2_u2 + p_y1_u1 * p_u2_u1 * 
    p_m2_u2 + p_m2_y1]
grid1[, ry1y2 := p_y2_m2 * p_m2_y1 + p_y2_y1 + p_y2_m2 * p_m2_m1 * p_y1_m1 + p_y2_m1 * p_y1_m1 + p_y2_m2 * p_m2_m1 * p_m1_u1 * 
    p_y1_u1 + p_y2_m1 * p_m1_u1 * p_y1_u1 + p_y2_m2 * p_m2_u2 * p_u2_u1 * p_m1_u1 * p_y1_m1 + p_y2_u2 * 
    p_u2_u1 * p_m1_u1 * p_y1_m1 + p_y2_m2 * p_m2_u2 * p_u2_u1 * p_y1_u1 + p_y2_u2 * p_u2_u1 * p_y1_u1]
grid1[, rm1y1 := p_y1_m1 + p_m1_u1 * p_y1_u1]
grid1[, rm1x := 0]
grid1[, ry1x := 0]
grid1[, rm2x := p_m2_x]
grid1[, ry2x := p_m2_x * p_y2_m2 + p_y2_x]
grid1[, ry1m2_m1 := (ry1m2 - rm1y1 * rm1m2)/sqrt((1 - rm1y1^2) * (1 - rm1m2^2))]
grid1[, ry1y2_m1 := (ry1y2 - rm1y1 * rm1y2)/sqrt((1 - rm1y1^2) * (1 - rm1y2^2))]
grid1[, rm2y2_m1 := (rm2y2 - rm1m2 * rm1y2)/sqrt((1 - rm1m2^2) * (1 - rm1y2^2))]
grid1[, ry1x_m1 := (ry1x - rm1y1 * rm1x)/sqrt((1 - rm1y1^2) * (1 - rm1x^2))]
grid1[, rxy2_m1 := (ry2x - rm1x * rm1y2)/sqrt((1 - rm1x^2) * (1 - rm1y2^2))]
grid1[, rxm2_m1 := (rm2x - rm1x * rm1m2)/sqrt((1 - rm1x^2) * (1 - rm1m2^2))]
grid1[, sd_m2_m1y1 := sqrt(1 - (ry1m2^2 + rm1m2^2 - 2 * ry1m2 * rm1m2 * rm1y1)/(1 - rm1y1^2))]
grid1[, sd_y2_m1y1 := sqrt(1 - (ry1y2^2 + rm1y2^2 - 2 * ry1y2 * rm1y2 * rm1y1)/(1 - rm1y1^2))]
grid1[, by2m2_x := (rm2y2 - ry2x * rm2x)/((1 - rm2x^2))]
grid1[, rm2y2_m1y1 := (rm2y2_m1 - ry1m2_m1 * ry1y2_m1)/sqrt((1 - ry1m2_m1^2) * (1 - ry1y2_m1^2))]
grid1[, rxy2_m1y1 := (rxy2_m1 - ry1x_m1 * ry1y2_m1)/sqrt((1 - ry1x_m1^2) * (1 - ry1y2_m1^2))]
grid1[, rxm2_m1y1 := (rxm2_m1 - ry1x_m1 * ry1m2_m1)/sqrt((1 - ry1x_m1^2) * (1 - ry1m2_m1^2))]
grid1[, bm2y2_xm1y1 := ((rm2y2_m1y1 - rxm2_m1y1 * rxy2_m1y1)/(1 - rxm2_m1y1^2)) * sd_y2_m1y1/sd_m2_m1y1]


grid1 <- grid1[sd_m2_m1y1^2 * (1-rxm2_m1y1^2) > 1e-10]

# Variance of raw mediator change conditional on X
grid1[, var_dm_x :=
        2 - 2 * rm1m2 - (rm2x - rm1x)^2]

# Covariance between the two raw change scores conditional on X
grid1[, cov_dy_dm_x :=
        (rm2y2 - rm1y2 - ry1m2 + rm1y1) -
        (ry2x - ry1x) * (rm2x - rm1x)]

# Variance of M2 conditional on X
grid1[, var_m2_x :=
        1 - rm2x^2]

# Covariance between Delta Y and M2 conditional on X
grid1[, cov_dy_m2_x :=
        (rm2y2 - ry1m2) -
        (ry2x - ry1x) * rm2x]

# Remove parameter combinations producing invalid conditional variances
grid1 <- grid1[
  var_dm_x > 1e-10 &
  var_m2_x > 1e-10
]

grid1[,`:=`(change = (rm2x - rm1x) *
        cov_dy_dm_x / var_dm_x,
            
            change_1 = rm2x *
        cov_dy_m2_x / var_m2_x,
            ancova = p_m2_x * bm2y2_xm1y1 ,
            truth = p_m2_x * p_y2_m2,
            naive =p_m2_x * by2m2_x)]



# computing bias
grid1[,`:=`(bias_change = change - truth,
            bias_ancova = ancova - truth,
            bias_naive = naive - truth,
            bias_change_1 = change_1 - truth)]
# add the column showing the degree of violation of the ignorability assumption
grid1$diff <- abs(grid1$p_m2_u2 * grid1$p_y2_u2)
# delta1,delta2,delta3,delta4 = p_m1_u1,p_y1_u1,p_m2_u2,p_y2_u2
# zeta1,zeta2,zeta3,zeta4,zeta5 = p_m2_m1,p_y2_y1,p_y2_m1,p_m2_y1,p_y1_m1
# eta = p_u2_u1. The following quantities are covariances, not simulated scores.
grid1[, cov_m2_u2 := p_m2_m1*p_m1_u1*p_u2_u1 +
  p_m2_y1*p_u2_u1*(p_y1_u1+p_m1_u1*p_y1_m1) + p_m2_u2]
grid1[, ct_cov := p_y2_m1*rm1m2 + (p_y2_y1-1)*ry1m2 + p_y2_u2*cov_m2_u2]
grid1[, ct_index := ct_cov/var_m2_x]
grid1[, ct_restriction1 := p_y2_u2-p_u2_u1*((1-p_y2_y1)*
  (p_y1_u1+p_m1_u1*p_y1_m1)-p_m1_u1*p_y2_m1)]
grid1[, ct_restriction2 := p_y2_m1-(1-p_y2_y1)*
  (p_y1_m1+p_m1_u1*p_y1_u1)+p_u2_u1*p_m1_u1*p_y2_u2]
grid1[, `:=`(common_sufficient=abs(ct_restriction1)<=TOL &
  abs(ct_restriction2)<=TOL & abs(p_m2_y1)<=TOL,
  linear_common=abs(ct_index)<=TOL, ignorable=diff<=TOL)]



  grid1 <- grid1[is.finite(ancova) & is.finite(naive) & is.finite(change) & is.finite(change_1)]
  grid1
}

# Checkpoint after every beta/zeta1 block (49 blocks on the seven-point grid).
script_arg <- grep('^--file=',commandArgs(FALSE),value=TRUE)
config <- list(points=N_POINTS,h=hs,alpha=p_m2_x,gamma=p_y2_x,
 md5=if(length(script_arg)) unname(tools::md5sum(sub('^--file=','',script_arg[1]))) else NA)
curves <- NULL; completed <- 0L; baseline_N <- 0
if(file.exists(checkpoint)) {
 z <- readRDS(checkpoint)
 if(!identical(config,z$config)) stop('Code/settings differ from checkpoint. Use a new output folder.')
 curves <- z$curves; completed <- z$completed; baseline_N <- z$baseline_N
 message('Resuming after block ',completed)
}
free <- c('p_y2_y1','p_m2_u2','p_y1_u1','p_m1_u1','p_y1_m1','p_u2_u1')
block <- 0L
for(beta in ng) for(zeta1 in ng) {
 block <- block+1L
 if(block<=completed) next
 raw <- do.call(CJ,setNames(rep(list(ng),length(free)),free))
 raw[,`:=`(p_y2_m2=beta,p_m2_m1=zeta1,p_m2_x=.2,p_y2_x=.2,p_m2_y1=0)]
 raw[,p_y2_u2:=p_u2_u1*(1-p_y2_y1)*p_y1_u1*(1-p_m1_u1^2)/(1-p_u2_u1^2*p_m1_u1^2)]
 raw[,p_y2_m1:=(1-p_y2_y1)*(p_y1_m1+p_m1_u1*p_y1_u1)-p_m1_u1*p_u2_u1*p_y2_u2]
 base <- calculate_chunk(copy(raw))
 baseline_N <- baseline_N+nrow(base)
 if(nrow(base)) {
 stopifnot(max(abs(base$bias_change_1))<1e-8,all(base$common_sufficient))
 for(h in hs) {
  d <- copy(base)
  d[,p_y2_m1:=p_y2_m1+h] # zeta3 ONLY; delta3 and delta4 are unchanged.
  if(h!=0) d <- calculate_chunk(d)
  # Exact Change(D) identity for this perturbation, checked for retained rows.
  if(nrow(d)) stopifnot(max(abs(d$bias_change_1-.2*h*d$rm1m2/d$var_m2_x))<1e-8)
  for(v in bias_names) {
   b <- d[[v]]
   row <- data.table(estimator=v,h=h,N=as.double(length(b)),sum_bias=sum(b),
     sum_abs=sum(abs(b)),max_abs=if(length(b)) max(abs(b)) else NA_real_)
   curves <- rbindlist(list(curves,row))[,.(N=sum(N),sum_bias=sum(sum_bias),sum_abs=sum(sum_abs),
     max_abs=if(all(is.na(max_abs))) NA_real_ else max(max_abs,na.rm=TRUE)),by=.(estimator,h)]
  }
 }
 }
 tmp <- paste0(checkpoint,'.tmp')
 saveRDS(list(config=config,completed=block,curves=curves,baseline_N=baseline_N),tmp)
 if(!file.rename(tmp,checkpoint)) stop('Checkpoint save failed.')
 message(format(Sys.time()),' block ',block,'/',length(ng)^2,' completed; baseline N=',baseline_N)
}
curves[,`:=`(mean_bias=ifelse(N>0,sum_bias/N,NA_real_),mean_abs_bias=ifelse(N>0,sum_abs/N,NA_real_))]
setorder(curves,estimator,h)
fwrite(curves,file.path(out,'common_trend_zeta3_curve.csv'))
writeLines(c(paste('Baseline admissible N:',baseline_N),paste('Grid:',paste(ng,collapse=', ')),
 'Only zeta3 is perturbed. Other structural coefficients are fixed; residual variances and admissibility are recalculated.',
 'Each retained configuration has equal weight within h. Counts may vary across h.',capture.output(sessionInfo())),file.path(out,'session_info.txt'))
if(Sys.getenv('DRAW_PLOTS','FALSE')=='TRUE') {
 if(requireNamespace('ggplot2',quietly=TRUE)) {
  library(ggplot2)
  labels <- c(bias_naive='Naive',bias_ancova='ANCOVA',bias_change='Change (F)',bias_change_1='Change (D)')
  g <- copy(curves); g[,method:=factor(unname(labels[estimator]),levels=unname(labels))]
  g[abs(mean_abs_bias)<TOL,mean_abs_bias:=0]
  # Portable PDF font defaults to Times. Set PLOT_FONT when a local font is available.
  font <- Sys.getenv('PLOT_FONT','Times')
  p <- ggplot(g,aes(h,mean_abs_bias,color=method,shape=method,linetype=method))+
   geom_hline(yintercept=0,color='grey80')+geom_line(linewidth=.8)+geom_point(size=2.4)+
   scale_color_manual(values=c('Naive'='#777777','ANCOVA'='#222222','Change (F)'='#0072B2','Change (D)'='#D55E00'))+
   scale_shape_manual(values=c('Naive'=16,'ANCOVA'=15,'Change (F)'=17,'Change (D)'=18))+
   scale_linetype_manual(values=c('Naive'='solid','ANCOVA'='dotted','Change (F)'='solid','Change (D)'='dashed'))+
   labs(x=expression('Departure '*h*' from common-trend '*zeta[3]),y='Mean absolute population bias',color=NULL,shape=NULL,linetype=NULL)+
   theme_classic(base_size=12,base_family=font)
  tryCatch(ggsave(file.path(out,'common_trend_zeta3.pdf'),p,device=grDevices::pdf,
    width=7,height=4.7,family=font,useDingbats=FALSE),error=function(e) warning('CSV saved; plot failed: ',conditionMessage(e)))
 } else warning('CSV saved. Install ggplot2 and rerun the same command to create the plot without repeating completed blocks.')
}
message('Saved to: ',normalizePath(out))
