# Shared-confounder boundary analysis: eta=1, U2=U1.
# Only the U2 residual variance is zero. All other admissibility checks retained.
library(data.table)
setDTthreads(as.integer(Sys.getenv("R_THREADS","1")))
N_POINTS <- as.integer(Sys.getenv("N_POINTS","7"))
stopifnot(N_POINTS %in% c(3L,7L,9L))
TOL <- 1e-10
p_m2_x <- p_y2_x <- .2
ng <- if(N_POINTS==3L) c(-.1,0,.1) else {
 positive <- .1^(1/2^(0:((N_POINTS-3L)/2L)))
 c(-positive,0,rev(positive))
}
out <- Sys.getenv("OUTPUT_DIR","eta1_results")
checkpoint <- file.path(out,"checkpoint.rds")
if(dir.exists(out) && !file.exists(checkpoint)) stop("Existing output folder has no checkpoint; choose a new OUTPUT_DIR.")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
bias_names <- c("bias_ancova","bias_naive","bias_change","bias_change_1")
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


grid1 <- grid1[abs(var_eps_u2) <= TOL & var_eps_m1 > 1e-10 & var_eps_y1 > 1e-10 & var_eps_m2 > 1e-10 & var_eps_y2 > 1e-10]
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

# Six inner dimensions cap the default chunk at 7^6 rows.
free <- c('p_y2_y1','p_y2_u2','p_m2_u2','p_m2_y1','p_y1_u1','p_y2_m1','p_m1_u1','p_y1_m1','p_m2_m1','p_y2_m2')
inner <- free[1:6]; outer <- free[7:10]
blocks <- do.call(CJ,setNames(rep(list(ng),length(outer)),outer))
script_arg <- grep('^--file=',commandArgs(FALSE),value=TRUE)
config <- list(points=N_POINTS,eta=1,alpha=.2,gamma=.2,
 md5=if(length(script_arg)) unname(tools::md5sum(sub('^--file=','',script_arg[1]))) else NA)
summary <- curves <- frequency <- NULL
completed <- 0L; candidates <- retained <- 0
if(file.exists(checkpoint)) {
 z <- readRDS(checkpoint)
 if(!identical(config,z$config)) stop('Code/settings differ; use a new OUTPUT_DIR.')
 summary <- z$summary; curves <- z$curves; frequency <- z$frequency
 completed <- z$completed; candidates <- z$candidates; retained <- z$retained
 message('Resuming after block ',completed)
}
for(i in seq_len(nrow(blocks))) {
 if(i<=completed) next
 raw <- do.call(CJ,setNames(rep(list(ng),length(inner)),inner))
 for(v in outer) raw[,(v):=blocks[[v]][i]]
 raw[,`:=`(p_u2_u1=1,p_m2_x=.2,p_y2_x=.2)]
 candidates <- candidates+nrow(raw)
 d <- calculate_chunk(raw)
 retained <- retained+nrow(d)
 if(nrow(d)) {
  # Independent shared-U ANCOVA identity using residual variance of U | M1,Y1.
  # Y1-zeta5*M1 = delta2*U + epsilonY1 supplies the second noisy measure.
  q <- 1/(1+d$p_m1_u1^2/d$var_eps_m1+d$p_y1_u1^2/d$var_eps_y1)
  expected <- .2*d$p_m2_u2*d$p_y2_u2*q/(d$var_eps_m2+d$p_m2_u2^2*q)
  stopifnot(max(abs(d$bias_ancova-expected))<1e-8)
  if(any(d$ignorable)) stopifnot(max(abs(d[ignorable==TRUE]$bias_ancova))<1e-8)
  for(sn in c('all','ignorability','nonzero_confounding')) {
   a <- switch(sn,all=d,ignorability=d[ignorable==TRUE],nonzero_confounding=d[ignorable==FALSE])
   if(!nrow(a)) next
   for(v in bias_names) {
    b <- a[[v]]
    row <- data.table(scenario=sn,estimator=v,N=as.double(length(b)),sum_bias=sum(b),sum_abs=sum(abs(b)),max_abs=max(abs(b)))
    summary <- rbindlist(list(summary,row))[,.(N=sum(N),sum_bias=sum(sum_bias),sum_abs=sum(sum_abs),max_abs=max(max_abs)),by=.(scenario,estimator)]
   }
  }
  for(v in bias_names) {
   b <- d[[v]]
   z <- data.table(estimator=v,diff=round(d$diff,12),b=b)[,.(N=as.double(.N),sum_bias=sum(b),sum_abs=sum(abs(b))),by=.(estimator,diff)]
   curves <- rbindlist(list(curves,z))[,.(N=sum(N),sum_bias=sum(sum_bias),sum_abs=sum(sum_abs)),by=.(estimator,diff)]
   z <- data.table(estimator=v,value=round(b,4))[,.(n=as.double(.N)),by=.(estimator,value)]
   frequency <- rbindlist(list(frequency,z))[,.(n=sum(n)),by=.(estimator,value)]
  }
 }
 tmp <- paste0(checkpoint,'.tmp')
 saveRDS(list(config=config,completed=i,candidates=candidates,retained=retained,summary=summary,curves=curves,frequency=frequency),tmp)
 if(!file.rename(tmp,checkpoint)) stop('Checkpoint save failed.')
 message(format(Sys.time()),' block ',i,'/',nrow(blocks),'; retained=',retained)
}
summary[,`:=`(mean_bias=sum_bias/N,mean_abs_bias=sum_abs/N)]
curves[,`:=`(mean_bias=sum_bias/N,mean_abs_bias=sum_abs/N)]
setorder(curves,estimator,diff)
fwrite(summary,file.path(out,'bias_summary.csv'))
fwrite(curves,file.path(out,'ignorability_violation_curve.csv'))
fwrite(frequency,file.path(out,'bias_frequency.csv'))
fwrite(data.table(candidates=candidates,retained=retained),file.path(out,'counts.csv'))
saveRDS(list(summary=summary,curves=curves,frequency=frequency),file.path(out,'plot_results.rds'))
writeLines(c('eta=1: U2=U1. Only var(epsilon_U2)=0 is allowed.',
 paste('Grid:',paste(ng,collapse=', ')),
 'Exact population biases, not Monte Carlo estimates. Each admissible configuration has equal weight.',
 'nonzero_confounding means delta3*delta4 != 0; it does NOT mean violation of both identifying conditions.',
 capture.output(sessionInfo())),file.path(out,'session_info.txt'))
print(summary)
message('Saved to: ',normalizePath(out))
