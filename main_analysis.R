
# Install once: install.packages(c("data.table", "ggplot2", "ggdist", "jtools", "ragg"))
library(data.table)
N_POINTS <- as.integer(Sys.getenv("N_POINTS", "7"))
INNER_DIM <- as.integer(Sys.getenv("INNER_DIM", "6"))
OUTPUT_DIR <- Sys.getenv("OUTPUT_DIR", paste0("four_scenarios_", format(Sys.time(), "%Y%m%d_%H%M%S")))
DRAW_PLOTS <- Sys.getenv("DRAW_PLOTS", "FALSE") == "TRUE"
setDTthreads(as.integer(Sys.getenv("R_THREADS", "1")))
stopifnot(N_POINTS %in% c(3L, 7L, 9L), INNER_DIM >= 1, INNER_DIM <= 6)
TOL <- 1e-10
# Common-trend sensitivity: perturb zeta3 by h from its exact restricted value,
# keeping delta4 and all other structural coefficients fixed. Recheck unit-variance
# admissibility at every h; counts may differ across departure levels.
CT_DEPARTURES <- as.numeric(strsplit(Sys.getenv(
  "CT_DEPARTURES", "-0.2,-0.1,-0.05,0,0.05,0.1,0.2"), ",", fixed=TRUE)[[1]])
stopifnot(length(CT_DEPARTURES)>0, all(is.finite(CT_DEPARTURES)))
CT_DEPARTURES <- sort(unique(c(0,CT_DEPARTURES)))
CHECKPOINT <- file.path(OUTPUT_DIR,"checkpoint.rds")
if (dir.exists(OUTPUT_DIR) && !file.exists(CHECKPOINT)) stop("Existing directory has no checkpoint; choose a new OUTPUT_DIR.")
if (DRAW_PLOTS) for (pkg in c("ggplot2","ggdist","jtools"))
  if (!requireNamespace(pkg, quietly=TRUE)) stop("Install package: ",pkg)
dir.create(OUTPUT_DIR, recursive=TRUE, showWarnings=FALSE)
# Three points are for testing only.
ng <- if (N_POINTS==3L) c(-.1,0,.1) else {
  positive <- .1^(1/2^(0:((N_POINTS-3L)/2L)))
  c(-positive,0,rev(positive))
}
p_m2_x <- .2
p_y2_x <- .2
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

# Aggregate full-precision bias before rounding only the plot frequencies.
frequency <- summary_table <- wins <- curves <- ct_curves <- NULL
counts <- list()
record_counts <- function(scenario, candidates, retained) {
  z <- counts[[scenario]]
  if (is.null(z)) z <- data.table(scenario=scenario,candidates=0,retained=0)
  z$candidates <- z$candidates + as.double(candidates)
  z$retained <- z$retained + as.double(retained)
  counts[[scenario]] <<- z
}
add_results <- function(d, scenario) {
  if (!nrow(d)) return(invisible(NULL))
  if (scenario=="common" && (max(abs(d$bias_change_1))>1e-8 ||
      !all(d$common_sufficient))) stop("Common-trend check failed.")
  if (scenario=="ignorability" &&
      max(abs(d$bias_ancova))>1e-8) stop("ANCOVA identifying-condition check failed.")
  for (v in bias_names) {
    b <- d[[v]]
    graph1 <- data.table(scenario=scenario,estimator=v,value=round(b,4),diff=round(d$diff,4))
    graph1 <- graph1[,.(n=as.double(.N)),by=.(scenario,estimator,value,diff)]
    frequency <<- rbindlist(list(frequency,graph1),use.names=TRUE)[,
      .(n=sum(n)),by=.(scenario,estimator,value,diff)]
    z <- data.table(scenario=scenario,estimator=v,N=as.double(length(b)),
      sum_bias=sum(b),sum_abs=sum(abs(b)),max_abs=max(abs(b)))
    summary_table <<- rbindlist(list(summary_table,z),use.names=TRUE)[,
      .(N=sum(N),sum_bias=sum(sum_bias),sum_abs=sum(sum_abs),max_abs=max(max_abs)),
      by=.(scenario,estimator)]
    if (scenario=="general") {
      z <- data.table(estimator=v,diff=round(d$diff,12),b=b)[,
        .(N=as.double(.N),sum_bias=sum(b),sum_abs=sum(abs(b))),by=.(estimator,diff)]
      curves <<- rbindlist(list(curves,z),use.names=TRUE)[,
        .(N=sum(N),sum_bias=sum(sum_bias),sum_abs=sum(sum_abs)),by=.(estimator,diff)]
    }
  }
  ab <- abs(as.matrix(d[,..bias_names]))
  tied <- abs(ab-apply(ab,1,min))<=TOL
  z <- data.table(Min=ifelse(rowSums(tied)>1,"Tie",bias_names[max.col(tied,ties.method="first")]))
  z <- z[,.(n=as.double(.N)),by=Min][,scenario:=scenario]
  wins <<- rbindlist(list(wins,z),use.names=TRUE)[,.(n=sum(n)),by=.(scenario,Min)]
}
add_ct_curve <- function(d,h) {
  if (!nrow(d)) return(invisible(NULL))
  # Signed slope identity is also checked independently of the restriction formulas.
  if (max(abs(d$bias_change_1-p_m2_x*d$ct_index))>1e-8)
    stop("Change(D) covariance identity failed.")
  for (v in bias_names) {
    z <- data.table(estimator=v,h=h,N=as.double(nrow(d)),sum_bias=sum(d[[v]]),
      sum_abs=sum(abs(d[[v]])),max_abs=max(abs(d[[v]])),sum_index=sum(d$ct_index),
      sum_abs_index=sum(abs(d$ct_index)))
    ct_curves <<- rbindlist(list(ct_curves,z),use.names=TRUE)[,
      .(N=sum(N),sum_bias=sum(sum_bias),sum_abs=sum(sum_abs),max_abs=max(max_abs),
        sum_index=sum(sum_index),sum_abs_index=sum(sum_abs_index)),by=.(estimator,h)]
  }
}

# Refuse incompatible checkpoints, including changes to model, grid or departures.
script_arg <- grep("^--file=",commandArgs(trailingOnly=FALSE),value=TRUE)
script_md5 <- if (length(script_arg)) unname(tools::md5sum(sub("^--file=","",script_arg[1]))) else NA_character_
config <- list(version="three_scenarios_zeta3_v1",script_md5=script_md5,model=2L,points=N_POINTS,inner=INNER_DIM,
  alpha=p_m2_x,gamma=p_y2_x,tolerance=TOL,departures=CT_DEPARTURES,
  calculation=deparse(body(calculate_chunk)),accumulation=deparse(body(add_results)),
  ct_accumulation=deparse(body(add_ct_curve)))
resume <- NULL
if (file.exists(CHECKPOINT)) {
  resume <- readRDS(CHECKPOINT)
  if (!identical(resume$config,config)) stop("Checkpoint settings/code differ; choose a new OUTPUT_DIR.")
  frequency <- resume$frequency; summary_table <- resume$summary_table
  wins <- resume$wins; curves <- resume$curves; ct_curves <- resume$ct_curves; counts <- resume$counts
  message("Resuming after ",resume$phase," beta index ",resume$beta)
}
save_checkpoint <- function(phase,i) {
  tmp <- paste0(CHECKPOINT,".tmp")
  saveRDS(list(config=config,phase=phase,beta=i,frequency=frequency,
    summary_table=summary_table,wins=wins,curves=curves,ct_curves=ct_curves,counts=counts),tmp)
  if (!file.rename(tmp,CHECKPOINT)) stop("Could not save checkpoint.")
}

# Two enumeration passes produce the three main, overlapping scenarios.
# General: enumerate once, then extract the ignorability subset.
# Common: solve the two simultaneous coefficient restrictions, not shared-U restrictions.
for (phase in c("general","common")) {
  free_names <- c("p_m2_m1","p_y2_y1","p_y2_u2","p_m2_u2","p_m2_y1",
    "p_y1_u1","p_y2_m1","p_m1_u1","p_y1_m1","p_u2_u1")
  if (phase=="common") free_names <- setdiff(free_names,c("p_y2_u2","p_y2_m1","p_m2_y1"))
  inner_names <- tail(free_names,min(INNER_DIM,length(free_names)))
  outer_names <- setdiff(free_names,inner_names)
  outer_grid <- if (length(outer_names)) do.call(CJ,setNames(rep(list(ng),length(outer_names)),outer_names)) else data.table(dummy=1)
  if (!is.null(resume) && match(phase,c("general","common")) < match(resume$phase,c("general","common"))) next
  same_resume <- !is.null(resume) && phase==resume$phase
  for (i in seq_along(ng)) {
    if (same_resume && i<=resume$beta) next
    beta_value <- ng[i]
    for (j in seq_len(nrow(outer_grid))) {
      raw <- do.call(CJ,setNames(rep(list(ng),length(inner_names)),inner_names))
      for (v in outer_names) raw[, (v):=outer_grid[[v]][j]]
      raw[, `:=`(p_y2_m2=beta_value,p_m2_x=p_m2_x,p_y2_x=p_y2_x)]
      if (phase=="general") {
        cand_ig <- raw[,sum(abs(p_m2_u2*p_y2_u2)<=TOL)]
        d <- calculate_chunk(copy(raw))
        record_counts("general",nrow(raw),nrow(d)); add_results(d,"general")
        ig <- d[ignorable==TRUE]
        record_counts("ignorability",cand_ig,nrow(ig)); add_results(ig,"ignorability")
      } else {
        raw[, p_m2_y1 := 0]
        denominator <- 1-raw$p_u2_u1^2*raw$p_m1_u1^2
        if (any(denominator<=TOL)) stop("Singular common-trend restriction system.")
        raw[, p_y2_u2 := p_u2_u1*(1-p_y2_y1)*p_y1_u1*(1-p_m1_u1^2)/
          (1-p_u2_u1^2*p_m1_u1^2)]
        raw[, p_y2_m1 := (1-p_y2_y1)*(p_y1_m1+p_m1_u1*p_y1_u1)-
          p_m1_u1*p_u2_u1*p_y2_u2]
        base <- calculate_chunk(copy(raw))
        record_counts("common",nrow(raw),nrow(base)); add_results(base,"common")
        # Sensitivity starts only from admissible exact-restriction baselines.
        for (h in CT_DEPARTURES) {
          perturbed <- copy(base)
          perturbed[, p_y2_m1 := p_y2_m1+h]
          d <- if (h==0) base else calculate_chunk(perturbed)
          record_counts(paste0("common_h_",format(h,trim=TRUE)),nrow(base),nrow(d))
          add_ct_curve(d,h)
        }
      }
    }
    save_checkpoint(phase,i)
    message(phase,": beta ",i,"/",length(ng)," completed")
  }
}
summary_table[, `:=`(mean_bias=sum_bias/N,mean_abs_bias=sum_abs/N)]
wins[,proportion:=n/sum(n),by=scenario]
curves[, `:=`(mean_bias=sum_bias/N,mean_abs_bias=sum_abs/N)]
ct_curves[, `:=`(mean_bias=sum_bias/N,mean_abs_bias=sum_abs/N,
  mean_index=sum_index/N,mean_abs_index=sum_abs_index/N)]
fwrite(summary_table,file.path(OUTPUT_DIR,"bias_summary.csv"))
fwrite(wins,file.path(OUTPUT_DIR,"best_estimator.csv"))
fwrite(rbindlist(counts),file.path(OUTPUT_DIR,"counts.csv"))
fwrite(curves,file.path(OUTPUT_DIR,"violation_curve.csv"))
fwrite(ct_curves,file.path(OUTPUT_DIR,"common_trend_zeta3_curve.csv"))
saveRDS(list(frequency=frequency,summary=summary_table,curves=curves,ct_curves=ct_curves),file.path(OUTPUT_DIR,"plot_results.rds"))
stems <- c(bias_ancova="ancova",bias_naive="naive",bias_change="change",bias_change_1="change1")
for (sn in unique(frequency$scenario)) for (v in bias_names) {
  graph1 <- frequency[scenario==sn & estimator==v,.(value,diff,n)]
  graph1[,perc:=n/sum(n)]
  suffix <- switch(sn,general="2_1",common="2_1_c",ignorability="2_1_i",
    time_invariant="2_1_t",neither="2_1_neither")
  fwrite(graph1,file.path(OUTPUT_DIR,paste0(stems[[v]],"_",suffix,".csv")))
}
plot_halfeye <- function(d, name, output_dir, save_tex = FALSE) {
  labels <- c(naive = "Naive", change = "Change (F)", 
              change_1 = "Change (D)", ancova = "ANCOVA")
  display_order <- c("Naive", "ANCOVA", "Change (F)", "Change (D)")
  # coord_flip displays the last factor level at the top.
  graph <- copy(d)
  setnames(graph, c("method", "value", "n"), c("method", "value", "n"))
  graph[, method := unname(labels[method])]
  graph[, percent := 100 * n / sum(n), by = method]
  graph[, method := factor(method, levels = rev(display_order))]
  fwrite(graph, file.path(output_dir, paste0(name, "_halfeye_data.csv")))
  variable <- graph[, .(k = uniqueN(value)), by = method][k > 1, method]
  # A degenerate distribution has no density; retain its zero-width boxplot.
  p <- ggplot2::ggplot(graph, ggplot2::aes(x = method, y = value, fill = method, weight = percent)) +
    ggdist::stat_halfeye(data = graph[method %in% variable],
      adjust = if (name %in% c("new_sim2","new_sim2_2")) 5 else .5,
      justification = -.2, .width = 0, point_colour = NA, show.legend = FALSE) +
    ggplot2::geom_boxplot(width = .12, outlier.color = NA, alpha = .5, show.legend = FALSE) +
    ggplot2::scale_x_discrete(limits=rev(display_order)) +
    ggplot2::scale_fill_manual(values=setNames(scales::hue_pal()(4),sort(unname(labels))),drop=FALSE) +
    ggplot2::labs(x = "Method", y = "Raw Bias") +
    # Zoom after density estimation: do not discard tails outside the display window.
    ggplot2::coord_flip(ylim = c(-.5, .5)) +
    jtools::theme_apa()
  ggplot2::ggsave(file.path(output_dir, paste0(name, ".pdf")), p,
    device = grDevices::pdf, width = 6, height = 6, useDingbats = FALSE)
  if (requireNamespace("ragg", quietly = TRUE))
    ggplot2::ggsave(file.path(output_dir, paste0(name, ".png")), p,
      device = ragg::agg_png, width = 6, height = 6, dpi = 300)
  if (save_tex) {
    tikzDevice::tikz(file.path(output_dir, paste0(name, ".tex")),
                     width = 5.5, height = 5, standAlone = TRUE)
    tryCatch(print(p), finally = grDevices::dev.off())
  }
  invisible(p)
}



if (DRAW_PLOTS) for (sn in unique(frequency$scenario)) {
  graph1 <- frequency[scenario==sn,.(n=sum(n)),by=.(method=sub("^bias_","",estimator),value)]
  name <- switch(sn,general="new_sim2_1",common="new_sim2_2",ignorability="new_sim2_3",time_invariant="new_sim2_time_invariant",neither="new_sim2_neither")
  plot_halfeye(graph1,name,OUTPUT_DIR)
}

if (DRAW_PLOTS) {
  labels <- c(bias_naive="Naive",bias_ancova="ANCOVA",bias_change="Change (F)",bias_change_1="Change (D)")
  g <- copy(curves)
  g[,method:=factor(unname(labels[estimator]),levels=unname(labels))]
  setorder(g,method,diff)
  endpoints <- g[, .SD[.N], by=method]
  setorder(endpoints,mean_abs_bias)
  endpoints[,label_y:=mean_abs_bias]
  gap <- max(base::diff(range(g$mean_abs_bias))*.07,.001)
  if(nrow(endpoints)>1) for(k in 2:nrow(endpoints)) endpoints$label_y[k] <- max(endpoints$label_y[k],endpoints$label_y[k-1]+gap)
  endpoints[,label_x:=diff+max(g$diff)*.06]
  p <- ggplot2::ggplot(g,ggplot2::aes(diff,mean_abs_bias,linetype=method))+
    ggplot2::geom_line(linewidth=.85)+
    ggplot2::geom_segment(data=endpoints,ggplot2::aes(x=diff,xend=label_x,y=mean_abs_bias,yend=label_y),inherit.aes=FALSE,linewidth=.3)+
    ggplot2::geom_text(data=endpoints,ggplot2::aes(x=label_x,y=label_y,label=method),inherit.aes=FALSE,hjust=0,size=3.3,fontface="italic")+
    ggplot2::scale_linetype_manual(values=c("solid","dashed","dotted","dotdash"))+
    ggplot2::scale_x_continuous(expand=ggplot2::expansion(mult=c(.02,.35)))+
    ggplot2::labs(x="Violation of Ignorability Assumption",y="Mean Absolute Asymptotic Bias")+
    jtools::theme_apa()+ggplot2::theme(legend.position="none")
  ggplot2::ggsave(file.path(OUTPUT_DIR,"sim_2_ig_2.pdf"),p,device=grDevices::pdf,width=6,height=6,useDingbats=FALSE)
  if(requireNamespace("ragg",quietly=TRUE)) ggplot2::ggsave(file.path(OUTPUT_DIR,"sim_2_ig_2.png"),p,device=ragg::agg_png,width=6,height=6,dpi=300)
}

if (DRAW_PLOTS && nrow(ct_curves)) {
  ct <- copy(ct_curves)
  ct[,method:=factor(unname(labels[estimator]),levels=unname(labels))]
  ct <- melt(ct,id.vars=c("method","h"),measure.vars=c("mean_bias","mean_abs_bias"),
    variable.name="measure",value.name="bias")
  # Keep full precision in CSVs; avoid plotting roundoff as substantive signed bias.
  ct[abs(bias)<TOL,bias:=0]
  p <- ggplot2::ggplot(ct,ggplot2::aes(h,bias,linetype=method,group=method))+
    ggplot2::geom_hline(yintercept=0,colour="grey75")+
    ggplot2::geom_line(linewidth=.85)+ggplot2::geom_point(size=1.2)+
    ggplot2::facet_wrap(~measure,scales="free_y",labeller=ggplot2::as_labeller(
      c(mean_bias="Mean signed bias",mean_abs_bias="Mean absolute bias")))+
    ggplot2::labs(x="Departure h from common-trend zeta3",y="Population bias",linetype="Estimator")+
    jtools::theme_apa()
  ggplot2::ggsave(file.path(OUTPUT_DIR,"common_trend_zeta3.pdf"),p,
    device=grDevices::pdf,width=9,height=5,useDingbats=FALSE)
  if(requireNamespace("ragg",quietly=TRUE)) ggplot2::ggsave(file.path(OUTPUT_DIR,"common_trend_zeta3.png"),p,
    device=ragg::agg_png,width=9,height=5,dpi=300)
}

writeLines(c(paste("Grid:",paste(ng,collapse=", ")),paste("Inner dimensions:",INNER_DIM),
  "Complete enumeration of free coefficients; common-trend derived coefficients may be off-grid.",
  paste("Common-trend departures h:",paste(CT_DEPARTURES,collapse=", ")),
  "Common sensitivity perturbs delta4 only from admissible common baselines; counts may differ by h.",
  "Common curves use h, not the grouped zero-covariance index; mean_index and mean_abs_index are saved separately.",
  "Neither means nonzero linear common-trend index and nonzero delta3*delta4, tolerance 1e-10.",
  "Neither is an auxiliary subset of general, not a fifth primary scenario; its candidate count is NA.",
  "TI means eta=delta3=delta4=0; it is a subset of ignorability.",
  "N_POINTS=3 is a diagnostic grid only, not publication results.",
  capture.output(sessionInfo())),file.path(OUTPUT_DIR,"session_info.txt"))
print(summary_table)
message("Saved to: ",normalizePath(OUTPUT_DIR))
