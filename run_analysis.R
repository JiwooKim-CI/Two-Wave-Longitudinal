# Single entry point. Invoke with Rscript --vanilla run_analysis.R [task]
# tasks: main, zeta3, eta1, all. Default main; default grid 3 (diagnostic).
args <- commandArgs(TRUE)
task <- if(length(args)) args[1] else 'main'
if(!task %in% c('main','zeta3','eta1','all')) stop('Task must be main, zeta3, eta1, or all.')
script <- sub('^--file=','',grep('^--file=',commandArgs(FALSE),value=TRUE)[1])
root <- dirname(normalizePath(script,mustWork=TRUE))
points <- Sys.getenv('N_POINTS','3')
if(!points %in% c('3','7','9')) stop('N_POINTS must be 3, 7, or 9.')
Sys.setenv(N_POINTS=points)
if(Sys.getenv('DRAW_PLOTS','')=='') Sys.setenv(DRAW_PLOTS='FALSE')
base <- Sys.getenv('RESULTS_DIR',file.path(root,paste0('results/grid_',points)))
dir.create(base,recursive=TRUE,showWarnings=FALSE)
base <- normalizePath(base,mustWork=TRUE)
files <- c(main='main_analysis.R',zeta3='zeta3_only.R',eta1='eta1_analysis.R')
tasks <- if(task=='all') c('main','eta1') else task
for(t in tasks) {
 Sys.setenv(OUTPUT_DIR=file.path(base,t))
 message('Running ',t,'; N_POINTS=',points,'; output=',Sys.getenv('OUTPUT_DIR'))
 status <- system2(file.path(R.home('bin'),'Rscript'),c('--vanilla',shQuote(file.path(root,'R',files[[t]]))))
 if(status!=0) stop('Task ',t,' failed with exit status ',status,'. Completed checkpoints are retained.')
}
message('Finished. Results: ',base)
