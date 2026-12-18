# Export the simulation tables and CSVs without requiring the application data.
out <- "manuscript/results"; tables <- "manuscript/tables"
dir.create(tables, showWarnings=FALSE, recursive=TRUE)
write_csv <- function(x, name) write.csv(as.data.frame(x),file.path(out,paste0(name,".csv")),row.names=FALSE)
tex_table <- function(headers, rows, name, align=NULL) {
  if (is.null(align)) align <- paste0("l",paste(rep("r",length(headers)-1),collapse=""))
  lines <- c(paste0("\\begin{tabular}{",align,"}"),"\\toprule",
    paste0(paste(headers,collapse=" & ")," \\\\"),"\\midrule",
    vapply(rows,function(row) paste0(paste(row,collapse=" & ")," \\\\"),character(1)),
    "\\bottomrule","\\end{tabular}")
  writeLines(lines,file.path(tables,paste0(name,".tex")))
}
fmt <- function(x,digits=3) {
  x[abs(x) < 0.5*10^(-digits)] <- 0
  formatC(x,format="f",digits=digits)
}
sim <- readRDS(file.path(out,"simulation.rds"))
write_csv(sim$raw,"simulation-replications"); write_csv(sim$summary,"simulation-summary")
for (evaluation in c("joint","walk")) {
  d <- sim$summary[sim$summary$scenario=="mixture" & sim$summary$evaluation==evaluation,]
  b <- d[d$gamma==0,]; rows <- list(c("0 (uncapped)",paste0("\\multicolumn{4}{c}{",fmt(b$mse),"}")))
  best <- min(d$mse[d$gamma>0])
  for (g in sim$config$gammas) {
    cells <- vapply(sim$config$kappas,function(k) {
      r <- d[d$gamma==g & !is.na(d$kappa) & d$kappa==k,]
      value <- fmt(r$mse)
      if (isTRUE(all.equal(r$mse,best,tolerance=1e-12))) paste0("\\textbf{",value,"}") else value
    },character(1))
    rows[[length(rows)+1]] <- c(as.character(g),cells)
  }
  tex_table(c("$\\gamma$",paste0("$\\kappa=",sim$config$kappas,"$")),rows,paste0("simulation-",evaluation))
}
