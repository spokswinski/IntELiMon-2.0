# Loads named functions and values from the production script into the global environment, so benchmarks use production's
# own code, including its 1 mm LAS coordinates, and cannot drift from it.

load_production <- function(script, wanted) {
  walk <- function(e) {
    if (!is.call(e)) return(invisible())
    if (identical(e[[1]], as.name("{"))) {
      for (s in as.list(e)[-1]) walk(s)
    } else if (as.character(e[[1]])[1] %in% c("=", "<-") && as.character(e[[2]])[1] %in% wanted) {
      eval(e, globalenv())
    }
    invisible()
  }
  for (e in parse(script)) walk(e)
  missing <- setdiff(wanted, ls(globalenv()))
  if (length(missing)) stop("Not found in production script: ", paste(missing, collapse = ", "))
}

# Production's conversion to the 15 m LAS, written to outfile
production_las <- function(script, ptx, outfile, radius = 15) {
  load_production(script, c("ptxToLas", "lasdata", "lhead"))
  ptxToLas(ptx, outfile, lhead, radius)
}
