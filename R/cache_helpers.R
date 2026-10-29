# R/cache_helpers.R helper script
# Cache the result of any R computation


load_or_compute <- function(file, expr) {
  
  if (file.exists(file)) {
    message("Loading cached result: ", file)
    return(readRDS(file))
  }
  
  dir.create(
    dirname(file),
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  message("Computing: ", file)
  
  result <- force(expr)
  saveRDS(result, file)
  
  result
}
