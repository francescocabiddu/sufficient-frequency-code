# R/fit_cached_brms.R helper script

fit_cached_brms <- function(formula, data, priors, file, ...) {
  
  dir.create(dirname(file), recursive = TRUE,
             showWarnings = FALSE)
  
  message(
    if (file.exists(paste0(file, ".rds")))
      "Loading cached model: "
    else
      "Fitting new model: ",
    file
  )
  
  brms::brm(
    formula = formula,
    data = data,
    prior = priors,
    file = file,
    file_refit = "never",
    ...
  )
}