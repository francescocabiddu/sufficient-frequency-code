# R/brms_diagnostics.R helper script
# Reusable MCMC diagnostics for brms models


check_diagnostics <- function(fit, model_name, max_treedepth = 12) {
  
  draws_summary <- posterior::summarise_draws(
    posterior::as_draws_array(fit)
  )
  
  sampler_params <- rstan::get_sampler_params(
    fit$fit,
    inc_warmup = FALSE
  )
  
  ebfmi <- vapply(sampler_params, function(x) {
    energy <- x[, "energy__"]
    mean(diff(energy)^2) / var(energy)
  }, numeric(1))
  
  tibble::tibble(
    model = model_name,
    max_Rhat = max(draws_summary$rhat, na.rm = TRUE),
    min_Bulk_ESS = min(draws_summary$ess_bulk, na.rm = TRUE),
    min_Tail_ESS = min(draws_summary$ess_tail, na.rm = TRUE),
    divergences = sum(vapply(
      sampler_params,
      function(x) sum(x[, "divergent__"]),
      numeric(1)
    )),
    max_treedepth_events = sum(vapply(
      sampler_params,
      function(x) sum(x[, "treedepth__"] >= max_treedepth),
      numeric(1)
    )),
    min_E_BFMI = min(ebfmi)
  )
}


check_chains <- function(fit, model_name, max_treedepth = 12) {
  
  sampler_params <- rstan::get_sampler_params(
    fit$fit,
    inc_warmup = FALSE
  )
  
  purrr::imap_dfr(sampler_params, function(x, chain) {
    energy <- x[, "energy__"]
    
    tibble::tibble(
      model = model_name,
      chain = as.integer(chain),
      step_size = median(x[, "stepsize__"]),
      divergences = sum(x[, "divergent__"]),
      max_treedepth_events = sum(
        x[, "treedepth__"] >= max_treedepth
      ),
      E_BFMI = mean(diff(energy)^2) / var(energy)
    )
  })
}
