
library(rstan)
veg_standata <- readRDS(file = "data/veg_model_standata.Rdata")
veg_IVT_standata <- readRDS(file = "data/veg_model_IVT_standata.Rdata")
veg_winter_standata <- readRDS(file = "data/veg_model_winter_standata.Rdata")
veg_autumn_standata <- readRDS(file = "data/veg_model_autumn_standata.Rdata")
proj_seed <- 12345

# Set y as the response variable for the Stan model
veg_standata$y <- veg_standata$pa # Use presence-absence data for the model
veg_IVT_standata$y <- veg_IVT_standata$pa # Use presence-absence data for the model
veg_winter_standata$y <- veg_winter_standata$pa # Use presence-absence data for the model
veg_autumn_standata$y <- veg_autumn_standata$pa # Use presence-absence data for the model

# --- Run Stan model to get draws parameters
# Call the rstan package
rstan::rstan_options(auto_write = TRUE)
options(mc.cores = parallel::detectCores())

# Full year vegetation model
time_start <- Sys.time()
veg_stanfit <- stan(file = "stancode/veg_multitaxon_pa.stan", # Stan code for occurrence model
                    data = veg_standata,
                    iter = 500,
                    chains = 4, 
                    seed = proj_seed,
                    # control = list(adapt_delta = 0.9, max_treedepth = 15),
                    sample_file = "draws/veg_multitaxon_pa_draws.csv",
                    verbose = F) 

draws <- rstan::extract(veg_stanfit, inc_warmup = FALSE) # Extract the draws parameters
saveRDS(draws, "draws/veg_multitaxon_pa_draws.RData")

diag_veg <- as.data.frame(monitor(veg_stanfit, warmup = 0, print = FALSE))
write.csv(diag_veg, "notes/veg_multitaxon_pa_draws_diagnostics.csv", row.names = TRUE)

# --- Sampler convergence and efficiency diagnostics
time_end <- Sys.time() - time_start
time_end # Time difference of 3.41022 hours
# draws <- readRDS("draws/veg_multitaxon_pa_draws.RData")

# Write diagnostics to a file:
diag_veg_report <- paste0("Number of parameters: ", nrow(diag_veg), "\n",
                      "Number of iterations: ", veg_stanfit@stan_args[[1]]$iter, "\n",
                      "Number of warmup iterations: ", veg_stanfit@stan_args[[1]]$warmup, "\n",
                      "Divergent Transitions: ", num_divergent(veg_stanfit), "\n",
                      "Minimum Bulk_ESS: ", min(diag_veg$Bulk_ESS), " (", rownames(diag_veg)[which.min(diag_veg$Bulk_ESS)], ")", "\n",
                      "Minimum Tail_ESS: ", min(diag_veg$Tail_ESS), " (", rownames(diag_veg)[which.min(diag_veg$Tail_ESS)], ")", "\n",
                      "Minimum n_eff: ", min(na.omit(diag_veg$n_eff)), " (", rownames(diag_veg)[which.min(diag_veg$n_eff)], ")", "\n",
                      "Max Rhat: ", max(diag_veg$Rhat), " (", rownames(diag_veg)[which.max(diag_veg$Rhat)], ")", "\n",
                      "EBFMI: ", paste(round(check_energy(veg_stanfit), 3), collapse = ", "), "\n",
                      "Time taken: ", round(as.numeric(time_end, units = "hours"), 2), " hours")

writeLines(diag_veg_report, con = "notes/veg_stanfit_diagnostics.txt")

# ---------------------------
# IVT period vegetation model

time_start <- Sys.time()
veg_IVT_stanfit <- stan(file = "stancode/veg_multitaxon_pa.stan", # Stan code for occurrence model
                    data = veg_IVT_standata,
                    iter = 500,
                    chains = 4, 
                    seed = proj_seed,
                    # control = list(adapt_delta = 0.9),
                    verbose = F) 

draws_IVT <- rstan::extract(veg_IVT_stanfit, inc_warmup = FALSE) # Extract the draws parameters
saveRDS(draws_IVT, "draws/veg_IVT_multitaxon_pa_draws.RData")

diag_veg_IVT <- as.data.frame(monitor(veg_IVT_stanfit, warmup = 0, print = FALSE))
write.csv(diag_veg_IVT, "notes/veg_IVT_multitaxon_pa_draws_diagnostics.csv", row.names = TRUE)

# --- Sampler convergence and efficiency diagnostics
time_end <- Sys.time() - time_start
time_end # Time difference of 3.41022 hours
# draws <- readRDS("draws/veg_multitaxon_pa_draws.RData")

# Write diagnostics to a file:
diag_veg_IVT_report <- paste0("Number of parameters: ", nrow(diag_veg_IVT), "\n",
                          "Number of iterations: ", veg_IVT_stanfit@stan_args[[1]]$iter, "\n",
                          "Number of warmup iterations: ", veg_IVT_stanfit@stan_args[[1]]$warmup, "\n",
                          "Divergent Transitions: ", num_divergent(veg_IVT_stanfit), "\n",
                          "Minimum Bulk_ESS: ", min(diag_veg_IVT$Bulk_ESS), " (", rownames(diag_veg_IVT)[which.min(diag_veg_IVT$Bulk_ESS)], ")", "\n",
                          "Minimum Tail_ESS: ", min(diag_veg_IVT$Tail_ESS), " (", rownames(diag_veg_IVT)[which.min(diag_veg_IVT$Tail_ESS)], ")", "\n",
                          "Minimum n_eff: ", min(na.omit(diag_veg_IVT$n_eff)), " (", rownames(diag_veg_IVT)[which.min(diag_veg_IVT$n_eff)], ")", "\n",
                          "Max Rhat: ", max(diag_veg_IVT$Rhat), " (", rownames(diag_veg_IVT)[which.max(diag_veg_IVT$Rhat)], ")", "\n",
                          "EBFMI: ", paste(round(check_energy(veg_IVT_stanfit), 3), collapse = ", "), "\n",
                          "Time taken: ", round(as.numeric(time_end, units = "hours"), 2), " hours")

writeLines(diag_veg_IVT_report, con = "notes/veg_IVT_stanfit_diagnostics.txt")

# ---------------------------
# Winter period vegetation model

time_start <- Sys.time()
veg_winter_stanfit <- stan(file = "stancode/veg_multitaxon_pa.stan", # Stan code for occurrence model
                        data = veg_winter_standata,
                        iter = 500,
                        chains = 4, 
                        seed = proj_seed,
                        # control = list(adapt_delta = 0.9),
                        verbose = F) 

draws_winter <- rstan::extract(veg_winter_stanfit, inc_warmup = FALSE) # Extract the draws parameters
saveRDS(draws_winter, "draws/veg_winter_multitaxon_pa_draws.RData")

diag_veg_winter <- as.data.frame(monitor(veg_winter_stanfit, warmup = 0, print = FALSE))
write.csv(diag_veg_winter, "notes/veg_winter_multitaxon_pa_draws_diagnostics.csv", row.names = TRUE)

# --- Sampler convergence and efficiency diagnostics
time_end <- Sys.time() - time_start
time_end # Time difference of 3.41022 hours
# draws <- readRDS("draws/veg_multitaxon_pa_draws.RData")

# Write diagnostics to a file:
diag_veg_winter_report <- paste0("Number of parameters: ", nrow(diag_veg_winter), "\n",
                              "Number of iterations: ", veg_winter_stanfit@stan_args[[1]]$iter, "\n",
                              "Number of warmup iterations: ", veg_winter_stanfit@stan_args[[1]]$warmup, "\n",
                              "Divergent Transitions: ", num_divergent(veg_winter_stanfit), "\n",
                              "Minimum Bulk_ESS: ", min(diag_veg_winter$Bulk_ESS), " (", rownames(diag_veg_winter)[which.min(diag_veg_winter$Bulk_ESS)], ")", "\n",
                              "Minimum Tail_ESS: ", min(diag_veg_winter$Tail_ESS), " (", rownames(diag_veg_winter)[which.min(diag_veg_winter$Tail_ESS)], ")", "\n",
                              "Minimum n_eff: ", min(na.omit(diag_veg_winter$n_eff)), " (", rownames(diag_veg_winter)[which.min(diag_veg_winter$n_eff)], ")", "\n",
                              "Max Rhat: ", max(diag_veg_winter$Rhat), " (", rownames(diag_veg_winter)[which.max(diag_veg_winter$Rhat)], ")", "\n",
                              "EBFMI: ", paste(round(check_energy(veg_winter_stanfit), 3), collapse = ", "), "\n",
                              "Time taken: ", round(as.numeric(time_end, units = "hours"), 2), " hours")

writeLines(diag_veg_winter_report, con = "notes/veg_winter_stanfit_diagnostics.txt")

# ---------------------------
# Autumn period vegetation model

time_start <- Sys.time()
veg_autumn_stanfit <- stan(file = "stancode/veg_multitaxon_pa.stan", # Stan code for occurrence model
                           data = veg_autumn_standata,
                           iter = 500,
                           chains = 4, 
                           seed = proj_seed,
                           # control = list(adapt_delta = 0.9),
                           verbose = F) 

draws_autumn <- rstan::extract(veg_autumn_stanfit, inc_warmup = FALSE) # Extract the draws parameters
saveRDS(draws_autumn, "draws/veg_autumn_multitaxon_pa_draws.RData")

diag_veg_autumn <- as.data.frame(monitor(veg_autumn_stanfit, warmup = 0, print = FALSE))
write.csv(diag_veg_autumn, "notes/veg_autumn_multitaxon_pa_draws_diagnostics.csv", row.names = TRUE)

# --- Sampler convergence and efficiency diagnostics
time_end <- Sys.time() - time_start
time_end # Time difference of 3.41022 hours
# draws <- readRDS("draws/veg_multitaxon_pa_draws.RData")

# Write diagnostics to a file:
diag_veg_autumn_report <- paste0("Number of parameters: ", nrow(diag_veg_autumn), "\n",
                                 "Number of iterations: ", veg_autumn_stanfit@stan_args[[1]]$iter, "\n",
                                 "Number of warmup iterations: ", veg_autumn_stanfit@stan_args[[1]]$warmup, "\n",
                                 "Divergent Transitions: ", num_divergent(veg_autumn_stanfit), "\n",
                                 "Minimum Bulk_ESS: ", min(diag_veg_autumn$Bulk_ESS), " (", rownames(diag_veg_autumn)[which.min(diag_veg_autumn$Bulk_ESS)], ")", "\n",
                                 "Minimum Tail_ESS: ", min(diag_veg_autumn$Tail_ESS), " (", rownames(diag_veg_autumn)[which.min(diag_veg_autumn$Tail_ESS)], ")", "\n",
                                 "Minimum n_eff: ", min(na.omit(diag_veg_autumn$n_eff)), " (", rownames(diag_veg_autumn)[which.min(diag_veg_autumn$n_eff)], ")", "\n",
                                 "Max Rhat: ", max(diag_veg_autumn$Rhat), " (", rownames(diag_veg_autumn)[which.max(diag_veg_autumn$Rhat)], ")", "\n",
                                 "EBFMI: ", paste(round(check_energy(veg_autumn_stanfit), 3), collapse = ", "), "\n",
                                 "Time taken: ", round(as.numeric(time_end, units = "hours"), 2), " hours")

writeLines(diag_veg_autumn_report, con = "notes/veg_autumn_stanfit_diagnostics.txt")