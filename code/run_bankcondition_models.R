
library(rstan)
bank_standata <- readRDS(file = "data/bank_standata.rds")
proj_seed <- 12345

# --- Run Stan model to get draws parameters
# Call the rstan package
rstan::rstan_options(auto_write = TRUE)
options(mc.cores = parallel::detectCores())

# Full year vegetation model
time_start <- Sys.time()
bank_stanfit <- stan(file = "stancode/bank_condition_binom_BankZone.stan", # Stan code for occurrence model
                    data = bank_standata,
                    iter = 2000,
                    chains = 4, 
                    seed = proj_seed,
                    control = list(adapt_delta = 0.9),
                    sample_file = "draws/bank_condition_draws.csv",
                    verbose = F) 

draws <- rstan::extract(bank_stanfit, inc_warmup = FALSE) # Extract the draws parameters
saveRDS(draws, "draws/bank_condition_draws.RData")

diag_bank <- as.data.frame(monitor(bank_stanfit, warmup = 0, print = FALSE))
write.csv(diag_bank, "notes/bank_condition_mon.csv", row.names = TRUE)

# --- Sampler convergence and efficiency diagnostics
time_end <- Sys.time() - time_start
time_end # Time difference of ? hours

# draws <- 

# Write diagnostics to a file:
diag_veg_report <- paste0("Number of parameters: ", nrow(diag_bank), "\n",
                      "Number of iterations: ", bank_stanfit@stan_args[[1]]$iter, "\n",
                      "Number of warmup iterations: ", bank_stanfit@stan_args[[1]]$warmup, "\n",
                      "Divergent Transitions: ", num_divergent(bank_stanfit), "\n",
                      "Minimum Bulk_ESS: ", min(diag_bank$Bulk_ESS), " (", rownames(diag_bank)[which.min(diag_bank$Bulk_ESS)], ")", "\n",
                      "Minimum Tail_ESS: ", min(diag_bank$Tail_ESS), " (", rownames(diag_bank)[which.min(diag_bank$Tail_ESS)], ")", "\n",
                      "Minimum n_eff: ", min(na.omit(diag_bank$n_eff)), " (", rownames(diag_bank)[which.min(diag_bank$n_eff)], ")", "\n",
                      "Max Rhat: ", max(diag_bank$Rhat), " (", rownames(diag_bank)[which.max(diag_bank$Rhat)], ")", "\n",
                      "EBFMI: ", paste(round(check_energy(bank_stanfit), 3), collapse = ", "), "\n",
                      "Time taken: ", round(as.numeric(time_end, units = "hours"), 2), " hours")

writeLines(diag_veg_report, con = "notes/bank_condition_stanfit_diagnostics.txt")
