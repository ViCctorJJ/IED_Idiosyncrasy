# Initialization
library(tidyverse)
library(DescTools)
library(brms)
library(cmdstanr)
options(brms.backend = "cmdstanr")

n_cores <- as.numeric(Sys.getenv("SLURM_CPUS_PER_TASK", unset = parallel::detectCores() - 1))
seedn <- 27
set.seed(seedn)

user_dir <- "USER_DIR" # Set user_dir
atlas_info <- list(
  Schaefer = list(
    n_rois = 200,
    label = "Schaefer",
    file_path = file.path(user_dir, "methods_general", "Atlas", "Schaefer200", "Schaefer2018_200Parcels_7Networks_order_FSLMNI152_1mm.nii.gz")
  ),
  sub_HO = list(
    n_rois = 21,
    label = "sub_HO",
    file_path = file.path(user_dir, "methods_general", "Atlas", "sub_HO", "HarvardOxford-sub-prob-2mm.nii.gz")
  )
)

focus_atlas <- "Schaefer"
focus_phase <- "All"
subcor_atlas <- "sub_HO"
subcor = TRUE
control_behav <- c("ER_isc","ATTR_isc")
# control_behav <- c()
control_race <- TRUE
control_tag <- if (length(control_behav) > 0) {
  paste(control_behav, collapse = "_")
} else {
  "noctrl"
}

# contrast <- "combined" / "IHvsII" / "HHvsII" / "HHvsIH"
contrast <- "HHvsIH"

data_dir <- "../../data"
results_dir <- "../../results"
n_rois <- atlas_info[[focus_atlas]]$n_rois
sub_LHA <- read.csv(file.path(data_dir, "participants", "LHA_subj.csv"))
isc <- read.csv(file.path(results_dir, "isc_scaled_lme", sprintf("dyad_isc_%s_%d_%s.csv", atlas_info[[focus_atlas]]$label, n_rois, focus_phase)))

if(subcor == TRUE){
  n_rois_subcor <- atlas_info[[subcor_atlas]]$n_rois
  isc_subcor <- read.csv(file.path(results_dir, "isc_scaled_lme", sprintf("dyad_isc_%s_%d_%s.csv", atlas_info[[subcor_atlas]]$label, n_rois_subcor, focus_phase)))
  target_roi_ids <- c(4:7, 9:11, 15:21) + 1000
  isc_subcor_flitered <- subset(isc_subcor, parcel %in% target_roi_ids)
  isc <- rbind(isc, isc_subcor_flitered)
}

# Merge data
# Next, we transform the dataframe with the LHA values into a dyad-level dataframe.
dyad_list <- unique(isc[,c("sub1", "sub2")])
aggression_dyad <- dyad_list %>%
  merge(sub_LHA, by.x = "sub1", by.y = "ID") %>%
  select(-LHA_Aggression) %>%
  dplyr::rename(sub1_Dx_Group = Dx_Group) %>%
  merge(sub_LHA, by.x = c("sub2"), by.y = c("ID")) %>%
  select(-LHA_Aggression) %>%
  dplyr::rename(sub2_Dx_Group = Dx_Group) %>%
  mutate(
    dyad_Group_binary = case_when(
      sub1_Dx_Group + sub2_Dx_Group == 0 ~ "low_low",
      sub1_Dx_Group + sub2_Dx_Group == 2 ~ "high_high",
      TRUE ~ "low_high"
    ))

# Merge ISC with aggression data
aggression_isc_dyad <- aggression_dyad %>%
  left_join(isc, by = c("sub1", "sub2"))

aggression_isc_dyad$cor_fz <- FisherZ(aggression_isc_dyad$cor)

# Add in behavior similarity.
# ignoring the missing data (marked as 0) instead of using mean value to fill in
missing_method <- "ignore"
behav_isc_ER <- read.csv(file.path(data_dir, "responses", sprintf("dyad_isc_ER_%s.csv", missing_method)))
behav_isc_ATTR <- read.csv(file.path(data_dir, "responses", sprintf("dyad_isc_ATTR_%s.csv", missing_method)))
# "parcel" here actually reflects "type" - need to be changed later; parcel=1 -> All trials
behav_isc_ER <- behav_isc_ER[behav_isc_ER$parcel==1,]
behav_isc_ATTR <- behav_isc_ATTR[behav_isc_ATTR$parcel==1,]

behav_isc_ER <- behav_isc_ER %>%
  select(-parcel) %>%
  dplyr::rename(ER_isc = cor)
behav_isc_ATTR <- behav_isc_ATTR %>%
  select(-parcel) %>%
  dplyr::rename(ATTR_isc = cor)
colnames(behav_isc_ER)[3] <- "ER_isc"
colnames(behav_isc_ATTR)[3] <- "ATTR_isc"

behav_isc <- full_join(behav_isc_ER, behav_isc_ATTR, by = c("sub1", "sub2"))

aggression_isc_dyad <- full_join(aggression_isc_dyad, behav_isc, by = c("sub1", "sub2"))
aggression_isc_dyad <- aggression_isc_dyad[!is.na(aggression_isc_dyad$sub1_Dx_Group), ]

if (contrast == "HHvsII") {
  aggression_isc_dyad <- aggression_isc_dyad[
    (aggression_isc_dyad$sub1_Dx_Group + aggression_isc_dyad$sub2_Dx_Group) != 1,
  ]
} else if (contrast == "HHvsIH") {
  aggression_isc_dyad <- aggression_isc_dyad[
    (aggression_isc_dyad$sub1_Dx_Group + aggression_isc_dyad$sub2_Dx_Group) != 2,
  ]
} else if (contrast == "IHvsII") {
  aggression_isc_dyad <- aggression_isc_dyad[
    (aggression_isc_dyad$sub1_Dx_Group + aggression_isc_dyad$sub2_Dx_Group) != 0,
  ]
} else if (contrast == "combined") {
  # Run model on all data across three contrasts
}

# Add race
aggression_isc_dyad$race1 <- factor(sub_LHA$Race_Simple[match(aggression_isc_dyad$sub1, sub_LHA$ID)])
aggression_isc_dyad$race2 <- factor(sub_LHA$Race_Simple[match(aggression_isc_dyad$sub2, sub_LHA$ID)])

# Run the analysis
cat(">>> Control:", control_tag, "\n")
cat(">>> Contrast:", contrast, "\n")
cat(">>> Focus phase:", focus_phase, "\n")

# Bayesian model
dat <- aggression_isc_dyad %>%
  mutate(
    # x_ij = x_i + x_j
    x_ij = sub1_Dx_Group + sub2_Dx_Group
    # parcel = factor(parcel)
  ) %>%
  mutate(
    x_ij = factor(x_ij),
    sub1  = factor(sub1),
    sub2  = factor(sub2))

# using the data's SD as a scale for the residual sigma prior, which is a common practice to set a reasonable scale for the half-Cauchy prior on sigma.
sd_y <- sd(dat$cor_fz, na.rm = TRUE)

priors <- c(
  # population-level coefficients (intercept and x_ij): no informative priors (brms defaults to flat priors)
  # set_prior("normal(0, 1000)", class = "b"),

  # ROI layer: random effect standard deviation (half-t or half-normal); in brms, the prior for sd is naturally positive
  # set_prior("student_t(3, 0, 1)", class = "sd", group = "parcel"),        # sd for parcel effects

  # multimembership of sub1 and sub2: set sd prior to half-t with 3 degrees of freedom, location 0, and scale 1 (a common weakly informative prior for sd)
  set_prior("student_t(3, 0, 1)", class = "sd", group = "mmsub1sub2"),

  # residual sigma: half-Cauchy with scale equal to the SD of the outcome variable (a common weakly informative prior for residual standard deviation)
  set_prior(paste0("cauchy(0, ", signif(sd_y, 4), ")"), class = "sigma")
)

# fixed part: base formula without control variables
if (control_race) {
  base_formula <- "cor_fz ~ 1 + x_ij + race1 + race2"
  null_formula <- "cor_fz ~ 1 + race1 + race2"
} else {
     base_formula <- "cor_fz ~ 1 + x_ij"
     null_formula <- "cor_fz ~ 1"
}

if (length(control_behav) > 0) {
  control_terms <- paste(control_behav, collapse = " + ")
  full_formula_str <- paste(base_formula, "+", control_terms,
                            "+ (1 | mm(sub1, sub2))")
  null_formula_str <- paste(null_formula, "+", control_terms,
                            "+ (1 | mm(sub1, sub2))")
} else {
  full_formula_str <- paste(base_formula,
                            "+ (1 | mm(sub1, sub2))")
  null_formula_str <- paste(null_formula,
                            "+ (1 | mm(sub1, sub2))")
}

cat(">>> Using formula:\n", full_formula_str, "\n\n")

# turn the formula string into a brms formula object
form <- bf(as.formula(full_formula_str))
null_form <- bf(as.formula(null_formula_str))

# designate iter and warmup
iter <- 4000
warmup <- 2000
cat(">>> MCMC settings: ", iter, " iterations, ", warmup, " warmup\n\n")

start_time <- Sys.time()
cat("==== [", format(start_time, "%Y-%m-%d %H:%M:%S"), "] start fitting ====\n")
cat("Cores in use:", n_cores, "\n\n")

parcels <- unique(dat$parcel)
fit_bml_list <- list()
fit_null_list <- list()

for (p in parcels) {
  dat_sub <- dat %>% filter(parcel == p)
  cat("Fitting parcel:", p, "\n")

  fit_bml <- brm(
    formula = form,
    data    = dat_sub,
    family  = gaussian(),
    prior   = priors,
    chains  = 4, iter = iter, warmup = warmup, cores = n_cores, threads = threading(12),
    control = list(adapt_delta = 0.95, max_treedepth = 12),
    save_pars = save_pars(all = TRUE),
    seed    = seedn,
    backend = "cmdstanr",
    silent = 2,  # Suppress output for cleaner logs
    refresh = 0  # Suppress output for cleaner logs
  )

  fit_null <- brm(
    formula = null_form,
    data    = dat_sub,
    family  = gaussian(),
    prior   = priors,
    chains  = 4, iter = iter, warmup = warmup, cores = n_cores, threads = threading(12),
    control = list(adapt_delta = 0.95, max_treedepth = 12),
    save_pars = save_pars(all = TRUE),
    seed    = seedn,
    backend = "cmdstanr",
    silent = 2,  # Suppress output for cleaner logs
    refresh = 0  # Suppress output for cleaner logs
  )


  fit_bml <- add_criterion(fit_bml, "loo")
  fit_bml <- add_criterion(fit_bml, "waic")

  fit_null <- add_criterion(fit_null, "loo")
  fit_null <- add_criterion(fit_null, "waic")

  # loo(fit_bml)

  fit_bml_list[[as.character(p)]] <- fit_bml
  fit_null_list[[as.character(p)]] <- fit_null
}

cat(">>> Fitting complete:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")

# --- Check Convergence ---
# cat("\n=== Convergence Diagnostics ===\n")
# print(summary(fit_bml))

# Save the data
output_file <- paste0("workspace_", format(Sys.time(), "%Y-%m-%d_%H-%M-%S"), "_", focus_phase, "_", control_tag, "_", contrast, "_", "by_roi")
if(control_race){
  output_file <- paste0(output_file, "_race", ".RData")
} else{
  output_file <- paste0(output_file, ".RData")
}

save.image(file = file.path(
  results_dir, "3_Bayesian_model", output_file
))

running_end <- Sys.time()
elapsed <- as.numeric(difftime(running_end, start_time, units = "secs"))
cat(sprintf(">>> Duration: %02dh %02dm %02ds\n\n",
            elapsed %/% 3600,
            (elapsed %% 3600) %/% 60,
            round(elapsed %% 60)))

### --- below is analysis ---
library(posterior)

if (contrast == "HHvsII" || contrast == "IHvsII") {
  coln <- "b_x_ij2"
} else if (contrast == "HHvsIH") {
  coln <- "b_x_ij1"
} else if (contrast == "combined") {
  coln <- "b_x_ij"
}

roi_prob_table <- tibble(
  parcel = numeric(),
  mean = numeric(),
  l95 = numeric(),
  u95 = numeric(),
  p_gt0 = numeric(),
  p_lt0 = numeric()
)

for (p in parcels) {
  post <- as_draws_df(fit_bml_list[[as.character(p)]])

  b <- post[[coln]]

  roi_prob_table <- roi_prob_table |> 
    add_row(
      parcel = p,
      mean   = mean(b),
      l95    = quantile(b, 0.025),
      u95    = quantile(b, 0.975),
      p_gt0  = mean(b > 0),
      p_lt0  = mean(b < 0)
    )
}

# Because we hypothesize beta < 0, the posterior error probability should be p_gt0
roi_prob_table <- roi_prob_table %>%
  arrange(p_gt0) %>%
  mutate(p_sig = ifelse(p_gt0 < 0.05, "yes", "no"))

# Calculate cumulative mean as q value: include rois until we reach an expectation of 10% FDR (0.1)
roi_prob_table <- roi_prob_table %>%
  mutate(qvalue = cummean(p_gt0),
         q_sig = ifelse(qvalue < .01, "yes", "no")) 

roi_prob_table

# Check Rhat values
bad_rhat_list <- list()

for (p in parcels) {
  fit <- fit_bml_list[[as.character(p)]]
  rhats <- rhat(fit)

  idx <- which(rhats >= 1.05)

  if (length(idx) > 0) {
    bad_rhat_list[[as.character(p)]] <- data.frame(
      parcel    = p,
      parameter = names(rhats)[idx],
      rhat      = as.numeric(rhats[idx]),
      row.names = NULL
    )
  }
}

bad_rhat <- do.call(rbind, bad_rhat_list)

bad_rhat

# get significant parcels based on q_sig
sig_parcels <- roi_prob_table$parcel[roi_prob_table$q_sig == "yes"]
bad_rhat_sig_parcels <- intersect(sig_parcels, bad_rhat$parcel)

bad_rhat_sig_parcels

# WAIC
bad_waic_loo <- data.frame(
  parcel      = integer(),
  type        = character(),
  waic        = numeric(),
  loo         = numeric(),
  lower_waic  = logical(),
  lower_loo   = logical(),
  stringsAsFactors = FALSE
)

for (p in parcels) {
  pid <- as.character(p)

  fit_bml  <- fit_bml_list[[pid]]
  fit_null <- fit_null_list[[pid]]

  waic_bml  <- fit_bml$criteria$waic$estimates["elpd_waic", "Estimate"]
  waic_null <- fit_null$criteria$waic$estimates["elpd_waic", "Estimate"]

  loo_bml   <- fit_bml$criteria$loo$estimates["elpd_loo", "Estimate"]
  loo_null  <- fit_null$criteria$loo$estimates["elpd_loo", "Estimate"]

  ## as long as one of them is lower, we consider it as bad
  lower_waic_flag <- waic_bml < waic_null
  lower_loo_flag  <- loo_bml  < loo_null

  if (lower_waic_flag || lower_loo_flag) {
    bad_waic_loo <- rbind(
      bad_waic_loo,
      data.frame(
        parcel     = p,
        type       = "bml",
        waic       = waic_bml,
        loo        = loo_bml,
        lower_waic = lower_waic_flag,
        lower_loo  = lower_loo_flag,
        stringsAsFactors = FALSE
      ),
      data.frame(
        parcel     = p,
        type       = "null",
        waic       = waic_null,
        loo        = loo_null,
        lower_waic = NA,
        lower_loo  = NA,
        stringsAsFactors = FALSE
      )
    )
  }
}

bad_waic_loo

sig_parcels <- roi_prob_table$parcel[roi_prob_table$q_sig == "yes"]
bad_waic_loo_sig_parcels <- intersect(sig_parcels, bad_waic_loo$parcel)

bad_waic_loo_sig_parcels

# ESS
ess_summary <- data.frame(
  parcel       = integer(),
  tail_ESS     = numeric(),
  less_than_200 = logical(),
  stringsAsFactors = FALSE
)

for (p in parcels) {
  pid <- as.character(p)
  fit <- fit_bml_list[[pid]]

  draws <- as_draws_df(fit) %>%
    extract_variable_matrix(coln)

  # calculate tail ESS for the parameter of interest
  ess_tbl <- ess_tail(draws)
  ess_summary <- rbind(
    ess_summary,
    data.frame(
      parcel        = p,
      tail_ESS      = ess_tbl,
      less_than_200 = (ess_tbl < 200),
      stringsAsFactors = FALSE
    )
  )
}
ess_summary[ess_summary$less_than_200 == TRUE]

# Uncomment the following line to remove the large model objects from memory before saving, if you only want to save the summary tables and not the full model fits.
# rm(fit_bml_list, fit_null_list)
save.image(file = file.path(
  results_dir, "3_Bayesian_model",
  paste0(output_file, "_analysis.RData")
))