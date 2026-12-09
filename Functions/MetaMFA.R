# MetaMFA Function and Example Data Preparation


library(dplyr)
library(here)
library(FactoMineR)
library(metafor)


# load data
McLouth_Data <- readRDS(here("data/McLouth_data.rds"))


# Variable grouping for MUTOS
# M – Methods
methods_vars <- c(
  "ROB_seq_gen_clean", "ROB_alloc_clean",
  "ROB_participant_blinding_clean", "ROB_assessor_blinding_clean",
  "ROB_outcome_reporting_clean", "attrition_overall", "attrition_differential"
)

# U – Units
units_vars <- c(
  "age_M_cent", "female_pct_cent", "nonwhite_pct_cent", "college_pct"
)

# T – Treatment
treatment_vars <- c(
  "trt_arm", "ctl_arm", "intervention_detailed", "intervention_class",
  "control_class", "sessions", "session_length", "total_hours",
  "delivery_format", "in_person", "care_provider", "discipline"
)

# O – Outcomes
outcome_vars <- c(
  "outcome", "outcome_group", "outcome_category", "facit"
)

# S – Settings
settings_vars <- c(
  "cancer_type", "type", "stage", "phase", "focus", "n_weeks", "weeks_cent", "weeks_post"
)

# Ordered MUTOS variables
MUTOS_vars <- c(methods_vars, units_vars, treatment_vars, outcome_vars, settings_vars)

# Group sizes
group_sizes_MUTOS <- c(
  length(methods_vars),
  length(units_vars),
  length(treatment_vars),
  length(outcome_vars),
  length(settings_vars)
)


# MetaMFA function
MetaMFA <- function(data, study_col, yi_col, vi_col, rho, num_pcs,
                     group_assignments, group_sizes, group_type, group_names,
                     singleton_weight = 1, ...) {


  dat <- data %>%
    select(all_of(group_assignments))

  # Cleaning
  s <- data[[study_col]]
  if (!is.factor(s)) s <- factor(s)
  y <- as.numeric(data[[yi_col]])
  v <- as.numeric(data[[vi_col]])

  # Split by study
  split_idx <- split(seq_len(nrow(data)), s)

  # tau2 via an intercept-only rma.mv model
  N <- nrow(data)
  V <- matrix(0, N, N)
  for (idx in split_idx) {
    if (length(idx) > 1) {
      V[idx, idx] <- rho * outer(sqrt(v[idx]), sqrt(v[idx]))
    }
    V[cbind(idx, idx)] <- v[idx]
  }

  mv_df <- data.frame(y = y, study = s)
  tau2_fit <- rma.mv(
    yi     = y,
    V      = V,
    random = ~ 1 | study,
    data   = mv_df,
    method = "REML"
  )
  tau2_hat <- as.numeric(tau2_fit$sigma2[1])

  # Inverse-eigenvalue row weights
  # Singleton studies (k_j = 1) have no within-study eigenvalue, so they get a fixed default weight instead (singleton_weight, default 1). 
  
  study_lambda1 <- setNames(rep(NA_real_, length(split_idx)), names(split_idx))
  study_weight  <- setNames(rep(NA_real_, length(split_idx)), names(split_idx))

  for (study_name in names(split_idx)) {
    idx <- split_idx[[study_name]]
    k_j <- length(idx)

    if (k_j <= 1L) {
      study_weight[[study_name]] <- singleton_weight
      next
    }

    mfa_j <- tryCatch(
      MFA(
        dat[idx, , drop = FALSE],
        group      = group_sizes,
        type       = group_type,
        name.group = group_names,
        ncp        = 1,
        graph      = FALSE
      ),
      error = function(e) NULL
    )

    if (is.null(mfa_j)) {
      study_weight[[study_name]] <- singleton_weight
    } else {
      lambda1 <- mfa_j$eig[1, 1]
      study_lambda1[[study_name]] <- lambda1
      study_weight[[study_name]]  <- 1 / max(lambda1, 1e-8)
    }
  }

  inverse_eigen_w <- numeric(nrow(data))
  for (study_name in names(split_idx)) {
    idx <- split_idx[[study_name]]
    inverse_eigen_w[idx] <- study_weight[[study_name]]
  }

  MetaMFA_result <- MFA(
    dat,
    group      = group_sizes,
    type       = group_type,
    name.group = group_names,
    ncp        = num_pcs,
    row.w      = inverse_eigen_w,
    ...
  )

  list(
    results       = MetaMFA_result,
    tau2          = tau2_hat,
    study_lambda1 = study_lambda1,
    study_weight  = study_weight
  )

}


# Example function call
MetaMFA_model <- MetaMFA(
  data   = McLouth_Data,
  study = "study_id",
  yi    = "g",
  vi    = "Vg",
  rho   = 0.8,
  num_pcs = 100,
  group_assignments = MUTOS_vars,
  group_sizes = group_sizes_MUTOS,
  group_type = c("m", "s", "m","n", "m"),
  group_names = c("Methods", "Units", "Treatment", "Outcomes", "Settings"),
  graph = FALSE
)

# Example function results
MetaMFA_model$tau2           # Reports tau squared for the model (via rma.mv intercept model)
MetaMFA_model$results        # Reports the principal component results from the MetaMFA
MetaMFA_model$study_lambda1  # Each study's leading eigenvalue (NA for singleton/failed studies)
MetaMFA_model$study_weight   # Each study's inverse-eigenvalue weight used in the final MFA
