# Model PCB uptake in PAN
# Non-shaking experiments
# First-order uptake model
# Conventional nonlinear regression on log10 scale

# Load libraries ----------------------------------------------------------
library(dplyr)
library(ggplot2)
library(ggrepel)
library(stringr)
library(tidyr)
library(minpack.lm)
library(robustbase)

# Select PCB --------------------------------------------------------------
selected_pcb <- "PCB52"  # PCB4, PCB18 or PCB52

# Read data ---------------------------------------------------------------
dat <- read.csv("Data/Water/data_Uptake_noShakingV3.csv")

# Remove extra rows
dat <- dat %>%
  filter(sample_id != "sample_id")

# Long format -------------------------------------------------------------
dat_long <- dat %>%
  pivot_longer(
    cols = c(PCB4, PCB18, PCB52),
    names_to = "compound",
    values_to = "concentration"
  )

# Change format and units -------------------------------------------------
dat_long <- dat_long %>%
  mutate(
    concentration = as.numeric(concentration),
    mass_mg = as.numeric(mass_mg),
    time_hr = as.numeric(time_hr)
  ) %>%
  mutate(
    concentration_new = case_when(
      unit == "ng" ~ concentration / mass_mg * 1e6, # ng/kg
      unit == "ng/100 mL" ~ concentration * 10      # ng/L
    ),
    unit_new = case_when(
      unit == "ng" ~ "ng/kg",
      unit == "ng/100 mL" ~ "ng/L"
    ),
    replicate = str_extract(sample_id, "R\\d+")
  )

# Select PCB --------------------------------------------------------------
pcb <- dat_long %>%
  filter(
    compound == selected_pcb,
    !is.na(time_hr)
  )

# PAN ---------------------------------------------------------------------
pan <- pcb %>%
  filter(unit_new == "ng/kg") %>%
  select(
    compound,
    time_hr,
    replicate,
    Cpan = concentration_new
  )

# Water -------------------------------------------------------------------
water <- pcb %>%
  filter(unit_new == "ng/L") %>%
  select(
    compound,
    time_hr,
    replicate,
    Cw = concentration_new
  )

# Prepare modeling dataset ------------------------------------------------
model_dat <- left_join(
  pan,
  water,
  by = c("compound", "time_hr", "replicate"),
  relationship = "one-to-one"
) %>%
  mutate(Kpan_obs = Cpan / Cw)

# Select valid observations -----------------------------------------------
fit_dat <- model_dat %>%
  filter(
    is.finite(Cpan),
    is.finite(Cw),
    is.finite(Kpan_obs),
    is.finite(time_hr),
    Cpan > 0,
    Cw > 0,
    Kpan_obs > 0,
    time_hr > 0
  )

# Verify dataset ----------------------------------------------------------
unique(fit_dat$compound)

nrow(model_dat)
nrow(fit_dat)

# Inspect observations not included in fitting
excluded_dat <- anti_join(
  model_dat,
  fit_dat,
  by = c("compound", "time_hr", "replicate")
)

excluded_dat

# Quick inspection --------------------------------------------------------
ggplot(fit_dat, aes(time_hr, Kpan_obs, color = replicate)) +
  geom_point(size = 3) +
  geom_text_repel(aes(label = replicate), size = 3.5) +
  scale_y_log10() +
  labs(
    x = "Time (h)",
    y = expression(K[PAN]~"(L kg"^{-1}*")"),
    title = paste(selected_pcb, "- Non-shaking")
  ) +
  theme_bw() +
  theme(legend.position = "none")


# PRIMARY KINETIC ANALYSIS ================================================
# Conventional nonlinear regression on log10 scale
# All valid observations retained

fitK_log <- nlsLM(
  log10(Kpan_obs) ~ log10(Kpan * (1 - exp(-ke * time_hr))),
  data = fit_dat,
  start = list(
    Kpan = max(fit_dat$Kpan_obs),
    ke = 0.5
  ),
  lower = c(
    Kpan = 1e-6,
    ke = 1e-6
  )
)

summary(fitK_log)

# Extract parameter estimates ---------------------------------------------
coef_table <- summary(fitK_log)$coefficients

Kpan <- coef_table["Kpan", "Estimate"]
Kpan_SE <- coef_table["Kpan", "Std. Error"]

ke <- coef_table["ke", "Estimate"]
ke_SE <- coef_table["ke", "Std. Error"]

# Time to reach 90% of equilibrium
t90 <- log(10) / ke

# Approximate SE using delta method
t90_SE <- log(10) * ke_SE / ke^2

# Predict fitted curve ----------------------------------------------------
pred_dat <- data.frame(
  time_hr = seq(
    min(fit_dat$time_hr),
    max(fit_dat$time_hr),
    length.out = 1000
  )
) %>%
  mutate(
    Kpan_pred = Kpan * (1 - exp(-ke * time_hr))
  )

# Plot fitted model -------------------------------------------------------
plot.k <- ggplot(fit_dat, aes(time_hr, Kpan_obs)) +
  geom_point(
    size = 3,
    shape = 21,
    fill = "black"
  ) +
  geom_line(
    data = pred_dat,
    aes(time_hr, Kpan_pred),
    linewidth = 0.5,
    color = "black"
  ) +
  annotate(
    "text",
    x = Inf,
    y = Inf,
    label = str_replace(selected_pcb, "PCB", "PCB "),
    hjust = 1.2,
    vjust = 1.5,
    size = 5
  ) +
  scale_y_log10() +
  theme_classic() +
  labs(
    x = "t (h)",
    y = expression(K[PAN]~"(L kg"^{-1}*")")
  ) +
  theme(
    axis.text = element_text(face = "bold", size = 14),
    axis.title = element_text(face = "bold", size = 14),
    legend.text = element_text(size = 11),
    legend.position = "bottom"
  )

# See plot
plot.k

# Export plot -------------------------------------------------------------
ggsave(
  filename = paste0(
    "Output/Plots/Water/",
    selected_pcb,
    "_nonshaking_log10.png"
  ),
  plot = plot.k,
  width = 6,
  height = 5,
  dpi = 500
)

# Model diagnostics -------------------------------------------------------
fit_dat <- fit_dat %>%
  mutate(
    fitted = predict(fitK_log),
    residuals = log10(Kpan_obs) - fitted,
    Kpan_fitted = 10^fitted
  )

# Residuals vs time -------------------------------------------------------
ggplot(fit_dat, aes(time_hr, residuals)) +
  geom_point(size = 3) +
  geom_hline(yintercept = 0, linetype = 2) +
  labs(
    x = "Time (h)",
    y = expression("Residuals ("*log[10]*" scale)"),
    title = paste(selected_pcb, "- Non-shaking")
  ) +
  theme_bw()

# Residuals vs fitted -----------------------------------------------------
ggplot(fit_dat, aes(fitted, residuals)) +
  geom_point(size = 3) +
  geom_hline(yintercept = 0, linetype = 2) +
  labs(
    x = expression("Fitted "*log[10]*"(K)"),
    y = expression("Residuals ("*log[10]*" scale)"),
    title = paste(selected_pcb, "- Non-shaking")
  ) +
  theme_bw()

# Goodness of fit ---------------------------------------------------------
# All metrics calculated on log10 scale

# RMSE
RMSE <- sqrt(mean(fit_dat$residuals^2))

# Residual sum of squares
RSS <- sum(fit_dat$residuals^2)

# Total sum of squares
TSS <- sum(
  (log10(fit_dat$Kpan_obs) -
     mean(log10(fit_dat$Kpan_obs)))^2
)

# Pseudo-R2
R2 <- 1 - RSS / TSS

# Residual standard error
RSE <- summary(fitK_log)$sigma

# Summary table -----------------------------------------------------------
fit_stats <- data.frame(
  compound = selected_pcb,
  n = nrow(fit_dat),
  RMSE_log10 = RMSE,
  R2_log10 = R2,
  RSE_log10 = RSE
)

fit_stats

# Export primary parameter estimates --------------------------------------
results <- data.frame(
  compound = selected_pcb,
  experiment = "Non-shaking",
  method = "Conventional nonlinear regression - log10",
  fitting_interval = "Complete",
  n_total = nrow(fit_dat),
  n_fitted = nrow(fit_dat),
  n_not_fitted = 0,
  Kpan = Kpan,
  Kpan_SE = Kpan_SE,
  ke = ke,
  ke_SE = ke_SE,
  t90_hr = t90,
  t90_SE = t90_SE,
  RMSE_log10 = RMSE,
  R2_log10 = R2,
  RSE_log10 = RSE
)

results

write.csv(
  results,
  paste0(
    "Output/Data/Water/",
    selected_pcb,
    "_kinetic_parameters_nonshaking_log10.csv"
  ),
  row.names = FALSE
)

# SENSITIVITY ANALYSIS ====================================================
# Robust nonlinear regression on log10 scale
# All valid observations retained

fitK_robust <- nlrob(
  log10(Kpan_obs) ~ log10(Kpan * (1 - exp(-ke * time_hr))),
  data = fit_dat,
  start = list(
    Kpan = 1873.649,
    ke = 0.2343834
  ),
  lower = c(
    Kpan = 1e-6,
    ke = 1e-6
  ),
  algorithm = "port",
  method = "M",
  maxit = 200
)

summary(fitK_robust)

# Extract robust parameter estimates --------------------------------------
coef_robust <- summary(fitK_robust)$coefficients

Kpan_robust <- coef_robust["Kpan", "Estimate"]
Kpan_SE_robust <- coef_robust["Kpan", "Std. Error"]

ke_robust <- coef_robust["ke", "Estimate"]
ke_SE_robust <- coef_robust["ke", "Std. Error"]

t90_robust <- log(10) / ke_robust
t90_SE_robust <- log(10) * ke_SE_robust / ke_robust^2

# Goodness of fit on log10 scale ------------------------------------------
obs_log <- log10(fit_dat$Kpan_obs)
pred_log <- predict(fitK_robust)

RMSE_robust <- sqrt(mean((obs_log - pred_log)^2))

R2_robust <- 1 - sum((obs_log - pred_log)^2) /
  sum((obs_log - mean(obs_log))^2)

# Summary of sensitivity analysis ----------------------------------------
results_robust <- data.frame(
  compound = selected_pcb,
  experiment = "Non-shaking",
  method = "Robust log10",
  n = nrow(fit_dat),
  Kpan = Kpan_robust,
  Kpan_SE = Kpan_SE_robust,
  ke = ke_robust,
  ke_SE = ke_SE_robust,
  t90_hr = t90_robust,
  t90_SE = t90_SE_robust,
  RMSE_log10 = RMSE_robust,
  R2_log10 = R2_robust,
  RSE_robust_log10 = fitK_robust$Scale
)

results_robust

# Export sensitivity analysis ---------------------------------------------
write.csv(
  results_robust,
  paste0(
    "Output/Data/Water/",
    selected_pcb,
    "_kinetic_parameters_nonshaking_robust_sensitivity.csv"
  ),
  row.names = FALSE
)
