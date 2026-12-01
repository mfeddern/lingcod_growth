remotes::install_github("pfmc-assessments/indexwc")
library(nwfscSurvey)
library(sdmTMB)
library(dplyr)
library(dplyr)
library(tidyr)
library(sf)
library(rnaturalearth)
library(sdmTMB)
library(ggplot2)
bio_dat_raw <- pull_bio(common_name = "lingcod")
names(bio_dat_raw) <- tolower(names(bio_dat_raw))
bio_dat_raw$yday <- lubridate::yday(bio_dat_raw$date)

#grabbing from the indexwc output
load("output/coastwide/2019/lingcod/wcgbts/lat_32.1-48.5_years_2003-2019/delta_gamma/diagnostics/predictions.rdata")
#load("output/south/2019/lingcod/wcgbts/lat_32.1-40.2_years_2003-2019/delta_gamma/diagnostics/predictions.rdata")
head(predictions)
exp(predictions$est)
sex_selection='M'
location_selection="N"
l_inf<- 103.645

run_growth <- function(sex_selection, location_selection, l_inf) {
  
  message("Step 1/6: Filtering data and preparing variables...")
  bio_dat <- bio_dat_raw |>
    dplyr::filter(
      sex == sex_selection,
      !is.na(age),
      !is.na(length_cm),
      length_cm < l_inf # Prevents log(<= 0) NaNs
    )
  
  bio_dat$y_lin <- log(l_inf - bio_dat$length_cm)
  
  bio_dat <- sdmTMB::add_utm_columns(
    bio_dat,
    ll_names = c("longitude_dd", "latitude_dd")
  )
  
  message("Step 2/6: Generating SPDE mesh...")
  mesh <- sdmTMB::make_mesh(bio_dat, xy_cols = c("X", "Y"), cutoff = 20)
  
  message("Step 3/6: Centering and scaling covariates...")
  year_pars <- c(mean(bio_dat$year), sd(bio_dat$year))
  bio_dat$year_scaled <- (bio_dat$year - year_pars[1]) / year_pars[2]
  age_pars <- c(mean(bio_dat$age), sd(bio_dat$age))
  bio_dat$age_scaled <- (bio_dat$age - age_pars[1]) / age_pars[2]
  bio_dat$fyear <- as.factor(bio_dat$year)
  doy_pars <- c(mean(bio_dat$yday), sd(bio_dat$yday))
  bio_dat$doy_scaled <- (bio_dat$yday - doy_pars[1]) / doy_pars[2]
  bio_dat$doy_scaled2 <- bio_dat$doy_scaled^2
  
  # Store metadata in bio_dat so it carries into fit$data
  bio_dat$sex_selection <- sex_selection
  bio_dat$location_selection <- location_selection
  bio_dat$l_inf <- l_inf
  
  map_list <- list(
    ln_tau_Z = factor(rep(1, times = length(unique(bio_dat$fyear))))
  )
  
  message("Step 4/6: Fitting sdmTMB model...")
  fit <- sdmTMB(
    y_lin ~ age + fyear + doy_scaled + doy_scaled2,
    spatial_varying = ~ age:fyear,
    mesh = mesh,
    spatiotemporal = "off",
    data = bio_dat,
    time = "year",
    control = sdmTMBcontrol(newton_loops = 1, map = map_list)
  )
  
  fit$sex_selection <- sex_selection
  fit$location_selection <- location_selection
  fit$l_inf <- l_inf
  
  message("Step 5/6: Filtering grid and calculating biomass weights...")
  pred_grid <- predictions |>
    sf::st_drop_geometry() |>
    dplyr::ungroup()
  
  if (location_selection == "N") {
    pred_grid <- dplyr::filter(pred_grid, split_mendocino == "N")
  } else if (location_selection == "S") {
    pred_grid <- dplyr::filter(pred_grid, split_mendocino == "S")
  } else if (location_selection != "Coastwide") {
    stop("Invalid location_selection: must be 'Coastwide', 'N', or 'S'.")
  }
  
  # Clean grid with annual normalized biomass weights (sums to 1 per year)
  grid_age8 <- pred_grid |>
    dplyr::filter(year %in% unique(bio_dat$year)) |>
    dplyr::group_by(year) |>
    dplyr::mutate(
      age = 8,
      doy_scaled = 0,
      doy_scaled2 = 0,
      fyear = as.factor(year),
      biomass_wt = exp(est) / sum(exp(est), na.rm = TRUE)
    ) |>
    dplyr::ungroup()
  
  rm(pred_grid)
  gc(verbose = FALSE)
  
  grid_age9 <- dplyr::mutate(grid_age8, age = 9)
  
  message("Step 6/6: Running get_index() and compiling k_index...")
  idx_8FC <- sdmTMB::get_index(
    fit,
    newdata = grid_age8,
    area = grid_age8$biomass_wt,
    bias_correct = FALSE
  )
  
  idx_9FC <- sdmTMB::get_index(
    fit,
    newdata = grid_age9,
    area = grid_age9$biomass_wt,
    bias_correct = FALSE
  )
  
  k_index <- data.frame(
    year = idx_8FC$year,
    k_est = idx_8FC$est - idx_9FC$est
  ) |>
    dplyr::mutate(
      sex = sex_selection,
      location = location_selection,
      l_inf = l_inf
    )
  
  years <- sort(unique(grid_age8$year))
  n_yrs <- length(years)
  
  k_summary <- lapply(seq_along(years), function(i) {
    yr <- years[i]
    yr_start <- Sys.time()
    
    message(sprintf("[%d/%d] Processing year %s...", i, n_yrs, yr))
    
    g8_yr <- dplyr::filter(grid_age8, year == yr)
    g9_yr <- dplyr::filter(grid_age9, year == yr)
    
    w <- exp(g8_yr$est)
    w <- w / sum(w)
    
    set.seed(42)
    s8 <- predict(fit, newdata = g8_yr, nsim = 200)
    
    set.seed(42)
    s9 <- predict(fit, newdata = g9_yr, nsim = 200)
    
    yr_draws <- colSums((s8 - s9) * w)
    
    rm(s8, s9)
    gc(verbose = FALSE)
    
    yr_elapsed <- round(difftime(Sys.time(), yr_start, units = "secs"), 1)
    message(sprintf("   -> Done (%s sec) | k_est = %.4f", yr_elapsed, mean(yr_draws)))
    
    data.frame(
      year               = yr,
      k_est              = mean(yr_draws),
      k_se               = sd(yr_draws),
      k_lwr              = quantile(yr_draws, 0.025, names = FALSE),
      k_upr              = quantile(yr_draws, 0.975, names = FALSE),
      sex_selection      = sex_selection,
      location_selection = location_selection,
      l_inf              = l_inf
    )
  }) |> dplyr::bind_rows()
  
  return(list(
    k = k_summary,
    fit_model = fit
  ))
}
k_index_FC<- run_growth("F", "Coastwide",l_inf)
#saveRDS(k_index_FC, file = "output/k_index_FC.rds")
k_index_MC<- run_growth("M", "Coastwide",79.115)
#saveRDS(k_index_MC, file = "output/k_index_MC.rds")
k_index_FN<- run_growth("F", "N",l_inf)
k_index_MN<- run_growth("M", "N",79.115)
k_index_FS<- run_growth("F", "S",97.906)
k_index_MS<- run_growth("M", "S",80.805)
#k_summary_north <- k_summary%>%mutate(region="N")
#k_summary_south <- k_summary_south%>%mutate(region="S",sex="F")

k_index <-k_index_FC[["k"]]%>%
  bind_rows(k_index_MC[["k"]], k_index_FN[["k"]],k_index_MN[["k"]], k_index_FS[["k"]],k_index_MS[["k"]])
saveRDS(k_index, file = "output/k_index.rds")

models <- list(
  k_index_MC = k_index_MC[["fit_model"]],
  k_index_FC = k_index_FC[["fit_model"]],
  k_index_FN = k_index_FN[["fit_model"]],
  k_index_MN = k_index_MN[["fit_model"]],
  k_index_FS = k_index_FS[["fit_model"]],
  k_index_MS = k_index_MS[["fit_model"]]
)
saveRDS(models, file = "output/k_models.rds")


build_k_df <- function(models, newdata = pred_grid_sub) {
  purrr::imap_dfr(models, function(mod, name) {
    age_coef <- tidy(mod, effects = "fixed") |>
      filter(term == "age") |>
      pull(estimate)
    
    predict(mod, newdata = newdata) |>
      pivot_longer(
        cols = starts_with("zeta_s_age:fyear"),
        names_to = "zeta_s_fyear",
        names_prefix = "zeta_s_age:fyear",
        values_to = "zeta_s_vals"
      ) |>
      mutate(
        model = name,
        year_anom = as.integer(zeta_s_fyear),
        k = -(zeta_s_vals + age_coef)
      ) |>
      group_by(X, Y) |>
      mutate(
        mean_k = mean(k, na.rm = TRUE),
        sd_k = sd(k, na.rm = TRUE),
        anom_k = k - mean_k
      ) |>
      ungroup()
  })
}

