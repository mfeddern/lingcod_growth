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
library(patchwork)
models<- readRDS("output/k_models.rds")
k_index<- readRDS("output/k_index.rds")
models_plot<-tibble::lst(k_index_FC = k_index_FC$fit_model, k_index_MC = k_index_MC$fit_model)

# 1. Base map projected to WGS84 / UTM Zone 10N (meters)
coast <- ne_states(returnclass = "sf", country = "united states of america") |>
  st_crop(c(xmin = -145, ymin = 25, xmax = -117, ymax = 48.5)) |>
  st_transform(crs = 32610)

# 2. Prepare prediction grid (exact same as original)
ref_year <- 2003

pred_grid_sub <- predictions |>
  ungroup() |>
  filter(year == ref_year) |>
  mutate(
    age = 8,
    doy_scaled = 0,
    doy_scaled2 = 0,
    fyear = factor(year)
  )

# 3. Combine into one dataframe using your exact original math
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

# 4. Plot function using sex-specific max_anom
plot_annual_anom <- function(k_df, model_name, title = model_name) {
  df_sub   <- filter(k_df, model == model_name)
  max_anom <- max(abs(df_sub$anom_k), na.rm = TRUE)
  
  ggplot(coast) +
    geom_tile(
      data = df_sub,
      aes(x = X * 1000, y = Y * 1000, fill = anom_k),
      width = 4000, height = 4000
    ) +
    geom_sf(fill = "grey85", color = "grey40", linewidth = 0.25) +
    scale_fill_distiller(
      palette = "RdBu", direction = 1,
      limits = c(-max_anom, max_anom),
      name = expression(Delta * k)
    ) +
    facet_wrap(~ year_anom) +
    coord_sf(
      xlim = range(df_sub$X * 1000, na.rm = TRUE),
      ylim = range(df_sub$Y * 1000, na.rm = TRUE),
      expand = FALSE
    ) +
    theme_bw() +
    labs(x = NULL, y = NULL, title = title) +
    theme(
      strip.background = element_rect(fill = "white"),
      axis.text.x = element_text(angle = 45, hjust = 1),
      panel.grid = element_blank()
    )
}

plot_mean_k <- function(k_df, model_name, title = model_name) {
  df_sub <- filter(k_df, model == model_name) |> distinct(X, Y, mean_k)
  
  ggplot(coast) +
    geom_sf() +
    geom_tile(
      data = df_sub,
      aes(x = X * 1000, y = Y * 1000, fill = mean_k),
      width = 4000, height = 4000
    ) +
    scale_fill_viridis_c(name = "k") +
    coord_sf(
      xlim = range(df_sub$X * 1000, na.rm = TRUE),
      ylim = range(df_sub$Y * 1000, na.rm = TRUE)
    ) +
    theme_bw() +
    labs(x = NULL, y = NULL, subtitle = title) +
    theme(
      strip.background = element_rect(fill = "white"),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
}

plot_k_trends <- function(
    data,
    title = "k_est Trends Over Time by Sex and Region",
    subtitle = "Error bars represent ±1 Standard Error (SE)"
) {
  ggplot(data, aes(x = year, y = k_est, color = location_selection)) +
    geom_errorbar(
      aes(ymin = k_est - k_se, ymax = k_est + k_se),
      width = 0.2,
      alpha = 0.7
    ) +
    geom_line(linewidth = 1) +
    geom_point(size = 2) +
    facet_wrap(
      ~ sex_selection,
      scales = "free_y",
      labeller = labeller(sex_selection = c("F" = "Female", "M" = "Male"))
    ) +
    labs(
      title = title,
      subtitle = subtitle,
      x = "Year",
      y = "k Estimate (k_est)",
      color = "Region"
    ) +
    theme_bw() +
    theme(
      legend.position = "bottom",
      strip.background = element_rect(fill = "gray90"),
      strip.text = element_text(face = "bold", size = 11)
    )
}

plot_k_zscore <- function(
    k_df,
    model_name,
    subtitle = paste(model_name, "- Standardized Growth Rate Anomaly (SD)"),
    legend_label = expression(z(k))
) {
  plot_df <- k_df |>
    dplyr::filter(model == model_name) |>
    dplyr::distinct(X, Y, mean_k) |>
    dplyr::mutate(
      z_score = (mean_k - mean(mean_k, na.rm = TRUE)) / sd(mean_k, na.rm = TRUE)
    )
  
  max_abs <- max(abs(plot_df$z_score), na.rm = TRUE)
  
  ggplot(coast) +
    geom_sf() +
    geom_tile(
      data = plot_df,
      aes(x = X * 1000, y = Y * 1000, fill = z_score),
      width = 4000,
      height = 4000
    ) +
    scale_fill_gradient2(
      name = legend_label,
      low = "#2166ac",
      mid = "white",
      high = "#b2182b",
      midpoint = 0,
      limits = c(-max_abs, max_abs)
    ) +
    coord_sf(
      xlim = range(plot_df$X * 1000, na.rm = TRUE),
      ylim = range(plot_df$Y * 1000, na.rm = TRUE)
    ) +
    theme_bw() +
    xlab("") +
    ylab("") +
    labs(subtitle = subtitle) +
    theme(
      strip.background = element_rect(fill = "white"),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
}

# Pass existing model list to be plotted
k_df <- build_k_df(models_plot, pred_grid_sub)

#### Generating the growth plots ####

plot_annual_anom(k_df, "k_index_FC", "Female - Annual Spatial Growth Anomalies")
plot_annual_anom(k_df, "k_index_MC", "Male - Annual Spatial Growth Anomalies")

plot_mean_k(k_df, "k_index_FC", "Female - Mean Growth Rate")
plot_mean_k(k_df, "k_index_MC", "Male - Mean Growth Rate")

plot_k_trends(
  k_index,
  title = "k_est Trends Over Time"
)

plot_k_zscore(
  k_df,
  model_name = "k_index_MC",
  subtitle = "Lingcod (Male) - Standardized Growth Rate Anomaly (SD)",
  legend_label = expression(z(k[m]))
)

plot_k_zscore(
  k_df,
  model_name = "k_index_FC",
  subtitle = "Lingcod (Female) - Standardized Growth Rate Anomaly (SD)",
  legend_label = expression(z(k[f]))
)
