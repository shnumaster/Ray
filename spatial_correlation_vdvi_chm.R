library(sf)
library(terra)
library(dplyr)
library(stringr)
library(tidyr)
library(tibble)
library(spdep)
library(ggplot2)

# 1. PATHS
POLY_DIR    <- "C:/UCProjects/04TLM2024/10_merged_tree_lignum_watershed_EcoIndicators"
IMAGERY_DIR <- "C:/UCProjects/04TLM2024/04_50by50mImages"
CHM_DIR     <- "C:/UCProjects/04TLM2024/08_chm_3m_cates_0.3m_50by50m"
OUT_DIR     <- "C:/UCProjects/04TLM2024/16_SpatialCorrelation"

if (!dir.exists(OUT_DIR)) dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# 2. SETTINGS
THRESH_VDVI <- 0.01176
base_seq <- seq(THRESH_VDVI * 0.90, THRESH_VDVI * 1.10, length.out = 20)

special_vals <- c(
  THRESH_VDVI,
  THRESH_VDVI * 0.90,
  THRESH_VDVI * 0.95,
  THRESH_VDVI * 1.05,
  THRESH_VDVI * 1.10
)

Thresholds_SA <- sort(unique(c(base_seq, special_vals)))

MAJORITY    <- 0.5
AREA_CRS    <- "EPSG:3577"
MIN_POLY_M2 <- 0
CHM_LIGNUM_MIN <- 0.5
CHM_TREE_MIN   <- 3.3

sites <- c("H16A", "H19", "Lnew", "H14A")

# 3. HELPERS
normalize_label <- function(x) {
  x |>
    as.character() |>
    str_trim() |>
    tolower() |>
    str_replace_all("[[:space:]]+", "_") |>
    str_replace_all("-", "_")
}

get_site_vdvi <- function(site) {
  rpath <- file.path(IMAGERY_DIR, paste0(site, "_GF.tif"))
  if (!file.exists(rpath)) stop("Raster not found: ", rpath)

  r <- rast(rpath)

  if (nlyr(r) >= 3) {
    R <- r[[1]]
    G <- r[[2]]
    B <- r[[3]]

    num <- (2 * G) - R - B
    den <- (2 * G) + R + B
    vdvi <- num / den
  } else {
    vdvi <- r[[1]]
  }

  vdvi
}

get_site_chm <- function(site) {
  chm_path <- file.path(CHM_DIR, paste0(site, "_chm3.tif"))
  if (!file.exists(chm_path)) return(NULL)
  rast(chm_path)
}

classify_patch <- function(pct_high_vdvi, pct_tree_chm, majority = 0.5) {
  vig_state <- ifelse(is.na(pct_high_vdvi), NA_character_, ifelse(pct_high_vdvi >= majority, "vigorous", "dormant"))
  veg_state <- ifelse(is.na(pct_tree_chm), NA_character_, ifelse(pct_tree_chm >= majority, "tree", "lignum"))

  dplyr::case_when(
    is.na(vig_state) | is.na(veg_state) ~ NA_character_,
    veg_state == "lignum" & vig_state == "dormant" ~ "dormant",
    veg_state == "lignum" & vig_state == "vigorous" ~ "vigorous",
    veg_state == "tree" & vig_state == "dormant" ~ "dormant_tree",
    veg_state == "tree" & vig_state == "vigorous" ~ "vigorous_tree",
    TRUE ~ NA_character_
  )
}

calc_multiclass_metrics <- function(conf_mat) {
  total <- sum(conf_mat)
  accuracy <- ifelse(total == 0, NA_real_, sum(diag(conf_mat)) / total)

  row_prop <- rowSums(conf_mat) / total
  col_prop <- colSums(conf_mat) / total
  pe <- sum(row_prop * col_prop)
  kappa <- ifelse((1 - pe) == 0, NA_real_, (accuracy - pe) / (1 - pe))

  class_metrics <- purrr::map_dfr(colnames(conf_mat), function(cls) {
    tp <- conf_mat[cls, cls]
    fp <- sum(conf_mat[, cls]) - tp
    fn <- sum(conf_mat[cls, ]) - tp

    precision <- ifelse((tp + fp) == 0, NA_real_, tp / (tp + fp))
    recall <- ifelse((tp + fn) == 0, NA_real_, tp / (tp + fn))
    f1 <- ifelse(is.na(precision) | is.na(recall) | (precision + recall) == 0,
                 NA_real_,
                 2 * precision * recall / (precision + recall))

    tibble(class = cls, precision = precision, recall = recall, f1 = f1)
  })

  macro_precision <- mean(class_metrics$precision, na.rm = TRUE)
  macro_recall <- mean(class_metrics$recall, na.rm = TRUE)
  macro_f1 <- mean(class_metrics$f1, na.rm = TRUE)

  tibble(
    accuracy = accuracy,
    kappa = kappa,
    macro_precision = macro_precision,
    macro_recall = macro_recall,
    macro_f1 = macro_f1
  )
}

calc_patch_residual_moran <- function(g_eval, residual_col = "residual", k = 8, max_points = 5000) {
  if (nrow(g_eval) < 5) {
    return(data.frame(
      Moran_I = NA_real_,
      Expected_I = NA_real_,
      Variance = NA_real_,
      Z_score = NA_real_,
      p_value = NA_real_,
      N_used = nrow(g_eval),
      interpretation = "Too few patches"
    ))
  }

  cent <- suppressWarnings(st_centroid(g_eval))
  coords <- st_coordinates(cent)
  residual_vals <- g_eval[[residual_col]]

  valid_idx <- which(
    is.finite(coords[, 1]) &
      is.finite(coords[, 2]) &
      !is.na(residual_vals)
  )

  coords <- coords[valid_idx, , drop = FALSE]
  residual_vals <- residual_vals[valid_idx]

  if (length(residual_vals) < 5) {
    return(data.frame(
      Moran_I = NA_real_,
      Expected_I = NA_real_,
      Variance = NA_real_,
      Z_score = NA_real_,
      p_value = NA_real_,
      N_used = length(residual_vals),
      interpretation = "Too few valid patches"
    ))
  }

  if (nrow(coords) > max_points) {
    set.seed(123)
    idx <- sample(seq_len(nrow(coords)), max_points)
    coords <- coords[idx, , drop = FALSE]
    residual_vals <- residual_vals[idx]
  }

  if (length(unique(residual_vals)) < 2) {
    return(data.frame(
      Moran_I = NA_real_,
      Expected_I = NA_real_,
      Variance = NA_real_,
      Z_score = NA_real_,
      p_value = NA_real_,
      N_used = length(residual_vals),
      interpretation = "Residuals are constant"
    ))
  }

  k_use <- min(k, nrow(coords) - 1)
  if (k_use < 1) {
    return(data.frame(
      Moran_I = NA_real_,
      Expected_I = NA_real_,
      Variance = NA_real_,
      Z_score = NA_real_,
      p_value = NA_real_,
      N_used = length(residual_vals),
      interpretation = "Insufficient neighbors"
    ))
  }

  nb <- knn2nb(knearneigh(coords, k = k_use))
  lw <- nb2listw(nb, style = "W", zero.policy = TRUE)

  mt <- moran.test(residual_vals, lw, zero.policy = TRUE)
  moran_i <- unname(mt$estimate["Moran I statistic"])

  interpretation <- dplyr::case_when(
    is.na(moran_i) ~ "Not available",
    abs(moran_i) < 0.05 ~ "Very low / near-random residual pattern",
    moran_i < 0.15 ~ "Low residual spatial autocorrelation",
    moran_i < 0.30 ~ "Moderate residual spatial autocorrelation",
    TRUE ~ "High residual spatial autocorrelation"
  )

  data.frame(
    Moran_I = moran_i,
    Expected_I = unname(mt$estimate["Expectation"]),
    Variance = unname(mt$estimate["Variance"]),
    Z_score = unname(mt$statistic),
    p_value = mt$p.value,
    N_used = length(residual_vals),
    interpretation = interpretation
  )
}

# 4. MAIN
SA_Summary <- list()
Residual_Summary <- list()

eval_levels <- c("dormant", "vigorous", "dormant_tree", "vigorous_tree")

for (THRESH_VDVI in Thresholds_SA) {
  cat("\n==============================\n")
  cat("Threshold =", THRESH_VDVI, "\n")
  cat("==============================\n")

  for (site in sites) {
    cat("site =", site, "\n")

    shp_path <- file.path(POLY_DIR, paste0(site, "_chm_cut_watershed_VDVI_class.shp"))
    if (!file.exists(shp_path)) {
      cat("  Missing shapefile -> skip\n")
      next
    }

    g <- suppressWarnings(st_read(shp_path, quiet = TRUE))
    if (nrow(g) == 0) {
      cat("  Empty shapefile -> skip\n")
      next
    }

    vdvi <- tryCatch(get_site_vdvi(site), error = function(e) e)
    if (inherits(vdvi, "error")) {
      cat(" ", vdvi$message, "-> skip\n")
      next
    }

    chm <- tryCatch(get_site_chm(site), error = function(e) NULL)
    if (is.null(chm)) {
      cat("  Missing CHM raster -> skip\n")
      next
    }

    g <- g |>
      st_make_valid() |>
      mutate(
        patch_id = row_number(),
        truth_class = normalize_label(GTCover)
      )

    g_area <- suppressWarnings(st_transform(g, AREA_CRS))
    g$area_m2 <- as.numeric(st_area(g_area))

    if (MIN_POLY_M2 > 0) {
      g <- g |>
        filter(area_m2 >= MIN_POLY_M2)
    }

    if (nrow(g) == 0) {
      cat("  No polygons left after area filter -> skip\n")
      next
    }

    g_vdvi <- suppressWarnings(st_transform(g, crs(vdvi, proj = TRUE)))
    ext_vdvi <- terra::extract(vdvi, vect(g_vdvi)) |> as_tibble()
    names(ext_vdvi)[2] <- "vdvi"

    patch_vdvi <- ext_vdvi |>
      mutate(high_vdvi = vdvi >= THRESH_VDVI) |>
      group_by(ID) |>
      summarise(
        n_valid_vdvi = sum(!is.na(vdvi)),
        mean_vdvi = mean(vdvi, na.rm = TRUE),
        median_vdvi = median(vdvi, na.rm = TRUE),
        sd_vdvi = sd(vdvi, na.rm = TRUE),
        pct_high_vdvi = mean(high_vdvi, na.rm = TRUE),
        .groups = "drop"
      )

    g_chm <- suppressWarnings(st_transform(g, crs(chm, proj = TRUE)))
    ext_chm <- terra::extract(chm, vect(g_chm)) |> as_tibble()
    names(ext_chm)[2] <- "chm"

    patch_chm <- ext_chm |>
      mutate(
        valid_lignum = !is.na(chm) & chm >= CHM_LIGNUM_MIN,
        tree_pix = valid_lignum & chm > CHM_TREE_MIN
      ) |>
      group_by(ID) |>
      summarise(
        n_valid_chm = sum(!is.na(chm)),
        n_lignum_or_tree = sum(valid_lignum),
        mean_chm = mean(chm, na.rm = TRUE),
        median_chm = median(chm, na.rm = TRUE),
        max_chm = max(chm, na.rm = TRUE),
        sd_chm = sd(chm, na.rm = TRUE),
        pct_tree_chm = ifelse(n_lignum_or_tree == 0, NA_real_, mean(tree_pix[valid_lignum], na.rm = TRUE)),
        .groups = "drop"
      )

    g_out <- g |>
      mutate(ID = row_number()) |>
      left_join(patch_vdvi, by = "ID") |>
      left_join(patch_chm, by = "ID") |>
      mutate(
        pred_class = classify_patch(pct_high_vdvi = pct_high_vdvi, pct_tree_chm = pct_tree_chm, majority = MAJORITY),
        pred_class = normalize_label(pred_class),
        truth_class = normalize_label(truth_class)
      )

    patch_attr_path <- file.path(
      OUT_DIR,
      paste0(site, "_patch_attributes_thresh_", format(round(THRESH_VDVI, 5), nsmall = 5), ".csv")
    )

    g_out |>
      st_drop_geometry() |>
      write.csv(patch_attr_path, row.names = FALSE)

    g_eval <- g_out |>
      filter(
        truth_class %in% eval_levels,
        pred_class %in% eval_levels
      ) |>
      mutate(
        residual = ifelse(pred_class == truth_class, 0, 1)
      )

    if (nrow(g_eval) == 0) {
      cat("  No valid evaluation classes in GT/pred -> skip\n")
      next
    }

    conf_mat <- table(
      factor(g_eval$truth_class, levels = eval_levels),
      factor(g_eval$pred_class, levels = eval_levels)
    )

    print(conf_mat)

    metrics <- calc_multiclass_metrics(conf_mat) |>
      mutate(
        siteName = site,
        VDVI_value = THRESH_VDVI,
        n_patches = nrow(g_eval)
      ) |>
      select(siteName, VDVI_value, n_patches, everything())

    print(metrics)

    SA_Summary[[length(SA_Summary) + 1]] <- metrics

    moran_res <- calc_patch_residual_moran(
      g_eval = g_eval,
      residual_col = "residual",
      k = 8,
      max_points = 5000
    ) |>
      mutate(
        site = site,
        VDVI_value = THRESH_VDVI
      ) |>
      relocate(site, VDVI_value)

    print(moran_res)

    Residual_Summary[[length(Residual_Summary) + 1]] <- moran_res

    moran_path <- file.path(
      OUT_DIR,
      paste0(site, "_patch_residual_moran_thresh_", format(round(THRESH_VDVI, 5), nsmall = 5), ".csv")
    )
    write.csv(moran_res, moran_path, row.names = FALSE)

    g_plot <- g_eval |>
      mutate(
        error_bin = factor(
          residual,
          levels = c(0, 1),
          labels = c("Correct", "Error")
        )
      )

    p <- ggplot(g_plot) +
      geom_sf(aes(fill = error_bin), color = NA) +
      scale_fill_manual(
        values = c("Correct" = "forestgreen", "Error" = "red"),
        name = "Classification"
      ) +
      ggtitle(
        paste0(
          site,
          " error map (Threshold = ",
          format(round(THRESH_VDVI, 5), nsmall = 5),
          ")"
        )
      ) +
      theme_minimal() +
      theme(
        plot.title = element_text(hjust = 0.5),
        legend.position = "right"
      )

    plot_path <- file.path(
      OUT_DIR,
      paste0(
        site,
        "_error_map_thresh_",
        format(round(THRESH_VDVI, 5), nsmall = 5),
        ".png"
      )
    )

    ggsave(plot_path, p, width = 8, height = 6, dpi = 300)
  }

  if (length(SA_Summary) > 0) {
    SA_df <- bind_rows(SA_Summary)
    write.csv(
      SA_df,
      file.path(OUT_DIR, "patch_level_vdvi_sensitivity_accuracy.csv"),
      row.names = FALSE
    )
  }

  if (length(Residual_Summary) > 0) {
    Residual_df <- bind_rows(Residual_Summary)
    write.csv(
      Residual_df,
      file.path(OUT_DIR, "patch_level_vdvi_sensitivity_residual_moran.csv"),
      row.names = FALSE
    )
  }
}
