# Revision (Ecology Letters resubmission, Dec 2026): introduced species, their native ranges and residence time
# (Fig. 6, Tables S5-S6, Fig. S7, Table S14). Ported from the revision scripts (australian_annuals_old_private,
# revision/00a, 00b, 00c, 05, 07, 15, 16, 27).
#
# Native ranges: WCVP version 16 (rWCVPdata), TDWG level 3, native and not doubtful. As in the revision, the
# introduced species matched to WCVP are those introduced (national APC status) with a Wenk_2023 life history in the
# main pipeline's data_analysis_individuals; the analyses then use the revision's state-level status and life history.

wc_rast <- function(worldclim_tifs_all, b) terra::rast(worldclim_bio_path(worldclim_tifs_all, b))

# ---------------------------------------------------------------------------
# WCVP native ranges (was 00a)
# ---------------------------------------------------------------------------
rev_wcvp_origin <- function(data_analysis_individuals) {
  intro <- data_analysis_individuals |>
    dplyr::filter(!is.na(life_history), establishment_means == "introduced") |>
    dplyr::distinct(species, life_history)
  wn <- rWCVPdata::wcvp_names |> dplyr::filter(taxon_rank == "Species")
  # exact match on name; prefer Accepted, else follow synonym to accepted
  m <- intro |>
    dplyr::left_join(dplyr::select(wn, taxon_name, plant_name_id, taxon_status, accepted_plant_name_id),
                     by = c("species" = "taxon_name"), relationship = "many-to-many") |>
    dplyr::mutate(pri = dplyr::case_when(taxon_status == "Accepted" ~ 1,
                                         taxon_status %in% c("Synonym", "Orthographic", "Artificial Hybrid") ~ 2, TRUE ~ 3)) |>
    dplyr::group_by(species) |> dplyr::slice_min(pri, n = 1, with_ties = FALSE) |> dplyr::ungroup() |>
    dplyr::mutate(acc_id = ifelse(taxon_status == "Accepted", plant_name_id, accepted_plant_name_id))
  dist <- rWCVPdata::wcvp_distributions |> dplyr::filter(introduced == 0, location_doubtful == 0)
  nat <- m |>
    dplyr::filter(!is.na(acc_id)) |>
    dplyr::select(species, life_history, acc_id) |>
    dplyr::inner_join(dist, by = c("acc_id" = "plant_name_id"), relationship = "many-to-many")
  list(m = m, nat = nat)
}

# Per species: WCVP family and climate zone, native continents and regions, and native-range climate as the
# unweighted mean over native regions of each region's median climate (was 00b; used for the exotic side of the
# domestic-invader climate comparison).
rev_origin_info <- function(wcvp_origin, worldclim_tifs_all) {
  vars <- c(bio12 = 12, bio15 = 15, bio8 = 8)
  poly <- terra::vect(rWCVPdata::wgsrpd3)
  area_clim <- tibble::tibble(area_code_l3 = poly$LEVEL3_COD)
  for (v in names(vars)) {
    r <- terra::aggregate(wc_rast(worldclim_tifs_all, vars[[v]]), 6, na.rm = TRUE)   # 0.25 deg
    area_clim[[v]] <- terra::extract(r, poly, fun = stats::median, na.rm = TRUE)[[2]]
  }
  origin <- wcvp_origin$nat |>
    dplyr::left_join(area_clim, by = "area_code_l3") |>
    dplyr::group_by(species) |>
    dplyr::summarise(native_continents = paste(sort(unique(stringr::str_to_title(continent))), collapse = "; "),
                     native_regions = paste(sort(unique(region)), collapse = "; "),
                     dplyr::across(dplyr::all_of(names(vars)), ~ mean(.x, na.rm = TRUE), .names = "origin_{.col}"), .groups = "drop")
  wn <- rWCVPdata::wcvp_names |> dplyr::select(plant_name_id, family, climate_description)
  wcvp_origin$m |>
    dplyr::distinct(species, acc_id) |>
    dplyr::left_join(wn, by = c("acc_id" = "plant_name_id")) |>
    dplyr::left_join(origin, by = "species") |>
    dplyr::transmute(species, family, wcvp_climate = climate_description, native_continents, native_regions,
                     origin_median_MAP_mm = round(origin_bio12), origin_median_precip_seasonality = round(origin_bio15, 1),
                     origin_median_temp_wettest_qtr_C = round(origin_bio8, 1))
}

# Native-range climate as the area-weighted mean over all land in a species' native regions (was 16): each TDWG
# level-3 region contributes its land-pixel climate sum and land area (0.25 deg).
rev_tdwg_region_climate <- function(worldclim_tifs_all) {
  vars <- c(bio12 = 12, bio15 = 15, bio8 = 8)
  poly <- terra::vect(rWCVPdata::wgsrpd3)
  reg <- tibble::tibble(area_code_l3 = poly$LEVEL3_COD)
  for (v in names(vars)) {
    r <- terra::aggregate(wc_rast(worldclim_tifs_all, vars[[v]]), 6, na.rm = TRUE)
    a <- terra::mask(terra::cellSize(r, unit = "km"), r)
    s <- terra::extract(c(r * a, a), poly, exact = TRUE)
    names(s) <- c("ID", "va", "a", "fraction")
    s <- s |> tibble::as_tibble() |> dplyr::group_by(ID) |>
      dplyr::summarise(sum = sum(va * fraction, na.rm = TRUE), area = sum(a * fraction, na.rm = TRUE))
    s <- dplyr::left_join(tibble::tibble(ID = seq_len(nrow(reg))), s, by = "ID")
    reg[[paste0(v, "_sum")]] <- s$sum; reg[[paste0(v, "_area")]] <- s$area
  }
  reg |> dplyr::group_by(area_code_l3) |>
    dplyr::summarise(dplyr::across(dplyr::everything(), \(x) sum(x, na.rm = TRUE)), .groups = "drop")   # multi-part regions
}

rev_origin_area_weighted <- function(wcvp_origin, region_climate) {
  wcvp_origin$nat |>
    dplyr::distinct(species, area_code_l3) |>
    dplyr::left_join(region_climate, by = "area_code_l3") |>
    dplyr::group_by(species) |>
    dplyr::summarise(n_native_areas = dplyr::n_distinct(area_code_l3), native_area_km2 = sum(bio12_area, na.rm = TRUE),
                     origin_MAP_mm = sum(bio12_sum, na.rm = TRUE) / sum(bio12_area, na.rm = TRUE),
                     origin_precip_seasonality = sum(bio15_sum, na.rm = TRUE) / sum(bio15_area, na.rm = TRUE),
                     origin_temp_wettest_qtr_C = sum(bio8_sum, na.rm = TRUE) / sum(bio8_area, na.rm = TRUE), .groups = "drop") |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("origin_"), \(x) dplyr::if_else(is.finite(x), x, NA_real_)))
}

# First Australian herbarium record per introduced species (was 00c; Dodd et al. 2016): earliest preserved-specimen
# year in the raw GBIF download (mostly AVH), without the pipeline's year >= 1900 filter; GBIF names mapped to APC
# accepted names through the pipeline's alignment.
rev_first_records <- function(gbif_raw, data_analysis_individuals) {
  g <- data.table::fread(gbif_raw, quote = "",
    select = c("species", "year", "basisOfRecord", "countryCode", "occurrenceStatus", "issue", "institutionCode"))
  g <- g[basisOfRecord == "PRESERVED_SPECIMEN" & countryCode == "AU" & occurrenceStatus == "PRESENT" &
           !is.na(year) & year >= 1770 & species != "" & !grepl("RECORDED_DATE_UNLIKELY", issue)]
  fr_gbif <- g[, .(first_year = min(year), n_specimens = .N), by = species]
  rm(g); gc()
  data_analysis_individuals |>
    dplyr::filter(establishment_means == "introduced") |>
    dplyr::distinct(species, original_name) |>
    dplyr::inner_join(tibble::as_tibble(fr_gbif), by = c("original_name" = "species")) |>
    dplyr::group_by(species) |>
    dplyr::summarise(first_year = min(first_year), n_specimens = sum(n_specimens), .groups = "drop")
}

# ---------------------------------------------------------------------------
# Australian climate of each introduced species (was 15 a): records introduced under state-level status, cells
# >= 50% land, land-mean climate (as the main models), with the native-range climate (area-weighted).
# ---------------------------------------------------------------------------
rev_introduced_au_climate <- function(individuals_status, grid_climate, origin_info, origin_aw, lh) {
  au <- individuals_status |>
    dplyr::filter(em_state == "introduced", !is.na(lh_main)) |>
    dplyr::distinct(species, cell) |>
    dplyr::inner_join(dplyr::select(grid_climate, cell, bio12, bio15, bio8, pop_accessibility), by = "cell") |>
    dplyr::group_by(species) |>
    dplyr::summarise(au_n_cells = dplyr::n(), au_MAP_mm = mean(bio12), au_precip_seasonality = mean(bio15),
                     au_temp_wettest_qtr_C = mean(bio8), au_pop_accessibility = mean(pop_accessibility, na.rm = TRUE), .groups = "drop")
  orig <- origin_info |>
    dplyr::select(species, family, wcvp_climate, native_continents, native_regions) |>
    dplyr::left_join(dplyr::select(origin_aw, species, origin_MAP_mm, origin_precip_seasonality, origin_temp_wettest_qtr_C),
                     by = "species")
  au |>
    dplyr::inner_join(orig, by = "species") |>
    dplyr::left_join(dplyr::select(lh, species, life_history = lh_main), by = "species")
}

# Species in Fig. 6: >= 5 Australian cells, with native-range climate and life history.
rev_fig6_species <- function(tab) {
  tab |> dplyr::filter(au_n_cells >= 5, !is.na(origin_MAP_mm), !is.na(life_history))
}

rev_origin_panels <- tibble::tribble(~var, ~origin, ~au, ~label, ~log,
  "MAP", "origin_MAP_mm", "au_MAP_mm", "Mean annual precipitation (mm)", TRUE,
  "seasonality", "origin_precip_seasonality", "au_precip_seasonality", "Precipitation seasonality (CV)", FALSE,
  "bio8", "origin_temp_wettest_qtr_C", "au_temp_wettest_qtr_C", "Mean temp of wettest quarter (°C)", FALSE)

rev_fit_origin_slope <- function(d, origin, au, log) {
  tx <- if (log) log10 else identity
  f <- stats::lm(tx(d[[au]]) ~ tx(d[[origin]]))
  tibble::tibble(n_species = nrow(d), slope = stats::coef(f)[2], slope_low = stats::confint(f)[2, 1],
                 slope_high = stats::confint(f)[2, 2], r2 = summary(f)$r.squared, rse = stats::sigma(f))
}

# Table S5 (was 05): Australia ~ native range, per variable and life history.
rev_origin_stats <- function(tab) {
  pd <- rev_fig6_species(tab)
  purrr::pmap_dfr(rev_origin_panels, function(var, origin, au, label, log) purrr::map_dfr(c("annual", "perennial"), function(lh) {
    rev_fit_origin_slope(dplyr::filter(pd, life_history == lh), origin, au, log) |>
      dplyr::mutate(variable = label, life_history = lh, .before = 1)
  }))
}

# Fig. 6 (was 05): native-range vs Australian climate, with margins showing how common each climate is on land
# (top: global land excluding Antarctica; right: continental Australia; 0.75 deg) and the species' own distributions.
rev_origin_figure <- function(tab, stats, worldclim_tifs_all) {
  pd <- rev_fig6_species(tab) |> dplyr::arrange(dplyr::desc(life_history))
  land_vals <- function(b) {
    r <- terra::aggregate(wc_rast(worldclim_tifs_all, b), 18, na.rm = TRUE)
    xy <- terra::xyFromCell(r, seq_len(terra::ncell(r))); v <- terra::values(r)[, 1]
    glob <- v[!is.na(v) & xy[, 2] > -60]
    au <- terra::values(terra::mask(r, terra::rasterize(terra::vect(ozmaps::ozmap_country), r)))[, 1]
    list(global = glob, australia = au[!is.na(au)])
  }
  marg_dens <- function(b, lim, log, n = 256) {
    lv <- land_vals(b); tx <- if (log) function(x) log10(pmax(x, 1)) else identity; back <- if (log) function(x) 10^x else identity
    rng <- tx(lim)
    dens <- function(v) { d <- stats::density(tx(v), from = rng[1], to = rng[2], n = n); d$y / max(d$y) }
    tibble::tibble(v = back(seq(rng[1], rng[2], length.out = n)), global = dens(lv$global), australia = dens(lv$australia))
  }
  bio_of <- c(origin_MAP_mm = 12, origin_precip_seasonality = 15, origin_temp_wettest_qtr_C = 8)
  fills <- c(annual = "#440154", perennial = "#B9D7F0"); lines <- c(annual = "#440154", perennial = "#4F8FC6")
  sp_dens <- function(vals, lh, lim, log, n = 256) {
    tx <- if (log) function(x) log10(pmax(x, 1)) else identity; back <- if (log) function(x) 10^x else identity; rng <- tx(lim)
    purrr::map_dfr(c("annual", "perennial"), function(l) {
      d <- stats::density(tx(vals[lh == l]), from = rng[1], to = rng[2], n = n)
      tibble::tibble(v = back(d$x), d = d$y / max(d$y), life_history = l) |> dplyr::filter(d > 0.01)
    })
  }
  axis_scales <- function(lim, log) {
    if (log) { br <- c(100, 200, 500, 1000, 2000, 5000); br <- br[br >= lim[1] & br <= lim[2]]
      list(x = ggplot2::scale_x_log10(limits = lim, breaks = br, expand = c(0, 0)), y = ggplot2::scale_y_log10(limits = lim, breaks = br, expand = c(0, 0)))
    } else { br <- scales::breaks_extended(6)(lim)
      list(x = ggplot2::scale_x_continuous(limits = lim, breaks = br, expand = c(0, 0)), y = ggplot2::scale_y_continuous(limits = lim, breaks = br, expand = c(0, 0))) }
  }
  marg_theme <- ggplot2::theme_void(9) + ggplot2::theme(plot.margin = ggplot2::margin(0, 0, 0, 0))
  plots <- purrr::pmap(list(rev_origin_panels$origin, rev_origin_panels$au, rev_origin_panels$label, rev_origin_panels$log, letters[1:3]),
                       function(origin, au, label, log, tag) {
    st <- dplyr::filter(stats, variable == label)
    lim <- range(c(pd[[origin]], pd[[au]]), na.rm = TRUE)
    lim <- if (log) 10^(log10(lim) + c(-1, 1) * 0.03 * diff(log10(lim))) else lim + c(-1, 1) * 0.03 * diff(lim)
    md <- marg_dens(bio_of[[origin]], lim, log); sc <- axis_scales(lim, log)
    main <- ggplot2::ggplot(pd, ggplot2::aes(.data[[origin]], .data[[au]])) +
      ggplot2::geom_abline(slope = 1, intercept = 0, colour = "grey60", linetype = 2) +
      ggplot2::geom_point(ggplot2::aes(fill = life_history, colour = life_history, alpha = life_history), shape = 21, size = 1.3, stroke = 0.25) +
      ggplot2::geom_smooth(ggplot2::aes(colour = life_history), method = "lm", se = FALSE, linewidth = 1, formula = y ~ x, key_glyph = "path") +
      ggplot2::scale_fill_manual(values = fills, name = "Introduced species:",
                                 guide = ggplot2::guide_legend(override.aes = list(size = 3, alpha = 1, stroke = 0.6))) +
      ggplot2::scale_colour_manual(values = lines, name = "Introduced species:") +
      ggplot2::scale_alpha_manual(values = c(annual = 0.75, perennial = 0.4), guide = "none") +
      sc$x + sc$y +
      ggplot2::labs(x = "Native range (mean)", y = "Australia (mean of occupied cells)") + ggplot2::theme_bw(10)
    sx <- sp_dens(pd[[origin]], pd$life_history, lim, log); sy <- sp_dens(pd[[au]], pd$life_history, lim, log)
    top <- ggplot2::ggplot(md, ggplot2::aes(v, global)) + ggplot2::geom_area(fill = "grey80", colour = NA) +
      ggplot2::geom_line(data = sx, ggplot2::aes(v, d, colour = life_history), linewidth = 0.6) +
      ggplot2::scale_colour_manual(values = lines, guide = "none") + sc$x +
      ggplot2::scale_y_continuous(limits = c(0, 1.05), expand = c(0, 0)) +
      ggplot2::labs(tag = tag, title = label, subtitle = sprintf("r²: annual %.2f, perennial %.2f", st$r2[1], st$r2[2]), y = "global\nland") +
      marg_theme +
      ggplot2::theme(plot.title = ggplot2::element_text(size = 10, face = "bold", margin = ggplot2::margin(b = 2)),
                     plot.subtitle = ggplot2::element_text(size = 8.5, colour = "grey25", margin = ggplot2::margin(b = 3)),
                     plot.tag = ggplot2::element_text(size = 12),
                     axis.title.y = ggplot2::element_text(size = 8, colour = "grey30", angle = 0, vjust = 0.5, hjust = 1, margin = ggplot2::margin(r = 4)))
    right <- ggplot2::ggplot(md, ggplot2::aes(australia, v)) + ggplot2::geom_area(orientation = "y", fill = "grey80", colour = NA) +
      ggplot2::geom_path(data = sy, ggplot2::aes(d, v, colour = life_history), linewidth = 0.6) +
      ggplot2::scale_colour_manual(values = lines, guide = "none") + sc$y +
      ggplot2::scale_x_continuous(limits = c(0, 1.05), expand = c(0, 0)) +
      ggplot2::labs(x = "Australia") + marg_theme +
      ggplot2::theme(axis.title.x = ggplot2::element_text(size = 8, colour = "grey30", margin = ggplot2::margin(t = 4)))
    top + patchwork::plot_spacer() + main + right + patchwork::plot_layout(ncol = 2, widths = c(5, 1), heights = c(1.1, 5))
  })
  patchwork::wrap_plots(plots, ncol = 3) + patchwork::plot_layout(guides = "collect") & ggplot2::theme(legend.position = "bottom")
}

# ---------------------------------------------------------------------------
# Residence time (was 15 b; Table S6, Fig. S7): Australia ~ native range by era of first herbarium record.
# ---------------------------------------------------------------------------
rev_eras <- c("Before 1900", "1900–1949", "1950 onwards")

rev_residence_data <- function(tab, first_records) {
  rev_fig6_species(tab) |>
    dplyr::inner_join(first_records, by = "species") |>
    dplyr::mutate(era = factor(cut(first_year, c(-Inf, 1900, 1950, Inf), right = FALSE, labels = rev_eras), levels = rev_eras))
}

rev_residence_time <- function(tab, pd) {
  sig3 <- function(d, cols) dplyr::mutate(d, dplyr::across(dplyr::all_of(cols), ~ signif(.x, 3)))
  summary <- tibble::tibble(n_fig7 = nrow(rev_fig6_species(tab)), n_first_record = nrow(pd), median_first_year = stats::median(pd$first_year))
  by_era <- function(d) purrr::pmap_dfr(rev_origin_panels, function(var, origin, au, label, log)
    d |> dplyr::group_by(life_history, era) |>
      dplyr::group_modify(~ rev_fit_origin_slope(.x, origin, au, log)) |> dplyr::ungroup() |> dplyr::mutate(variable = var, .before = 1))
  slopes <- by_era(pd)
  # same, restricted to species in 5-30 cells (older species occupy more cells; averaging over more cells flattens slopes)
  slopes_all <- dplyr::bind_rows(dplyr::mutate(slopes, species_set = "all (>= 5 cells)"),
                                 dplyr::mutate(by_era(dplyr::filter(pd, au_n_cells <= 30)), species_set = "5-30 cells"))
  # change of slope with first-record year: interaction of native-range climate with year (per century)
  inter <- purrr::pmap_dfr(rev_origin_panels, function(var, origin, au, label, log) purrr::map_dfr(c("annual", "perennial"), function(lh) {
    d <- dplyr::filter(pd, life_history == lh); tx <- if (log) log10 else identity
    d$o <- tx(d[[origin]]); d$a <- tx(d[[au]]); d$cent <- (d$first_year - 1900) / 100
    broom::tidy(stats::lm(a ~ o * cent, d)) |> dplyr::filter(term == "o:cent") |> dplyr::mutate(variable = var, life_history = lh, .before = 1)
  }))
  comp <- pd |> dplyr::group_by(life_history, era) |>
    dplyr::summarise(n = dplyr::n(), median_first_year = stats::median(first_year), median_cells = stats::median(au_n_cells),
                     median_origin_bio8 = stats::median(origin_temp_wettest_qtr_C),
                     share_origin_bio8_below15 = mean(origin_temp_wettest_qtr_C < 15),
                     share_origin_bio8_20plus = mean(origin_temp_wettest_qtr_C >= 20),
                     share_temperate = mean(wcvp_climate == "temperate", na.rm = TRUE),
                     share_tropical_subtropical = mean(wcvp_climate %in% c("wet tropical", "seasonally dry tropical", "montane tropical", "subtropical"), na.rm = TRUE),
                     share_europe = mean(stringr::str_detect(native_continents, "Europe")),
                     share_americas = mean(stringr::str_detect(native_continents, "America")),
                     median_origin_MAP = stats::median(origin_MAP_mm), median_au_MAP = stats::median(au_MAP_mm),
                     median_au_bio8 = stats::median(au_temp_wettest_qtr_C), .groups = "drop")
  # Reviewer 2, point 2: are later arrivals concentrated in wetter, more populated places?
  humid <- dplyr::bind_rows(dplyr::mutate(pd, species_set = "all (>= 5 cells)"),
                            dplyr::mutate(dplyr::filter(pd, au_n_cells <= 30), species_set = "5-30 cells")) |>
    dplyr::group_by(species_set, life_history, era) |>
    dplyr::summarise(n = dplyr::n(), median_cells = stats::median(au_n_cells), median_au_MAP = stats::median(au_MAP_mm),
                     median_au_accessibility = stats::median(au_pop_accessibility), .groups = "drop")
  trend <- purrr::map_dfr(c("annual", "perennial"), function(lh) purrr::map_dfr(c("log10(au_MAP_mm)", "log10(au_pop_accessibility)"), function(y) {
    d <- dplyr::filter(pd, life_history == lh)
    dplyr::bind_rows(
      broom::tidy(stats::lm(stats::as.formula(paste(y, "~ I((first_year - 1900) / 100)")), d)) |> dplyr::mutate(model = "first-record year"),
      broom::tidy(stats::lm(stats::as.formula(paste(y, "~ I((first_year - 1900) / 100) + log10(au_n_cells)")), d)) |>
        dplyr::mutate(model = "+ log10 cells occupied")) |>
      dplyr::filter(stringr::str_detect(term, "first_year")) |> dplyr::mutate(life_history = lh, response = y, .before = 1)
  }))
  list(summary = summary, slopes = slopes,
       slopes_csv = sig3(slopes_all, c("slope", "slope_low", "slope_high", "r2", "rse")),
       interaction = dplyr::mutate(inter, dplyr::across(where(is.double), ~ signif(.x, 3))),
       composition = dplyr::mutate(comp, dplyr::across(where(is.double), ~ signif(.x, 3))),
       humid_populated = dplyr::mutate(humid, dplyr::across(where(is.double), ~ signif(.x, 3))),
       humid_trend = dplyr::mutate(trend, dplyr::across(where(is.double), ~ signif(.x, 3))))
}

# Fig. S7: rows = rainfall, seasonality, wet-season temperature; columns = era (style of Fig. 6)
rev_residence_figure <- function(pd, slopes) {
  fills <- c(annual = "#440154", perennial = "#B9D7F0"); lines <- c(annual = "#440154", perennial = "#4F8FC6")
  era_row <- function(origin, au, label, log, var) {
    lim <- range(c(pd[[origin]], pd[[au]]), na.rm = TRUE)
    st <- dplyr::filter(slopes, variable == var) |> dplyr::group_by(era) |>
      dplyr::summarise(txt = paste0("slope: annual ", sprintf("%.2f", slope[life_history == "annual"]),
                                    ", perennial ", sprintf("%.2f", slope[life_history == "perennial"]),
                                    "\nn = ", n_species[life_history == "annual"], " annual, ", n_species[life_history == "perennial"], " perennial"))
    p <- ggplot2::ggplot(dplyr::arrange(pd, dplyr::desc(life_history)), ggplot2::aes(.data[[origin]], .data[[au]])) +
      ggplot2::geom_abline(slope = 1, intercept = 0, colour = "grey60", linetype = 2) +
      ggplot2::geom_point(ggplot2::aes(fill = life_history, colour = life_history, alpha = life_history), shape = 21, size = 1.2, stroke = 0.25) +
      ggplot2::geom_smooth(ggplot2::aes(colour = life_history), method = "lm", se = FALSE, linewidth = 1, formula = y ~ x, key_glyph = "path") +
      ggplot2::geom_text(data = dplyr::mutate(st, x = lim[1], y = lim[2]), ggplot2::aes(x = x, y = y, label = txt),
                         hjust = 0, vjust = 1, size = 2.7, lineheight = 0.95, inherit.aes = FALSE) +
      ggplot2::facet_wrap(~era) +
      ggplot2::scale_fill_manual(values = fills, name = "Introduced species:",
                                 guide = ggplot2::guide_legend(override.aes = list(size = 3, alpha = 1, stroke = 0.6))) +
      ggplot2::scale_colour_manual(values = lines, name = "Introduced species:") +
      ggplot2::scale_alpha_manual(values = c(annual = 0.75, perennial = 0.4), guide = "none") +
      ggplot2::labs(title = label, x = "Native range (mean of distribution)", y = "Australia (mean of occupied cells)") +
      ggplot2::theme_bw(10) + ggplot2::theme(plot.title = ggplot2::element_text(size = 10, face = "bold"),
                                             strip.background = ggplot2::element_rect(fill = "grey95"))
    if (log) p + ggplot2::scale_x_log10(limits = lim) + ggplot2::scale_y_log10(limits = lim) else p + ggplot2::coord_cartesian(xlim = lim, ylim = lim)
  }
  (era_row("origin_MAP_mm", "au_MAP_mm", "a. Mean annual precipitation (mm)", TRUE, "MAP") /
     era_row("origin_precip_seasonality", "au_precip_seasonality", "b. Precipitation seasonality (CV)", FALSE, "seasonality") /
     era_row("origin_temp_wettest_qtr_C", "au_temp_wettest_qtr_C", "c. Mean temperature of the wettest quarter (°C)", FALSE, "bio8")) +
    patchwork::plot_layout(guides = "collect") & ggplot2::theme(legend.position = "bottom")
}

# ---------------------------------------------------------------------------
# Domestic invaders (was 07 and 27; Table S14): species native in part of Australia and naturalised elsewhere,
# compared with species introduced from overseas and with natives.
# ---------------------------------------------------------------------------
rev_intro_codes <- c("naturalised", "doubtfully naturalised", "formerly naturalised")
rev_state_adjacency <- list(WA = c("NT", "SA"), NT = c("WA", "SA", "Qld"), SA = c("WA", "NT", "Qld", "NSW", "Vic"),
                            Qld = c("NT", "SA", "NSW"), NSW = c("Qld", "SA", "Vic", "ACT"), Vic = c("SA", "NSW"),
                            ACT = "NSW", Tas = character())

rev_domestic_invaders <- function(individuals_status, state_origin, growth_form, grid_climate, lh, origin_info, worldclim_tifs_all) {
  domestic_sp <- state_origin |> dplyr::group_by(species) |>
    dplyr::filter(any(grepl("^native", origin)) & any(origin %in% rev_intro_codes)) |>
    dplyr::ungroup() |> dplyr::distinct(species) |> dplyr::pull()
  clim <- grid_climate |> dplyr::transmute(cell, lmap = log10(bio12 + 1), bio15, bio8, lacc = log10(pop_accessibility + 1e-4))

  # species-part table: domestic native part, domestic introduced part, exotics, native-only
  parts <- individuals_status |>
    dplyr::filter(!is.na(lh_main), establishment_means %in% c("native", "introduced")) |>
    dplyr::mutate(group = dplyr::case_when(
      establishment_means == "introduced" ~ "exotic",
      species %in% domestic_sp & em_state == "introduced" ~ "domestic: introduced part",
      species %in% domestic_sp ~ "domestic: native part",
      TRUE ~ "native only")) |>
    dplyr::distinct(species, group, lh_main, lh_strict, cell) |>
    dplyr::inner_join(clim, by = "cell") |>
    dplyr::group_by(species, group, lh_main, lh_strict) |>
    dplyr::summarise(n_cells = dplyr::n(), dplyr::across(c(lmap, bio15, bio8, lacc), mean), .groups = "drop") |>
    dplyr::left_join(growth_form, by = "species")

  # population accessibility: domestic (introduced part) vs exotic, given range size; within species
  acc_vs_exotic <- parts |>
    dplyr::filter(group %in% c("exotic", "domestic: introduced part")) |>
    dplyr::mutate(group = forcats::fct_relevel(group, "exotic")) |>
    dplyr::group_by(lh_main) |>
    dplyr::group_modify(function(d, k) {
      f <- stats::lm(lacc ~ group + log10(n_cells), data = d); s <- stats::coef(summary(f))
      tibble::tibble(comparison = "domestic introduced part minus exotic (log10 pop accessibility, given range size)",
                     n_domestic = sum(d$group != "exotic"), n_exotic = sum(d$group == "exotic"),
                     estimate = s["groupdomestic: introduced part", 1], std.error = s["groupdomestic: introduced part", 2],
                     r2 = summary(f)$r.squared, rse = stats::sigma(f))
    }) |> dplyr::ungroup()
  acc_within <- parts |>
    dplyr::filter(stringr::str_starts(group, "domestic")) |>
    dplyr::select(species, lh_main, group, lacc) |>
    tidyr::pivot_wider(names_from = group, values_from = lacc) |> tidyr::drop_na() |>
    dplyr::mutate(diff = `domestic: introduced part` - `domestic: native part`) |>
    dplyr::group_by(lh_main) |>
    dplyr::summarise(comparison = "domestic: introduced part minus native part, within species", n_domestic = dplyr::n(),
                     estimate = mean(diff), std.error = stats::sd(diff) / sqrt(dplyr::n()), frac_higher = mean(diff > 0), .groups = "drop")

  # geography: naturalised states adjacent to a native state?
  geo <- state_origin |> dplyr::filter(species %in% domestic_sp) |>
    dplyr::group_by(species) |>
    dplyr::summarise(native_states = list(state[grepl("^native", origin)]), intro_states = list(state[origin %in% rev_intro_codes]),
                     .groups = "drop") |>
    dplyr::mutate(n_intro_states = lengths(intro_states),
                  any_disjunct = purrr::map2_lgl(native_states, intro_states,
                                                 \(n, i) any(!purrr::map_lgl(i, \(s) any(rev_state_adjacency[[s]] %in% n)))),
                  all_adjacent = !any_disjunct) |>
    dplyr::left_join(dplyr::distinct(lh, species, lh_main), by = "species")

  # climate shift, native range measured by TDWG level-3 areas (Australian states) for domestic invaders
  poly <- terra::vect(rWCVPdata::wgsrpd3)
  au_poly <- poly[poly$LEVEL3_COD %in% c("NSW", "NTA", "QLD", "SOA", "TAS", "VIC", "WAU")]
  area_clim <- tibble::tibble(area = au_poly$LEVEL3_COD)
  for (v in c("bio12", "bio15", "bio8")) {
    area_clim[[v]] <- terra::extract(terra::aggregate(wc_rast(worldclim_tifs_all, as.integer(sub("bio", "", v))), 6, na.rm = TRUE),
                                     au_poly, fun = stats::median, na.rm = TRUE)[[2]]
  }
  state_l3 <- c(NSW = "NSW", ACT = "NSW", Vic = "VIC", Qld = "QLD", SA = "SOA", WA = "WAU", Tas = "TAS", NT = "NTA")
  dom_origin <- geo |> dplyr::select(species, native_states) |> tidyr::unnest(native_states) |>
    dplyr::mutate(area = state_l3[native_states]) |> dplyr::distinct(species, area) |>
    dplyr::left_join(area_clim, by = "area") |>
    dplyr::group_by(species) |>
    dplyr::summarise(o_lmap = mean(log10(bio12)), o_bio15 = mean(bio15), o_bio8 = mean(bio8), .groups = "drop")
  dom <- parts |> dplyr::filter(group == "domestic: introduced part") |>
    dplyr::inner_join(dom_origin, by = "species") |>
    dplyr::left_join(parts |> dplyr::filter(group == "domestic: native part") |>
                       dplyr::select(species, r_lmap = lmap, r_bio15 = bio15, r_bio8 = bio8), by = "species")
  exo_tab <- origin_info |> dplyr::filter(!is.na(origin_median_MAP_mm)) |>
    dplyr::transmute(species, o_lmap = log10(origin_median_MAP_mm), o_bio15 = origin_median_precip_seasonality,
                     o_bio8 = origin_median_temp_wettest_qtr_C)
  exo <- parts |> dplyr::filter(group == "exotic") |> dplyr::inner_join(exo_tab, by = "species")
  shift <- dplyr::bind_rows(domestic = dom, exotic = exo, .id = "invader") |>
    dplyr::filter(n_cells >= 5) |>
    dplyr::mutate(d_lmap = lmap - o_lmap, d_bio15 = bio15 - o_bio15, d_bio8 = bio8 - o_bio8)
  fit_stats <- purrr::map_dfr(c("lmap", "bio15", "bio8"), function(v) purrr::map_dfr(c("domestic", "exotic"), function(g) {
    d <- dplyr::filter(shift, invader == g); f <- stats::lm(d[[v]] ~ d[[paste0("o_", v)]])
    tibble::tibble(variable = v, invader = g, n = nrow(d), slope = stats::coef(f)[2], r2 = summary(f)$r.squared, rse = stats::sigma(f))
  }))
  list(parts = parts, accessibility = dplyr::bind_rows(acc_vs_exotic, acc_within),
       states = geo |> dplyr::mutate(native_states = purrr::map_chr(native_states, paste, collapse = " "),
                                     intro_states = purrr::map_chr(intro_states, paste, collapse = " ")),
       climate_shift = shift, origin_fit = fit_stats)
}

# Table S14 (was 27), on the species basis of Table 1: domestic invaders = species with records both where native
# and where naturalised; overseas = species recorded only as introduced; native throughout = the rest.
rev_tableS14 <- function(individuals_status, dom) {
  sp <- individuals_status |>
    dplyr::filter(!is.na(lh_main), em_state %in% c("native", "introduced")) |>
    dplyr::distinct(species, em_state, lh_main)
  both <- sp |> dplyr::distinct(species, em_state) |> dplyr::count(species) |> dplyr::filter(n == 2) |> dplyr::pull(species)
  parts <- dom$parts
  gf <- parts |> dplyr::group_by(species) |> dplyr::summarise(growth_form = dplyr::first(stats::na.omit(growth_form)), .groups = "drop")
  comp <- sp |> dplyr::group_by(species, lh_main) |>
    dplyr::summarise(group = dplyr::case_when(species[1] %in% both ~ "domestic invaders",
                                              all(em_state == "introduced") ~ "introduced from overseas",
                                              TRUE ~ "native throughout"), .groups = "drop") |>
    dplyr::left_join(gf, by = "species") |>
    dplyr::group_by(group) |>
    dplyr::summarise(n_species = dplyr::n(), pct_annual = 100 * mean(lh_main == "annual"),
                     pct_woody = 100 * mean(growth_form == "woody", na.rm = TRUE), .groups = "drop")
  dp <- parts |> dplyr::filter(!(stringr::str_starts(group, "domestic") & !species %in% both))
  acc_ov <- dp |> dplyr::filter(group %in% c("exotic", "domestic: introduced part")) |>
    dplyr::mutate(group = forcats::fct_relevel(group, "exotic")) |> dplyr::group_by(lh_main) |>
    dplyr::group_modify(\(d, k) { s <- stats::coef(summary(stats::lm(lacc ~ group, data = d)))
      tibble::tibble(measure = "accessibility: naturalised minus overseas", n = sum(d$group != "exotic"), est = s[2, 1], se = s[2, 2]) }) |>
    dplyr::ungroup()
  acc_wi <- dp |> dplyr::filter(stringr::str_starts(group, "domestic")) |> dplyr::select(species, lh_main, group, lacc) |>
    tidyr::pivot_wider(names_from = group, values_from = lacc) |> tidyr::drop_na() |>
    dplyr::mutate(d = `domestic: introduced part` - `domestic: native part`) |> dplyr::group_by(lh_main) |>
    dplyr::summarise(measure = "accessibility: naturalised minus native, same species", n = dplyr::n(), est = mean(d),
                     se = stats::sd(d) / sqrt(dplyr::n()), .groups = "drop")
  geo <- dom$states |> dplyr::filter(species %in% both)
  adj <- dplyr::bind_rows(geo, dplyr::mutate(geo, lh_main = "all")) |> dplyr::group_by(lh_main) |>
    dplyr::summarise(measure = "naturalised only in states adjacent to native states", n = dplyr::n(), est = sum(all_adjacent),
                     se = NA, .groups = "drop")
  dom_rec <- dp |> dplyr::filter(group == "domestic: native part") |> dplyr::select(species, r_lmap = lmap, r_bio15 = bio15, r_bio8 = bio8)
  sh <- dom$climate_shift |> dplyr::filter(invader == "domestic", species %in% both) |>
    dplyr::select(species, lh_main, lmap, bio15, bio8) |> dplyr::inner_join(dom_rec, by = "species")
  clim <- purrr::map_dfr(c("lmap", "bio15", "bio8"), \(v) dplyr::bind_rows(sh, dplyr::mutate(sh, lh_main = "all")) |>
    dplyr::group_by(lh_main) |>
    dplyr::group_modify(\(d, k) { f <- stats::lm(d[[v]] ~ d[[paste0("r_", v)]])
      tibble::tibble(measure = paste("climate match R2 (est) and RSE (se):", v), n = nrow(d), est = summary(f)$r.squared, se = stats::sigma(f)) }) |>
    dplyr::ungroup())
  list(composition = comp, naturalised = dplyr::bind_rows(acc_ov, acc_wi, adj, clim))
}
