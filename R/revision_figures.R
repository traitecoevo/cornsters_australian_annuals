# Revision (Ecology Letters resubmission, Dec 2026): main-text figures, Table 1 and Appendix S1 figures.
# Ported from the revision scripts (australian_annuals_old_private, revision/08, 12, 13 (a, c), 22, 23, 25, 26).
#
# Main-text figure numbers (manuscript of 8 Dec 2026) and their files in outputs/revision/main/:
#   Fig. 1 climate (fig1.png); Fig. 2 richness and fraction annual (fig2.png); Fig. 3 partial residuals (fig3.png);
#   Fig. 4 fraction annual in climate space (fig4.png); Fig. 5 richness vs climate, shaded by population accessibility
#   (fig5.png; step 12 called it fig6); Fig. 6 introduced species, Australia vs native range (fig6.png; step 12: fig7).
#   The submitted Fig. 5 (make_fig5, collapsed groups) is written as fig5_submitted.png.

rev_map_base <- function(d, fill, title, scale, oz, sea) {
  ggplot2::ggplot(oz) + ggplot2::geom_tile(data = d, ggplot2::aes(x, y, fill = .data[[fill]])) + scale +
    ggplot2::geom_sf(data = sea, fill = "white", colour = NA) + map_coords() + map_theme() +
    ggplot2::labs(x = NULL, y = NULL, title = title) +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 11, hjust = 0.5), legend.title = ggplot2::element_text(size = 8),
                   legend.text = ggplot2::element_text(size = 7), legend.key.size = ggplot2::unit(0.35, "cm"))
}

# Fig. 1: climate maps and climate space
rev_fig1 <- function(grid_climate, oz, sea) {
  gc <- grid_climate
  f1a <- rev_map_base(gc, "bio12", "Mean annual precipitation",
                      ggplot2::scale_fill_viridis_c(trans = "log10", name = "mm", breaks = c(100, 300, 1000, 3000)), oz, sea)
  f1b <- rev_map_base(gc, "bio15", "Precipitation seasonality", ggplot2::scale_fill_viridis_c(name = "CV"), oz, sea)
  f1c <- rev_map_base(gc, "bio8", "Mean temp. of wettest quarter", ggplot2::scale_fill_viridis_c(option = "magma", name = "°C"), oz, sea)
  f1d <- ggplot2::ggplot(gc, ggplot2::aes(bio12, bio15)) +
    ggplot2::stat_bin_hex(ggplot2::aes(fill = ggplot2::after_stat(count / sum(count))), bins = 25) +
    ggplot2::scale_x_log10() +
    ggplot2::scale_fill_viridis_c(name = "Share of\ncells", labels = scales::percent_format(accuracy = 0.1)) +
    ggplot2::labs(x = "Mean annual precipitation (mm)", y = "Precipitation seasonality (CV)", title = "Australian climate space") +
    ggplot2::theme_classic(10) +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 11, hjust = 0.5), legend.title = ggplot2::element_text(size = 8),
                   legend.text = ggplot2::element_text(size = 7), legend.key.size = ggplot2::unit(0.35, "cm"))
  (f1a + f1b) / (f1c + f1d) + patchwork::plot_annotation(tag_levels = "a") &
    ggplot2::theme(plot.tag = ggplot2::element_text(size = 13, face = "bold"))
}

# Fig. 2 (linear scale per panel, plus fraction annual) and Fig. S9 (shared log10 scale). Cells with records but no
# species of a group in grey (Reviewer 3).
rev_fig2 <- function(g, oz, sea, log = FALSE) {
  g2 <- g |> dplyr::select(cell, x, y, establishment_means, n_annual, n_perennial) |>
    tidyr::complete(tidyr::nesting(cell, x, y), establishment_means = c("native", "introduced"),
                    fill = list(n_annual = 0, n_perennial = 0)) |>
    tidyr::pivot_longer(c(n_annual, n_perennial), names_to = "lh", values_to = "n") |>
    dplyr::mutate(n = dplyr::na_if(n, 0))
  p2 <- function(em, lh, title, row) {
    rev_map_base(dplyr::filter(g2, establishment_means == em, lh == !!lh), "n", title,
      if (log) ggplot2::scale_fill_viridis_c(trans = "log10", name = "species", na.value = "grey80", limits = range(g2$n, na.rm = TRUE))
      else ggplot2::scale_fill_viridis_c(name = "species", na.value = "grey80", limits = c(0, NA)), oz, sea) +
      ggplot2::labs(y = row) +
      ggplot2::theme(plot.title = ggplot2::element_text(size = 12, hjust = 0.5), axis.title.y = ggplot2::element_text(size = 12))
  }
  # fraction annual, cells with at least five species in the group (former Fig. 4a, b)
  p3 <- function(em, row) {
    rev_map_base(dplyr::filter(g, establishment_means == em, n_species_total >= 5), "frac_annuals", NULL,
                 ggplot2::scale_fill_viridis_c(name = "fraction\nannual", limits = c(0, 1)), oz, sea) +
      ggplot2::labs(y = row) + ggplot2::theme(axis.title.y = ggplot2::element_text(size = 12))
  }
  f <- (p2("native", "n_annual", "Natives", "Annuals") + p2("introduced", "n_annual", "Introduced", NULL)) /
    (p2("native", "n_perennial", NULL, "Perennials") + p2("introduced", "n_perennial", NULL, NULL))
  f <- if (log) f + patchwork::plot_layout(guides = "collect") else f / (p3("native", "Fraction annual") + p3("introduced", NULL))
  f + patchwork::plot_annotation(tag_levels = "a") & ggplot2::theme(plot.tag = ggplot2::element_text(size = 13, face = "bold"))
}

# Fig. 4: the pipeline's make_fig4 with the hex panels narrowed (aspect ratio 0.85); Fig. S6: its climate-space
# panels only (former Fig. 4c-h). Built by substitution so R/figures.R stays the submitted version.
rev_make_fig4_variant <- function(climate_space_only = FALSE) {
  src <- paste(deparse(make_fig4), collapse = "\n")
  src <- sub("ggplot2::theme_classic() +", "ggplot2::theme_classic() + ggplot2::theme(aspect.ratio = 0.85) +", src, fixed = TRUE)
  stopifnot(grepl("aspect.ratio = 0.85", src, fixed = TRUE), grepl("y = bio15", src, fixed = TRUE))
  if (climate_space_only) {
    src2 <- sub("(a + b)/(cc + d)", "(cc + d)", src, fixed = TRUE); stopifnot(src2 != src); src <- src2
  }
  eval(parse(text = src))
}

# Fig. 5: richness against each climate variable, cells shaded by population accessibility
rev_fig_richness_accessibility <- function(g) {
  dm6 <- rev_model_frame(g) |> dplyr::mutate(acc = log10(pop_accessibility))
  long6 <- dm6 |> dplyr::select(cell, establishment_means, acc, bio12, bio15, bio8, n_annual, n_perennial) |>
    tidyr::pivot_longer(c(n_annual, n_perennial), names_to = "lh", values_to = "richness") |>
    dplyr::mutate(row = factor(paste(establishment_means, lh),
                               c("native n_annual", "introduced n_annual", "native n_perennial", "introduced n_perennial"),
                               c("Native annuals", "Introduced annuals", "Native perennials", "Introduced perennials")))
  acc_lim <- range(long6$acc, na.rm = TRUE)
  y_lim <- range(long6$richness[long6$richness > 0], na.rm = TRUE)
  cols6 <- tibble::tribble(~xvar, ~xlab, ~logx,
    "bio12", "Mean annual precipitation (mm)", TRUE,
    "bio15", "Precipitation seasonality (CV)", FALSE,
    "bio8", "Mean temp. of wettest quarter (°C)", FALSE)
  rows6 <- levels(long6$row)
  panel6 <- function(r, j, tag) {
    cc <- cols6[j, ]; last <- r == rows6[length(rows6)]
    p <- ggplot2::ggplot(dplyr::filter(long6, row == r), ggplot2::aes(.data[[cc$xvar]], richness, fill = acc)) +
      ggplot2::geom_point(shape = 21, stroke = 0.15, size = 1.1, alpha = 0.6) +
      ggplot2::scale_y_log10(limits = y_lim) +
      ggplot2::scale_fill_viridis_c(name = "Population\naccessibility\n(log10)", limits = acc_lim) +
      ggplot2::labs(x = if (last) cc$xlab else NULL, y = if (j == 1) "Species richness" else NULL, tag = tag) +
      ggplot2::theme_bw(10) + ggplot2::theme(legend.title = ggplot2::element_text(size = 8),
                                             plot.tag = ggplot2::element_text(size = 14, face = "bold"),
                                             plot.margin = ggplot2::margin(6, 8, 6, 8))
    if (j > 1) p <- p + ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank())
    if (!last) p <- p + ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank())
    if (cc$logx) p + ggplot2::scale_x_log10() else p
  }
  lab6 <- function(r) patchwork::wrap_elements(grid::textGrob(sub(" ", "\n", r), x = 0.05, hjust = 0,
                                                              gp = grid::gpar(fontsize = 11, fontface = "bold")))
  pl6 <- list(); k <- 0
  for (r in rows6) {
    pl6[[length(pl6) + 1]] <- lab6(r)
    for (j in 1:3) { k <- k + 1; pl6[[length(pl6) + 1]] <- panel6(r, j, letters[k]) }
  }
  patchwork::wrap_plots(pl6, ncol = 4, widths = c(0.32, 1, 1, 1)) + patchwork::plot_layout(guides = "collect")
}

# Table 1: species with records by status and life history. Status is by state, so species native in some states and
# naturalised in others are counted under both (in_both).
rev_table1 <- function(individuals_status) {
  sp <- individuals_status |>
    dplyr::filter(!is.na(lh_main), em_state %in% c("native", "introduced")) |>
    dplyr::distinct(species, em_state, lh_main)
  both <- sp |> dplyr::distinct(species, em_state) |> dplyr::count(species) |> dplyr::filter(n == 2) |> dplyr::pull(species)
  t1 <- sp |> dplyr::count(em_state, lh_main) |> tidyr::pivot_wider(names_from = em_state, values_from = n) |>
    dplyr::mutate(total_unique = purrr::map_int(lh_main, \(l) dplyr::n_distinct(sp$species[sp$lh_main == l])))
  t1 <- dplyr::bind_rows(t1, tibble::tibble(lh_main = "total", native = dplyr::n_distinct(sp$species[sp$em_state == "native"]),
                                            introduced = dplyr::n_distinct(sp$species[sp$em_state == "introduced"]),
                                            total_unique = dplyr::n_distinct(sp$species)))
  t1$in_both <- c(sum(both %in% sp$species[sp$lh_main == "annual"]), sum(both %in% sp$species[sp$lh_main == "perennial"]), length(both))
  t1
}

# Fig. S2: Australian climate space within global climate space (was step 25). Global land on the 0.75 deg grid
# (WorldClim 2.5' aggregated x18, Antarctica excluded), weighted by cos(latitude); dashed lines: global 5th and 95th
# percentiles as in Table S8; cells < 10 mm left off.
rev_global_climate_075 <- function(worldclim_tifs_all) {
  r <- terra::rast(c(worldclim_bio_path(worldclim_tifs_all, 12), worldclim_bio_path(worldclim_tifs_all, 15))) |>
    terra::aggregate(18, na.rm = TRUE)
  names(r) <- c("bio12", "bio15")
  terra::as.data.frame(r, xy = TRUE, na.rm = TRUE) |> tibble::as_tibble() |> dplyr::filter(y > -60)
}

rev_figS_climate_space <- function(global_075, grid_climate) {
  gcl <- dplyr::mutate(global_075, w = cos(y * pi / 180))
  band <- stats::quantile(gcl$bio15, c(0.05, 0.95)); band_map <- stats::quantile(gcl$bio12, c(0.05, 0.95))
  gcl <- dplyr::filter(gcl, bio12 >= 10)
  brk <- c(0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, Inf)
  brk_lab <- c("< 0.05%", "0.05–0.1%", "0.1–0.15%", "0.15–0.2%", "0.2–0.3%", "0.3–0.4%", "> 0.4%")
  ggplot2::ggplot(gcl, ggplot2::aes(bio12, bio15)) +
    ggplot2::stat_bin_hex(ggplot2::aes(weight = w, fill = ggplot2::after_stat(cut(100 * count / sum(count), brk, labels = brk_lab))), bins = 40) +
    ggplot2::scale_fill_manual(values = grDevices::grey.colors(length(brk_lab), start = 0.93, end = 0.08), name = "Global land\n(share of area)") +
    ggplot2::geom_hline(yintercept = band, linetype = "dashed", linewidth = 0.4, colour = "grey10") +
    ggplot2::geom_vline(xintercept = band_map, linetype = "dashed", linewidth = 0.4, colour = "grey10") +
    ggplot2::geom_point(data = grid_climate, colour = "#43BF71", size = 0.5, alpha = 0.6) +
    ggplot2::scale_x_log10(breaks = c(10, 100, 1000, 10000), labels = scales::label_comma()) +
    ggplot2::labs(x = "Mean annual precipitation (mm)", y = "Precipitation seasonality (CV)") + ggplot2::theme_classic(11)
}

# ---------------------------------------------------------------------------
# Facultative annuals (was steps 8 and 26; Figs S8, S23, S24)
# ---------------------------------------------------------------------------
rev_facultative_cells <- function(individuals_status, grid_main, grid_climate) {
  cells <- rev_model_frame(grid_main) |> dplyr::distinct(cell, establishment_means)
  individuals_status |>
    dplyr::filter(lh_class %in% c("obligate annual", "facultative annual"), em_state %in% c("native", "introduced")) |>
    dplyr::distinct(cell, establishment_means = em_state, species, lh_class) |>
    dplyr::count(cell, establishment_means, lh_class) |>
    tidyr::pivot_wider(names_from = lh_class, values_from = n, values_fill = 0) |>
    dplyr::rename(n_facultative = `facultative annual`, n_obligate = `obligate annual`) |>
    dplyr::semi_join(cells, by = c("cell", "establishment_means")) |>
    dplyr::mutate(n_annual = n_facultative + n_obligate, frac_facultative = n_facultative / n_annual) |>
    dplyr::inner_join(grid_climate, by = "cell") |>
    dplyr::mutate(region = dplyr::if_else(y > -23.44, "tropical (north of -23.4)", "extratropical"))
}

# Fig. S8: obligate and facultative annuals per cell, and the facultative share
rev_facultative_map <- function(fac, oz, sea) {
  map_panel <- function(d, fill, title, lab, limits = NULL) {
    ggplot2::ggplot(oz) +
      ggplot2::geom_tile(data = d, ggplot2::aes(x, y, fill = .data[[fill]])) +
      ggplot2::scale_fill_viridis_c(name = lab, limits = limits) +
      ggplot2::geom_sf(data = sea, fill = "white") +
      map_coords() + ggplot2::theme_bw() + ggplot2::labs(x = NULL, y = NULL, title = title) +
      ggplot2::theme(plot.title = ggplot2::element_text(size = 11, hjust = 0.5), legend.title = ggplot2::element_text(size = 8),
                     legend.text = ggplot2::element_text(size = 7), legend.key.size = ggplot2::unit(0.35, "cm"))
  }
  nat <- dplyr::filter(fac, establishment_means == "native"); intr <- dplyr::filter(fac, establishment_means == "introduced")
  (map_panel(nat, "n_obligate", "Native obligate annuals", "species", c(0, NA)) +
     map_panel(nat, "n_facultative", "Native facultative annuals", "species", c(0, NA)) +
     map_panel(nat, "frac_facultative", "Native: facultative share of annuals", "fraction", c(0, 1))) /
    (map_panel(intr, "n_obligate", "Introduced obligate annuals", "species", c(0, NA)) +
       map_panel(intr, "n_facultative", "Introduced facultative annuals", "species", c(0, NA)) +
       map_panel(intr, "frac_facultative", "Introduced: facultative share of annuals", "fraction", c(0, 1))) +
    patchwork::plot_annotation(tag_levels = "a")
}

# Facultative share ~ climate: linear R2 / RSE (each variable and all three), beta-binomial slopes, native genera
rev_facultative_tables <- function(fac, individuals_status, grid_main, grid_climate) {
  one <- function(d, rhs) { f <- stats::lm(stats::as.formula(paste("frac_facultative ~", rhs)), data = d)
    c(r2 = summary(f)$r.squared, rse = stats::sigma(f)) }
  sets <- c(`log MAP` = "log10(bio12 + 1)", bio15 = "bio15", bio8 = "bio8", `all three` = "log10(bio12 + 1) + bio15 + bio8")
  fit_tab <- tidyr::expand_grid(group = c("native", "introduced"), predictors = names(sets)) |>
    dplyr::mutate(res = purrr::map2(group, predictors, ~ one(dplyr::filter(fac, establishment_means == .x), sets[[.y]])),
                  r2 = purrr::map_dbl(res, "r2"), rse = purrr::map_dbl(res, "rse")) |> dplyr::select(-res)
  bb <- purrr::map_dfr(c("native", "introduced"), function(g) {
    f <- glmmTMB::glmmTMB(cbind(n_facultative, n_obligate) ~ log10(bio12 + 1) + bio15 + bio8,
                          data = dplyr::filter(fac, establishment_means == g), family = glmmTMB::betabinomial())
    broom.mixed::tidy(f) |> dplyr::filter(effect == "fixed", term != "(Intercept)") |>
      dplyr::transmute(group = g, term, estimate, std.error, p.value)
  })
  cells <- rev_model_frame(grid_main) |> dplyr::distinct(cell, establishment_means)
  sp_region <- individuals_status |>
    dplyr::filter(lh_class %in% c("obligate annual", "facultative annual"), em_state %in% c("native", "introduced")) |>
    dplyr::distinct(cell, establishment_means = em_state, species, lh_class) |>
    dplyr::semi_join(cells, by = c("cell", "establishment_means")) |>
    dplyr::inner_join(dplyr::select(grid_climate, cell, y), by = "cell") |>
    dplyr::group_by(establishment_means, species, lh_class) |>
    dplyr::summarise(frac_cells_tropical = mean(y > -23.44), .groups = "drop")
  gen <- sp_region |> dplyr::filter(establishment_means == "native", lh_class == "facultative annual") |>
    dplyr::mutate(genus = stringr::word(species, 1)) |> dplyr::group_by(genus) |>
    dplyr::summarise(n_species = dplyr::n(), n_mostly_tropical = sum(frac_cells_tropical > 0.5), .groups = "drop") |>
    dplyr::arrange(dplyr::desc(n_species))
  list(by_cell = dplyr::select(fac, cell, x, y, establishment_means, region, n_facultative, n_obligate, frac_facultative, bio12, bio15, bio8),
       fit = fit_tab, betabinomial = bb, native_genera = gen)
}

# Fig. S23: facultative share vs each climate variable, partial residuals and beta-binomial predictions
rev_facultative_share_plot <- function(fac) {
  pr <- purrr::map_dfr(c("native", "introduced"), function(g) {
    d <- dplyr::filter(fac, establishment_means == g) |> dplyr::mutate(lmap = log10(bio12 + 1))
    X <- as.matrix(d[, c("lmap", "bio15", "bio8")])
    f <- glmmTMB::glmmTMB(cbind(n_facultative, n_obligate) ~ X, data = cbind(d, X = I(X)), family = glmmTMB::betabinomial())
    b <- glmmTMB::fixef(f)$cond[-1]; eta <- stats::predict(f, type = "link"); mu <- stats::plogis(eta)
    res <- (d$frac_facultative - mu) / (mu * (1 - mu))
    purrr::map_dfr(1:3, function(j) {
      xc <- X[, j] - mean(X[, j])
      tibble::tibble(establishment_means = g, var = c("bio12", "bio15", "bio8")[j], x = d[[c("bio12", "bio15", "bio8")[j]]],
                     line = stats::plogis(mean(eta) + b[j] * xc), adj = stats::plogis(mean(eta) + b[j] * xc + res))
    })
  })
  ps <- purrr::map(c("bio12", "bio15", "bio8"), function(v) {
    p <- ggplot2::ggplot(dplyr::filter(pr, var == v), ggplot2::aes(x, adj, colour = establishment_means)) +
      ggplot2::geom_point(alpha = 0.35, size = 0.9, stroke = 0) + ggplot2::geom_line(ggplot2::aes(y = line), linewidth = 0.9) +
      ggplot2::scale_colour_manual(values = em_cols, name = NULL) + ggplot2::scale_y_continuous(limits = c(0, 1)) +
      ggplot2::labs(x = var_labels[[v]], y = if (v == "bio12") "Facultative share of annual species" else NULL) + ggplot2::theme_bw(10)
    if (v == "bio12") p + ggplot2::scale_x_log10() else p
  })
  patchwork::wrap_plots(ps, ncol = 3) + patchwork::plot_annotation(tag_levels = "a") + patchwork::plot_layout(guides = "collect") &
    ggplot2::theme(legend.position = "bottom")
}

# Fig. S24 (was step 26): climates occupied by obligate annuals, facultative annuals and perennials; species-level
# mean climate of the model cells they occupy, species in >= 5 cells.
rev_facultative_niche_plot <- function(individuals_status, grid_main, grid_climate) {
  cells <- rev_model_frame(grid_main) |> dplyr::distinct(cell, establishment_means)
  clim <- grid_climate |> dplyr::transmute(cell, lmap = log10(bio12 + 1), bio15, bio8)
  vars <- c("lmap", "bio15", "bio8")
  cls <- c("obligate annual", "facultative annual", "perennial")
  niche <- individuals_status |>
    dplyr::filter(lh_class %in% cls, em_state %in% c("native", "introduced")) |>
    dplyr::distinct(cell, establishment_means = em_state, species, lh_class) |>
    dplyr::semi_join(cells, by = c("cell", "establishment_means")) |>
    dplyr::inner_join(clim, by = "cell") |>
    dplyr::group_by(establishment_means, species, lh_class) |>
    dplyr::summarise(n_cells = dplyr::n(), dplyr::across(dplyr::all_of(vars), mean), .groups = "drop") |>
    dplyr::filter(n_cells >= 5)
  xlab <- c(lmap = "Mean annual precipitation (mm)", bio15 = "Precipitation seasonality (CV)", bio8 = "Mean temp of wettest quarter (°C)")
  cols <- c("obligate annual" = "#D55E00", "facultative annual" = "#0072B2", perennial = "grey45")
  panel <- function(em, v, letter) {
    d <- dplyr::filter(niche, establishment_means == em) |> dplyr::mutate(lh_class = factor(lh_class, cls))
    p <- ggplot2::ggplot(d, ggplot2::aes(.data[[v]], colour = lh_class, fill = lh_class)) +
      ggplot2::geom_density(alpha = 0.12, linewidth = 0.7) +
      ggplot2::scale_colour_manual(values = cols, aesthetics = c("colour", "fill"), name = NULL) +
      ggplot2::labs(x = xlab[[v]], y = if (v == "lmap") paste0(stringr::str_to_sentence(em), " species (density)") else NULL, tag = letter) +
      ggplot2::theme_bw(11) + ggplot2::theme(legend.position = "bottom")
    if (v == "lmap") p <- p + ggplot2::scale_x_continuous(breaks = log10(c(100, 300, 1000, 3000)),
                                                          labels = scales::label_comma()(c(100, 300, 1000, 3000)))
    p
  }
  ps <- list(panel("native", "lmap", "a"), panel("native", "bio15", "b"), panel("native", "bio8", "c"),
             panel("introduced", "lmap", "d"), panel("introduced", "bio15", "e"), panel("introduced", "bio8", "f"))
  patchwork::wrap_plots(ps, nrow = 2) + patchwork::plot_layout(guides = "collect") & ggplot2::theme(legend.position = "bottom")
}

# ---------------------------------------------------------------------------
# Table S2 (was steps 13 a and 23): introduced share of annual species ~ population accessibility x climate,
# beta-binomial; predictors centred so each main effect is the slope at the average of the others (the table and
# Results 3.5). The uncentred fit gives the overdispersion check (binomial vs beta-binomial).
# ---------------------------------------------------------------------------
rev_intro_share_frame <- function(g) {
  g |> dplyr::filter(n_obs_per_cell >= 500, bio12 > 0, bio15 > 0) |>
    dplyr::select(cell, pop_accessibility, bio12, bio15, bio8, establishment_means, n_annual) |>
    tidyr::pivot_wider(names_from = establishment_means, values_from = n_annual, values_fill = 0) |>
    dplyr::filter(introduced + native > 1) |> dplyr::mutate(lmap = log10(bio12 + 1))
}

rev_intro_share <- function(g) {
  fi <- rev_intro_share_frame(g)
  form <- cbind(introduced, native) ~ pop_accessibility * (lmap + bio15 + bio8)
  fb <- glmmTMB::glmmTMB(form, data = fi, family = stats::binomial())
  fbb <- glmmTMB::glmmTMB(form, data = fi, family = glmmTMB::betabinomial())
  disp <- function(f) { s <- DHARMa::simulateResiduals(f, n = 250); unname(DHARMa::testDispersion(s, plot = FALSE)$statistic) }
  tidy_bb <- function(f, d) broom.mixed::tidy(f) |> dplyr::filter(effect == "fixed") |>
    dplyr::select(term, estimate, std.error, statistic, p.value) |> dplyr::mutate(n_cells = nrow(d))
  fc <- dplyr::mutate(fi, dplyr::across(c(pop_accessibility, lmap, bio15, bio8), ~ .x - mean(.x)))
  fcbb <- glmmTMB::glmmTMB(form, data = fc, family = glmmTMB::betabinomial())
  list(overdispersion = tibble::tibble(model = c("binomial", "beta-binomial"), dispersion_ratio = c(disp(fb), disp(fbb)),
                                       AIC = c(stats::AIC(fb), stats::AIC(fbb))),
       coefficients = tidy_bb(fbb, fi), coefficients_centred = tidy_bb(fcbb, fc))
}

# ---------------------------------------------------------------------------
# Whole-flora totals quoted in the Methods (was step 22): APC accepted species, native anywhere in Australia, with
# life-history scores (Wenk_2023 and the revision's Wenk_2026_2).
# ---------------------------------------------------------------------------
rev_flora_totals <- function(lh_wenk2023, lh_2026, version = apc_version) {
  res <- apc_resources(version)
  sp <- res$APC |> dplyr::filter(taxon_rank == "species", taxonomic_status == "accepted") |> dplyr::distinct(species = canonical_name)
  nat <- APCalign::native_anywhere_in_australia(sp$species, resources = res)
  sp <- sp |> dplyr::left_join(dplyr::distinct(nat, species, native_anywhere_in_aus), by = "species") |>
    dplyr::mutate(status = dplyr::if_else(native_anywhere_in_aus == "native", "native", "introduced"))
  tot <- function(lh, label) {
    d <- sp |> dplyr::left_join(dplyr::select(lh, species, lh_main, lh_class), by = "species")
    tibble::tibble(scores = label, species = nrow(d), native = sum(d$status == "native"), introduced = sum(d$status == "introduced"),
                   with_lh = sum(!is.na(d$lh_main)), perennial = sum(d$lh_main == "perennial", na.rm = TRUE),
                   annual = sum(d$lh_main == "annual", na.rm = TRUE),
                   facultative = sum(d$lh_class == "facultative annual", na.rm = TRUE),
                   pct_native_annual = 100 * mean(d$lh_main[d$status == "native"] == "annual", na.rm = TRUE),
                   pct_introduced_annual = 100 * mean(d$lh_main[d$status == "introduced"] == "annual", na.rm = TRUE))
  }
  dplyr::bind_rows(tot(lh_wenk2023, "Wenk_2023"), tot(lh_2026, "Dec 2026 sources")) |>
    dplyr::mutate(pct_perennial = 100 * perennial / with_lh, pct_annual = 100 * annual / with_lh,
                  pct_native = 100 * native / species, pct_introduced = 100 * introduced / species)
}
