# Revision (Ecology Letters resubmission, Dec 2026): models, diagnostics and the partial-residual figure.
# Ported unchanged from the revision scripts (australian_annuals_old_private, revision/R/models.R).
#
#
# Main model (revision note 3, editor point 1): each response ~ (log10 MAP +
# precipitation seasonality + mean temp of wettest quarter) x establishment_means.
# Richness: gaussian on log10 counts (as submitted). Fraction: binomial and,
# after the overdispersion check (editor point 5), beta-binomial.

rev_vars <- c("bio12", "bio15", "bio8")
var_labels <- c(bio12 = "Mean annual precipitation (mm)", bio15 = "Precipitation seasonality (CV)",
                bio8 = "Mean temp of wettest quarter (°C)")
em_cols <- c(introduced = "#440154FF", native = "#43BF71FF")

term_of <- function(v) if (v %in% c("bio12", "bio13", "bio14", "bio16", "bio17", "bio18", "bio19")) sprintf("log10(%s + 1)", v) else v
rhs_of <- function(vars) paste(vapply(vars, term_of, ""), collapse = " + ")
rhs_int <- function(vars) paste0("(", rhs_of(vars), ") * establishment_means")

responses <- c(n_annual = "log10(n_annual)", n_perennial = "log10(n_perennial)", frac = "cbind(n_annual, n_perennial)")

# Interaction models, one per response (as fit_fig3, plus bio8).
rev_fit <- function(dm, vars = rev_vars, frac_family = "betabinomial") {
  f <- function(lhs) stats::as.formula(paste(lhs, "~", rhs_int(vars)))
  list(
    n_annual = glmmTMB::glmmTMB(f(responses["n_annual"]), data = dm, family = gaussian()),
    n_perennial = glmmTMB::glmmTMB(f(responses["n_perennial"]), data = dm, family = gaussian()),
    frac = glmmTMB::glmmTMB(f(responses["frac"]), data = dm,
                            family = if (frac_family == "binomial") binomial() else glmmTMB::betabinomial())
  )
}

# Coefficient table with distribution, link and n (reviewer 1, Tables S1/S2).
rev_coef_table <- function(fits, dm) {
  purrr::imap_dfr(fits, function(fit, nm) {
    fam <- stats::family(fit)
    broom.mixed::tidy(fit, conf.int = TRUE) |>
      dplyr::filter(effect == "fixed" | is.na(effect), component == "cond") |>
      dplyr::transmute(response = nm, distribution = fam$family, link = fam$link,
                       n_cells_native = sum(dm$establishment_means == "native"),
                       n_cells_introduced = sum(dm$establishment_means == "introduced"),
                       term, estimate, std.error, statistic, p.value, conf.low, conf.high)
  }) |> dplyr::mutate(dplyr::across(where(is.numeric), \(x) signif(x, 4)))
}

# Climate slopes per group from the interaction models: introduced slope, native slope
# (introduced + interaction, SE from the covariance) and native minus introduced.
# Used to compare codings side by side in the SI.
rev_group_slopes <- function(fits, vars = rev_vars) {
  purrr::imap_dfr(fits, function(fit, nm) {
    b <- glmmTMB::fixef(fit)$cond; V <- stats::vcov(fit)$cond
    purrr::map_dfr(vapply(vars, term_of, ""), function(t) {
      ti <- paste0(t, ":establishment_meansnative")
      tibble::tibble(
        response = nm, term = t, slope = c("introduced", "native", "native minus introduced"),
        estimate = c(b[t], b[t] + b[ti], b[ti]),
        std.error = sqrt(c(V[t, t], V[t, t] + V[ti, ti] + 2 * V[t, ti], V[ti, ti])))
    })
  })
}

# Per-group linear fits: R2 and RSE for a set of predictors (as fit_rse; the fraction
# is fitted on the raw proportion, as in the talk/Q&A comparisons).
rev_fit_group <- function(dm, vars, group, response) {
  d <- dm[dm$establishment_means == group, ]
  lhs <- switch(response, n_annual = "log10(n_annual)", n_perennial = "log10(n_perennial)", frac = "frac_annuals")
  stats::lm(stats::as.formula(paste(lhs, "~", rhs_of(vars))), data = d)
}
rev_fit_table <- function(dm, var_sets) {
  tidyr::expand_grid(set = names(var_sets), group = c("native", "introduced"), response = c("n_annual", "n_perennial", "frac")) |>
    dplyr::mutate(fit = purrr::pmap(list(set, group, response), \(s, g, r) rev_fit_group(dm, var_sets[[s]], g, r)),
                  n = purrr::map_int(fit, \(f) length(stats::residuals(f))),
                  r2 = purrr::map_dbl(fit, \(f) summary(f)$r.squared),
                  rse = purrr::map_dbl(fit, stats::sigma)) |>
    dplyr::select(-fit)
}

# Partial-residual figure (reviewer 1, Fig 3): per group, per predictor, adjusted
# observations = mean + b_x (x - mean x) + residual, on the model's own scale.
# Richness from per-group gaussian fits on log10 counts; fraction from per-group
# binomial GLMs on the logit scale (working residuals). Per-group fits give the same
# coefficients as the interaction model.
rev_partial_data <- function(dm, vars = rev_vars) {
  purrr::map_dfr(c("native", "introduced"), function(g) {
    d <- dm[dm$establishment_means == g, ]
    X <- vapply(vars, function(v) { t <- term_of(v); eval(parse(text = t), d) }, numeric(nrow(d)))
    fits <- list(
      n_annual = stats::lm(log10(d$n_annual) ~ X),
      n_perennial = stats::lm(log10(d$n_perennial) ~ X),
      # beta-binomial, as the reported models (per-group fit = same slopes as the interaction model)
      frac = glmmTMB::glmmTMB(cbind(n_annual, n_perennial) ~ X, data = cbind(d, X = I(X)), family = glmmTMB::betabinomial())
    )
    purrr::imap_dfr(fits, function(fit, r) {
      if (r == "frac") {
        b <- glmmTMB::fixef(fit)$cond[-1]
        eta <- stats::predict(fit, type = "link"); mu <- stats::plogis(eta)
        pobs <- d$n_annual / (d$n_annual + d$n_perennial)
        res <- (pobs - mu) / (mu * (1 - mu))            # working residual on the logit scale
      } else {
        b <- stats::coef(fit)[-1]; eta <- stats::fitted(fit); res <- stats::residuals(fit)
      }
      purrr::map_dfr(seq_along(vars), function(j) {
        xc <- X[, j] - mean(X[, j])
        tibble::tibble(establishment_means = g, response = r, var = vars[j], x = d[[vars[j]]],
                       line = mean(eta) + b[j] * xc, adj = mean(eta) + b[j] * xc + res)
      })
    })
  })
}

rev_partial_plot <- function(pd) {
  back <- function(r, v) if (r == "frac") stats::plogis(v) else 10^v
  pd <- pd |> dplyr::mutate(adj_b = purrr::map2_dbl(response, adj, back), line_b = purrr::map2_dbl(response, line, back))
  ylabs <- c(frac = "Fraction annuals", n_annual = "Annual species richness", n_perennial = "Perennial species richness")
  panels <- list()
  for (r in c("frac", "n_annual", "n_perennial")) for (v in rev_vars) {
    d <- dplyr::filter(pd, response == r, var == v)
    p <- ggplot2::ggplot(d, ggplot2::aes(x, adj_b, colour = establishment_means)) +
      ggplot2::geom_point(alpha = 0.35, size = 0.9, stroke = 0) +
      ggplot2::geom_line(ggplot2::aes(y = line_b), linewidth = 0.9) +
      ggplot2::scale_colour_manual(values = em_cols, name = NULL) +
      ggplot2::labs(x = if (r == "n_perennial") var_labels[[v]] else NULL, y = if (v == "bio12") ylabs[[r]] else NULL) +
      ggplot2::theme_bw(10) + ggplot2::theme(legend.position = "none")
    if (v == "bio12") p <- p + ggplot2::scale_x_log10()
    p <- p + if (r == "frac") ggplot2::scale_y_continuous(limits = c(0, 1)) else ggplot2::scale_y_log10()
    panels[[paste(r, v)]] <- p
  }
  patchwork::wrap_plots(panels, ncol = 3) + patchwork::plot_annotation(tag_levels = "a") +
    patchwork::plot_layout(guides = "collect") & ggplot2::theme(legend.position = "bottom")
}

# Overdispersion (editor point 5): DHARMa test on the binomial fraction model.
rev_overdispersion <- function(dm, vars = rev_vars) {
  fb <- glmmTMB::glmmTMB(stats::as.formula(paste("cbind(n_annual, n_perennial) ~", rhs_int(vars))), data = dm, family = binomial())
  fbb <- glmmTMB::glmmTMB(stats::as.formula(paste("cbind(n_annual, n_perennial) ~", rhs_int(vars))), data = dm, family = glmmTMB::betabinomial())
  sim <- DHARMa::simulateResiduals(fb, n = 250)
  disp <- DHARMa::testDispersion(sim, plot = FALSE)
  simbb <- DHARMa::simulateResiduals(fbb, n = 250)
  dispbb <- DHARMa::testDispersion(simbb, plot = FALSE)
  list(binomial = fb, betabinomial = fbb,
       summary = tibble::tibble(model = c("binomial", "beta-binomial"),
                                dispersion_ratio = c(unname(disp$statistic), unname(dispbb$statistic)),
                                p = c(disp$p.value, dispbb$p.value),
                                AIC = c(stats::AIC(fb), stats::AIC(fbb))))
}

# Spatial autocorrelation (editor point 3): Moran's I of residuals per group,
# k = 8 nearest-neighbour weights on cell centres; then a sensitivity refit with
# a spatial smooth s(x, y) per group (mgcv).
rev_morans <- function(dm, fits) {
  purrr::imap_dfr(fits, function(fit, r) {
    res <- if (r == "frac") stats::residuals(fit, type = "pearson") else stats::residuals(fit)
    purrr::map_dfr(c("native", "introduced"), function(g) {
      i <- which(dm$establishment_means == g)
      nb <- spdep::knn2nb(spdep::knearneigh(cbind(dm$x[i], dm$y[i]), k = 8))
      mt <- spdep::moran.test(res[i], spdep::nb2listw(nb, style = "W"))
      tibble::tibble(response = r, group = g, morans_I = unname(mt$estimate[1]), p = mt$p.value)
    })
  })
}

rev_spatial_refit <- function(dm, vars = rev_vars, k = 60) {
  purrr::map_dfr(c("native", "introduced"), function(g) {
    d <- dm[dm$establishment_means == g, ]
    rhs <- rhs_of(vars)
    specs <- list(
      n_annual = list(lhs = "log10(n_annual)", fam = gaussian()),
      n_perennial = list(lhs = "log10(n_perennial)", fam = gaussian()),
      frac = list(lhs = "cbind(n_annual, n_perennial)", fam = mgcv::betar())
    )
    purrr::imap_dfr(specs, function(s, r) {
      if (r == "frac") {
        d$fr <- (d$n_annual * (nrow(d) - 1) / nrow(d) + 0.5 / nrow(d)) / d$n_species_total  # squeeze off 0/1
        f0 <- mgcv::gam(stats::as.formula(paste("frac_annuals ~", rhs)), data = d, family = stats::quasibinomial(), weights = n_species_total / mean(n_species_total))
        f1 <- mgcv::gam(stats::as.formula(paste("frac_annuals ~", rhs, "+ s(x, y, k =", k, ")")), data = d, family = stats::quasibinomial(), weights = n_species_total / mean(n_species_total))
      } else {
        f0 <- mgcv::gam(stats::as.formula(paste(s$lhs, "~", rhs)), data = d, family = s$fam)
        f1 <- mgcv::gam(stats::as.formula(paste(s$lhs, "~", rhs, "+ s(x, y, k =", k, ")")), data = d, family = s$fam)
      }
      tt <- function(f, m) { st <- summary(f)$p.table; tibble::tibble(term = rownames(st), estimate = st[, 1], se = st[, 2], p = st[, 4], model = m) }
      dplyr::bind_rows(tt(f0, "no spatial term"), tt(f1, "with s(x, y)")) |>
        dplyr::filter(term != "(Intercept)") |> dplyr::mutate(response = r, group = g)
    })
  })
}

# Standard fig 3 layout with three predictors: raw points + model lines with the
# other two predictors held at their means (caption must say so); the partial
# residual version is rev_partial_plot().

# Spatial sensitivity, conventional form: gaussian richness models refitted by GLS
# with an exponential residual correlation on cell-centre distance (km), per group.
# Unlike a flexible s(x, y), this keeps the climate terms as the mean structure and
# lets the residual correlation widen their uncertainty.
rev_gls_spatial <- function(dm, vars = rev_vars) {
  purrr::map_dfr(c("native", "introduced"), function(g) {
    d <- dm[dm$establishment_means == g, ]
    d$xk <- d$x * 111 * cos(-25 * pi / 180); d$yk <- d$y * 111
    d$jit <- seq_len(nrow(d)) * 1e-6
    purrr::map_dfr(c(n_annual = "log10(n_annual)", n_perennial = "log10(n_perennial)"), function(lhs) {
      f <- stats::as.formula(paste(lhs, "~", rhs_of(vars)))
      f0 <- nlme::gls(f, data = d, method = "ML")
      f1 <- nlme::gls(f, data = d, method = "ML", correlation = nlme::corExp(form = ~ xk + yk, nugget = TRUE))
      tt <- function(f, m) { s <- summary(f)$tTable; tibble::tibble(term = rownames(s), estimate = s[, 1], se = s[, 2], p = s[, 4], model = m) }
      rng <- tryCatch(unname(stats::coef(f1$modelStruct$corStruct, unconstrained = FALSE)[1]), error = function(e) NA)
      dplyr::bind_rows(tt(f0, "OLS"), tt(f1, "GLS exponential")) |>
        dplyr::filter(term != "(Intercept)") |>
        dplyr::mutate(group = g, response = sub("log10\\((.*)\\)", "\\1", lhs), range_km = rng, AIC_ols = stats::AIC(f0), AIC_gls = stats::AIC(f1))
    })
  })
}

# ---------------------------------------------------------------------------
# Pipeline wrappers (were the body of revision/02_models.R)
# ---------------------------------------------------------------------------

# The sets of predictors compared in the R2 / RSE table.
rev_var_sets <- list(`MAP + seasonality` = c("bio12", "bio15"), `MAP + seasonality + bio8` = rev_vars)

# One coding: model frame, interaction fits, coefficient table, R2 / RSE table.
rev_run_set <- function(dm) {
  fits <- rev_fit(dm)
  list(dm = dm, fits = fits, coefs = rev_coef_table(fits, dm), fit_tab = rev_fit_table(dm, rev_var_sets))
}

# Side-by-side SI comparison of codings: group slopes (with SE), cells per group, R2 / RSE.
rev_compare_sets <- function(sets) {
  list(
    coefficients = purrr::imap_dfr(sets, function(s, nm) rev_group_slopes(s$fits) |>
      dplyr::mutate(coding = nm, n_cells_native = sum(s$dm$establishment_means == "native"),
                    n_cells_introduced = sum(s$dm$establishment_means == "introduced"), .before = 1)),
    fit = purrr::imap_dfr(sets, function(s, nm) s$fit_tab |>
      dplyr::filter(set == "MAP + seasonality + bio8") |> dplyr::mutate(coding = nm, .before = 1))
  )
}

# Native and introduced slopes and their difference, with z-tests from the interaction model.
rev_slopes_table <- function(fits) {
  rev_group_slopes(fits) |> dplyr::mutate(z = estimate / std.error, p = 2 * stats::pnorm(-abs(z)))
}

# Moran's I uses the binomial fraction model (as reported); richness models as fitted.
rev_morans_main <- function(set, overdispersion) {
  fits <- set$fits; fits$frac <- overdispersion$binomial
  rev_morans(set$dm, fits)
}

write_revision_csv <- function(x, filename) write_output_csv(x, file.path("revision", filename))
write_revision_plot <- function(plot, filename, ...) write_output_plot(plot, file.path("revision", filename), ...)
