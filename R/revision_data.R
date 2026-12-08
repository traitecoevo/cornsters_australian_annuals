# Revision (Ecology Letters resubmission, Dec 2026): data layer.
#
# Ported from the revision scripts (australian_annuals_old_private, revision/R/data.R and
# revision/01_build_data.R). Functions take pipeline targets rather than reading files, and life history
# comes from the archived Wenk_2026_2 dataset (data/Wenk_2026_2.rds) rather than from a local checkout of the
# austraits.build flora-extractions branch. Wenk_2026_2's original_name column holds the APC-accepted names
# used in the revision, so reading it by original_name reproduces the revision's life-history table exactly.

# ---------------------------------------------------------------------------
# Life history
#
# Codings, from each species' combined life-history string (lh_value):
#   original : "annual" anywhere in the Wenk_2023 string           (submitted paper)
#   main     : "annual" or "ephemeral" anywhere                    (revision main analysis)
#   strict   : annual/ephemeral and no perennial, short_lived_perennial or biennial
#              (facultative annuals -> perennial; SI sensitivity)
# lh_class: obligate annual / facultative annual / perennial.
# ---------------------------------------------------------------------------
code_life_history <- function(lh_value) {
  annual_any <- grepl("annual|ephemeral", lh_value)
  perennial_any <- grepl("perennial|biennial", lh_value)
  tibble::tibble(
    lh_class = dplyr::case_when(
      annual_any & !perennial_any ~ "obligate annual",
      annual_any & perennial_any ~ "facultative annual",
      TRUE ~ "perennial"
    ),
    lh_original = ifelse(grepl("annual", lh_value), "annual", "perennial"),
    lh_main = ifelse(annual_any, "annual", "perennial"),
    lh_strict = ifelse(annual_any & !perennial_any, "annual", "perennial")
  )
}

# Wenk_2023 strings per APC-accepted species (the submitted paper's source); gives lh_original.
life_history_wenk2023 <- function(austraits_rds, version = apc_version) {
  aus <- readRDS(austraits_rds)
  split_join <- function(v) paste(sort(unique(unlist(strsplit(v, " ")))), collapse = " ")
  raw <- aus |>
    austraits::extract_dataset("Wenk_2023") |>
    austraits::extract_trait("life_history") |>
    purrr::pluck("traits") |>
    dplyr::select(taxon_name, value) |>
    dplyr::group_by(taxon_name) |>
    dplyr::summarise(value = split_join(value), .groups = "drop")
  lookup <- APCalign::create_taxonomic_update_lookup(raw$taxon_name, resources = apc_resources(version)) |>
    dplyr::filter(taxonomic_status == "accepted") |>
    dplyr::select(original_name, species = accepted_name)
  out <- lookup |>
    dplyr::left_join(raw, by = c("original_name" = "taxon_name")) |>
    dplyr::group_by(species) |>
    dplyr::summarise(lh_value = split_join(value), .groups = "drop")
  dplyr::bind_cols(out, code_life_history(out$lh_value))
}

# Revision life history (Dec 2026): Wenk_2026_2, one combined string per APC-accepted species, built from the
# 2026 flora extractions, then Wenk_2025, then Wenk_2023 (see the dataset's metadata). lh_original stays the
# submitted Wenk_2023 rule, so the "submitted" grid still reproduces the submitted paper.
life_history_2026 <- function(wenk_2026_2_rds, lh_wenk2023) {
  w <- readRDS(wenk_2026_2_rds)$traits |>
    dplyr::filter(trait_name == "life_history") |>
    dplyr::distinct(species = original_name, lh_value = value)
  stopifnot(!anyDuplicated(w$species))
  dplyr::bind_cols(w, code_life_history(w$lh_value)) |>
    dplyr::select(-lh_original) |>
    dplyr::left_join(dplyr::select(lh_wenk2023, species, lh_original), by = "species")
}

# Woodiness from AusTraits dataset Wenk_2022, trait woodiness_detailed. Herbaceous = scored only "herbaceous",
# or herbaceous with a woody rootstock ("woody_root"); everything else, including partly woody stems, is woody.
# Used for the herbaceous-only sensitivity.
growth_form_wenk2022 <- function(austraits_rds, version = apc_version) {
  aus <- readRDS(austraits_rds)
  wd <- aus$traits |>
    dplyr::filter(dataset_id == "Wenk_2022", trait_name == "woodiness_detailed") |>
    dplyr::select(taxon_name, value) |>
    dplyr::mutate(herb = vapply(strsplit(value, " "),
                                function(v) all(v %in% c("herbaceous", "woody_root")) && "herbaceous" %in% v, logical(1))) |>
    dplyr::group_by(taxon_name) |>
    dplyr::summarise(herb = all(herb), .groups = "drop")
  lookup <- APCalign::create_taxonomic_update_lookup(wd$taxon_name, resources = apc_resources(version)) |>
    dplyr::filter(taxonomic_status == "accepted") |>
    dplyr::select(original_name, species = accepted_name)
  lookup |>
    dplyr::left_join(wd, by = c("original_name" = "taxon_name")) |>
    dplyr::group_by(species) |>
    dplyr::summarise(growth_form = dplyr::if_else(all(herb, na.rm = TRUE) & any(!is.na(herb)), "herbaceous", "woody"),
                     .groups = "drop")
}

# All codings in one table (NA = species left out of that coding):
#   obligate   : facultative annuals omitted
#   herbaceous : main coding, herbaceous species only
life_history_codings <- function(lh, gf) {
  lh |>
    dplyr::left_join(gf, by = "species") |>
    dplyr::mutate(
      lh_obligate = dplyr::if_else(lh_class == "facultative annual", NA_character_, lh_main),
      lh_herbaceous = dplyr::if_else(!is.na(growth_form) & growth_form == "herbaceous", lh_main, NA_character_)
    )
}

# ---------------------------------------------------------------------------
# State-level native / introduced status
#
# APC gives origin per state. A record of a species native somewhere in Australia is recoded "introduced"
# when it falls in a state where APC lists the species as naturalised, doubtfully naturalised or formerly
# naturalised. "Native and naturalised" within a state cannot be resolved below state level and stays native;
# records in a state where APC lists the species as "not present" stay native (flagged).
# ---------------------------------------------------------------------------
state_origin_matrix <- function(version = apc_version) {
  res <- apc_resources(version)
  APCalign::create_species_state_origin_matrix(resources = res) |>
    dplyr::select(species, ACT, NSW, NT, Qld, SA, Tas, Vic, WA) |>
    tidyr::pivot_longer(-species, names_to = "state", values_to = "origin")
}

state_codes <- c(
  "New South Wales" = "NSW", "Victoria" = "Vic", "Queensland" = "Qld",
  "South Australia" = "SA", "Western Australia" = "WA", "Tasmania" = "Tas",
  "Northern Territory" = "NT", "Australian Capital Territory" = "ACT"
)

# State for each point; points just offshore take the nearest state.
point_state <- function(x, y) {
  st <- ozmaps::ozmap_states |>
    dplyr::filter(NAME %in% names(state_codes)) |>
    sf::st_transform(4326)
  pts <- sf::st_as_sf(data.frame(x = x, y = y), coords = c("x", "y"), crs = 4326)
  sf::sf_use_s2(FALSE)
  hit <- sf::st_intersects(pts, st)
  idx <- vapply(hit, function(i) if (length(i)) i[1] else NA_integer_, integer(1))
  miss <- which(is.na(idx))
  if (length(miss)) idx[miss] <- sf::st_nearest_feature(pts[miss, ], st)
  unname(state_codes[st$NAME[idx]])
}

# Adds em_state (state-level status), em_flag, and em_state_excl (SI: records of native species in states
# where they are naturalised dropped) next to the national establishment_means.
recode_establishment <- function(ind, state_origin) {
  intro_codes <- c("naturalised", "doubtfully naturalised", "formerly naturalised")
  mixed <- state_origin |>
    dplyr::group_by(species) |>
    dplyr::filter(any(grepl("^native", origin)) & any(origin %in% intro_codes)) |>
    dplyr::ungroup()
  need <- which(ind$establishment_means == "native" & ind$species %in% unique(mixed$species))
  ind$state <- NA_character_
  ind$state[need] <- point_state(ind$x[need], ind$y[need])
  ind |>
    dplyr::left_join(mixed, by = c("species", "state")) |>
    dplyr::mutate(
      em_state = dplyr::if_else(!is.na(origin) & origin %in% intro_codes, "introduced", establishment_means),
      em_flag = dplyr::case_when(
        !is.na(origin) & origin %in% intro_codes ~ "native species, naturalised in this state",
        !is.na(origin) & origin == "not present" ~ "native species, APC: not present in this state",
        TRUE ~ NA_character_
      ),
      em_state_excl = dplyr::if_else(!is.na(origin) & origin %in% intro_codes, NA_character_, establishment_means)
    ) |>
    dplyr::select(-origin)
}

# Analysis records (individuals_filtered: the paper's record filters) with every life-history coding and
# state-level status.
make_individuals_status <- function(individuals_filtered, lh, state_origin) {
  ind <- individuals_filtered |>
    dplyr::select(x, y, cell, species, establishment_means) |>
    dplyr::left_join(dplyr::select(lh, dplyr::any_of(c(
      "species", "lh_class", "lh_original", "lh_main", "lh_strict", "lh_obligate", "lh_herbaceous", "growth_form"))),
      by = "species")
  recode_establishment(ind, state_origin)
}

# ---------------------------------------------------------------------------
# Grid-cell climate, all 19 WorldClim variables
# ---------------------------------------------------------------------------
worldclim_bio_path <- function(worldclim_tifs, b) {
  p <- worldclim_tifs[grepl(sprintf("_bio_%d\\.tif$", b), worldclim_tifs)]
  stopifnot(length(p) == 1)
  p
}

# Submitted method (SI sensitivity): bilinear value at each cell centre, the pipeline's cells.
make_grid_climate_centroid <- function(data_grid_climate, worldclim_tifs) {
  g <- data_grid_climate |>
    dplyr::filter(!is.na(wc2.1_2.5m_bio_1) & !is.na(pop_density)) |>
    dplyr::filter(!(x == 134.1 & y == -25.7)) |>
    dplyr::select(x, y, cell, pop_density, pop_accessibility = pop_accessibility_250km)
  for (b in 1:19) {
    r <- terra::rast(worldclim_bio_path(worldclim_tifs, b))
    g[[paste0("bio", b)]] <- terra::extract(r, cbind(g$x, g$y), method = "bilinear")[[1]]
  }
  g
}

# Main method (Reviewer 1): mean over each cell's land pixels, plus land fraction. Each 0.75 deg cell is an
# exact 18 x 18 block of 2.5' pixels, so aggregate(fact = 18) reproduces the analysis grid; land fraction =
# share of the 324 pixels with WorldClim data. Cells with less than half their area on land are dropped.
make_grid_climate_land <- function(data_grid_climate, worldclim_tifs, min_land = 0.5) {
  g <- data_grid_climate |>
    dplyr::filter(!(x == 134.1 & y == -25.7)) |>
    dplyr::select(x, y, cell, pop_density, pop_accessibility = pop_accessibility_250km)
  xy <- cbind(g$x, g$y)
  r1 <- terra::rast(worldclim_bio_path(worldclim_tifs, 1))
  land <- terra::aggregate(!is.na(r1), 18, fun = "sum", na.rm = TRUE)
  g$land_frac <- terra::extract(land, xy)[[1]] / 324
  for (b in 1:19) {
    r <- terra::rast(worldclim_bio_path(worldclim_tifs, b))
    g[[paste0("bio", b)]] <- terra::extract(terra::aggregate(r, 18, fun = "mean", na.rm = TRUE), xy)[[1]]
  }
  dplyr::filter(g, land_frac > 0, land_frac >= min_land)
}

# ---------------------------------------------------------------------------
# Grid tables and model frames
# ---------------------------------------------------------------------------

# Cell x establishment table of annual / perennial richness for one coding.
make_rev_grid <- function(ind, lh_col = "lh_main", em_col = "em_state", grid_climate) {
  ind |>
    dplyr::transmute(cell, species, establishment_means = .data[[em_col]], life_history = .data[[lh_col]]) |>
    dplyr::filter(!is.na(life_history), establishment_means %in% c("native", "introduced")) |>
    dplyr::group_by(cell) |>
    dplyr::mutate(n_obs_per_cell = dplyr::n(), n_spp_per_cell = dplyr::n_distinct(species)) |>
    dplyr::ungroup() |>
    dplyr::group_by(cell, establishment_means, life_history) |>
    dplyr::summarise(n_obs_per_cell = dplyr::first(n_obs_per_cell), n_spp_per_cell = dplyr::first(n_spp_per_cell),
                     n_spp = dplyr::n_distinct(species), .groups = "drop") |>
    tidyr::pivot_wider(names_from = life_history, values_from = n_spp, values_fill = 0) |>
    dplyr::rename(n_annual = annual, n_perennial = perennial) |>
    dplyr::mutate(n_species_total = n_annual + n_perennial, frac_annuals = n_annual / n_species_total) |>
    dplyr::left_join(grid_climate, by = "cell") |>
    dplyr::filter(!is.na(x))
}

# The grid codings used in the revision (main analysis and SI sensitivities).
rev_grid_specs <- tibble::tribble(
  ~coding,              ~lh_col,         ~em_col,               ~climate,
  "submitted",          "lh_original",   "establishment_means", "land",
  "main",               "lh_main",       "em_state",            "land",
  "main_national",      "lh_main",       "establishment_means", "land",
  "strict",             "lh_strict",     "em_state",            "land",
  "main_excl_domestic", "lh_main",       "em_state_excl",       "land",
  "obligate",           "lh_obligate",   "em_state",            "land",
  "herbaceous",         "lh_herbaceous", "em_state",            "land",
  "main_centroid",      "lh_main",       "em_state",            "centroid"
)

make_rev_grids <- function(individuals_status, grid_climate_land, grid_climate_centroid, specs = rev_grid_specs) {
  out <- purrr::pmap(specs, function(coding, lh_col, em_col, climate) {
    make_rev_grid(individuals_status, lh_col, em_col,
                  if (climate == "land") grid_climate_land else grid_climate_centroid)
  })
  rlang::set_names(out, specs$coding)
}

# Modelling frame: the paper's primary filters (effort cutoff 500 records per cell).
rev_model_frame <- function(grid, cutoff = 500) {
  grid |>
    dplyr::filter(bio12 > 0, bio15 > 0, n_annual > 1, n_perennial > 1, n_obs_per_cell >= cutoff, !is.na(bio8))
}
