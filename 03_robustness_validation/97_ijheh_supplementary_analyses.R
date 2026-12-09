# Supplementary analyses for the IJHEH submission. Inputs are read-only.
# See docs/IJHEH_SUPPLEMENTARY_ANALYSES.md for input provenance and access.
valid_modes <- c("audit", "core", "time", "gee", "gee_ar1", "fe_logit",
                 "fe_anchor", "time_wald", "lopo")
args <- commandArgs(trailingOnly = TRUE)
usage <- function() {
  cat(
    "Usage: Rscript --vanilla 03_robustness_validation/97_ijheh_supplementary_analyses.R <mode>\n",
    "       Rscript --vanilla 03_robustness_validation/97_ijheh_supplementary_analyses.R --check-inputs <mode>\n",
    "Modes: ", paste(valid_modes, collapse = ", "), "\n",
    "Environment variables: QH_IJHEH_MODEL_DIR and QH_IJHEH_OUTPUT_DIR.\n",
    "--check-inputs checks file presence and readability only. It does not load data, fit models or write outputs.\n",
    sep = ""
  )
}
if (!length(args) || identical(args, "--help") || identical(args, "-h")) {
  usage()
  quit(save = "no", status = 0L)
}
check_only <- identical(args[[1L]], "--check-inputs")
if (check_only) args <- args[-1L]
if (length(args) != 1L || !args[[1L]] %in% valid_modes) {
  usage()
  stop("Specify exactly one supported analysis mode.", call. = FALSE)
}
mode <- args[[1L]]
p <- Sys.getenv("QH_IJHEH_MODEL_DIR",
                unset = file.path("model_outputs", "reanalysis_v4_t2m_20260825"))
out <- Sys.getenv("QH_IJHEH_OUTPUT_DIR",
                  unset = file.path("outputs", "ijheh_supplementary_analyses"))
if (!nzchar(p) || !nzchar(out)) {
  stop("Input and output directory settings must not be empty.", call. = FALSE)
}
bundle_rel <- file.path("confirmatory_anomaly_shape_20260831",
                        "confirmatory_anomaly_bundle.rds")
panel_rel <- "county_week_panel_v4_t2m_2016_2025.rds"
future_rel <- file.path("result5_temporal_supplement_20260902",
                        "conditional_future_interaction.rds")
fold_rel <- file.path("result5_robustness_20260901",
                      sprintf("lopo_city_%02d_alt.rds", seq_len(8L)))
input_rel <- c(bundle_rel, panel_rel,
               if (mode == "time_wald") future_rel,
               if (mode == "lopo") fold_rel)
readable_file <- function(path) {
  file.exists(path) & !dir.exists(path) & file.access(path, 4L) == 0L
}
missing_inputs <- input_rel[!readable_file(file.path(p, input_rel))]
if (length(missing_inputs)) {
  stop("Missing or unreadable authorised input(s) under QH_IJHEH_MODEL_DIR: ",
       paste(missing_inputs, collapse = ", "),
       ". See docs/IJHEH_SUPPLEMENTARY_ANALYSES.md.", call. = FALSE)
}
if (mode == "lopo" && !readable_file(file.path(out, "core_anomaly_contrasts.csv"))) {
  stop("Run the core mode first with the same inputs and output directory: ",
       "core_anomaly_contrasts.csv is missing or unreadable.", call. = FALSE)
}
if (check_only) {
  cat("Input paths are present and readable for mode: ", mode, ". Contents not checked.\n",
      sep = "")
  quit(save = "no", status = 0L)
}

suppressPackageStartupMessages({
  library(dplyr)
  library(dlnm)
  library(glmmTMB)
  library(geepack)
})

if (!dir.exists(out) && !dir.create(out, recursive = TRUE, showWarnings = FALSE)) {
  stop("Could not create the configured output directory.", call. = FALSE)
}
b <- readRDS(file.path(p, bundle_rel))
panel <- readRDS(file.path(p, panel_rel))
old <- b$confirm_dat
group <- sort(unique(panel$county[is.finite(panel$altitude)]))
weeks <- seq(as.Date("2017-01-02"), as.Date("2024-12-23"), by = "week")
g <- data.frame(county = rep(group, each = length(weeks)),
                week_start = rep(weeks, length(group)))
g <- left_join(g, select(panel, county, week_start, temperature,
                        met_valid_5day_main), by = c("county", "week_start"),
               relationship = "one-to-one")
g$temp <- ifelse(g$met_valid_5day_main %in% TRUE, g$temperature, NA_real_)
ids <- old$exposure_row_id
stopifnot(nrow(g) == nrow(b$cb_spline_grid),
          all(g$county[ids] == as.character(old$county)),
          all(g$week_start[ids] == old$week_start),
          !anyDuplicated(ids))
g <- g |>
  left_join(select(panel, county, week_start, iso_year, iso_week),
            by = c("county", "week_start"), relationship = "one-to-one")
met <- panel |>
  filter(iso_year %in% 2016:2024, met_valid_5day_main %in% TRUE,
         is.finite(temperature), is.finite(altitude)) |>
  select(county, iso_week, iso_year, week_start, temperature)
weather <- bind_rows(lapply(2016:2024, function(y) {
  ref <- met |>
    filter(iso_year != y) |>
    group_by(county, iso_week) |>
    summarise(base = mean(temperature), .groups = "drop")
  met |>
    filter(iso_year == y) |>
    left_join(ref, by = c("county", "iso_week"), relationship = "many-to-one") |>
    transmute(county, week_start, anomaly = temperature - base)
}))
g <- left_join(g, weather, by = c("county", "week_start"), relationship = "one-to-one")
g$anomaly <- ifelse(g$met_valid_5day_main %in% TRUE, g$anomaly, NA_real_)
make_basis <- function(x) {
  crossbasis(x, lag = c(0, 2), argvar = list(fun = "ns", df = 3),
             arglag = list(fun = "poly", degree = 1), group = g$county)
}
cb_abs <- make_basis(g$temp)
cb_anom <- make_basis(g$anomaly)
stopifnot(isTRUE(all.equal(as.vector(cb_anom), as.vector(b$cb_spline_grid),
                            tolerance = 1e-10)))

matched <- old[complete.cases(cb_abs[ids, , drop = FALSE]), , drop = FALSE]
stopifnot(all(complete.cases(cb_anom[matched$exposure_row_id, , drop = FALSE])),
          all(matched$positive >= 0), all(matched$positive <= matched$tests))
bases <- list(absolute = cb_abs, anomaly = cb_anom)
contrast <- list(absolute = c(-5, 0), anomaly = c(-2, 2))
anchors <- c(2150.4, 2980, 4000)
a_center <- unique(round(old$altitude - 1000 * old$altitude_1000_c, 7))
stopifnot(length(a_center) == 1L)
clim <- grep("^clim_[0-9]+$", names(old), value = TRUE)
season <- grep("^season_(sin|cos)_[0-9]+$", names(old), value = TRUE)
trend <- grep("^portable_trend_[0-9]+$", names(old), value = TRUE)
controls <- c(season, trend, "pandemic_period", clim)
# One fixed temporal sensitivity: calendar-year indicators replacing the
# pooled long-term spline and pandemic-period indicator, retaining seasonality.
time_controls <- c(season, "factor(iso_year)", clim)
write_table <- function(x, f) {
  write.csv(x, file.path(out, f), row.names = FALSE, fileEncoding = "UTF-8")
}
say <- function(...) {
  cat(format(Sys.time(), "%H:%M:%S"), ..., "\n")
  flush.console()
}
attach_cb <- function(d, cb, prefix = "x") {
  main <- paste0(prefix, seq_len(ncol(cb)))
  ints <- paste0(main, "_alt")
  d[main] <- as.data.frame(unclass(cb)[d$exposure_row_id, , drop = FALSE])
  for (i in seq_along(main)) d[[ints[i]]] <- d[[main[i]]] * d$altitude_1000_c
  list(d = d, main = main, ints = ints)
}
m_formula <- function(terms, gee = FALSE) {
  reformulate(terms, if (gee) "positivity" else "cbind(positive, tests - positive)")
}
bb_fit <- function(d, terms, label, start = NULL) {
  say("Fitting", label)
  glmmTMB(m_formula(terms), data = d, family = betabinomial(link = "logit"),
          start = start,
          control = glmmTMBControl(parallel = 1L,
                                   optCtrl = list(iter.max = 2000, eval.max = 3000)))
}
bb_ok <- function(z) isTRUE(z$fit$convergence == 0) && isTRUE(z$sdr$pdHess)
bb_diag <- function(z, label) {
  grad <- z$sdr$gradient.fixed
  data.frame(model = label, n = nobs(z), convergence = z$fit$convergence,
             pdHess = z$sdr$pdHess,
             max_abs_gradient = if (length(grad)) max(abs(grad)) else NA_real_,
             logLik = as.numeric(logLik(z)), AIC = AIC(z), BIC = BIC(z))
}
lr <- function(z0, z1, label) {
  g0 <- logLik(z0); g1 <- logLik(z1)
  stat <- 2 * as.numeric(g1 - g0)
  df <- attr(g1, "df") - attr(g0, "df")
  ok <- bb_ok(z0) && bb_ok(z1) && df > 0 && stat >= 0 && nobs(z0) == nobs(z1)
  data.frame(test = label, n = nobs(z1), df = df, chisq = stat,
             p = if (ok) pchisq(stat, df, lower.tail = FALSE) else NA_real_,
             delta_AIC = AIC(z1) - AIC(z0), delta_BIC = BIC(z1) - BIC(z0),
             interpretable = ok)
}
support <- function(d, scale) {
  value <- if (scale == "absolute") d$temperature else d$anomaly_for_basis
  do.call(rbind, lapply(anchors, function(a) {
    take <- abs(d$altitude - a) <= 250
    quant <- quantile(value[take], c(.10, .90), na.rm = TRUE, names = FALSE)
    data.frame(scale = scale, altitude_m = a, n = sum(take), tests = sum(d$tests[take]),
               p10 = quant[1], p90 = quant[2])
  }))
}
support_flag <- function(s, range) {
  min(range) >= max(s$p10) && max(range) <= min(s$p90)
}
# Obtain the cumulative DLNM contrast vector from crosspred using unit
# coefficient vectors and zero covariance, so it uses the exact fitted basis.
contrast_vector <- function(cb, range) {
  vapply(seq_len(ncol(cb)), function(k) {
    e <- numeric(ncol(cb)); e[k] <- 1
    unname(crosspred(cb, coef = e, vcov = matrix(0, length(e), length(e)),
                     model.link = "logit", at = range[1], cen = range[2])$allfit[1])
  }, numeric(1))
}
contrast_rows <- function(beta, V, q, main, ints, label, supported, valid) {
  stopifnot(all(c(main, ints) %in% names(beta)))
  make <- function(estimand, values) {
    L <- setNames(numeric(length(beta)), names(beta))
    L[c(main, ints)] <- values
    use <- c(main, ints)
    eta <- sum(L[use] * beta[use])
    var <- as.numeric(crossprod(L[use], V[use, use, drop = FALSE] %*% L[use]))
    valid <- valid && is.finite(eta) && is.finite(var) && var >= 0
    se <- if (valid) sqrt(var) else NA_real_
    data.frame(model = label, estimand = estimand,
               estimate = if (valid) exp(eta) else NA_real_,
               lower = exp(eta - qnorm(.975) * se), upper = exp(eta + qnorm(.975) * se),
               log_estimate = if (valid) eta else NA_real_, se = se,
               common_P10_P90 = supported, fit_valid = valid)
  }
  bind_rows(lapply(anchors, function(a) make(paste0("OR at ", a, " m"),
                    c(q, q * (a - a_center) / 1000))),
            make("ROR per 1000 m", c(q * 0, q)),
            make("ROR 4000 m vs 2150.4 m", c(q * 0, q * diff(anchors[c(1, 3)]) / 1000)))
}
bb_contrast <- function(z, x, scale, name) {
  cr <- contrast[[scale]]
  con <- contrast_rows(fixef(z)$cond, vcov(z)$cond, contrast_vector(bases[[scale]], cr),
                       x$main, x$ints, name, support_flag(support(x$d, scale), cr), bb_ok(z))
  mutate(con, scale = scale, numerator_degC = cr[1], reference_degC = cr[2])
}
re <- c("(1 | city)", "(1 | county_nested)")
warm <- function(z, d, fixed) {
  cf <- fixef(z)$cond
  cols <- colnames(model.matrix(reformulate(fixed), data = d))
  beta <- cf[cols]
  beta[is.na(beta)] <- 0
  pars <- z$fit$parfull
  list(beta = unname(beta), theta = unname(pars[names(pars) == "theta"]),
       betadisp = unname(pars[names(pars) == "betadisp"]))
}
if (mode == "audit") {
  z <- b$fit_spline_alt
  old_contrasts <- b$signed_contrasts_confirm |>
    filter(contrast == "-2 C versus +2 C") |>
    arrange(altitude)
  reproduced <- contrast_rows(fixef(z)$cond, vcov(z)$cond,
                              contrast_vector(cb_anom, contrast$anomaly),
                              b$spline_names, b$spline_int_names, "old_anomaly",
                              TRUE, bb_ok(z)) |>
    filter(grepl("^OR at", estimand))
  err <- max(abs(old_contrasts$estimate - reproduced$estimate))
  stopifnot(nrow(old_contrasts) == 3L, nrow(reproduced) == 3L, err < 1e-8)
  write_table(data.frame(check = "Reproduce archived signed anomaly contrasts",
                         all_three_match = TRUE, max_absolute_difference = err),
              "contrast_reproduction_qa.csv")
}
if (mode == "core") {
  writeLines(capture.output(sessionInfo()), file.path(out, "session_info.txt"))
  write_table(data.frame(panel = c("old_anomaly", "matched_both"),
                         county_weeks = c(nrow(old), nrow(matched)),
                         tests = c(sum(old$tests), sum(matched$tests)),
                         positives = c(sum(old$positive), sum(matched$positive)),
                         counties = c(n_distinct(old$county), n_distinct(matched$county)),
                         prefectures = c(n_distinct(old$city), n_distinct(matched$city))),
              "sample_flow.csv")
  write_table(bind_rows(lapply(names(bases), function(s) support(matched, s))),
              "common_support.csv")
  for (s in names(bases)) {
    x <- attach_cb(matched, bases[[s]])
    t <- c(x$main, "altitude_1000_c", controls, re)
    z0 <- bb_fit(x$d, t, paste(s, "reduced"))
    z1 <- bb_fit(x$d, c(t, x$ints), paste(s, "interaction"))
    write_table(bind_rows(bb_diag(z0, paste0(s, "_reduced")),
                          bb_diag(z1, paste0(s, "_interaction"))),
                paste0("core_", s, "_diagnostics.csv"))
    write_table(lr(z0, z1, paste0(s, " altitude interaction")),
                paste0("core_", s, "_interaction.csv"))
    write_table(bb_contrast(z1, x, s, paste0(s, "_interaction")),
                paste0("core_", s, "_contrasts.csv"))
  }
}
if (mode == "time") {
  forward <- g |>
    group_by(county) |>
    mutate(lead5 = lead(anomaly, 5)) |>
    ungroup()
  future_basis <- make_basis(forward$lead5)
  f <- matched[complete.cases(future_basis[matched$exposure_row_id, , drop = FALSE]), , drop = FALSE]
  x <- attach_cb(f, cb_anom)
  y <- attach_cb(x$d, future_basis, "future")
  for (version in c("main", "year_FE")) {
    c <- if (version == "main") controls else time_controls
    terms <- c(x$main, "altitude_1000_c", c, re)
    t_int <- c(terms, x$ints)
    a <- bb_fit(y$d, terms, paste(version, "reduced on future-available sample"))
    d <- bb_fit(y$d, t_int, paste(version, "observed interaction"))
    m <- bb_fit(y$d, c(t_int, y$main), paste(version, "future main"))
    j <- bb_fit(y$d, c(t_int, y$main, y$ints), paste(version, "future interaction"))
    write_table(bind_rows(lr(a, d, "observed anomaly altitude interaction"),
                          lr(d, m, "incremental future anomaly main effect"),
                          lr(m, j, "incremental future anomaly altitude interaction")),
                paste0("time_", version, "_tests.csv"))
    labs <- c("observed_reduced", "observed_full", "future_main", "future_full")
    write_table(bind_rows(Map(bb_diag, list(a, d, m, j), labs)),
                paste0("time_", version, "_diagnostics.csv"))
    write_table(bb_contrast(d, x, "anomaly", version),
                paste0("time_", version, "_contrasts.csv"))
  }
}
if (mode %in% c("gee", "gee_ar1")) {
  # Same rows and anomaly specification as the old two-way GEE.
  # Working independence is an alternative diagnostic to AR(1).
  type <- if (mode == "gee") "independence" else "ar1"
  x <- attach_cb(old, cb_anom)
  x$d <- x$d |>
    arrange(county, week_index) |>
    mutate(county = factor(county), week_id = factor(week_id), positivity = positive / tests)
  for (which in c("full", "reduced")) {
    terms <- c(x$main, if (which == "full") x$ints, clim, "county", "week_id")
    xgee <- x$d
    say("Fitting", type, which, "county and week fixed effects")
    z <- geeglm(m_formula(terms, gee = TRUE), family = binomial(link = "logit"),
                data = xgee, weights = tests, id = county, waves = week_index,
                corstr = type, std.err = "san.se",
                control = geese.control(maxit = if (type == "ar1") 75L else 50L))
    co <- coef(z)
    V <- z$geese$vbeta
    dimnames(V) <- list(names(co), names(co))
    err <- z$geese$error
    ok <- isTRUE(err == 0) && all(is.finite(co))
    alpha <- if(length(z$geese$alpha)) z$geese$alpha[1] else NA_real_
    diag <- data.frame(corstr = type, model = which, error = err, valid = ok,
                       alpha = alpha, n = nobs(z), clusters = n_distinct(xgee$county))
    if (which == "full") {
      C <- V[x$ints, x$ints, drop = FALSE]
      good <- ok && all(is.finite(C)) && min(eigen(C, symmetric = TRUE, only.values = TRUE)$values) > 0
      stat <- if (good) drop(crossprod(co[x$ints], solve(C, co[x$ints]))) else NA_real_
      diag$wald <- stat
      diag$wald_df <- length(x$ints)
      diag$p <- pchisq(stat, length(x$ints), lower.tail = FALSE)
      write_table(contrast_rows(co, V, contrast_vector(cb_anom, contrast$anomaly),
                               x$main, x$ints, paste0("two_way_GEE_", type),
                               support_flag(support(x$d, "anomaly"), contrast$anomaly), good),
                  paste0("gee_", type, "_contrasts.csv"))
    }
    write_table(diag, paste0("gee_", type, "_", which, ".csv"))
  }
}
if (mode %in% c("fe_logit", "fe_anchor")) {
  # Working-independence estimating equations are those of weighted binomial
  # logit. Constant-outcome FE strata imply infinite intercepts, so remove
  # them iteratively, record the restriction and fit both models on it.
  d <- old
  repeat {
    before <- nrow(d)
    for (key in c("week_id", "county")) {
      s <- d |>
        group_by(.data[[key]]) |>
        summarise(Y = sum(positive), N = sum(tests), .groups = "drop")
      d <- d[d[[key]] %in% s[[key]][s$Y > 0 & s$Y < s$N], , drop = FALSE]
    }
    if (nrow(d) == before) break
  }
  x <- attach_cb(d, cb_anom)
  d <- x$d |> mutate(county = factor(county), week_id = factor(week_id))
  if (mode == "fe_anchor") {
    # Diagnostic added after finding the all-zero weeks: same informative
    # subset as the FE alternative, but retain the original hierarchical model.
    x$d <- d
    fixed <- c(x$main, x$ints, "altitude_1000_c", controls)
    label <- "hierarchical_on_FE_informative_subset"
    zz <- b$fit_spline_alt
    st <- warm(zz, d, fixed)
    source_coef <- fixef(zz)$cond
    st$beta[match(c(x$main, x$ints), colnames(model.matrix(reformulate(fixed), d)))] <-
      source_coef[c(b$spline_names, b$spline_int_names)]
    z <- bb_fit(d, c(fixed, re), label, st)
    write_table(bb_diag(z, label), "fe_anchor_diagnostics.csv")
    write_table(bb_contrast(z, x, "anomaly", label), "fe_anchor_contrasts.csv")
  } else {
  diagnostics <- list()
  for (which in c("reduced", "full")) {
    lab <- paste0("county_week_FE_logit_", which)
    say("Fitting", lab)
    terms <- c(x$main, if (which == "full") x$ints, clim, "county", "week_id")
    z <- glm(m_formula(terms), data = d, family = binomial(link = "logit"),
             control = glm.control(maxit = 60L, epsilon = 1e-9), x = TRUE)
    co <- coef(z)
    ok <- isTRUE(z$converged) && z$rank == length(co) && all(is.finite(co)) &&
      !isTRUE(z$boundary)
    row <- data.frame(model = lab, valid = ok, n = nobs(z), tests = sum(d$tests),
                      drops = nrow(old) - nrow(d), counties = n_distinct(d$county),
                      weeks = n_distinct(d$week_id), iterations = z$iter, rank = z$rank,
                      parameters = length(co), boundary = z$boundary)
    if (which == "full" && ok) {
      M <- z$x
      inv <- chol2inv(chol(crossprod(M, M * z$weights)))
      # County-cluster CR1 sandwich with grouped-binomial scores.
      score <- rowsum(M * (d$positive - d$tests * fitted(z)), d$county)
      K <- nrow(score); n <- nrow(M); k <- ncol(M)
      V <- K/(K-1) * (n-1)/(n-k) * crossprod(score %*% inv)
      dimnames(V) <- list(names(co), names(co))
      C <- V[x$ints, x$ints, drop = FALSE]
      good <- all(is.finite(C)) && min(eigen(C, symmetric = TRUE, only.values = TRUE)$values) > 0
      stat <- if (good) drop(crossprod(co[x$ints], solve(C, co[x$ints]))) else NA_real_
      row$wald <- stat
      row$wald_df <- length(x$ints)
      row$p <- pchisq(stat, length(x$ints), lower.tail = FALSE)
      write_table(contrast_rows(co, V, contrast_vector(cb_anom, contrast$anomaly),
                                x$main, x$ints, lab,
                                support_flag(support(d, "anomaly"), contrast$anomaly), good),
                  "fe_logit_contrasts.csv")
    }
    diagnostics[[which]] <- row
  }
  write_table(bind_rows(diagnostics), "fe_logit_diagnostics.csv")
  }
}
if (mode == "time_wald") {
  # Economy run: one year-FE fit plus the verified archived base specification.
  # Tests below are like-for-like Wald tests in the two full models, not LRTs.
  future <- g |> group_by(county) |> mutate(lead5 = lead(anomaly, 5)) |> ungroup()
  fb <- make_basis(future$lead5)
  f <- matched[complete.cases(fb[matched$exposure_row_id, , drop = FALSE]), , drop = FALSE]
  x <- attach_cb(f, cb_anom)
  y <- attach_cb(x$d, fb, "future")
  current_main <- b$spline_names
  current_int <- b$spline_int_names
  future_main <- paste0("r5_future_cond_ns_", seq_len(ncol(fb)))
  future_int <- paste0("r5_future_cond_alt_", seq_len(ncol(fb)))
  terms_x <- c(current_main, current_int, future_main, future_int)
  aliases <- c(x$main, x$ints, y$main, y$ints)
  d <- y$d
  d[terms_x] <- d[aliases]
  archival <- readRDS(file.path(p, future_rel))
  archive_frame <- model.frame(archival)
  stopifnot(nrow(archive_frame) == nrow(d),
            isTRUE(all.equal(unname(model.response(archive_frame)),
                            unname(cbind(d$positive, d$tests - d$positive)))),
            all(vapply(c(terms_x, "altitude_1000_c", controls), function(k)
              isTRUE(all.equal(archive_frame[[k]], d[[k]], tolerance = 1e-9)),
              logical(1))))
  fixed <- c(terms_x, "altitude_1000_c", time_controls)
  new <- bb_fit(d, c(fixed, re), "year FE with observed and future anomaly terms",
                warm(archival, d, fixed))
  wald <- function(z, terms, lab, test) {
    co <- fixef(z)$cond[terms]
    V <- vcov(z)$cond[terms, terms, drop = FALSE]
    ok <- bb_ok(z) && all(is.finite(V)) &&
      min(eigen(V, symmetric = TRUE, only.values = TRUE)$values) > 0
    stat <- if (ok) drop(crossprod(co, solve(V, co))) else NA_real_
    data.frame(model = lab, test = test, n = nobs(z), wald = stat,
               df = length(co), p = pchisq(stat, length(co), lower.tail = FALSE),
               interpretable = ok)
  }
  tab <- bind_rows(lapply(c("main", "year_FE"), function(lab) {
    z <- if (lab == "main") archival else new
    bind_rows(wald(z, current_int, lab, "observed anomaly altitude interaction"),
              wald(z, future_int, lab, "future anomaly altitude interaction"))
  }))
  write_table(tab, "time_wald_tests.csv")
  write_table(bind_rows(bb_diag(archival, "archival_main"), bb_diag(new, "year_FE")),
              "time_wald_diagnostics.csv")
}
if (mode == "lopo") {
  # Influence analysis, not prediction: evaluate the preselected fixed
  # temperature-anomaly contrast in the remaining training counties only.
  # Keep the full-sample basis/knots, altitudes, reference and calendar design.
  # Existing prediction-fold fits are reused only after verification against
  # every response and design term of the expected leave-one-prefecture panel.
  fold_out <- file.path(out, "leave_one_prefecture")
  dir.create(fold_out, showWarnings = FALSE)
  stopifnot(identical(matched$exposure_row_id, old$exposure_row_id))
  z_full <- b$fit_spline_alt
  expected_rhs <- c(b$spline_names, b$spline_int_names, "altitude_1000_c",
                    controls, re)
  expected_terms <- attr(terms(reformulas::nobars(m_formula(expected_rhs))), "term.labels")
  pref <- sort(unique(as.character(matched$city)))
  stopifnot(length(pref) == 8L)
  fold_root <- file.path(p, "result5_robustness_20260901")
  files <- c(NA_character_, file.path(fold_root,
                                     sprintf("lopo_city_%02d_alt.rds", seq_along(pref))))

  printable_name <- function(s) {
    if (is.na(s)) return("Full sample")
    # Archived Windows inputs store some labels as literal <U+XXXX> sequences.
    if (!grepl("^ *(<U\\+[0-9A-Fa-f]+>)+ *$", s)) return(enc2utf8(s))
    units <- strsplit(gsub("^<U\\+|>$", "", trimws(s)), "><U+", fixed = TRUE)[[1]]
    intToUtf8(strtoi(units, 16L))
  }
  same_column <- function(a, b) {
    if (is.factor(a) || is.factor(b)) {
      return(identical(as.character(a), as.character(b)))
    }
    isTRUE(all.equal(a, b, tolerance = 1e-10, check.attributes = FALSE))
  }
  cr <- contrast$anomaly
  q <- contrast_vector(cb_anom, cr)
  ss <- list(); ee <- list(); dd <- list()
  for (i in seq_along(files)) {
    exclude <- if (i == 1L) NA_character_ else pref[i - 1L]
    d <- if (is.na(exclude)) matched else matched[as.character(matched$city) != exclude, ]
    z <- if (i == 1L) z_full else readRDS(files[i])
    mf <- model.frame(z)
    terms_z <- attr(terms(reformulas::nobars(formula(z))), "term.labels")
    lhs <- cbind(d$positive, d$tests - d$positive)
    fam <- family(z)
    chk <- c(same_rows = nrow(d) == nrow(mf),
             same_response = same_column(model.response(mf), lhs),
             same_formula = setequal(terms_z, expected_terms) &&
               identical(deparse(formula(z)), deparse(formula(z_full))),
             same_design = all(vapply(names(mf)[-1], function(k)
               same_column(mf[[k]], d[[k]]), logical(1))),
             family_and_link = identical(fam$family, "betabinomial") &&
               identical(fam$link, "logit"),
             no_weights_offset_or_priors = is.null(model.weights(mf)) &&
               is.null(model.offset(mf)) && !length(z$modelInfo$priors),
             correct_prefecture = setequal(as.character(mf$city),
                                            setdiff(pref, exclude)))
    if (!all(chk)) stop("Archive verification failed for fold ", i - 1L, ": ",
                        paste(names(chk)[!chk], collapse = ", "))
    nice <- printable_name(exclude)
    frame <- support(d, "anomaly")
    frame$nearby_counties <- vapply(frame$altitude_m, function(a)
      n_distinct(d$county[abs(d$altitude - a) <= 250]), integer(1))
    supported <- all(is.finite(c(frame$p10, frame$p90))) && support_flag(frame, cr)
    ss[[i]] <- mutate(frame, fold = i - 1L, omitted_prefecture = nice,
                      lower_common = max(p10), upper_common = min(p90),
                      supports_fixed_contrast = supported)
    ee[[i]] <- mutate(
      contrast_rows(fixef(z)$cond, vcov(z)$cond, q, b$spline_names, b$spline_int_names,
                    paste0("fold_", i - 1L), supported, bb_ok(z)),
      fold = i - 1L, omitted_prefecture = nice, county_weeks = nrow(d),
      tests = sum(d$tests), counties = n_distinct(d$county),
      retained_prefectures = n_distinct(d$city)
    )
    dd[[i]] <- mutate(bb_diag(z, paste0("fold_", i - 1L)),
                      fold = i - 1L, omitted_prefecture = nice,
                      archived_model = if (i == 1L) "bundle/fit_spline_alt" else basename(files[i]),
                      exact_response_design_formula_check = all(chk),
                      supports_fixed_contrast = supported)
  }
  eff <- bind_rows(ee)
  full <- eff[eff$fold == 0L & eff$estimand == "ROR per 1000 m", ]
  check_core <- read.csv(file.path(out, "core_anomaly_contrasts.csv"))
  check_core <- check_core[check_core$estimand == "ROR per 1000 m", ]
  stopifnot(nrow(full) == 1L, nrow(check_core) == 1L,
            abs(full$estimate - check_core$estimate) < 1e-5)
  key <- eff |>
    filter(estimand == "ROR per 1000 m") |>
    mutate(delta_log_ROR_vs_full = log_estimate - full$log_estimate,
           direction_vs_full = ifelse(sign(log_estimate) == sign(full$log_estimate),
                                      "same", "different"))
  write_fold <- function(x, f) {
    # UTF-8 with BOM keeps decoded prefecture labels legible in Windows Excel.
    buf <- readr::format_csv(x, quote = "needed", na = "NA")
    writeBin(c(as.raw(c(239, 187, 191)), charToRaw(enc2utf8(buf))), file.path(fold_out, f))
  }
  write_fold(key, "lopo_fixed_contrast_ror.csv")
  write_fold(eff, "lopo_fixed_contrast_all_estimates.csv")
  write_fold(bind_rows(ss), "lopo_temperature_support.csv")
  write_fold(bind_rows(dd), "lopo_model_qa.csv")
  say("Compared", length(pref), "verified archived folds with the full matched model")
}
say("Completed:", mode)
