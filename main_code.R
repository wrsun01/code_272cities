################################################################################
# Heatwave-air pollution interaction and attributable mortality
# in 272 Chinese cities
#
# Two-stage time-series analysis:
#   Stage 1  city-specific quasi-Poisson generalized additive models (mgcv)
#   Stage 2  random-effects (multivariate) meta-analysis (mixmeta)
#
# Analyses
#   A. Pollutant-mortality associations stratified by heatwave days
#      (8 heatwave definitions), pooled with a z-test of the difference
#   B. Additive interaction (RERI, SI) between heatwaves and air pollution
#      (2x2 design), with 95% CIs from a joint multivariate meta-analysis
#      (within-city covariance) and Monte Carlo sampling
#   C. Attributable deaths above counterfactual concentrations, with and
#      without heatwave effect modification (Monte Carlo 95% CIs)
#
################################################################################

library(data.table)
library(tsModel)   # Lag()
library(mgcv)      # gam()
library(splines)   # ns()
library(mixmeta)   # meta-analysis
library(MASS)      # mvrnorm()

## ------------------------------------------------------------------ config ----
path_data <- "raw_data/272city_0216.Rdata"
path_out  <- "output"

pollutants <- list(
  pm25 = list(col = "l02pm25", cuts = c(50)),       # effect-modification
  o3   = list(col = "l02o3",   cuts = 100)          # thresholds (ug/m3)
)
outcomes <- c("total", "cvd", "res")

hw_days   <- c(2, 3)                       # consecutive hot days required
hw_quants <- c(0.90, 0.925, 0.95, 0.975)  # city-specific temperature percentiles
hw_main   <- list(days = 2, q = 0.925)    # main heatwave definition (analysis C)


## ------------------------------------------------------------------- data ----
load(path_data)     # creates `list1` (272 city data.tables) and `data.city`
city_list <- list1
rm(list1, data.city)

## -------------------------------------------------------------- heatwaves ----
# A heatwave episode: `duration` consecutive days with temperature at or above
# the city-specific `q` percentile; the indicator covers the whole episode.
def_heatwave <- function(temp, duration, q) {
  hot <- as.numeric(temp >= quantile(temp, q, na.rm = TRUE))
  run <- rowSums(Lag(hot, 0:(duration - 1)))
  run[run < duration] <- 0
  hw  <- rowSums(Lag(run, 0:(1 - duration)))
  hw[hw > 0] <- 1
  hw[is.na(hw)] <- 0
  hw
}

hw_defs <- expand.grid(days = hw_days, q = hw_quants)
hw_defs$name  <- sprintf("hw_%dd_p%d", hw_defs$days, round(hw_defs$q * 1000))
hw_defs$label <- sprintf("p%s", sprintf("%g", hw_defs$q * 100))
hw_main_name  <- sprintf("hw_%dd_p%d", hw_main$days, round(hw_main$q * 1000))

city_list <- lapply(city_list, function(dt) {
  for (i in seq_len(nrow(hw_defs)))
    dt[, (hw_defs$name[i]) := def_heatwave(temp, hw_defs$days[i], hw_defs$q[i])]
  dt
})

## --------------------------------------------------------- model formulas ----
# Confounders shared by all city models: 3-df spline of relative humidity,
# day of week, and a smooth long-term trend (7 df per year).
adjust <- function(term)
  paste(term, "+ ns(l02rh, 3) + as.factor(dow)",
        "+ ns(date, df = round(7 * length(date) / 365.25))")

fml_strata <- function(outcome, poll_col)
  as.formula(paste(outcome, "~", adjust(poll_col)))
fml_2x2 <- function(outcome)
  as.formula(paste(outcome, "~", adjust("cat")))

## ---------------------------------------------------- stage 1: city GAMs ----
converged <- function(m) !is.null(m) && is.finite(m$gcv.ubre)

# Pollutant effect estimated separately on heatwave / non-heatwave days
city_strata <- function(dt, fml, hw_col) {
  m_hw <- tryCatch(gam(fml, data = dt[get(hw_col) == 1], family = quasipoisson,
                       na.action = na.exclude), error = function(e) NULL)
  m_nh <- tryCatch(gam(fml, data = dt[get(hw_col) == 0], family = quasipoisson,
                       na.action = na.exclude), error = function(e) NULL)
  out <- data.table(code_city = dt$code_city[1],
                    b_hw = NA_real_, se_hw = NA_real_,
                    b_nh = NA_real_, se_nh = NA_real_)
  if (converged(m_hw)) {
    s <- summary(m_hw)
    out[, c("b_hw", "se_hw") := .(s$p.coeff[2], s$se[2])]
  }
  if (converged(m_nh)) {
    s <- summary(m_nh)
    out[, c("b_nh", "se_nh") := .(s$p.coeff[2], s$se[2])]
  }
  out
}

# 2x2 design for the additive interaction:
# cat_poll = 1/2 (pollution below / above the threshold),
# cat_hw   = 1/2 (non-heatwave / heatwave), reference category "11"
city_2x2 <- function(dt, fml, poll_col, cut_point, hw_col) {
  dt <- copy(dt)
  dt[, cat_poll := as.numeric(cut(get(poll_col), c(0, cut_point, 999)))]
  dt[, cat_hw := get(hw_col) + 1]
  dt[, cat := ifelse(is.na(cat_poll) | is.na(cat_hw), NA_character_,
                     paste0(cat_poll, cat_hw))]
  m <- tryCatch(gam(fml, data = dt, family = quasipoisson, na.action = na.exclude),
                error = function(e) NULL)
  out <- data.table(code_city = dt$code_city[1],
                    b12 = NA_real_, se12 = NA_real_,
                    b21 = NA_real_, se21 = NA_real_,
                    b22 = NA_real_, se22 = NA_real_,
                    cov12_21 = NA_real_, cov12_22 = NA_real_, cov21_22 = NA_real_)
  if (!converged(m)) return(out)
  s <- summary(m)
  out[, c("b12", "se12", "b21", "se21") :=
        .(s$p.coeff["cat12"], s$se["cat12"], s$p.coeff["cat21"], s$se["cat21"])]
  if ("cat22" %in% names(s$p.coeff)) {
    out[, c("b22", "se22") := .(s$p.coeff["cat22"], s$se["cat22"])]
    V <- vcov(m, freq = FALSE)[c("cat12", "cat21", "cat22"),
                               c("cat12", "cat21", "cat22")]
    out[, c("cov12_21", "cov12_22", "cov21_22") := .(V[1, 2], V[1, 3], V[2, 3])]
  }
  out
}

## ---------------------------------------------------- stage 2: pooling ----
meta_one <- function(b, v, city) {
  keep <- is.finite(b) & is.finite(v)
  m <- mixmeta(b[keep], v[keep], random = ~1 | code_city,
               data = data.frame(code_city = city[keep]),
               control = list(showiter = FALSE))
  list(est = as.numeric(m$coefficients), se = as.numeric(sqrt(m$vcov)), n = sum(keep))
}

fmt_pct <- function(b, se) {          # % change per 10 ug/m3, 95% CI
  pct <- (exp(b * 10) - 1) * 100
  lo  <- (exp((b - 1.96 * se) * 10) - 1) * 100
  hi  <- (exp((b + 1.96 * se) * 10) - 1) * 100
  sprintf("%.2f (%.2f, %.2f)", pct, lo, hi)
}

fmt_rr <- function(b, se) {           # % excess risk, 95% CI
  pct <- (exp(b) - 1) * 100
  lo  <- (exp(b - 1.96 * se) - 1) * 100
  hi  <- (exp(b + 1.96 * se) - 1) * 100
  sprintf("%.2f (%.2f, %.2f)", pct, lo, hi)
}

# Joint multivariate meta-analysis of the three 2x2 coefficients (accounting
# for the within-city covariance), then Monte Carlo draws for RERI/SI.
pool_reri <- function(cr) {
  m12 <- meta_one(cr$b12, cr$se12^2, cr$code_city)
  m21 <- meta_one(cr$b21, cr$se21^2, cr$code_city)
  m22 <- meta_one(cr$b22, cr$se22^2, cr$code_city)
  out <- list(rr12 = fmt_rr(m12$est, m12$se), rr21 = fmt_rr(m21$est, m21$se),
              rr22 = fmt_rr(m22$est, m22$se),
              reri = exp(m22$est) - exp(m21$est) - exp(m12$est) + 1,
              si   = (exp(m22$est) - 1) / ((exp(m21$est) - 1) + (exp(m12$est) - 1)),
              reri_ci = NA_character_, si_ci = NA_character_, n_city = 0L)
  keep <- complete.cases(cr[, .(b12, b21, b22, cov12_21, cov12_22, cov21_22)])
  if (sum(keep) > 5) {
    y <- as.matrix(cr[keep, .(b12, b21, b22)])
    S <- lapply(which(keep), function(k) {
      r <- cr[k, .(se12, se21, se22, cov12_21, cov12_22, cov21_22)]
      matrix(c(r$se12^2, r$cov12_21, r$cov12_22,
               r$cov12_21, r$se21^2, r$cov21_22,
               r$cov12_22, r$cov21_22, r$se22^2), 3, 3, byrow = TRUE)
    })
    mJ <- mixmeta(y, S, random = ~1 | code_city,
                  data = data.frame(code_city = cr[keep, code_city]),
                  control = list(showiter = FALSE))
    set.seed(seed_reri)
    d <- mvrnorm(n_sim, as.numeric(coef(mJ)), vcov(mJ))
    d_reri <- exp(d[, 3]) - exp(d[, 2]) - exp(d[, 1]) + 1
    d_si   <- (exp(d[, 3]) - 1) / ((exp(d[, 2]) - 1) + (exp(d[, 1]) - 1))
    out$reri <- exp(coef(mJ)[3]) - exp(coef(mJ)[2]) - exp(coef(mJ)[1]) + 1
    out$si   <- (exp(coef(mJ)[3]) - 1) / ((exp(coef(mJ)[2]) - 1) + (exp(coef(mJ)[1]) - 1))
    out$reri_ci <- sprintf("%.2f (%.2f, %.2f)", quantile(d_reri, .5) * 100,
                           quantile(d_reri, .025) * 100, quantile(d_reri, .975) * 100)
    out$si_ci <- sprintf("%.3f (%.3f, %.3f)", quantile(d_si, .5),
                         quantile(d_si, .025), quantile(d_si, .975))
    out$n_city <- nrow(y)
  }
  out
}

## ------------------------------------------- analysis C: attributable deaths ----
attributable_deaths <- function(city_list, par, poll_col, hw_col) {
  unit <- 10
  af_sum <- function(t, x, rr) sum(t * (rr^x - 1) / rr^x)
  prep <- lapply(city_list, function(dt) {
    ok <- !is.na(dt[[poll_col]]) & !is.na(dt$total) & !is.na(dt[[hw_col]])
    x  <- pmax(dt[[poll_col]][ok] - par$counterfactual, 0) / unit
    hw <- dt[[hw_col]][ok] == 1
    list(t_hw = dt$total[ok][hw], x_hw = x[hw],
         t_nh = dt$total[ok][!hw], x_nh = x[!hw])
  })
  one <- function(r0, rh, rn) {
    x <- c(hw_nointer   = sum(vapply(prep, function(p) af_sum(p$t_hw, p$x_hw, r0), 0)),
           hw_inter     = sum(vapply(prep, function(p) af_sum(p$t_hw, p$x_hw, rh), 0)),
           nohw_nointer = sum(vapply(prep, function(p) af_sum(p$t_nh, p$x_nh, r0), 0)),
           nohw_inter   = sum(vapply(prep, function(p) af_sum(p$t_nh, p$x_nh, rn), 0)))
    c(x, total_nointer = x["hw_nointer"] + x["nohw_nointer"],
        total_inter   = x["hw_inter"] + x["nohw_inter"])
  }
  point <- one(exp(par$beta0), exp(par$beta_hw), exp(par$beta_nh))
  set.seed(seed_attrib)
  sim <- replicate(n_sim, one(exp(rnorm(1, par$beta0, par$se0)),
                              exp(rnorm(1, par$beta_hw, par$se_hw)),
                              exp(rnorm(1, par$beta_nh, par$se_nh))))
  p_two <- function(i, j) 2 * min(mean(sim[i, ] < sim[j, ]), mean(sim[i, ] > sim[j, ]))
  list(
    summary = data.table(metric = names(point), point = as.numeric(point),
                         lo = apply(sim, 1, quantile, 0.025),
                         hi = apply(sim, 1, quantile, 0.975)),
    p_inter_vs_nointer = c(hw    = p_two("hw_inter", "hw_nointer"),
                           nohw  = p_two("nohw_inter", "nohw_nointer"),
                           total = p_two("total_inter", "total_nointer"))
  )
}

## ==================================================================== run ----
dir.create(path_out, showWarnings = FALSE, recursive = TRUE)

## ---- A. stratified pollutant effects by heatwave status ----
strata_res <- rbindlist(lapply(names(pollutants), function(pn) {
  p <- pollutants[[pn]]
  rbindlist(lapply(outcomes, function(oc) {
    fml <- fml_strata(oc, p$col)
    rbindlist(lapply(seq_len(nrow(hw_defs)), function(i) {
      cr <- rbindlist(lapply(city_list, city_strata, fml = fml, hw_col = hw_defs$name[i]))
      # exclude implausible city estimates
      cr[abs(b_hw) > 0.1 | se_hw > 0.1, c("b_hw", "se_hw") := .(NA_real_, NA_real_)]
      cr[abs(b_nh) > 0.1 | se_nh > 0.1, c("b_nh", "se_nh") := .(NA_real_, NA_real_)]
      m_hw <- meta_one(cr$b_hw, cr$se_hw^2, cr$code_city)
      m_nh <- meta_one(cr$b_nh, cr$se_nh^2, cr$code_city)
      z <- (m_nh$est - m_hw$est) / sqrt(m_hw$se^2 + m_nh$se^2)
      data.table(pollutant = pn, outcome = oc,
                 hw_days = hw_defs$days[i], hw_p = hw_defs$label[i],
                 n_hw = m_hw$n, n_nh = m_nh$n,
                 pct_hw = fmt_pct(m_hw$est, m_hw$se),
                 pct_nh = fmt_pct(m_nh$est, m_nh$se),
                 p_diff = 2 * pnorm(-abs(z)))
    }))
  }))
}))
fwrite(strata_res, file.path(path_out, "strata_effects.csv"))

## ---- B. RERI / SI of the heatwave-pollution interaction ----
reri_res <- rbindlist(lapply(names(pollutants), function(pn) {
  p <- pollutants[[pn]]
  rbindlist(lapply(p$cuts, function(cp) {
    rbindlist(lapply(outcomes, function(oc) {
      fml <- fml_2x2(oc)
      rbindlist(lapply(seq_len(nrow(hw_defs)), function(i) {
        cr <- rbindlist(lapply(city_list, city_2x2, fml = fml, poll_col = p$col,
                               cut_point = cp, hw_col = hw_defs$name[i]))
        # exclude implausible city estimates
        cr[abs(b12) > 10 | se12 > 10,
           c("b12", "se12", "cov12_21", "cov12_22") := .(NA_real_, NA_real_, NA_real_, NA_real_)]
        cr[abs(b21) > 10 | se21 > 10,
           c("b21", "se21", "cov12_21", "cov21_22") := .(NA_real_, NA_real_, NA_real_, NA_real_)]
        cr[abs(b22) > 10 | se22 > 10,
           c("b22", "se22", "cov12_22", "cov21_22") := .(NA_real_, NA_real_, NA_real_, NA_real_)]
        r <- pool_reri(cr)
        data.table(pollutant = pn, outcome = oc, cut = cp,
                   hw_days = hw_defs$days[i], hw_p = hw_defs$label[i],
                   rr12 = r$rr12, rr21 = r$rr21, rr22 = r$rr22,
                   reri = r$reri, si = r$si,
                   reri_ci = r$reri_ci, si_ci = r$si_ci, n_city = r$n_city)
      }))
    }))
  }))
}))
fwrite(reri_res, file.path(path_out, "reri_si.csv"))

## ---- C. attributable deaths (with / without effect modification) ----
attrib_res <- list(); attrib_p <- list()
for (pn in names(attrib)) {
  r <- attributable_deaths(city_list, attrib[[pn]], pollutants[[pn]]$col, hw_main_name)
  attrib_res[[pn]] <- cbind(data.table(pollutant = pn), r$summary)
  attrib_p[[pn]] <- data.table(pollutant = pn,
                               comparison = names(r$p_inter_vs_nointer),
                               p = r$p_inter_vs_nointer)
}
fwrite(rbindlist(attrib_res), file.path(path_out, "attributable_deaths.csv"))
fwrite(rbindlist(attrib_p),   file.path(path_out, "attributable_deaths_p.csv"))
