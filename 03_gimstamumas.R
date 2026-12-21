# Gimstamumo modeliavimas: TFR ir amžiaus profilio prognozės 2025–2075 m.

years_hist <- 1970:2024
ages_fert <- 15:49
future_years <- 2025:2075
K <- 3L
eps <- 1e-8

# ---- Eurostat TFR ir ASFR duomenys ----
# TFR ir ASFR gaunami iš skirtingų Eurostat duomenų rinkinių.
# Trūkstamos ASFR reikšmės neinterpoliuojamos: modeliams naudojama tik
# nepertraukiama visų 15–49 metų amžių duomenų seka nuo 1995 m.
# Tyrime naudota oficialaus TFR seka saugoma kaip įvesties duomenys.
tfr_data <- readr::read_csv(file.path(eurostat_dir, "TFR.csv"), show_col_types = FALSE) %>%
  transmute(Year = as.integer(Year), TFR = as.numeric(TFR)) %>%
  arrange(Year)
if (anyDuplicated(tfr_data$Year)) stop("Pasikartojantys oficialaus TFR metai")
missing_tfr <- setdiff(1995:2024, tfr_data$Year[is.finite(tfr_data$TFR)])
if (length(missing_tfr)) {
  cat("Metai be oficialaus TFR:", paste(missing_tfr, collapse = ", "), "\n")
  stop("Oficiali demo_find TFR seka neapima visu 1995-2024 m. ",
       "Negalima papildyti reiksmemis; patikrink Eurostat duomenis.")
}
if (any(tfr_data$TFR <= 0)) stop("Negaliojantis oficialus TFR")
tfr_data <- tfr_data %>% filter(is.finite(TFR))
TFR_hist <- setNames(tfr_data$TFR, as.character(tfr_data$Year))
# Naudojama išsaugota ASFR duomenų kopija.
# Jeigu failo nėra, duomenys atsisiunčiami iš Eurostat.
asfr_file <- file.path(eurostat_dir, "ASFR.csv")
if (file.exists(asfr_file)) {
  fert <- readr::read_csv(asfr_file, show_col_types = FALSE) %>%
    transmute(Year = as.integer(Year), Age = as.integer(Age), ASFR = as.numeric(ASFR)) %>%
    arrange(Year, Age)
} else {
  message("Eurostat: atsisiunčiami ASFR duomenys (demo_frate).")
  raw_fert <- eurostat::get_eurostat("demo_frate", time_format = "num")
  if (!all(c("geo", "unit", "agedef", "age", "TIME_PERIOD", "values") %in% names(raw_fert)))
    stop("Eurostat demo_frate struktura pasikeite")
  fert <- raw_fert %>%
    filter(geo == "LT", unit == "NR", agedef == "COMPLET",
           TIME_PERIOD %in% years_hist) %>%
    mutate(Age = suppressWarnings(as.integer(str_remove(as.character(age), "^Y")))) %>%
    filter(Age %in% ages_fert) %>%
    transmute(Year = as.integer(TIME_PERIOD), Age, ASFR = as.numeric(values)) %>%
    arrange(Year, Age)
}
if (anyDuplicated(fert[c("Year", "Age")]))
  stop("Eurostat demo_frate grazino dubliuotas metu/amziaus poras")
if (any(!is.finite(fert$ASFR[!is.na(fert$ASFR)])) ||
    any(fert$ASFR[!is.na(fert$ASFR)] < 0))
  stop("Rastos netinkamos ASFR reiksmes")
expected <- tidyr::expand_grid(Year = years_hist, Age = ages_fert)
fert_grid <- expected %>% left_join(fert, by = c("Year", "Age"))
missing_asfr <- fert_grid %>% filter(is.na(ASFR)) %>% select(Year, Age)

complete_years <- fert_grid %>% group_by(Year) %>%
  summarise(Observed_ages = sum(is.finite(ASFR)),
            Complete = Observed_ages == length(ages_fert), .groups = "drop")
missing_by_year <- missing_asfr %>% group_by(Year) %>%
  summarise(Missing_ages = paste(Age, collapse = ";"), .groups = "drop")
export_table(complete_years %>%
  mutate(Missing_count = length(ages_fert) - Observed_ages) %>%
  left_join(missing_by_year, by = "Year"), "ASFR_duomenu_pilnumas.csv")
fdm_start <- 1995L
if (!isTRUE(complete_years$Complete[match(fdm_start, complete_years$Year)]))
  stop("Truksta 1995 m. pilno ASFR profilio; reikia keisti FDM laikotarpi")
fdm_end <- fdm_start
while (fdm_end + 1L <= max(years_hist) &&
       isTRUE(complete_years$Complete[match(fdm_end + 1L, complete_years$Year)])) {
  fdm_end <- fdm_end + 1L
}

if (fdm_end < 2021L)
  stop("Nebera pilnos 1995-2021 m. ASFR sekos; patikrink Eurostat duomenis")
if (fdm_end > 2021L)
  message("Eurostat turi naujesniu pilnu ASFR metu, taciau darbe fiksuotas 2021 m. profilis.")
fdm_end <- 2021L
fdm_years <- fdm_start:fdm_end
cat("FDM naudoti pilni ASFR metai:", fdm_start, "-", fdm_end, "\n")
cat("Trukstamu amziaus/metu poru visoje gardeleje:", nrow(missing_asfr), "\n")
ASFR_hist <- matrix(NA_real_, length(ages_fert), length(fdm_years),
                    dimnames = list(as.character(ages_fert), as.character(fdm_years)))
observed_fdm <- fert_grid %>% filter(Year %in% fdm_years)
ASFR_hist[cbind(match(observed_fdm$Age, ages_fert),
                match(observed_fdm$Year, fdm_years))] <- observed_fdm$ASFR
stopifnot(!anyNA(ASFR_hist), all(ASFR_hist >= 0), all(colSums(ASFR_hist) > 0))
if (!file.exists(asfr_file)) readr::write_csv(fert, asfr_file)
if (sum(missing_asfr$Year %in% 2022:2024) != 13L) {
  warning("ASFR duomenų pilnumas skiriasi nuo magistriniame darbe naudotos kopijos.")
}
# ASFR sumos naudojamos tik PASFR profiliams normalizuoti,
# bet nepakeičia atskirai atsisiųsto oficialaus TFR.
PASFR_hist <- sweep(ASFR_hist, 2, colSums(ASFR_hist), "/")
stopifnot(max(abs(colSums(PASFR_hist) - 1)) < 1e-12)

# ---- Funkcinis duomenų modelis (FDM) ----
# Kiekvienų metų log(PASFR) profilis glodinamas pagal amžių.
# Skaidant centruotą matricą SVD metodu, pirmųjų K komponenčių laiko koeficientai
# prognozuojami automatiškai parenkamais ARIMA modeliais; prognozės normalizuojamos.
# Logaritmavimui naudojama maža teigiama riba, kad nebūtų log(0).
# Įvertina funkcinį normalizuotų gimstamumo profilių modelį taikant glodinimą ir SVD.
# profiles – amžiaus profilių matrica (amžiai eilutėse, metai stulpeliuose).
# ages – amžių vektorius, K – komponenčių skaičius, eps – teigiama logaritmavimo riba.
# Grąžina vidutinį logaritminį profilį, komponentes, jų koeficientus ir paaiškintos variacijos dalis.
fit_fdm <- function(profiles, ages, K = 3L, eps = 1e-8) {
  smoothed <- vapply(seq_len(ncol(profiles)), function(j) {
    fit <- smooth.spline(x = ages, y = log(pmax(profiles[, j], eps)), cv = TRUE)
    as.numeric(predict(fit, x = ages)$y)
  }, numeric(length(ages)))
  mu <- rowMeans(smoothed)
  centered <- sweep(smoothed, 1, mu, "-")
  sv <- svd(centered)
  k <- min(K, ncol(sv$u), ncol(sv$v))
  list(mu = mu, phi = sv$u[, seq_len(k), drop = FALSE],
       scores = sweep(sv$v[, seq_len(k), drop = FALSE], 2, sv$d[seq_len(k)], "*"),
       explained = sv$d^2 / sum(sv$d^2))
}
# Prognozuoja normalizuotus gimstamumo amžiaus profilius.
# model – fit_fdm() rezultatas, horizon – prognozavimo horizontas metais.
# Grąžina profilių matricą, kurios kiekvieno stulpelio suma lygi vienetui.
forecast_fdm <- function(model, horizon) {
  scores_fc <- vapply(seq_len(ncol(model$scores)), function(k) {
    z <- forecast::auto.arima(ts(model$scores[, k], frequency = 1),
                              seasonal = FALSE, stepwise = FALSE, approximation = FALSE)
    as.numeric(forecast::forecast(z, h = horizon)$mean)
  }, numeric(horizon))
  scores_fc <- matrix(scores_fc, nrow = horizon, ncol = ncol(model$scores))
  log_prof <- matrix(model$mu, nrow = length(model$mu), ncol = horizon) +
    model$phi %*% t(scores_fc)
  raw <- exp(log_prof)
  sweep(raw, 2, colSums(raw), "/")
}

# AR(1), AR(2) ir automatiškai parenkami ARIMA modeliai lyginami pagal penkerių metų
# slenkančius retrospektyvinius testus.
# Galutinis TFR modelis: AR(2), įvertintas pagal 2000–2024 m. duomenis.
# Trys duomenų pradžios metai ir šeši prognozės pradžios taškai:
# iš viso 3 × 3 × 6 = 54 penkerių metų testai.
tfr_starts <- c(1995L, 2000L, 2005L)
tfr_methods <- c("AR1", "AR2", "Auto_ARIMA")
tfr_origins <- 2014:2019
# Įvertina pasirinktą suminio gimstamumo rodiklio laiko eilutės modelį.
# y – TFR reikšmių seka, method – AR1, AR2 arba Auto_ARIMA.
# Grąžina įvertintą ARIMA klasės modelį.
fit_tfr_candidate <- function(y, method) {
  y <- as.numeric(y)
  if (method == "AR1") {
    return(forecast::Arima(y, order = c(1, 0, 0), include.mean = TRUE, method = "ML"))
  }
  if (method == "AR2") {
    return(forecast::Arima(y, order = c(2, 0, 0), include.mean = TRUE, method = "ML"))
  }
  if (method == "Auto_ARIMA") {
    return(forecast::auto.arima(y, seasonal = FALSE, stepwise = FALSE,
                                approximation = FALSE, ic = "aicc",
                                allowmean = TRUE, allowdrift = TRUE))
  }
  stop("Nezinomas TFR modelis: ", method)
}
tfr_test_rows <- list()
for (start in tfr_starts) {
  for (origin in tfr_origins) {
    train <- as.numeric(TFR_hist[as.character(start:origin)])
    actual <- as.numeric(TFR_hist[as.character((origin + 1L):(origin + 5L))])
    if (any(!is.finite(train)) || any(!is.finite(actual))) {
      stop("Nepakanka TFR istorijos testams: ", start, "/", origin)
    }
    for (method in tfr_methods) {
      fit_test <- fit_tfr_candidate(train, method)
      predicted <- as.numeric(forecast::forecast(fit_test, h = 5L)$mean)
      if (any(!is.finite(predicted))) stop("Neapibrezta TFR prognoze")
      e <- predicted - actual
      tfr_test_rows[[length(tfr_test_rows) + 1L]] <- data.frame(
        Model = method, Start_year = start, Origin = origin,
        Test_start = origin + 1L, Test_end = origin + 5L,
        RMSE = sqrt(mean(e^2)), MAE = mean(abs(e)), Bias = mean(e))
    }
  }
}
tfr_tests <- dplyr::bind_rows(tfr_test_rows)
tfr_test_summary <- tfr_tests %>%
  dplyr::group_by(Model, Start_year) %>%
  dplyr::summarise(Mean_RMSE = mean(RMSE), Mean_MAE = mean(MAE),
                   Mean_Bias = mean(Bias), N_windows = dplyr::n(),
                   .groups = "drop") %>%
  dplyr::arrange(Mean_RMSE)

export_table(tfr_test_summary, "TFR_modeliu_palyginimas.csv")
cat("\nTFR modeliu palyginimas (mazesne RMSE geriau):\n")
print(as.data.frame(tfr_test_summary))
best_start <- 2000L
tfr_selected_method <- "AR2"
fit_tfr <- fit_tfr_candidate(
  TFR_hist[as.character(best_start:2024)], tfr_selected_method)
tfr_coef <- stats::coef(fit_tfr)
phi1 <- unname(tfr_coef["ar1"])
phi2 <- unname(tfr_coef["ar2"])
# AR(2) stacionarumas: visos charakteristinio polinomo
# 1 - phi1*z - phi2*z^2 šaknys turi būti už vienetinio apskritimo.
tfr_roots <- polyroot(c(1, -phi1, -phi2))
tfr_is_stationary <- all(Mod(tfr_roots) > 1 + 1e-8)
if (!tfr_is_stationary) {
  stop("AR(2) stacionarumo salyga netenkinama; perziurek TFR modelio pasirinkima")
}
# forecast::Arima() parametro "intercept" reikšmė AR(2) atveju
# yra besąlyginis vidurkis; c = mu*(1 - phi1 - phi2).
tfr_mu <- unname(tfr_coef["intercept"])
tfr_c <- tfr_mu * (1 - phi1 - phi2)
tfr_lb <- stats::Box.test(as.numeric(stats::residuals(fit_tfr)),
                         lag = 10L, type = "Ljung-Box", fitdf = 2L)
if (tfr_lb$p.value < 0.05) {
  warning("Pasirinkto AR(2) likuciu autokoreliacija statistiskai reiksminga")
}
export_table(data.frame(
  Model = tfr_selected_method, Start_year = best_start,
  Phi1 = phi1, Phi2 = phi2, Mu = tfr_mu, C = tfr_c,
  Min_root_modulus = min(Mod(tfr_roots)), Stationary = tfr_is_stationary,
  Ljung_Box_lag = 10L, Ljung_Box_p = as.numeric(tfr_lb$p.value),
  AICc = as.numeric(fit_tfr$aicc)),
  "TFR_AR2_parametrai.csv")
TFR_fc <- as.numeric(forecast::forecast(fit_tfr, h = length(future_years))$mean)
names(TFR_fc) <- as.character(future_years)
if (any(!is.finite(TFR_fc)) || any(TFR_fc <= 0)) stop("Negaliojanti TFR prognoze")

# ---- Gimstamumo rodiklių pagal amžių prognozės ----
# Bazinis scenarijus: pastovus paskutinių pilnų metų PASFR profilis.
# Alternatyva: FDM(3) prognozuojamas PASFR profilis.
# Abiem atvejais ASFR[x,t] = TFR[t] * PASFR[x,t].
fdm <- fit_fdm(PASFR_hist, ages_fert, K, eps)
# FDM prognozuojamas nuo pirmųjų metų po paskutinio pilno ASFR profilio,
# o vėliau atrenkama 2025–2075 m. dalis.
fdm_fc_years <- (fdm_end + 1L):max(future_years)
PASFR_fc_all <- forecast_fdm(fdm, length(fdm_fc_years))
colnames(PASFR_fc_all) <- as.character(fdm_fc_years)
PASFR_fc <- PASFR_fc_all[, as.character(future_years), drop = FALSE]
PASFR_FDM3 <- PASFR_fc
dimnames(PASFR_FDM3) <- list(as.character(ages_fert), as.character(future_years))
ASFR_FDM3 <- sweep(PASFR_FDM3, 2, TFR_fc, "*")
dimnames(ASFR_FDM3) <- list(as.character(ages_fert), as.character(future_years))
last_complete_profile <- PASFR_hist[, as.character(fdm_end)]
PASFR_constant <- matrix(
  rep(as.numeric(last_complete_profile), length(future_years)),
  nrow = length(ages_fert), ncol = length(future_years),
  dimnames = list(as.character(ages_fert), as.character(future_years)))
PASFR_base <- PASFR_constant
ASFR_base <- sweep(PASFR_base, 2, TFR_fc, "*")
dimnames(ASFR_base) <- dimnames(PASFR_base)
ASFR_fc <- ASFR_base
stopifnot(all(ASFR_fc >= 0), all(ASFR_FDM3 >= 0),
          max(abs(colSums(ASFR_fc) - TFR_fc)) < 1e-10,
          max(abs(colSums(ASFR_FDM3) - TFR_fc)) < 1e-10)
cat("BAZINIS gimstamumo profilis: pastovus, ", fdm_end, " m.\n", sep = "")
export_table(data.frame(Year = future_years, TFR = as.numeric(TFR_fc)),
          "TFR_prognoze.csv")

# ---- Amžiaus profilių retrospektyviniai testai ----
# 13 slenkančių penkerių metų testų: pastovus profilis,
# paskutinių penkerių metų vidurkis ir FDM(1), FDM(2), FDM(3).
if (fdm_end < 2021L) stop("Reikalingi pilni 1995-2021 m. ASFR profiliai")
# Kiekviename teste profilis įvertinamas tik pagal ankstesnių metų duomenis;
# testavimo laikotarpio stebėjimai modelio parametrams įvertinti nenaudojami.
profile_tests <- list()
for (origin in 2004:2016) {
  train <- PASFR_hist[, as.character(1995:origin), drop = FALSE]
  actual <- PASFR_hist[, as.character((origin + 1):(origin + 5)), drop = FALSE]
  last <- train[, ncol(train)]
  five <- rowMeans(train[, (ncol(train) - 4):ncol(train), drop = FALSE])
  five <- five / sum(five)
  candidates <- list(Pastovus_profilis = matrix(last, length(ages_fert), 5),
                     Penkeriu_metu_vidurkis = matrix(five, length(ages_fert), 5))
  for (k in 1:3) candidates[[paste0("FDM", k)]] <-
    forecast_fdm(fit_fdm(train, ages_fert, k, eps), 5)
  for (method in names(candidates)) {
    pred <- candidates[[method]]
    stopifnot(all(is.finite(pred)), all(pred >= 0),
              max(abs(colSums(pred) - 1)) < 1e-10)
    e <- pred - actual
    profile_tests[[length(profile_tests) + 1L]] <- data.frame(
      Origin = origin, Test_start = origin + 1, Test_end = origin + 5,
      Method = method, RMSE_PASFR = sqrt(mean(e^2)),
      MAE_PASFR = mean(abs(e)),
      Mean_abs_mother_age_error = mean(abs(as.numeric(crossprod(ages_fert + 0.5, pred)) -
                                           as.numeric(crossprod(ages_fert + 0.5, actual)))))
  }
}
rolling_tests <- bind_rows(profile_tests)
rolling_summary <- rolling_tests %>% group_by(Method) %>%
  summarise(N_tests = n(), Mean_RMSE_PASFR = mean(RMSE_PASFR),
            Mean_MAE_PASFR = mean(MAE_PASFR),
            Mean_abs_mother_age_error = mean(Mean_abs_mother_age_error),
            .groups = "drop") %>% arrange(Mean_RMSE_PASFR)

export_table(rolling_summary, "gimstamumo_profiliu_palyginimas.csv")
print(rolling_summary)

# ---- Bendro gimstamumo prognozavimo metodų palyginimo funkcijos ----
# Tiesioginis ASFR prognozavimas lyginamas su atskiru TFR ir PASFR
# modeliavimu, taikant vienodus retrospektyvinių testų laikotarpius.
lc_eps <- 1e-8
lc_ages <- as.integer(rownames(ASFR_hist))
lc_years <- as.integer(colnames(ASFR_hist))
stopifnot(identical(lc_ages, 15:49),
          identical(lc_years, 1995:fdm_end),
          all(is.finite(ASFR_hist)), all(ASFR_hist >= 0))
# Apskaičiuoja svertinį motinystės amžių kiekvieniems metams.
# asfr – gimstamumo rodiklių matrica, ages – amžių vektorius.
# Grąžina metinių svertinių motinystės amžių vektorių, naudojant amžių x + 0,5.
lc_mac <- function(asfr, ages) {
  den <- colSums(asfr)
  if (any(!is.finite(den) | den <= 0)) stop("MAC: neteisinga ASFR suma")
  as.numeric(crossprod(as.numeric(ages) + 0.5, asfr)) / den
}
# Įvertina gimstamumo prognozių tikslumą pagal vienodus kriterijus.
# actual ir pred – stebėtų ir prognozuotų rodiklių matricos, ages – amžių vektorius.
# Grąžina ASFR RMSE ir MAE bei iš ASFR apskaičiuotų TFR ir MAC RMSE lentelę.
lc_metrics <- function(actual, pred, ages) {
  if (!identical(dim(actual), dim(pred)) ||
      any(!is.finite(pred)) || any(pred < 0))
    stop("LC palyginime neteisinga prognoziu matrica")
  e <- pred - actual
  ea <- colSums(actual)
  ep <- colSums(pred)
  ma <- lc_mac(actual, ages)
  mp <- lc_mac(pred, ages)
  data.frame(RMSE_ASFR = sqrt(mean(e^2)),
             MAE_ASFR = mean(abs(e)),
             RMSE_TFR = sqrt(mean((ep - ea)^2)),
             RMSE_MAC = sqrt(mean((mp - ma)^2)))
}
# Įvertina Lee–Carter tipo gimstamumo modelio parametrus SVD metodu.
# asfr – gimstamumo rodiklių matrica, eps – teigiama logaritmavimo riba.
# Grąžina parametrų a, b ir k įverčius bei modelio vertinimo metus.
lc_fit <- function(asfr, eps = lc_eps) {
  z <- log(pmax(asfr, eps))
  a <- rowMeans(z)
  centered <- sweep(z, 1, a, "-")
  s <- svd(centered)
  b <- s$u[, 1]
  k <- s$d[1] * s$v[, 1]
  sb <- sum(b)
  if (!is.finite(sb) || abs(sb) < 1e-9)
    stop("Lee-Carter: b_x suma per arti nulio")
  b <- b / sb
  k <- k * sb
  km <- mean(k)
  k <- k - km
  a <- a + b * km
  list(a = a, b = b, k = k, train_years = colnames(asfr))
}
# Modifikuotame variante keičiamas tik amžiaus lygio parametras a[x]:
# jis apskaičiuojamas pagal paskutinių W mokymo metų duomenis.
# Įvertina Lee–Carter tipo modelį atnaujinant bazinį amžiaus profilį.
# asfr – gimstamumo rodiklių matrica, window – naujausių metų skaičius,
# eps – teigiama logaritmavimo riba.
# Grąžina modifikuotą modelį arba NULL, jei nepakanka istorinių metų.
lc_fit_modified <- function(asfr, window, eps = lc_eps) {
  if (ncol(asfr) < window) return(NULL)
  mod <- lc_fit(asfr, eps)
  recent <- (ncol(asfr) - window + 1L):ncol(asfr)
  mod$a <- rowMeans(log(pmax(asfr[, recent, drop = FALSE], eps)))
  mod$window <- window
  mod
}
# Prognozuoja gimstamumo rodiklius pagal amžių Lee–Carter tipo modeliu.
# mod – įvertintas modelis, h – prognozavimo horizontas metais.
# Grąžina teigiamų gimstamumo rodiklių prognozių matricą.
lc_forecast <- function(mod, h) {
  ar <- forecast::auto.arima(stats::ts(mod$k, frequency = 1),
                             seasonal = FALSE, stepwise = FALSE,
                             approximation = FALSE)

  cat("\nMokymo laikotarpis:", range(as.integer(mod$train_years)), "\n")
  cat("LC gimstamumo laiko indeksui parinktas modelis:\n")
  print(ar)

  kfuture <- as.numeric(forecast::forecast(ar, h = h)$mean)
  logfuture <- sweep(outer(mod$b, kfuture), 1, mod$a, "+")
  if (any(!is.finite(logfuture)) || any(logfuture > log(.Machine$double.xmax)))
    stop("Lee-Carter prognozes logaritmines reiksmes per dideles")
  ans <- exp(logfuture)
  if (any(!is.finite(ans))) stop("Lee-Carter prognozeje nebaigtines reiksmes")
  ans
}
# Įvertina funkcinį modelį tiesiogiai gimstamumo rodikliams pagal amžių.
# asfr – gimstamumo rodiklių matrica, ages – amžių vektorius,
# K – komponenčių skaičius, eps – teigiama logaritmavimo riba.
# Grąžina vidutinį logaritminį profilį, komponentes, jų koeficientus ir paaiškintos variacijos dalis.
lc_fdm_fit <- function(asfr, ages, K, eps = lc_eps) {
  sm <- vapply(seq_len(ncol(asfr)), function(j) {
    model <- stats::smooth.spline(ages, log(pmax(asfr[, j], eps)), cv = TRUE)
    as.numeric(stats::predict(model, x = ages)$y)
  }, numeric(length(ages)))
  mu <- rowMeans(sm)
  sv <- svd(sweep(sm, 1, mu, "-"))
  kk <- min(K, length(sv$d))
  list(mu = mu, phi = sv$u[, seq_len(kk), drop = FALSE],
       scores = sweep(sv$v[, seq_len(kk), drop = FALSE], 2,
                      sv$d[seq_len(kk)], "*"),
       explained = sv$d^2 / sum(sv$d^2))
}
# Prognozuoja gimstamumo rodiklius pagal amžių tiesioginiu funkciniu modeliu.
# mod – lc_fdm_fit() rezultatas, h – prognozavimo horizontas metais.
# Grąžina gimstamumo rodiklių prognozių matricą be normalizavimo.
lc_fdm_forecast <- function(mod, h) {
  k <- ncol(mod$scores)
  predicted <- vapply(seq_len(k), function(i) {
    ar <- forecast::auto.arima(stats::ts(mod$scores[, i], frequency = 1),
                               seasonal = FALSE, stepwise = FALSE,
                               approximation = FALSE)
    as.numeric(forecast::forecast(ar, h = h)$mean)
  }, numeric(h))
  predicted <- matrix(predicted, nrow = h, ncol = k)
  z <- matrix(mod$mu, nrow = length(mod$mu), ncol = h) +
    mod$phi %*% t(predicted)
  if (any(!is.finite(z)) || any(z > log(.Machine$double.xmax)))
    stop("Tiesioginio FDM prognoze uz skaitiniu ribu")
  exp(z)
}
# ---- Pagrindinis gimstamumo prognozavimo metodų palyginimas ----
# Aštuoni slenkantys penkerių metų testai visiems devyniems metodams.
# ASFR/PASFR modeliai įvertinami pagal 1995 m. prasidedančius duomenis,
# AR(2) – pagal oficialią TFR seką nuo 2000 m. iki prognozės pradžios.
# 20 metų modifikuotas LC neįtraukiamas: nepakanka duomenų visiems testams.
# Faktiniai TFR ir MAC vertinimui skaičiuojami iš tų pačių ASFR duomenų.
joint_origins <- 2009:2016
joint_horizon <- 5L
joint_results <- list()

for (origin in joint_origins) {
  train_years <- 1995:origin
  test_years <- (origin + 1L):(origin + joint_horizon)
  train_asfr <- ASFR_hist[, as.character(train_years), drop = FALSE]
  train_pasfr <- PASFR_hist[, as.character(train_years), drop = FALSE]
  actual_asfr <- ASFR_hist[, as.character(test_years), drop = FALSE]
  cat("\nGimstamumo metodų palyginimas:", min(test_years), "-", max(test_years), "\n")

  # Tiesioginiai ASFR modeliai.
  models <- list("Klasikinis LC" = lc_forecast(lc_fit(train_asfr), joint_horizon))
  for (w in c(10L, 15L)) {
    models[[paste0("Modifikuotas LC (", w, " m.)")]] <-
      lc_forecast(lc_fit_modified(train_asfr, w), joint_horizon)
  }
  for (k in 2:4) {
    models[[paste0("Tiesioginis FDM(", k, ")")]] <-
      lc_fdm_forecast(lc_fdm_fit(train_asfr, ages_fert, k), joint_horizon)
  }

  # Atskiras TFR ir PASFR modeliavimas.
  # AR(2) įvertinamas iš naujo kiekviename teste, kaip ir kiti modeliai.
  tfr_train <- as.numeric(TFR_hist[as.character(2000:origin)])
  stopifnot(all(is.finite(tfr_train)), all(tfr_train > 0))
  tfr_test_fit <- fit_tfr_candidate(tfr_train, "AR2")
  tfr_prediction <- as.numeric(forecast::forecast(tfr_test_fit, h = joint_horizon)$mean)
  stopifnot(all(is.finite(tfr_prediction)), all(tfr_prediction > 0))

  last_profile <- train_pasfr[, ncol(train_pasfr)]
  constant_profile <- matrix(last_profile, nrow = length(ages_fert), ncol = joint_horizon)
  models[["AR(2) + pastovus PASFR"]] <- sweep(constant_profile, 2, tfr_prediction, "*")

  recent_profile <- rowMeans(train_pasfr[, (ncol(train_pasfr) - 4L):ncol(train_pasfr), drop = FALSE])
  recent_profile <- recent_profile / sum(recent_profile)
  average_profile <- matrix(recent_profile, nrow = length(ages_fert), ncol = joint_horizon)
  models[["AR(2) + 5 m. PASFR vidurkis"]] <- sweep(average_profile, 2, tfr_prediction, "*")

  predicted_pasfr <- forecast_fdm(fit_fdm(train_pasfr, ages_fert, K = 3L, eps = eps), joint_horizon)
  stopifnot(max(abs(colSums(predicted_pasfr) - 1)) < 1e-10)
  models[["AR(2) + FDM(3) PASFR"]] <- sweep(predicted_pasfr, 2, tfr_prediction, "*")

  stopifnot(length(models) == 9L)
  for (method in names(models)) {
    predicted <- models[[method]]
    stopifnot(identical(dim(predicted), dim(actual_asfr)))
    dimnames(predicted) <- dimnames(actual_asfr)
    separate <- startsWith(method, "AR(2)")
    if (separate) {
      stopifnot(max(abs(colSums(predicted) - tfr_prediction)) < 1e-10)
    }
    joint_results[[length(joint_results) + 1L]] <- data.frame(
      Metodas = method,
      ASFR_mokymas = paste0("1995-", origin),
      TFR_mokymas = if (separate) paste0("2000-", origin) else NA_character_,
      Testas = paste0(min(test_years), "-", max(test_years)),
      lc_metrics(actual_asfr, predicted, ages_fert)
    )
  }
}

fertility_joint_tests <- dplyr::bind_rows(joint_results)
fertility_joint_summary <- fertility_joint_tests %>%
  dplyr::group_by(Metodas) %>%
  dplyr::summarise(Testu_sk = dplyr::n(),
                   RMSE_ASFR = mean(RMSE_ASFR),
                   MAE_ASFR = mean(MAE_ASFR),
                   RMSE_TFR = mean(RMSE_TFR),
                   RMSE_MAC = mean(RMSE_MAC),
                   .groups = "drop") %>%
  dplyr::arrange(RMSE_ASFR)
stopifnot(nrow(fertility_joint_tests) == 72L,
          nrow(fertility_joint_summary) == 9L,
          all(fertility_joint_summary$Testu_sk == length(joint_origins)),
          all(is.finite(as.matrix(fertility_joint_summary[, 3:6]))))
export_table(fertility_joint_summary, "gimstamumo_modeliu_bendras_palyginimas.csv")
cat("\nBendras gimstamumo prognozavimo metodų palyginimas:\n")
print(as.data.frame(fertility_joint_summary), digits = 9, row.names = FALSE)

# ---- Magistrinio darbo grafikai ----
# Naudojamas bendras projekto grafikų stilius.


historical_years <- c(1995, 2004, 2013, 2021)
if (!all(as.character(historical_years) %in% colnames(ASFR_hist))) {
  stop("Truksta istoriniams ASFR grafikams naudojamu metu")
}
historical_df <- expand.grid(Age = ages_fert, Year = historical_years)
historical_df$ASFR <- mapply(
  function(a, y) ASFR_hist[as.character(a), as.character(y)],
  historical_df$Age, historical_df$Year
)
historical_df$Year <- factor(historical_df$Year, levels = historical_years)
p_asfr <- ggplot(historical_df, aes(Age, ASFR, colour = Year, linetype = Year)) +
  geom_line(linewidth = 0.8) +
  scale_colour_manual(values = c("1995" = "#777777", "2004" = mif_light,
                                 "2013" = mif_mid, "2021" = mif_dark)) +
  scale_linetype_manual(values = c("1995" = "dotted", "2004" = "dotdash",
                                   "2013" = "dashed", "2021" = "solid")) +
  scale_x_continuous(breaks = seq(15, 49, 5)) +
  scale_y_mif(historical_df$ASFR) +
  labs(x = "Moters am\u017eius",
       y = "Gimstamumo rodiklis pagal am\u017ei\u0173",
       colour = "Metai", linetype = "Metai") +
  theme_mif()
ggsave(file.path(figures_dir, "05_asfr_istoriniai_profiliai.pdf"), p_asfr,
       width = 6.4, height = 4, units = "in", device = cairo_pdf)

history_df <- data.frame(
  Year = as.integer(names(TFR_hist)), TFR = as.numeric(TFR_hist),
  Type = "Istorija"
)
forecast_df <- data.frame(
  Year = future_years, TFR = as.numeric(TFR_fc),
  Type = "AR(2) prognoz\u0117"
)
tfr_plot_df <- dplyr::bind_rows(history_df, forecast_df)
tfr_plot_df$Type <- factor(tfr_plot_df$Type,
                           levels = c("Istorija", "AR(2) prognoz\u0117"))
p_tfr <- ggplot(tfr_plot_df, aes(Year, TFR, colour = Type, linetype = Type)) +
  geom_line(linewidth = 0.85) +
  geom_vline(xintercept = 2024.5, linetype = "dotted",
             colour = "#777777", linewidth = 0.45) +
  scale_colour_manual(values = c("Istorija" = mif_dark,
                                 "AR(2) prognoz\u0117" = mif_mid)) +
  scale_linetype_manual(values = c("Istorija" = "solid",
                                   "AR(2) prognoz\u0117" = "dashed")) +
  scale_x_continuous(breaks = c(1970, 1990, 2010, 2030, 2050, 2075)) +
  scale_y_mif(tfr_plot_df$TFR) +
  labs(x = "Metai", y = "Suminis gimstamumo rodiklis (TFR)",
       colour = NULL, linetype = NULL) +
  theme_mif()
ggsave(file.path(figures_dir, "06_tfr_istorija_ir_prognoze.pdf"), p_tfr,
       width = 6.4, height = 3.8, units = "in", device = cairo_pdf)

# ---- Gimstamumo prognozės gyventojų projekcijai ----
# TFR – metinių reikšmių vektorius. PASFR ir ASFR matricų eilutės
# atitinka amžių, o stulpeliai – kalendorinius metus.
project$fertility <- list(TFR = TFR_fc, PASFR_base = PASFR_base, ASFR_base = ASFR_base,
                          PASFR_FDM3 = PASFR_FDM3, ASFR_FDM3 = ASFR_FDM3,
                          ages = ages_fert, years = future_years, profile_base_year = fdm_end,
                          joint_tests = fertility_joint_tests,
                          joint_summary = fertility_joint_summary)
stopifnot(all(file.exists(file.path(figures_dir, c("05_asfr_istoriniai_profiliai.pdf", "06_tfr_istorija_ir_prognoze.pdf")))))
cat("\n3.2 poskyrio gimstamumo skaiciavimai baigti. Rezultatai:",
    normalizePath(output_dir), "\n")
cat("PASFR bazinio profilio metai:", fdm_end, "; TFR: AR(2), 2000-2024.\n")

# Magistrinio darbo grafikų patikra.
required_figures <- c("05_asfr_istoriniai_profiliai.pdf",
  "06_tfr_istorija_ir_prognoze.pdf")
missing_figures <- required_figures[!file.exists(file.path(figures_dir, required_figures))]
if (length(missing_figures)) stop("Truksta grafiku: ", paste(missing_figures, collapse = ", "))