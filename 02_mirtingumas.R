# Mirtingumo modeliavimas: 1995–2024 m. duomenys, 2025–2075 m. prognozės.

# ---- HMD duomenų paruošimas ----
# Puasono LC naudojami mirčių skaičiai ir ekspozicijos, o SVD testams – HMD mirtingumo dažniai.
files <- file.path(hmd_dir, c("Deaths_1x1.txt", "Exposures_1x1.txt", "Mx_1x1.txt"))
if (!all(file.exists(files))) stop("Missing HMD files: ", paste(files[!file.exists(files)], collapse = ", "))
deaths <- read_table(files[1], skip = 2, na = ".", show_col_types = FALSE)
exposures <- read_table(files[2], skip = 2, na = ".", show_col_types = FALSE)
mx <- read_table(files[3], skip = 2, na = ".", show_col_types = FALSE)

# Sutvarko HMD amžiaus stulpelį, atvirą 110+ grupę žymint skaičiumi 110.
# z – HMD duomenų lentelė. Grąžina lentelę su papildomu Age_num stulpeliu.
clean_age <- function(z) {
  z %>% mutate(Age = as.character(Age),
               Age_num = if_else(Age == "110+", 110, suppressWarnings(as.numeric(Age))))
}
deaths <- clean_age(deaths)
exposures <- clean_age(exposures)
mx <- clean_age(mx)

# Sudaro HMD duomenų matricą pagal pasirinktą amžiaus ir metų intervalą.
# data – duomenų lentelė, column – lyties stulpelis.
# yr_start, yr_end – metų ribos; age_start, age_end – amžiaus ribos.
# Grąžina skaitinę matricą: eilutės – amžiai, stulpeliai – metai.
make_hmd_matrix <- function(data, column, yr_start, yr_end, age_start, age_end) {
  yrs <- as.character(yr_start:yr_end)
  ages <- as.character(age_start:age_end)
  wide <- data %>%
    filter(Year >= yr_start, Year <= yr_end,
           Age_num >= age_start, Age_num <= age_end) %>%
    transmute(Age_num, Year = as.character(Year), Value = .data[[column]]) %>%
    pivot_wider(names_from = Year, values_from = Value) %>%
    arrange(Age_num)
  if (!all(yrs %in% names(wide)) || !identical(as.character(wide$Age_num), ages))
    stop("Missing ages or years in HMD matrix: ", column)
  M <- as.matrix(wide[, yrs, drop = FALSE])
  storage.mode(M) <- "double"
  dimnames(M) <- list(ages, yrs)
  if (any(!is.finite(M))) stop("Non-finite HMD observations: ", column)
  M
}


# ---- Klasikinio ir Puasono Lee–Carter modelių testai ----
# Abiem modeliams taikomi tie patys testavimo metai, 20–99 metų amžiaus intervalas ir RW su poslinkiu.
years_bt <- 1995:2024
ages_bt <- 20:99

M_F_bt <- make_hmd_matrix(mx, "Female", 1995, 2024, 20, 99)
M_M_bt <- make_hmd_matrix(mx, "Male", 1995, 2024, 20, 99)

D_F_bt <- make_hmd_matrix(deaths, "Female", 1995, 2024, 20, 99)
D_M_bt <- make_hmd_matrix(deaths, "Male", 1995, 2024, 20, 99)

E_F_bt <- make_hmd_matrix(exposures, "Female", 1995, 2024, 20, 99)
E_M_bt <- make_hmd_matrix(exposures, "Male", 1995, 2024, 20, 99)
if (any(M_F_bt <= 0) || any(M_M_bt <= 0)) stop("Classical LC requires positive mx")
LC_poisson <- lc(link = "log", const = "sum")

# Įvertina klasikinio Lee–Carter modelio parametrus SVD metodu.
# M – teigiamų centrinių mirtingumo dažnių matrica (amžius × metai).
# Grąžina parametrų ax, bx ir kt sąrašą, tenkinantį identifikavimo sąlygas.
fit_classic_lc <- function(M) {
  Zlog <- log(M)
  ax <- rowMeans(Zlog)
  sv <- svd(sweep(Zlog, 1, ax, "-"))
  bx <- sv$u[, 1]
  kt <- sv$d[1] * sv$v[, 1]
  if (abs(sum(bx)) < 1e-12) stop("LC normalization failed")
  scale <- sum(bx)
  bx <- bx / scale
  kt <- kt * scale
  center <- mean(kt)
  list(ax = ax + bx * center, bx = bx, kt = kt - center)
}

# Atlieka klasikinio Lee–Carter modelio retrospektyvinį testą.
# M – mirtingumo dažnių matrica; train_end – paskutiniai kalibravimo metai;
# h – prognozavimo horizontas metais. Grąžina RMSE logaritminėje skalėje.
classical_test <- function(M, train_end, h = 5) {
  tr <- years_bt <= train_end
  te <- years_bt > train_end & years_bt <= train_end + h
  fit_lc <- fit_classic_lc(M[, tr, drop = FALSE])
  kt_pred <- as.numeric(rwf(fit_lc$kt, h = sum(te), drift = TRUE)$mean)
  pred <- sweep(outer(fit_lc$bx, kt_pred), 1, fit_lc$ax, "+")
  sqrt(mean((log(M[, te, drop = FALSE]) - pred)^2))
}

# Atlieka Puasono Lee–Carter modelio retrospektyvinį testą.
# D, E, M – mirčių skaičių, ekspozicijų ir empirinių mirtingumo dažnių matricos.
# train_end – paskutiniai kalibravimo metai; h – prognozavimo horizontas.
# method – laiko indekso prognozavimo metodas: rw, arima210 arba auto.
# Grąžina RMSE logaritminėje skalėje ir įvertintą laiko eilutės modelį.
poisson_test <- function(D, E, M, train_end, h = 5, method = "rw") {
  tr <- years_bt <= train_end
  te <- years_bt > train_end & years_bt <= train_end + h
  model <- fit(LC_poisson, Dxt = D[, tr, drop = FALSE],
               Ext = E[, tr, drop = FALSE], ages = ages_bt,
               years = years_bt[tr], verbose = FALSE)
  kt <- as.numeric(model$kt[1, ])
  kt_model <- if (method == "rw") {
    Arima(kt, order = c(0, 1, 0), include.drift = TRUE)
  } else if (method == "arima210") {
    Arima(kt, order = c(2, 1, 0), include.drift = TRUE)
  } else {
    auto.arima(kt, seasonal = FALSE, stepwise = FALSE, approximation = FALSE)
  }
  kf <- as.numeric(forecast(kt_model, h = sum(te))$mean)
  pred <- sweep(outer(as.numeric(model$bx[, 1]), kf), 1,
                as.numeric(model$ax), "+")
  list(rmse = sqrt(mean((log(M[, te, drop = FALSE]) - pred)^2)),
       kt_model = kt_model)
}

train_ends <- c(2004, 2009, 2014)
classic_poisson_comparison <- bind_rows(lapply(train_ends, function(te) {
  data.frame(Period = paste0(te + 1, "-", te + 5),
             Classical_F = classical_test(M_F_bt, te),
             Poisson_F = poisson_test(D_F_bt, E_F_bt, M_F_bt, te)$rmse,
             Classical_M = classical_test(M_M_bt, te),
             Poisson_M = poisson_test(D_M_bt, E_M_bt, M_M_bt, te)$rmse)
}))
print(classic_poisson_comparison)

# Papildomas 2020–2024 m. retrospektyvinis testas.

covid_test <- data.frame(
  Period = "2020-2024",
  Classical_F = classical_test(M_F_bt, 2019),
  Poisson_F = poisson_test(D_F_bt, E_F_bt, M_F_bt, 2019)$rmse,
  Classical_M = classical_test(M_M_bt, 2019),
  Poisson_M = poisson_test(D_M_bt, E_M_bt, M_M_bt, 2019)$rmse
)

print(covid_test)

lc_mean <- classic_poisson_comparison %>%
  summarise(across(-Period, mean)) %>%
  mutate(Period = "Vidurkis (2005-2019)", .before = 1)
export_table(bind_rows(classic_poisson_comparison, lc_mean, covid_test),
             "LC_modeliu_palyginimas.csv")

# ---- Puasono Lee–Carter modelis ir nuokrypio liekanos ----
# Nuliniai mirčių skaičiai paliekami; D reikšmės nelogaritmuojamos.
years_plc <- 1995:2024
ages_plc <- 0:99
D_F <- make_hmd_matrix(deaths, "Female", 1995, 2024, 0, 99)
D_M <- make_hmd_matrix(deaths, "Male", 1995, 2024, 0, 99)
E_F <- make_hmd_matrix(exposures, "Female", 1995, 2024, 0, 99)
E_M <- make_hmd_matrix(exposures, "Male", 1995, 2024, 0, 99)
stopifnot(all(E_F > 0), all(E_M > 0), all(D_F >= 0), all(D_M >= 0))
PLC_F <- fit(LC_poisson, Dxt = D_F, Ext = E_F,
             ages = ages_plc, years = years_plc, verbose = FALSE)
PLC_M <- fit(LC_poisson, Dxt = D_M, Ext = E_M,
             ages = ages_plc, years = years_plc, verbose = FALSE)

# Apskaičiuoja įvertintus centrinius mirtingumo dažnius.
# z – įvertintas Puasono Lee–Carter modelis. Grąžina dažnių matricą.
fitted_mx <- function(z) {
  exp(sweep(outer(as.numeric(z$bx[, 1]), as.numeric(z$kt[1, ])),
            1, as.numeric(z$ax), "+"))
}
# Apskaičiuoja nestandartizuotas Puasono nuokrypio liekanas, įskaitant nulinius mirčių skaičius.
# D – stebėtų, expected – tikėtinų mirčių skaičių matrica.
# Grąžina nuokrypio liekanų matricą.
poisson_residuals <- function(D, expected) {
  dev <- 2 * expected
  nonzero <- D > 0
  dev[nonzero] <- 2 * (D[nonzero] * log(D[nonzero] / expected[nonzero]) -
                         (D[nonzero] - expected[nonzero]))
  sign(D - expected) * sqrt(pmax(dev, 0))
}
res_F <- poisson_residuals(D_F, E_F * fitted_mx(PLC_F))
res_M <- poisson_residuals(D_M, E_M * fitted_mx(PLC_M))
res_age_groups <- data.frame(Group = c("0-19", "20-39", "40-59", "60-79", "80-92", "93-99"),
                             From = c(0, 20, 40, 60, 80, 93),
                             To = c(19, 39, 59, 79, 92, 99))
res_age_groups$Female <- vapply(seq_len(nrow(res_age_groups)), function(i) {
  mean(abs(res_F[as.character(res_age_groups$From[i]:res_age_groups$To[i]), , drop = FALSE]))
}, numeric(1))
res_age_groups$Male <- vapply(seq_len(nrow(res_age_groups)), function(i) {
  mean(abs(res_M[as.character(res_age_groups$From[i]:res_age_groups$To[i]), , drop = FALSE]))
}, numeric(1))
# Nuliniai mirčių skaičiai įtraukiami į nuokrypio liekanų skaičiavimą.
res_age_groups$Zero_deaths_F <- vapply(seq_len(nrow(res_age_groups)), function(i) {
  sum(D_F[as.character(res_age_groups$From[i]:res_age_groups$To[i]), , drop = FALSE] == 0)
}, numeric(1))
res_age_groups$Zero_deaths_M <- vapply(seq_len(nrow(res_age_groups)), function(i) {
  sum(D_M[as.character(res_age_groups$From[i]:res_age_groups$To[i]), , drop = FALSE] == 0)
}, numeric(1))
export_table(res_age_groups, "PLC_nuokrypio_liekanos.csv")
residual_df <- bind_rows(
  data.frame(Age = rep(ages_plc, length(years_plc)),
             Year = rep(years_plc, each = length(ages_plc)),
             Residual = as.vector(res_F), Sex = "Moterys"),
  data.frame(Age = rep(ages_plc, length(years_plc)),
             Year = rep(years_plc, each = length(ages_plc)),
             Residual = as.vector(res_M), Sex = "Vyrai")
)
fig_res <- ggplot(residual_df, aes(Year, Age, fill = Residual)) +
  geom_tile() + facet_wrap(~Sex, ncol = 2) +
  scale_fill_gradient2(midpoint = 0, name = "Nuokrypio\nliekana") +
  labs(x = "Metai", y = "Am\u017eius") + theme_mif() +
  theme(panel.grid = element_blank())
ggsave(file.path(figures_dir, "01_poisson_lc_nuokrypio_liekanos.pdf"),
       fig_res, width = 6.4, height = 4.2, device = cairo_pdf)

# ---- Laiko indekso prognozavimo modelių palyginimas ----
# Palyginus RW ir ARIMA variantus, galutinei prognozei paliekamas RW su poslinkiu.
kt_F <- as.numeric(PLC_F$kt[1, ])
kt_M <- as.numeric(PLC_M$kt[1, ])
rw_F <- Arima(kt_F, order = c(0, 1, 0), include.drift = TRUE)
rw_M <- Arima(kt_M, order = c(0, 1, 0), include.drift = TRUE)
arima_F <- Arima(kt_F, order = c(2, 1, 0), include.drift = TRUE)
arima_M <- Arima(kt_M, order = c(2, 1, 0), include.drift = TRUE)
auto_F <- auto.arima(kt_F, seasonal = FALSE, stepwise = FALSE, approximation = FALSE)
auto_M <- auto.arima(kt_M, seasonal = FALSE, stepwise = FALSE, approximation = FALSE)
model_selection <- data.frame(
  Sex = rep(c("Moterys", "Vyrai"), each = 2),
  Model = rep(c("RW", "ARIMA(2,1,0)"), 2),
  AIC = c(AIC(rw_F), AIC(arima_F), AIC(rw_M), AIC(arima_M)),
  AICc = c(rw_F$aicc, arima_F$aicc, rw_M$aicc, arima_M$aicc),
  BIC = c(BIC(rw_F), BIC(arima_F), BIC(rw_M), BIC(arima_M)))
export_table(model_selection, "kt_informaciniai_kriterijai.csv")

ljung_box <- data.frame(
  Sex = model_selection$Sex,
  Model = model_selection$Model,
  Mean_residual = c(
    mean(residuals(rw_F), na.rm = TRUE),
    mean(residuals(arima_F), na.rm = TRUE),
    mean(residuals(rw_M), na.rm = TRUE),
    mean(residuals(arima_M), na.rm = TRUE)
  ),
  P_value = c(
    Box.test(residuals(rw_F), lag = 6, type = "Ljung-Box", fitdf = 0)$p.value,
    Box.test(residuals(arima_F), lag = 6, type = "Ljung-Box", fitdf = 2)$p.value,
    Box.test(residuals(rw_M), lag = 6, type = "Ljung-Box", fitdf = 0)$p.value,
    Box.test(residuals(arima_M), lag = 6, type = "Ljung-Box", fitdf = 2)$p.value
  )
)

print(ljung_box)
export_table(ljung_box, "kt_Ljung_Box.csv")






# RW ir ARIMA palyginimui naudojami tie patys penkerių metų testai.
kt_tests <- bind_rows(lapply(c("F", "M"), function(sex) {
  D <- if (sex == "F") D_F_bt else D_M_bt
  E <- if (sex == "F") E_F_bt else E_M_bt
  M <- if (sex == "F") M_F_bt else M_M_bt
  bind_rows(lapply(train_ends, function(te) {
    data.frame(Sex = if (sex == "F") "Moterys" else "Vyrai",
               Period = paste0(te + 1, "-", te + 5),
               RMSE_RW = poisson_test(D, E, M, te, method = "rw")$rmse,
               RMSE_ARIMA210 = poisson_test(D, E, M, te, method = "arima210")$rmse,
               RMSE_AutoARIMA = poisson_test(D, E, M, te, method = "auto")$rmse)
  }))
}))
kt_report <- kt_tests %>% select(Sex, Period, RMSE_RW, RMSE_AutoARIMA)
kt_mean <- kt_report %>% group_by(Sex) %>%
  summarise(across(c(RMSE_RW, RMSE_AutoARIMA), mean), .groups = "drop") %>%
  mutate(Period = "Vidurkis", .after = Sex)
export_table(bind_rows(kt_report, kt_mean), "kt_prognozavimo_tikslumas.csv")

# ---- Atsitiktinis klaidžiojimas ir prognozių glodinimas ----
# Puasono LC įvertinamas 0–99 metų amžiams, tačiau prognozės naudojamos 0–92 metų amžiams.
# Log(mx) glodinamas 1–92 m. fiksuotu bendro GCV parametru; 0 m. nekeičiamas.
future_years <- 2025:2075
ages_lc <- 0:92
n_h <- length(future_years)
kt_F_future <- as.numeric(forecast(rw_F, h = n_h)$mean)
kt_M_future <- as.numeric(forecast(rw_M, h = n_h)$mean)
ax_F <- as.numeric(PLC_F$ax[ages_lc + 1])
ax_M <- as.numeric(PLC_M$ax[ages_lc + 1])
bx_F <- as.numeric(PLC_F$bx[ages_lc + 1, 1])
bx_M <- as.numeric(PLC_M$bx[ages_lc + 1, 1])
mx_F_2024 <- exp(ax_F + bx_F * tail(kt_F, 1))
mx_M_2024 <- exp(ax_M + bx_M * tail(kt_M, 1))
names(mx_F_2024) <- names(mx_M_2024) <- as.character(ages_lc)
mx_F_rw <- exp(sweep(outer(bx_F, kt_F_future), 1, ax_F, "+"))
mx_M_rw <- exp(sweep(outer(bx_M, kt_M_future), 1, ax_M, "+"))
dimnames(mx_F_rw) <- dimnames(mx_M_rw) <-
  list(as.character(ages_lc), as.character(future_years))

# Parametrai parenkami atskirai pagal lytį, naudojant tik 1995–2024 m.
# PLC įvertintas kreives. Tas pats parametras taikomas pradinei ir
# visoms prognozuotoms kreivėms.
historical_fitted_F <- plc_fitted_rates(ax_F, bx_F, kt_F, ages_lc, 1995:2024)
historical_fitted_M <- plc_fitted_rates(ax_M, bx_M, kt_M, ages_lc, 1995:2024)
common_F <- select_common_spar(historical_fitted_F)
common_M <- select_common_spar(historical_fitted_M)
spar_F <- common_F$spar
spar_M <- common_M$spar

smoothed_F <- smooth_mortality_rates(cbind(`2024` = mx_F_2024, mx_F_rw), spar_F)
smoothed_M <- smooth_mortality_rates(cbind(`2024` = mx_M_2024, mx_M_rw), spar_M)
check_rw_smoothing(smoothed_F)
check_rw_smoothing(smoothed_M)
mx_F_2024 <- smoothed_F[, "2024"]
mx_M_2024 <- smoothed_M[, "2024"]
mx_F_rw <- smoothed_F[, as.character(future_years), drop = FALSE]
mx_M_rw <- smoothed_M[, as.character(future_years), drop = FALSE]

smoothing_parameters <- data.frame(
  Lytis = c("Moterys", "Vyrai"),
  Mokymo_pradzia = 1995L, Mokymo_pabaiga = 2024L,
  Amzius_nuo = min(mortality_smooth_ages),
  Amzius_iki = max(mortality_smooth_ages),
  Spar = c(spar_F, spar_M),
  GCV_bendras = c(common_F$GCV, common_M$GCV)
)
export_table(smoothing_parameters, "mirtingumo_glodinimo_parametrai.csv")
project$smoothing_parameters <- smoothing_parameters

# ---- Ilgalaikiai mirtingumo gerėjimo scenarijai ----
# Kubinė svorio funkcija užtikrina perėjimą prie 0 %, 1 % ir 1,5 % ilgalaikių tempų iki 2044 m.
# Apskaičiuoja metinius mirtingumo gerėjimo tempus.
# start – pradinių metų dažnių vektorius; future – prognozuotų dažnių matrica.
# Grąžina gerėjimo tempų matricą.
get_improvement <- function(start, future) {
  lagged <- cbind(start, future[, -ncol(future), drop = FALSE])
  1 - future / lagged
}
g_F <- get_improvement(mx_F_2024, mx_F_rw)
g_M <- get_improvement(mx_M_2024, mx_M_rw)
u <- pmin(pmax((future_years - 2024) / 20, 0), 1)
weight <- 3 * u^2 - 2 * u^3

# Taiko pasirinktą ilgalaikio mirtingumo gerėjimo scenarijų.
# start – pradinių metų dažniai; g – pradiniai gerėjimo tempai;
# rate – ilgalaikis metinis gerėjimo tempas.
# Grąžina koreguotų dažnių ir gerėjimo tempų matricas.
apply_scenario <- function(start, g, rate) {
  adjusted_g <- sweep(g, 2, 1 - weight, "*") +
    matrix(rep(weight * rate, each = nrow(g)), nrow = nrow(g))
  if (any(!is.finite(adjusted_g)) || any(adjusted_g >= 1))
    stop("Invalid improvement rate")
  M <- g
  M[, 1] <- start * (1 - adjusted_g[, 1])
  for (j in 2:ncol(M)) M[, j] <- M[, j - 1] * (1 - adjusted_g[, j])
  list(mx = M, improvement = adjusted_g)
}
scenario_0 <- list(F = apply_scenario(mx_F_2024, g_F, 0),
                   M = apply_scenario(mx_M_2024, g_M, 0))
scenario_1 <- list(F = apply_scenario(mx_F_2024, g_F, 0.01),
                   M = apply_scenario(mx_M_2024, g_M, 0.01))
scenario_15 <- list(F = apply_scenario(mx_F_2024, g_F, 0.015),
                    M = apply_scenario(mx_M_2024, g_M, 0.015))
stopifnot(max(abs(scenario_1$F$improvement[, "2044"] - 0.01)) < 1e-12,
          max(abs(scenario_1$M$improvement[, "2044"] - 0.01)) < 1e-12)

# ---- Kannisto ekstrapoliacija ----
# Bendras nuolydis nustatomas pagal 2015–2019 m. 80–92 metų amžiaus duomenis.
# Kiekvienais metais ir kiekvienai lyčiai Kannisto kreivė sujungiama ties 92 metų amžiumi.
# Apskaičiuoja laikotarpio centrinius mirtingumo dažnius 80–99 metų amžiams.
# sex – lyties stulpelis; period_years – nagrinėjami kalendoriniai metai.
# Grąžina lentelę su amžiumi, mirčių ir ekspozicijų sumomis bei jų santykiu.
period_mx <- function(sex, period_years = 2015:2019) {
  D <- deaths %>% filter(Year %in% period_years, Age_num %in% 80:99) %>%
    group_by(Age_num) %>% summarise(D = sum(.data[[sex]]), .groups = "drop")
  E <- exposures %>% filter(Year %in% period_years, Age_num %in% 80:99) %>%
    group_by(Age_num) %>% summarise(E = sum(.data[[sex]]), .groups = "drop")
  out <- left_join(D, E, by = "Age_num") %>%
    arrange(Age_num) %>% mutate(mx = D / E)
  if (!identical(as.integer(out$Age_num), 80:99) || any(!is.finite(out$mx)) ||
      any(out$mx <= 0) || any(out$mx >= 1)) stop("Invalid period mortality data")
  out
}
period_F <- period_mx("Female")
period_M <- period_mx("Male")
fit_K <- cokannisto.estimate(mxM = period_M$mx[1:13],
                            mxF = period_F$mx[1:13],
                            ages = 80:92, fitted = TRUE)
d_hat <- as.numeric(fit_K$female$coefficients["d"])
stopifnot(is.finite(d_hat), d_hat > 0,
          isTRUE(all.equal(fit_K$female$coefficients["d"],
                           fit_K$male$coefficients["d"])))
# Apskaičiuoja Kannisto modelio centrinius mirtingumo dažnius.
# age – amžius arba amžių vektorius; c0 – lygio, d – nuolydžio parametras.
# Grąžina apskaičiuotus mirtingumo dažnius.
kannisto <- function(age, c0, d) {
  z <- c0 * exp(d * age)
  z / (1 + z)
}
# Pratęsia Lee–Carter prognozes Kannisto modeliu, sujungiant ties 92 metų amžiumi.
# M – 0–92 metų amžiaus mirtingumo dažnių matrica.
# Grąžina 0–110 metų amžiaus dažnių matricą, taikant bendrą nuolydį d_hat.
join_kannisto <- function(M) {
  out <- matrix(NA_real_, nrow = 111, ncol = ncol(M),
                dimnames = list(as.character(0:110), colnames(M)))
  out[as.character(0:92), ] <- M
  for (yr in colnames(M)) {
    m92 <- M["92", yr]
    if (!is.finite(m92) || m92 <= 0 || m92 >= 1)
      stop("Invalid age-92 mortality for Kannisto joining")
    c0 <- (m92 / (1 - m92)) * exp(-92 * d_hat)
    out[as.character(93:110), yr] <- kannisto(93:110, c0, d_hat)
  }
  stopifnot(all(is.finite(out)), all(out > 0), all(out < 1))
  out
}
# Sudaro galutines abiejų lyčių mirtingumo prognozes pagal scenarijų.
# s – moterų ir vyrų scenarijaus prognozių sąrašas.
# Grąžina centrinių dažnių, vienerių metų mirties ir išgyvenimo tikimybių matricas.
make_final_scenario <- function(s) {
  f <- join_kannisto(s$F$mx)
  m <- join_kannisto(s$M$mx)
  list(mx_F = f, mx_M = m,
       qx_F = 1 - exp(-f), qx_M = 1 - exp(-m),
       px_F = exp(-f), px_M = exp(-m))
}
mortality_scenarios <- list(
  LT0 = make_final_scenario(scenario_0),
  LT1 = make_final_scenario(scenario_1),
  LT15 = make_final_scenario(scenario_15))
mx_F_final <- mortality_scenarios$LT1$mx_F
mx_M_final <- mortality_scenarios$LT1$mx_M
px_F_final <- mortality_scenarios$LT1$px_F
px_M_final <- mortality_scenarios$LT1$px_M

# Kannisto patikra: 93–99 metų amžiaus įverčiai lyginami su stebėtais mirtingumo dažniais.
val_F <- kannisto.predict(fit_K$female$coefficients, ages = 93:99)
val_M <- kannisto.predict(fit_K$male$coefficients, ages = 93:99)
kannisto_validation <- data.frame(Age = 93:99,
  Observed_F = period_F$mx[14:20], Predicted_F = as.numeric(val_F),
  Observed_M = period_M$mx[14:20], Predicted_M = as.numeric(val_M))

# ---- Kannisto parametrų jautrumas ir mirtingumo gerėjimo tempai ----
# Kannisto nuolydis papildomai įvertinamas trims penkerių metų laikotarpiams.
# Įvertina Kannisto nuolydį ir ekstrapoliacijos paklaidas pasirinktu laikotarpiu.
# start_year, end_year – laikotarpio pradžios ir pabaigos metai.
# Grąžina lentelę su laikotarpiu, nuolydžio įverčiu ir abiejų lyčių RMSE.
kannisto_period_test <- function(start_year, end_year) {
  pF <- period_mx("Female", start_year:end_year)
  pM <- period_mx("Male", start_year:end_year)
  model <- cokannisto.estimate(mxM = pM$mx[1:13], mxF = pF$mx[1:13],
                               ages = 80:92, fitted = TRUE)
  predF <- kannisto.predict(model$female$coefficients, ages = 93:99)
  predM <- kannisto.predict(model$male$coefficients, ages = 93:99)
  data.frame(Period = paste0(start_year, "-", end_year),
             d = as.numeric(model$female$coefficients["d"]),
             RMSE_F = sqrt(mean((pF$mx[14:20] - predF)^2)),
             RMSE_M = sqrt(mean((pM$mx[14:20] - predM)^2)))
}
kannisto_sensitivity <- bind_rows(
  kannisto_period_test(2010, 2014),
  kannisto_period_test(2015, 2019),
  kannisto_period_test(2020, 2024))
export_table(kannisto_sensitivity,
          "Kannisto_parametrai.csv")

# Istorinių ir prognozuojamų mirtingumo gerėjimo tempų
# palyginimas taikant vienodus fiksuotus amžiaus svorius
# ir logaritmines tendencijas.

age_groups <- list(
  "0-19" = 0:19,
  "20-39" = 20:39,
  "40-59" = 40:59,
  "60-79" = 60:79,
  "80-92" = 80:92
)

historical_years <- 1995:2019
projected_years <- 2025:2044

estimate_improvement <- function(mx, years) {
  stopifnot(
    length(mx) == length(years),
    all(is.finite(mx)),
    all(mx > 0)
  )
  
  slope <- unname(coef(lm(log(mx) ~ years))[2])
  
  100 * (1 - exp(slope))
}

trend_comparison <- bind_rows(
  lapply(c("F", "M"), function(sex) {
    
    D <- if (sex == "F") D_F else D_M
    E <- if (sex == "F") E_F else E_M
    
    projected <- scenario_1[[sex]]$mx
    
    bind_rows(lapply(names(age_groups), function(group) {
      
      ages <- as.character(age_groups[[group]])
      
      D_hist <- D[
        ages, as.character(historical_years),
        drop = FALSE
      ]
      
      E_hist <- E[
        ages, as.character(historical_years),
        drop = FALSE
      ]
      
      stopifnot(all(E_hist > 0))
      
      weights <- rowSums(E_hist)
      weights <- weights / sum(weights)
      
      historical_mx <- colSums(
        sweep(D_hist / E_hist, 1, weights, "*")
      )
      
      projected_mx <- colSums(
        sweep(
          projected[
            ages, as.character(projected_years),
            drop = FALSE
          ],
          1, weights, "*"
        )
      )
      
      data.frame(
        Sex = if (sex == "F") "Moterys" else "Vyrai",
        Age_group = group,
        
        Historical_1995_2019_pct =
          estimate_improvement(
            historical_mx,
            historical_years
          ),
        
        Projected_2025_2044_pct =
          estimate_improvement(
            projected_mx,
            projected_years
          )
      )
    }))
  })
)

export_table(
  trend_comparison,
  "mirtingumo_gerejimo_tempai.csv"
)

# ---- Magistrinio darbo grafikai ----


historical_df <- mx %>%
  filter(Year %in% c(1995, 2010, 2024), Age_num %in% 0:99) %>%
  transmute(Year = factor(Year), Age = Age_num, Female, Male) %>%
  pivot_longer(c(Female, Male), names_to = "Sex", values_to = "mx") %>%
  mutate(Sex = factor(Sex, levels = c("Female", "Male"),
                      labels = c("Moterys", "Vyrai"))) %>%
  filter(is.finite(mx), mx > 0)

p_hist <- ggplot(historical_df, aes(Age, log(mx), colour = Year)) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~Sex, ncol = 2) +
  scale_colour_manual(values = c("1995" = mif_dark, "2010" = mif_mid,
                                 "2024" = mif_light)) +
  scale_y_mif(log(historical_df$mx)) +
  labs(x = "Am\u017eius",
       y = expression(ln(m[x,t])),
       colour = "Metai") +
  theme_mif()

ggsave(file.path(figures_dir, "04_istorinis_mirtingumas.pdf"),
       p_hist, width = 6.4, height = 4, device = cairo_pdf)

bx_df <- bind_rows(data.frame(Age = ages_plc, bx = PLC_F$bx[, 1], Sex = "Moterys"),
                   data.frame(Age = ages_plc, bx = PLC_M$bx[, 1], Sex = "Vyrai"))
p_bx <- ggplot(bx_df, aes(Age, bx)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_vline(xintercept = 92.5, linetype = "dotted") +
  geom_line(colour = mif_dark, linewidth = 0.8) +
  facet_wrap(~Sex, ncol = 2) +
  scale_y_mif(c(bx_df$bx, 0)) +
  labs(x = "Am\u017eius", y = expression(b[x])) + theme_mif()
ggsave(file.path(figures_dir, "01_bx_poisson_lee_carter.pdf"),
       p_bx, width = 6.4, height = 3.7, device = cairo_pdf)

kt_df <- bind_rows(
  data.frame(Year = years_plc, kt = kt_F, Sex = "Moterys", Period = "Istorija"),
  data.frame(Year = future_years, kt = kt_F_future, Sex = "Moterys", Period = "RW su poslinkiu"),
  data.frame(Year = years_plc, kt = kt_M, Sex = "Vyrai", Period = "Istorija"),
  data.frame(Year = future_years, kt = kt_M_future, Sex = "Vyrai", Period = "RW su poslinkiu"))
p_kt <- ggplot(kt_df, aes(Year, kt, linetype = Period)) +
  geom_line(linewidth = 0.85) + facet_wrap(~Sex, ncol = 2) +
  scale_y_mif(kt_df$kt) +
  labs(x = "Metai", y = expression(k[t]), linetype = NULL) + theme_mif()
ggsave(file.path(figures_dir, "01_kt_arima_prognoze.pdf"),
       p_kt, width = 6.4, height = 3.7, device = cairo_pdf)

# Paruošia Lee–Carter ir Kannisto modelių sujungimo grafiko duomenis.
# M – galutinė mirtingumo dažnių matrica; sex – lyties pavadinimas.
# Grąžina lentelę su 2025, 2050 ir 2075 m. abiejų modelių dažniais.
join_plot_data <- function(M, sex) {
  bind_rows(lapply(c(2025, 2050, 2075), function(y) {
    yr <- as.character(y)
    m92 <- M["92", yr]
    c0 <- (m92 / (1 - m92)) * exp(-92 * d_hat)
    bind_rows(
      data.frame(Age = 80:92, mx = as.numeric(M[as.character(80:92), yr]),
                 Year = yr, Sex = sex, Model = "Puasono LC"),
      data.frame(Age = 92:110, mx = kannisto(92:110, c0, d_hat),
                 Year = yr, Sex = sex, Model = "Kannisto"))
  }))
}
join_df <- bind_rows(join_plot_data(mx_F_final, "Moterys"),
                     join_plot_data(mx_M_final, "Vyrai"))
p_join <- ggplot(
  join_df,
  aes(Age, mx, colour = Year, linetype = Model,
      group = interaction(Year, Model))
) +
  geom_line(linewidth = 0.85) +
  geom_vline(xintercept = 92.5, linetype = "dotted") +
  facet_wrap(~Sex, ncol = 2) +
  scale_colour_manual(
    values = c(
      "2025" = mif_dark,
      "2050" = mif_mid,
      "2075" = mif_light
    )
  ) +
  scale_linetype_manual(
    values = c(
      "Puasono LC" = "solid",
      "Kannisto" = "dashed"
    ),
    name = "Modelis"
  ) +
  scale_y_log_mif(join_df$mx) +
  labs(
    x = "Amžius",
    y = "Centrinis mirtingumo dažnis",
    colour = "Metai"
  ) +
  guides(
    colour = guide_legend(
      override.aes = list(linetype = "solid"), order = 1
    ),
    linetype = guide_legend(order = 2, override.aes = list(colour = mif_dark))
  ) +
  theme_mif() + theme(legend.box = "vertical")
ggsave(
  file.path(figures_dir, "03_poisson_kannisto_sujungimas.pdf"),
  p_join,
  width = 6.4,
  height = 4.5,
  device = cairo_pdf
)

prob_data <- bind_rows(lapply(names(mortality_scenarios), function(sc) {
  obj <- mortality_scenarios[[sc]]
  bind_rows(lapply(c("F", "M"), function(sx) {
    q <- obj[[paste0("qx_", sx)]]
    bind_rows(lapply(c(40, 65, 85), function(age) {
      data.frame(Year = future_years, Death_probability_pct = 100 * q[as.character(age), ],
                 Age = paste0(age, " m."),
                 Sex = if (sx == "F") "Moterys" else "Vyrai",
                 Scenario = c(LT0 = "0 %", LT1 = "1 %", LT15 = "1,5 %")[[sc]])
    }))
  }))
}))
prob_data$Scenario <- factor(prob_data$Scenario, levels = c("0 %", "1 %", "1,5 %"))
prob_data$Age <- factor(prob_data$Age, levels = c("40 m.", "65 m.", "85 m."))

p_prob <- ggplot(
  prob_data,
  aes(
    Year,
    Death_probability_pct,
    colour = Sex,
    linetype = Scenario,
    group = interaction(Sex, Scenario)
  )
) +
  geom_vline(
    xintercept = 2044,
    linetype = "dotted",
    colour = "#888888"
  ) +
  geom_line(
    data = subset(prob_data, Scenario != "1 %"),
    linewidth = 0.75
  ) +
  geom_line(
    data = subset(prob_data, Scenario == "1 %"),
    linewidth = 1.1
  ) +
  facet_wrap(
    ~Age,
    scales = "free_y",
    ncol = 1
  ) +
  scale_x_continuous(
    breaks = c(2025, 2044, 2060, 2075)
  ) +
  scale_y_mif_free(prob_data$Death_probability_pct, prob_data$Age) +
  scale_colour_manual(
    values = c(
      "Moterys" = mif_mid,
      "Vyrai" = mif_dark
    )
  ) +
  scale_linetype_manual(
    values = c(
      "0 %" = "dotted",
      "1 %" = "solid",
      "1,5 %" = "dashed"
    ),
    breaks = c("0 %", "1 %", "1,5 %")
  ) +
  labs(
    x = "Metai",
    y = "Vienerių metų mirties tikimybė (%)",
    colour = "Lytis",
    linetype = "Scenarijus"
  ) +
  theme_mif() +
  guides(
    colour = guide_legend(
      override.aes = list(linetype = "solid"),
      order = 1
    ),
    linetype = guide_legend(order = 2)
  ) + theme(legend.box = "vertical")

ggsave(
  file.path(
    figures_dir,
    "05_mirtingumo_scenariju_tikimybes.pdf"
  ),
  p_prob,
  width = 6.8,
  height = 7.5,
  device = cairo_pdf
)

# ---- Pereinamojo laikotarpio svoris ir gerėjimo tempai ----
weight_data <- data.frame(Year = c(2024L, future_years), Weight = c(0, weight))
p_weight <- ggplot(weight_data, aes(Year, Weight)) +
  geom_line(colour = mif_dark, linewidth = 0.9) +
  geom_vline(xintercept = 2044, linetype = "dotted", colour = "grey50") +
  scale_x_continuous(breaks = c(2024, 2034, 2044, 2055, 2065, 2075)) +
  scale_y_continuous(breaks = seq(0, 1, 0.25)) +
  labs(x = "Metai", y = expression(omega[t])) + theme_mif()
save_plot(p_weight, "02_mirtingumo_gerejimo_svoris.pdf")

improvement_scenarios <- list(`0 %` = scenario_0, `1 %` = scenario_1,
                              `1,5 %` = scenario_15)
improvement_plot_data <- bind_rows(lapply(names(improvement_scenarios), function(sc) {
  bind_rows(lapply(c("F", "M"), function(sex) {
    data.frame(Year = future_years,
               Improvement = 100 * as.numeric(improvement_scenarios[[sc]][[sex]]$improvement["65", ]),
               Sex = if (sex == "F") "Moterys" else "Vyrai", Scenario = sc) 
  }))
}))
improvement_plot_data$Scenario <- factor(improvement_plot_data$Scenario,
                                         levels = c("0 %", "1 %", "1,5 %"))
p_improvement <- ggplot(
  improvement_plot_data,
  aes(Year, Improvement,
      colour = Scenario,
      linetype = Scenario)
) +
  geom_vline(
    xintercept = 2044,
    linetype = "dotted",
    colour = "grey50"
  ) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~Sex) +
  scale_x_continuous(
    breaks = c(2025, 2034, 2044, 2060, 2075)
  ) +
  scale_y_mif(improvement_plot_data$Improvement) +
  scale_colour_manual(
    values = c(
      "0 %" = "#1C86EE",
      "1 %" = mif_dark,
      "1,5 %" = mif_mid
    ),
    breaks = c("0 %", "1 %", "1,5 %")
  ) +
  scale_linetype_manual(
    values = c(
      "0 %" = "dotted",
      "1 %" = "solid",
      "1,5 %" = "dashed"
    ),
    breaks = c("0 %", "1 %", "1,5 %")
  ) +
  labs(
    x = "Metai",
    y = "Metinis mirtingumo gerėjimo tempas (%)",
    colour = "Scenarijus",
    linetype = "Scenarijus"
  ) +
  theme_mif()

save_plot(
  p_improvement,
  "02_mirtingumo_gerejimo_scenarijai.pdf",
  width = 7.2
)

# ---- Mirtingumo prognozės gyventojų projekcijai ----
project$mortality <- list(scenarios = mortality_scenarios)
export_table(data.frame(Age = 93:99,
                     Female = as.numeric(PLC_F$bx[94:100, 1]),
                     Male = as.numeric(PLC_M$bx[94:100, 1])),
          "PLC_bx_parametrai.csv")

message("Mirtingumo modeliavimas baigtas.")

# Grafikų patikra.
required_figures <- c("04_istorinis_mirtingumas.pdf",
  "01_poisson_lc_nuokrypio_liekanos.pdf",
  "01_kt_arima_prognoze.pdf",
  "05_mirtingumo_scenariju_tikimybes.pdf",
  "01_bx_poisson_lee_carter.pdf",
  "03_poisson_kannisto_sujungimas.pdf",
  "02_mirtingumo_gerejimo_svoris.pdf",
  "02_mirtingumo_gerejimo_scenarijai.pdf")
missing_figures <- required_figures[!file.exists(file.path(figures_dir, required_figures))]
if (length(missing_figures)) stop("Truksta grafiku: ", paste(missing_figures, collapse = ", "))