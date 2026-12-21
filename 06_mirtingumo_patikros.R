# Papildomi mirtingumo modelių palyginimai ir jautrumo analizė.
# Atskiros vietinės aplinkos apsaugo vienodai pavadintus modelio parametrus.

# ---- Puasono Lee–Carter glodinimo patikra ----
local({
  # Delwarde, Denuit ir Eilers (2007), https://doi.org/10.1177/1471082X0600700103.
  # Baudos parametras parenkamas tik mokymo laikotarpio viduje.

  ages_fit <- 0:99
  ages_eval <- 0:92                 # šiuos amžius prognozuoja PLC dalis
  hist_years <- 1995:2024
  train_ends <- c(2009L, 2014L, 2019L)
  test_horizon <- 5L
  inner_validation_years <- 3L
  lambda_grid <- c(0.1, 1, 10, 100, 1000, 10000)

  age_groups <- list(
    `0-19` = 0:19,
    `20-39` = 20:39,
    `40-59` = 40:59,
    `60-79` = 60:79,
    `80-92` = 80:92
  )

  hmd_D <- read_hmd_table("Deaths_1x1.txt")
  hmd_E <- read_hmd_table("Exposures_1x1.txt")

  inputs <- list(
    Moterys = list(D = hmd_matrix(hmd_D, "Female", ages_fit, hist_years),
                   E = hmd_matrix(hmd_E, "Female", ages_fit, hist_years)),
    Vyrai   = list(D = hmd_matrix(hmd_D, "Male", ages_fit, hist_years),
                   E = hmd_matrix(hmd_E, "Male", ages_fit, hist_years))
  )

  for (sx in names(inputs)) {
    D <- inputs[[sx]]$D; E <- inputs[[sx]]$E
    if (any(!is.finite(D)) || any(D < 0) ||
        any(!is.finite(E)) || any(E <= 0))
      stop(sx, ": negaliojantys HMD mirčių arba ekspozicijų duomenys")
  }

  # ---- Puasono Lee–Carter ir laiko indekso prognozė ----

  lc_model <- StMoMo::lc(link = "log", const = "sum")

  # Įvertina Puasono Lee–Carter modelį ir normalizuoja parametrus.
  # D, E – mirčių skaičių ir ekspozicijų matricos.
  # Grąžina amžiaus parametrus ax, bx ir laiko indeksą kt.
  fit_plc <- function(D, E) {
    yrs <- as.integer(colnames(D))
    fit <- StMoMo::fit(
      lc_model, Dxt = D, Ext = E,
      ages = as.integer(rownames(D)), years = yrs,
      verbose = FALSE
    )
    b <- as.numeric(fit$bx[, 1])
    k <- as.numeric(fit$kt[1, ])
    a <- as.numeric(fit$ax)
    if (any(!is.finite(c(a, b, k))) || abs(sum(b)) < 1e-10)
      stop("PLC įverčiai negalioja arba b_x suma beveik nulinė")
    # Skaitinis normalizavimas: sum_x b_x = 1, sum_t k_t = 0.
    bs <- sum(b)
    b <- b / bs; k <- k * bs
    km <- mean(k)
    a <- a + b * km
    k <- k - km
    list(ax = a, bx = b, kt = k)
  }

  # Prognozuoja mirtingumo dažnius, taikant atsitiktinį klaidžiojimą su poslinkiu.
  # fit_obj – modelio parametrai, h – prognozės horizontas.
  # age_names, year_names – amžių ir prognozės metų žymos.
  # Grąžina prognozuotų mirtingumo dažnių matricą.
  forecast_rates <- function(fit_obj, h, age_names, year_names) {
    kt_fit <- forecast::Arima(
      as.numeric(fit_obj$kt), order = c(0, 1, 0), include.drift = TRUE
    )
    k_future <- as.numeric(forecast::forecast(kt_fit, h = h)$mean)
    log_rates <- outer(as.numeric(fit_obj$bx), k_future)
    log_rates <- sweep(log_rates, 1L, as.numeric(fit_obj$ax), "+")
    rates <- exp(log_rates)
    dimnames(rates) <- list(age_names, as.character(year_names))
    if (any(!is.finite(rates)) || any(rates <= 0))
      stop("Gautos netinkamos mirtingumo prognozės")
    rates
  }

  # ---- Baudžiamasis Puasono tikėtinumas ----
  # Funkcija, kurios minimumo ieškoma:
  #   -ell(a,b,k) + lambda/2 * sum_x [Delta^2(n_ages*b_x)]^2.
  # Poisson vidurkis mu_x,t = E_x,t * exp(a_x + b_x*k_t).
  # Apribojimai sum_x b_x = 1 ir sum_t k_t = 0 įgyvendinti parametrizavimu.
  # Daugiklis n_ages tik keičia lambda mastelį, ne patį glodumo kriterijų.
  # Optimizuojama visa a, b, k parametrų aibė, ne vien po fakto glodinami b.

  # Įvertina Puasono Lee–Carter modelį su bx glodumo bauda.
  # D, E – mirčių ir ekspozicijų matricos, lambda – baudos parametras.
  # start_fit – pradiniai modelio įverčiai, maxit – didžiausias optimizavimo iteracijų skaičius.
  # Grąžina parametrų sąrašą; kai lambda > 0, taip pat optimizavimo informaciją.
  penalized_plc <- function(D, E, lambda, start_fit, maxit = 1200L) {
    if (lambda < 0 || !is.finite(lambda)) stop("Negaliojantis lambda")
    if (lambda == 0) return(start_fit)

    na <- nrow(D); nt <- ncol(D)
    stopifnot(na >= 3L, nt >= 3L, identical(dim(D), dim(E)))
    scale <- max(1, sum(D))
    init <- c(start_fit$ax,
              start_fit$bx[seq_len(na - 1L)],
              start_fit$kt[seq_len(nt - 1L)])

    # Atkuria visus modelio parametrus iš laisvųjų parametrų vektoriaus z.
    # Grąžina a, b ir k vektorius, tenkinančius identifikavimo apribojimus.
    unpack <- function(z) {
      a <- z[seq_len(na)]
      b0 <- z[na + seq_len(na - 1L)]
      k0 <- z[(2L * na - 1L) + seq_len(nt - 1L)]
      b <- c(b0, 1 - sum(b0))
      k <- c(k0, -sum(k0))
      list(a = a, b = b, k = k)
    }

    # Apskaičiuoja masteliu perskaičiuotą baudos funkciją ir jos gradientą.
    # z – laisvųjų parametrų vektorius; grąžina funkcijos reikšmę f ir gradientą g.
    objective_gradient <- function(z) {
      p <- unpack(z)
      rate_log <- outer(p$b, p$k)
      rate_log <- sweep(rate_log, 1L, p$a, "+")
      if (any(!is.finite(rate_log)) || max(rate_log) > 30 || min(rate_log) < -100) {
        # Draudžiame nestabilią sritį; nuo pradinio PLC įverčio paprastai nenutolstama.
        return(list(f = 1e100, g = rep(0, length(z))))
      }
      mu <- E * exp(rate_log)
      residual <- mu - D
      d2 <- diff(na * p$b, differences = 2L)
      penalty <- 0.5 * lambda * sum(d2^2)
      nll <- sum(mu - D * rate_log) + penalty

      ga <- rowSums(residual)
      gb <- as.numeric(residual %*% p$k)
      gk <- as.numeric(crossprod(p$b, residual))

      # D2^T D2 b (antrosios skirtumų matricos gradientas).
      rough_grad <- numeric(na)
      ii <- seq_along(d2)
      rough_grad[ii] <- rough_grad[ii] + d2
      rough_grad[ii + 1L] <- rough_grad[ii + 1L] - 2 * d2
      rough_grad[ii + 2L] <- rough_grad[ii + 2L] + d2
      gb <- gb + lambda * na * rough_grad

      # Paskutiniai b ir k lygūs neigiamai kitų sumai (+1 b atveju).
      g <- c(ga, gb[seq_len(na - 1L)] - gb[na],
             gk[seq_len(nt - 1L)] - gk[nt])
      list(f = nll / scale, g = g / scale)
    }

    # Funkcija ir gradientas analitiniai.
    fit <- stats::optim(
      par = init,
      fn = function(z) objective_gradient(z)$f,
      gr = function(z) objective_gradient(z)$g,
      method = "L-BFGS-B",
      control = list(maxit = maxit, factr = 1e6, pgtol = 1e-9)
    )

    if (fit$convergence != 0L || !is.finite(fit$value)) {
      stop("Baudžiamasis PLC nepasiekė konvergencijos (lambda=", lambda,
           ", kodas=", fit$convergence, "). Neinterpretuok rezultatų.")
    }
    p <- unpack(fit$par)
    if (any(!is.finite(c(p$a, p$b, p$k))) ||
        abs(sum(p$b) - 1) > 1e-8 || abs(mean(p$k)) > 1e-8)
      stop("Netinkami baudžiamojo PLC parametrai")
    list(ax = p$a, bx = p$b, kt = p$k,
         lambda = lambda, convergence = fit$convergence,
         objective = fit$value)
  }

  # Pagrindinis kriterijus: Poisson deviance / ląstelių skaičius.
  # Papildomai RMSE ir MAE logaritmuotuose mirtingumo dažniuose.
  # Logaritminėms prognozavimo paklaidoms naudojama max(D, 0,5)/E.
  # Papildomai fiksuojamas nulinių mirčių skaičius.

  # Parenka baudos parametrą pagal vidinio retrospektyvinio testo Puasono nuokrypį.
  # D_train, E_train – mokymo imties matricos; sex – lytis, end_year – mokymo pabaiga.
  # Grąžina pasirinktą lambda ir kandidatų vertinimo lentelę.
  choose_lambda_inside_training <- function(D_train, E_train, sex, end_year) {
    yrs <- as.integer(colnames(D_train))
    inn_end <- max(yrs) - inner_validation_years
    inner_train <- as.character(yrs[yrs <= inn_end])
    inner_test <- as.character(yrs[yrs > inn_end])
    if (length(inner_train) < 10L)
      stop("Per mažai duomenų vidiniam lambda parinkimui")

    D_in <- D_train[, inner_train, drop = FALSE]
    E_in <- E_train[, inner_train, drop = FALSE]
    raw <- fit_plc(D_in, E_in)
    rows <- vector("list", length(lambda_grid))

    for (j in seq_along(lambda_grid)) {
      lam <- lambda_grid[j]
      # Jei vienas konkretus penalizavimo stiprumas nesukonverguoja,
      # jo nepasirenkame, tačiau leidžiame įvertinti kitus stiprumus.
      candidate <- tryCatch({
        penal <- penalized_plc(D_in, E_in, lam, start_fit = raw)
        pred <- forecast_rates(penal, length(inner_test),
                               rownames(D_in), inner_test)
        accuracy <- score_mortality_rates(D_train[, inner_test, drop = FALSE],
                                E_train[, inner_test, drop = FALSE],
                                pred, ages_eval)
        list(value = accuracy$Poisson_deviance_vienam_langeliui, status = "OK")
      }, error = function(e) {
        warning("Lambda=", lam, "; ", sex, "; ", end_year,
                ": modelis neįvertintas: ", conditionMessage(e))
        list(value = Inf, status = "Nekonvergavo")
      })
      rows[[j]] <- data.frame(Lytis = sex, Mokymo_pabaiga = end_year,
                              Lambda = lam, Vidine_deviacija = candidate$value,
                              Busena = candidate$status)
    }
    table <- dplyr::bind_rows(rows)
    if (!any(is.finite(table$Vidine_deviacija)))
      stop("Neįvertintas nė vienas lambda kandidatas: ", sex, ", ", end_year)
    best <- table$Lambda[which.min(table$Vidine_deviacija)]
    list(lambda = best, candidates = table)
  }

  # ---- Penkerių metų retrospektyviniai testai ----

  methods <- c("PLC_neglodintas", "PLC_po_prognozes_glodinimo", "PLC_bx_penalizuotas")
  test_rows <- list()
  cv_rows <- list()
  group_rows <- list()
  bx_rows <- list()

  for (sex in names(inputs)) {
    D_all <- inputs[[sex]]$D
    E_all <- inputs[[sex]]$E

    for (end_year in train_ends) {
      train_years <- as.character(hist_years[hist_years <= end_year])
      test_years <- as.character((end_year + 1L):(end_year + test_horizon))
      cat("\nLYTIS: ", sex, "; mokymas iki ", end_year,
          "; testas ", test_years[1L], "–", tail(test_years, 1L), "\n", sep = "")

      D_tr <- D_all[, train_years, drop = FALSE]
      E_tr <- E_all[, train_years, drop = FALSE]
      D_te <- D_all[, test_years, drop = FALSE]
      E_te <- E_all[, test_years, drop = FALSE]

      base <- fit_plc(D_tr, E_tr)
      cv <- choose_lambda_inside_training(D_tr, E_tr, sex, end_year)
      cv_rows[[length(cv_rows) + 1L]] <- cv$candidates
      smooth_b <- penalized_plc(D_tr, E_tr, cv$lambda, start_fit = base)

      raw_forecast <- forecast_rates(base, test_horizon,
                                     rownames(D_tr), test_years)
      historical <- plc_fitted_rates(base$ax, base$bx, base$kt,
                                     rownames(D_tr), train_years)
      common <- select_common_spar(historical)
      predicted <- list(
        PLC_neglodintas = raw_forecast,
        PLC_po_prognozes_glodinimo = smooth_mortality_rates(raw_forecast, common$spar),
        PLC_bx_penalizuotas = forecast_rates(smooth_b, test_horizon,
                                              rownames(D_tr), test_years)
      )

      for (method in methods) {
        metrics <- score_mortality_rates(D_te, E_te, predicted[[method]], ages_eval)
        test_rows[[length(test_rows) + 1L]] <- cbind(
          data.frame(Lytis = sex, Mokymo_pabaiga = end_year,
                     Testo_metai = paste0(test_years[1L], "-", tail(test_years, 1L)),
                     Metodas = method,
                     Parinktas_lambda = if (method == "PLC_bx_penalizuotas") cv$lambda else NA_real_),
          metrics
        )
        for (group in names(age_groups)) {
          gmet <- score_mortality_rates(D_te, E_te, predicted[[method]], age_groups[[group]])
          group_rows[[length(group_rows) + 1L]] <- cbind(
            data.frame(Lytis = sex, Mokymo_pabaiga = end_year,
                       Testo_metai = paste0(test_years[1L], "-", tail(test_years, 1L)),
                       Amziaus_grupe = group, Metodas = method), gmet
          )
        }
      }

      for (method in c("PLC_neglodintas", "PLC_bx_penalizuotas")) {
        b <- if (method == "PLC_neglodintas") base$bx else smooth_b$bx
        bx_rows[[length(bx_rows) + 1L]] <- data.frame(
          Lytis = sex, Mokymo_pabaiga = end_year, Metodas = method,
          BX_antruju_skirtumu_kvadratu_suma = sum(diff(b, differences = 2L)^2),
          BX_neigiamu_amziu_skaicius = sum(b < 0),
          Lambda = if (method == "PLC_bx_penalizuotas") cv$lambda else 0
        )
      }
    }
  }

  results <- dplyr::bind_rows(test_rows)
  cv_results <- dplyr::bind_rows(cv_rows)
  groups <- dplyr::bind_rows(group_rows)
  bx_roughness <- dplyr::bind_rows(bx_rows)

  # 2020–2024 m. testas nagrinėjamas atskirai nuo
  # 2010–2019 m. testų.
  results$Periodas <- ifelse(results$Mokymo_pabaiga == 2019L,
                             "2020-2024_COVID", "2010-2019_iki_COVID")
  summary <- results |>
    dplyr::group_by(Lytis, Periodas, Metodas) |>
    dplyr::summarise(
      N_langai = dplyr::n(),
      Vidutine_Poisson_deviacija = mean(Poisson_deviance_vienam_langeliui),
      Vidutine_RMSE_logmx = mean(RMSE_logmx),
      Vidutine_MAE_logmx = mean(MAE_logmx),
      .groups = "drop"
    ) |>
    dplyr::arrange(Lytis, Periodas, Vidutine_Poisson_deviacija)

  project$smoothing_tests <- results
})

# ---- Whittaker–Henderson glodinimo patikra ----
local({
  # Ramonat ir Kaufhold (2018), A Practitioner's Guide to Statistical Mortality Graduation.
  # https://www.soa.org/globalassets/assets/files/resources/tables-calcs-tools/2018-stat-mort-graduation.pdf

  ages_fit <- 0:99L
  ages_smooth <- mortality_smooth_ages
  ages_eval <- 0:92L
  hist_years <- 1995:2024L
  train_ends <- c(2009L, 2014L, 2019L)
  test_horizon <- 5L
  inner_validation_years <- 3L
  lambda_grid <- c(0, 0.01, 0.1, 1, 10, 100, 1000)
  method_wh <- "WH_pries_LC_SVD"
  method_lc_raw <- "LC_SVD_neglodintas"

  age_groups <- list(
    `0-19` = 0:19, `20-39` = 20:39, `40-59` = 40:59,
    `60-79` = 60:79, `80-92` = 80:92
  )

  raw_D <- read_hmd_table("Deaths_1x1.txt")
  raw_E <- read_hmd_table("Exposures_1x1.txt")
  inputs <- list(
    Moterys = list(D = hmd_matrix(raw_D, "Female", ages_fit, hist_years), E = hmd_matrix(raw_E, "Female", ages_fit, hist_years)),
    Vyrai = list(D = hmd_matrix(raw_D, "Male", ages_fit, hist_years), E = hmd_matrix(raw_E, "Male", ages_fit, hist_years))
  )
  for (sx in names(inputs)) {
    D <- inputs[[sx]]$D; E <- inputs[[sx]]$E
    if (!identical(dimnames(D), dimnames(E)) || any(!is.finite(D)) ||
        any(D < 0) || any(!is.finite(E)) || any(E <= 0))
      stop(sx, ": netinkami HMD mirciu / ekspoziciju duomenys")
  }

  # ---- Whittaker–Henderson glodinimas ----
  # Kiekvienais metais minimizuojama:
  #   SUM_x w_x (log(m_x) - z_x)^2 + lambda SUM_x (Delta^2 z_x)^2.
  # y = log(D/E), o nulinių mirčių atveju naudojama log(0,5/E).
  # Svoriai proporcingi D+0,5 ir normuojami, kad jų suma būtų lygi
  # glodinamų amžių skaičiui (SOA, 2018, Whittaker–Henderson skyrius).
  # Glodintos WH kreivės įvertinamos atskirai kiekvieniems kalendoriniams metams.
  # Amžiai už mortality_smooth_ages intervalo neglodinami, kaip ir
  # pagrindiniame po prognozavimo taikomo glodinimo variante.

  n_smooth <- length(ages_smooth)
  D2 <- matrix(0, nrow = n_smooth - 2L, ncol = n_smooth)
  for (i in seq_len(n_smooth - 2L)) D2[i, i:(i + 2L)] <- c(1, -2, 1)
  K <- crossprod(D2)

  # Glodina logaritmuotus mirtingumo dažnius Whittaker–Henderson metodu.
  # D_train, E_train – mokymo imties matricos, lambda – glodinimo parametras.
  # Grąžina logaritmuotų dažnių matricą; kai lambda = 0, dažniai neglodinami.
  wh_log_rates <- function(D_train, E_train, lambda) {
    if (!identical(dimnames(D_train), dimnames(E_train)) ||
        !is.finite(lambda) || lambda < 0) stop("Neteisingi WH parametrai")

    raw_log <- log(ifelse(D_train > 0, D_train, 0.5) / E_train)
    if (any(!is.finite(raw_log))) stop("Neteisingi istoriniai log(m_x,t)")
    result <- raw_log
    ix <- match(as.character(ages_smooth), rownames(D_train))
    if (anyNA(ix)) stop("Truksta WH glodinamu amziu")

    for (j in seq_len(ncol(D_train))) {
      w <- pmax(D_train[ix, j], 0) + 0.5
      w <- n_smooth * w / sum(w)
      if (lambda > 0) {
        A <- diag(w, n_smooth) + lambda * K
        result[ix, j] <- as.numeric(solve(A, w * raw_log[ix, j]))
      }
    }
    dimnames(result) <- dimnames(D_train)
    result
  }

  # log(m_x,t) = a_x + b_x k_t + e_x,t.
  # SVD taikomas tik atitinkamo mokymo laikotarpio duomenims.
  # Identifikacija: SUM_x b_x=1 ir SUM_t k_t=0.

  # Įvertina klasikinio Lee–Carter modelio parametrus SVD metodu.
  # log_rates – logaritmuotų mirtingumo dažnių matrica.
  # Grąžina normalizuotus ax, bx ir kt parametrus.
  fit_lc_svd <- function(log_rates) {
    if (!is.matrix(log_rates) || any(!is.finite(log_rates)))
      stop("Klasikiniam LC reikalinga baigtine log(m) matrica")
    ax <- rowMeans(log_rates)
    centered <- sweep(log_rates, 1L, ax, "-")
    decomp <- svd(centered, nu = 1L, nv = 1L)
    b <- as.numeric(decomp$u[, 1L]); k <- as.numeric(decomp$d[1L] * decomp$v[, 1L])
    bsum <- sum(b)
    if (abs(bsum) < 1e-8) stop("SVD b_x suma beveik nuline: reikia perziureti LC identifikavima")
    b <- b / bsum; k <- k * bsum
    km <- mean(k)
    ax <- ax + b * km
    k <- k - km
    names(ax) <- names(b) <- rownames(log_rates)
    names(k) <- colnames(log_rates)
    list(ax = ax, bx = b, kt = k)
  }

  # Prognozuoja klasikinio Lee–Carter modelio mirtingumo dažnius.
  # model – įvertinti parametrai, years_future – prognozės metai.
  # Grąžina mirtingumo dažnių matricą pagal amžių ir metus.
  forecast_lc <- function(model, years_future) {
    fit_k <- forecast::Arima(as.numeric(model$kt), order = c(0, 1, 0), include.drift = TRUE)
    k_fc <- as.numeric(forecast::forecast(fit_k, h = length(years_future))$mean)
    log_pred <- sweep(outer(model$bx, k_fc), 1L, model$ax, "+")
    rates <- exp(log_pred)
    dimnames(rates) <- list(names(model$ax), as.character(years_future))
    if (any(!is.finite(rates)) || any(rates <= 0)) stop("Negaliojancios prognozes")
    rates
  }

  # Puasono nuokrypis vertinamas pagal išorinio testo faktinius D ir E.
  # Logaritminėms RMSE ir MAE naudojama max(D, 0,5)/E.

  # ---- Vidinė lambda atranka ----
  # Vidinis testas apima paskutinius trejus mokymo laikotarpio metus.
  # Išorinių testų (2010–2014, 2015–2019, 2020–2024 m.) duomenys
  # lambda parinkimui nenaudojami. Kriterijus – Puasono nuokrypis.

  # Parenka Whittaker–Henderson glodinimo parametrą vidiniame teste.
  # D_train, E_train – mokymo imties matricos, sex – lytis, outer_end – mokymo pabaiga.
  # Grąžina pasirinktą lambda ir kandidatų vertinimo lentelę.
  select_lambda <- function(D_train, E_train, sex, outer_end) {
    years <- as.integer(colnames(D_train))
    cutoff <- max(years) - inner_validation_years
    yrs_inner_train <- as.character(years[years <= cutoff])
    yrs_inner_test <- as.character(years[years > cutoff])
    if (length(yrs_inner_train) < 10L) stop("Per trumpa vidine mokymo imtis")

    D_in <- D_train[, yrs_inner_train, drop = FALSE]
    E_in <- E_train[, yrs_inner_train, drop = FALSE]
    rows <- lapply(lambda_grid, function(lam) {
      tryCatch({
        z <- wh_log_rates(D_in, E_in, lam)
        model <- fit_lc_svd(z)
        fc <- forecast_lc(model, yrs_inner_test)
        m <- score_mortality_rates(D_train[, yrs_inner_test, drop = FALSE],
                         E_train[, yrs_inner_test, drop = FALSE], fc, ages_eval)
        data.frame(Lytis = sex, Mokymo_pabaiga = outer_end, Lambda = lam,
                   Vidine_Poisson_deviacija = m$Poisson_deviance_vienam_langeliui,
                   Busena = "OK")
      }, error = function(e) {
        warning("WH lambda=", lam, ", ", sex, ", ", outer_end, ": ", conditionMessage(e))
        data.frame(Lytis = sex, Mokymo_pabaiga = outer_end, Lambda = lam,
                   Vidine_Poisson_deviacija = Inf, Busena = "Nepavyko")
      })
    })
    tab <- dplyr::bind_rows(rows)
    if (!any(is.finite(tab$Vidine_Poisson_deviacija)))
      stop("Neivertintas ne vienas WH lambda kandidatas: ", sex, " / ", outer_end)
    list(best_lambda = tab$Lambda[which.min(tab$Vidine_Poisson_deviacija)], table = tab)
  }

  # Puasono LC rezultatai apskaičiuoti atskirame tyrimo etape.
  # Čia palyginami klasikinio LC variantai su WH glodinimu ir be jo.

  test_rows <- list(); group_rows <- list(); cv_rows <- list()
  for (sex in names(inputs)) {
    D_all <- inputs[[sex]]$D; E_all <- inputs[[sex]]$E
    for (end_year in train_ends) {
      train_years <- as.character(hist_years[hist_years <= end_year])
      test_years <- as.character((end_year + 1L):(end_year + test_horizon))
      D_tr <- D_all[, train_years, drop = FALSE]
      E_tr <- E_all[, train_years, drop = FALSE]
      D_te <- D_all[, test_years, drop = FALSE]
      E_te <- E_all[, test_years, drop = FALSE]
      cat("Testas: ", sex, "; mokymas iki ", end_year,
          "; prognoze ", test_years[1], "–", tail(test_years, 1), "\n", sep = "")

      cv <- select_lambda(D_tr, E_tr, sex, end_year)
      cv_rows[[length(cv_rows) + 1L]] <- cv$table
      # Abiem variantams taikomas tas pats SVD metodas; skiriasi WH glodinimas.
      fitted_wh <- fit_lc_svd(wh_log_rates(D_tr, E_tr, cv$best_lambda))
      fitted_raw <- fit_lc_svd(wh_log_rates(D_tr, E_tr, 0))
      predicted <- list(
        WH_pries_LC_SVD = forecast_lc(fitted_wh, test_years),
        LC_SVD_neglodintas = forecast_lc(fitted_raw, test_years)
      )
      for (method in names(predicted)) {
        scores <- score_mortality_rates(D_te, E_te, predicted[[method]], ages_eval)
        test_rows[[length(test_rows) + 1L]] <- cbind(
          data.frame(Lytis = sex, Mokymo_pabaiga = end_year,
                     Testo_metai = paste0(test_years[1], "-", tail(test_years, 1)),
                     Metodas = method,
                     Parinktas_lambda = if (method == method_wh) cv$best_lambda else NA_real_),
          scores
        )
        for (group in names(age_groups)) {
          m <- score_mortality_rates(D_te, E_te, predicted[[method]], age_groups[[group]])
          group_rows[[length(group_rows) + 1L]] <- cbind(
            data.frame(Lytis = sex, Mokymo_pabaiga = end_year,
                       Testo_metai = paste0(test_years[1], "-", tail(test_years, 1)),
                       Amziaus_grupe = group, Metodas = method), m
          )
        }
      }
    }
  }

  wh_test <- dplyr::bind_rows(test_rows)
  wh_groups <- dplyr::bind_rows(group_rows)
  wh_cv <- dplyr::bind_rows(cv_rows)

  # Tie patys trys išoriniai testai, 2010–2014, 2015–2019 ir 2020–2024 m.
  combined <- dplyr::bind_rows(project$smoothing_tests, wh_test)
  report <- combined %>%
    dplyr::filter(Metodas %in% c("WH_pries_LC_SVD", "PLC_po_prognozes_glodinimo")) %>%
    dplyr::select(Lytis, Testo_metai, Metodas, RMSE_logmx, MAE_logmx,
                  Poisson_deviance_vienam_langeliui)
  report_mean <- report %>%
    dplyr::group_by(Lytis, Metodas) %>%
    dplyr::summarise(dplyr::across(c(RMSE_logmx, MAE_logmx,
                      Poisson_deviance_vienam_langeliui), mean), .groups = "drop") %>%
    dplyr::mutate(Testo_metai = "Vidurkis (2010-2024)", .after = Lytis)
  export_table(dplyr::bind_rows(report, report_mean), "mirtingumo_glodinimo_palyginimas.csv")
})

# ---- Modelio įvertinimo amžiaus ribų patikra ----
local({
  ages_all <- 0:99L
  ages_eval <- 0:92L
  age_variants <- list(PLC_0_92 = 0:92L, PLC_0_99 = 0:99L)
  years_hist <- 1995:2024L
  train_ends <- c(2009L, 2014L, 2019L)
  h <- 5L
  future_years <- 2025:2075L
  sexes <- c(Moterys = "Female", Vyrai = "Male")
  age_groups <- list(
    `0-4` = 0:4,
    `5-19` = 5:19,
    `20-39` = 20:39,
    `40-59` = 40:59,
    `60-79` = 60:79,
    `80-92` = 80:92,
    `65-92` = 65:92
  )

  raw_D <- read_hmd_table("Deaths_1x1.txt")
  raw_E <- read_hmd_table("Exposures_1x1.txt")

  inputs <- lapply(sexes, function(sex) {
    D <- hmd_matrix(raw_D, sex, ages_all, years_hist)
    E <- hmd_matrix(raw_E, sex, ages_all, years_hist)
    if (any(D < 0) || any(E <= 0)) {
      stop("Neigiami mirties skaiciai arba neteigiamos ekspozicijos: ", sex)
    }
    list(D = D, E = E)
  })

  # ---- Puasono Lee–Carter modelis ir atsitiktinis klaidžiojimas ----
  plc <- StMoMo::lc(link = "log", const = "sum")

  # Įvertina Puasono Lee–Carter modelį pasirinktam amžių ir metų intervalui.
  # D_all, E_all – visos mirčių ir ekspozicijų matricos.
  # age_sel, years_train – modelio įvertinimui naudojami amžiai ir metai.
  # Grąžina parametrus, amžius, metus ir įvertinto modelio objektą.
  fit_plc <- function(D_all, E_all, age_sel, years_train) {
    rr <- as.character(age_sel)
    cc <- as.character(years_train)
    D <- D_all[rr, cc, drop = FALSE]
    E <- E_all[rr, cc, drop = FALSE]
    fit <- StMoMo::fit(
      plc, Dxt = D, Ext = E,
      ages = as.integer(age_sel), years = as.integer(years_train),
      verbose = FALSE
    )
    if (!isTRUE(fit$conv)) stop("PLC modelio ivertinimas nekonvergavo")
    ax <- as.numeric(fit$ax)
    bx <- as.numeric(fit$bx[, 1L])
    kt <- as.numeric(fit$kt[1L, ])
    if (length(ax) != length(age_sel) || length(bx) != length(age_sel) ||
        length(kt) != length(years_train) ||
        any(!is.finite(c(ax, bx, kt)))) {
      stop("Netinkami PLC parametrai / dimensijos")
    }
    names(ax) <- rr
    names(bx) <- rr
    names(kt) <- cc
    if (abs(sum(bx) - 1) > 1e-5) stop("Neivykdyta PLC sum(bx)=1 salyga")
    list(ax = ax, bx = bx, kt = kt, ages = age_sel, years = years_train,
         fit = fit)
  }

  # Abiem amžiaus intervalams taikomas tas pats RW su poslinkiu modelis.
  # Mokymo laikotarpio laiko eilutė apima visus kalendorinius metus.
  # Prognozuoja mirtingumo dažnius pagal įvertintą modelį mod.
  # years_forecast – nepertraukiama prognozės metų seka po mokymo laikotarpio.
  # Grąžina prognozuotų dažnių matricą.
  forecast_mx <- function(mod, years_forecast) {
    years_forecast <- as.integer(years_forecast)
    last_year <- max(mod$years)
    if (!identical(years_forecast,
                   seq.int(last_year + 1L, max(years_forecast)))) {
      stop("Prognozes metai turi sudaryti vientisa seka po mokymo metu")
    }
    rw <- forecast::Arima(
      as.numeric(mod$kt), order = c(0, 1, 0),
      include.drift = TRUE, method = "ML"
    )
    k_pred <- as.numeric(forecast::forecast(rw, h = length(years_forecast))$mean)
    log_rates <- sweep(outer(mod$bx, k_pred), 1L, mod$ax, "+")
    mx <- exp(log_rates)
    dimnames(mx) <- list(names(mod$bx), as.character(years_forecast))
    if (any(!is.finite(mx)) || any(mx <= 0)) {
      stop("Neteisingos prognozuotos mirtingumo reiksmes")
    }
    mx
  }

  # Po prognozavimo logaritmuoti m(x,t) glodinami fiksuotu bendro GCV parametru.
  # Lyginant modelio įvertinimo amžiaus ribas, abiem variantams taikoma ta pati taisyklė.

  # ---- Prognozių tikslumo rodikliai ----
  # Vertina prognozes pasirinktame amžių ir metų intervale.
  # D_all, E_all – mirčių ir ekspozicijų matricos, prediction – prognozių matrica.
  # ages, years – vertinami amžiai ir metai.
  # Grąžina Puasono nuokrypio, logaritminių paklaidų ir stebėjimų skaičių lentelę.
  score <- function(D_all, E_all, prediction, ages, years) {
    rr <- as.character(ages)
    cc <- as.character(years)
    D <- D_all[rr, cc, drop = FALSE]
    E <- E_all[rr, cc, drop = FALSE]
    mx <- prediction[rr, cc, drop = FALSE]
    if (!identical(dim(D), dim(mx)) || any(!is.finite(mx)) || any(mx <= 0)) {
      stop("Tikrinimo matricu nesutapimas")
    }
    mu <- E * mx
    # Dev = 2*sum[D*log(D/mu) - D + mu], su 0*log(0/mu)=0.
    positive <- D > 0
    term <- matrix(0, nrow(D), ncol(D))
    term[positive] <- D[positive] * log(D[positive] / mu[positive])
    dev <- 2 * sum(term - D + mu)
    # Logaritminėms RMSE ir MAE naudojama max(D, 0,5)/E.
    obs_mx <- pmax(D, 0.5) / E
    errors <- log(mx) - log(obs_mx)
    data.frame(
      Poisson_deviance_1_last = dev / length(D),
      RMSE_logmx = sqrt(mean(errors^2)),
      MAE_logmx = mean(abs(errors)),
      N_lasteliu = length(D),
      N_nuliniu_mirciu = sum(D == 0)
    )
  }

  # ---- Penkerių metų retrospektyviniai testai ----
  # Mokymas 1995–2009 -> testas 2010–2014
  # Mokymas 1995–2014 -> testas 2015–2019
  # Mokymas 1995–2019 -> testas 2020–2024 (pandemija, atskirai)
  # Pagrindine sprendimo metrika: 2010–2019 m. Poisson deviance.

  rows_tests <- list()
  rows_groups <- list()
  models_final <- list()

  for (sex in names(inputs)) {
    cat("\nLytis: ", sex, "\n", sep = "")
    D <- inputs[[sex]]$D
    E <- inputs[[sex]]$E

    for (train_end in train_ends) {
      train_years <- 1995:train_end
      test_years <- (train_end + 1L):(train_end + h)
      test_period <- paste0(min(test_years), "–", max(test_years))
      period_type <- if (min(test_years) >= 2020L) "2020-2024_COVID" else "2010-2019_iki_COVID"
      for (variant in names(age_variants)) {
        cat("  ", test_period, ": ", variant, "\n", sep = "")
        mod <- fit_plc(D, E, age_variants[[variant]], train_years)
        raw_pred <- forecast_mx(mod, test_years)
        historical <- plc_fitted_rates(mod$ax, mod$bx, mod$kt,
                                       mod$ages, mod$years)
        common <- select_common_spar(historical)
        smooth_pred <- smooth_mortality_rates(raw_pred, common$spar)
        preds <- list(Neglodinta_prognoze = raw_pred,
                      Po_prognozes_glodinimo = smooth_pred)

        for (sm in names(preds)) {
          val <- score(D, E, preds[[sm]], ages_eval, test_years)
          rows_tests[[length(rows_tests) + 1L]] <- cbind(
            data.frame(Lytis = sex,
                       Mokymo_metai = paste0("1995–", train_end),
                       Testo_metai = test_period,
                       Periodas = period_type,
                       Modelio_amziai = variant,
                       Prognozes_variantas = sm), val
          )
          for (grp in names(age_groups)) {
            vgrp <- score(D, E, preds[[sm]], age_groups[[grp]], test_years)
            rows_groups[[length(rows_groups) + 1L]] <- cbind(
              data.frame(Lytis = sex, Testo_metai = test_period,
                         Periodas = period_type, Modelio_amziai = variant,
                         Prognozes_variantas = sm,
                         Amziaus_grupe = grp), vgrp
            )
          }
        }
      }
    }

    models_final[[sex]] <- lapply(names(age_variants), function(variant) {
      fit_plc(D, E, age_variants[[variant]], years_hist)
    })
    names(models_final[[sex]]) <- names(age_variants)
  }

  tests <- do.call(rbind, rows_tests)
  group_tests <- do.call(rbind, rows_groups)
  row.names(tests) <- row.names(group_tests) <- NULL

  # Apibendrina retrospektyvinių testų rezultatus.
  # dat – testų lentelė, period – vertinamo laikotarpio žyma.
  # Grąžina vidutinius tikslumo rodiklius ir testų skaičių pagal modelio variantą bei lytį.
  aggregate_summary <- function(dat, period) {
    z <- dat[dat$Periodas == period, ]
    # Vienodai svertinis penkerių metų testų vidurkis; testų skaičius visiems variantams vienodas.
    ag <- aggregate(cbind(Poisson_deviance_1_last, RMSE_logmx, MAE_logmx) ~
                      Lytis + Modelio_amziai + Prognozes_variantas,
                    data = z, FUN = mean)
    names(ag)[names(ag) == "Poisson_deviance_1_last"] <- "Vidutine_Poisson_deviacija"
    names(ag)[names(ag) == "RMSE_logmx"] <- "Vidutine_RMSE_logmx"
    names(ag)[names(ag) == "MAE_logmx"] <- "Vidutine_MAE_logmx"
    ag$Testu_skaicius <- length(unique(z$Testo_metai))
    ag[order(ag$Lytis, ag$Prognozes_variantas, ag$Vidutine_Poisson_deviacija), ]
  }

  summary_pre <- aggregate_summary(tests, "2010-2019_iki_COVID")
  summary_covid <- aggregate_summary(tests, "2020-2024_COVID")

  # Porinis penkerių metų testų palyginimas, kai modelio įvertinimo
  # amžiaus intervalas sutrumpinamas nuo 0–99 iki 0–92 metų.
  short_tests <- tests[tests$Modelio_amziai == "PLC_0_92", ]
  long_tests <- tests[tests$Modelio_amziai == "PLC_0_99", ]
  paired_keys <- c("Lytis", "Testo_metai", "Periodas", "Prognozes_variantas")
  paired <- merge(short_tests, long_tests, by = paired_keys,
                  suffixes = c("_0_92", "_0_99"), all = TRUE)
  if (nrow(paired) != 12L || anyNA(paired$Poisson_deviance_1_last_0_92) ||
      anyNA(paired$Poisson_deviance_1_last_0_99)) {
    stop("Neteisingai sudarytas porinis retrospektyviniu testu palyginimas")
  }
  paired$Poisson_skirtumas_0_92_minus_0_99 <-
    paired$Poisson_deviance_1_last_0_92 - paired$Poisson_deviance_1_last_0_99
  paired$RMSE_skirtumas_0_92_minus_0_99 <-
    paired$RMSE_logmx_0_92 - paired$RMSE_logmx_0_99

  # Pateikiami testai su galutiniam modeliui taikomu prognozių glodinimu.
  export_table(tests[tests$Prognozes_variantas == "Po_prognozes_glodinimo", ],
               "mirtingumo_amziaus_ribu_palyginimas.csv")
})

# ---- COVID-19 duomenų jautrumas ----
local({
  # Schnürch, Kleinow, Korn ir Wagner (2022), https://doi.org/10.1017/S1748499522000045.
  # A: visi metai; B: be 2020–2021 m.; C: be 2020–2022 m.
  # Laiko indeksas prognozuojamas pagal faktinius kalendorinių metų tarpus.

  ages <- 0:99L
  ages_plc <- 0:92L
  hist_years <- 1995:2024
  future_years <- 2025:2075
  scenario_rates <- c(LT0 = 0, LT1 = 0.01, LT15 = 0.015)
  scenarios <- list(
    Visi_metai = integer(0),
    Be_2020_2021 = 2020:2021,
    Be_2020_2022 = 2020:2022
  )
  sexes <- c(Moterys = "Female", Vyrai = "Male")

  raw_deaths <- read_hmd_table("Deaths_1x1.txt")
  raw_exposures <- read_hmd_table("Exposures_1x1.txt")

  inputs <- lapply(sexes, function(sx) {
    D <- hmd_matrix(raw_deaths, sx, ages, hist_years)
    E <- hmd_matrix(raw_exposures, sx, ages, hist_years)
    if (any(D < 0) || any(E <= 0)) stop("Neteisingi D arba E: ", sx)
    list(D = D, E = E)
  })

  # ---- Puasono Lee–Carter parametrai ir laiko indeksas ----
  plc_model <- StMoMo::lc(link = "log", const = "sum")

  # Įvertina Puasono Lee–Carter modelį, prireikus praleidžiant pasirinktus metus.
  # D, E – mirčių ir ekspozicijų matricos; train_end – mokymo pabaiga.
  # excluded_years – neįtraukiami metai.
  # Grąžina modelio parametrus, naudotus metus, poslinkio ir dispersijos įverčius.
  fit_plc <- function(D, E, train_end, excluded_years = integer(0)) {
    kept <- setdiff(1995:train_end, excluded_years)
    if (length(kept) < 15L || tail(kept, 1L) != train_end)
      stop("Per trumpas arba netinkamas mokymo laikotarpis")
    fit <- StMoMo::fit(
      plc_model,
      Dxt = D[, as.character(kept), drop = FALSE],
      Ext = E[, as.character(kept), drop = FALSE],
      ages = ages, years = kept, verbose = FALSE
    )
    if (!isTRUE(fit$conv)) stop("Puasono LC nepasieke konvergencijos")
    a <- as.numeric(fit$ax)
    b <- as.numeric(fit$bx[, 1L])
    k <- as.numeric(fit$kt[1L, ])
    if (length(a) != length(ages) || length(b) != length(ages) ||
        length(k) != length(kept) || any(!is.finite(c(a,b,k)))) {
      stop("Neteisingos Lee-Carter parametru dimensijos")
    }
    if (abs(sum(b) - 1) > 1e-5) stop("Nesilaikoma sum(bx)=1 salygos")
    # RW su poslinkiu: k_{t+Delta}-k_t ~ N(d*Delta, sigma^2*Delta).
    # Didėjant metų tarpui, didėja ir pokyčio dispersija.
    # Didžiausio tikėtinumo poslinkio įvertis: d = (k_galutinis-k_pradinis)/(metų skirtumas).
    dt <- diff(kept)
    dk <- diff(k)
    drift <- sum(dk) / sum(dt)
    names(k) <- as.character(kept)
    list(ax = a, bx = b, kt = k, fit_years = kept,
         drift = as.numeric(drift), last_year = train_end,
         k_last = as.numeric(tail(k, 1L)),
         interval_sigma2 = sum((dk - drift * dt)^2 / dt) / length(dt),
         omitted = intersect(1995:train_end, excluded_years))
  }

  # Prognozuoja mirtingumo dažnius atsižvelgiant į kalendorinių metų tarpus.
  # model – įvertintas modelis, target_years – prognozės metai.
  # Grąžina mirtingumo dažnių matricą.
  forecast_plc <- function(model, target_years) {
    h <- as.integer(target_years) - model$last_year
    if (any(h <= 0L)) stop("Prognozes metai turi buti ateityje")
    k_future <- model$k_last + model$drift * h
    lp <- sweep(outer(model$bx, k_future), 1L, model$ax, "+")
    out <- exp(lp)
    dimnames(out) <- list(as.character(ages), as.character(target_years))
    if (any(!is.finite(out)) || any(out <= 0)) stop("Neteisinga prognoze")
    out
  }

  # Bendras GCV parenkamas tik pagal konkretaus modelio įtrauktus metus.
  model_spar <- function(model) {
    historical <- plc_fitted_rates(model$ax, model$bx, model$kt,
                                   ages, model$fit_years)
    select_common_spar(historical)$spar
  }

  # ---- Mirtingumo scenarijai ir Kannisto ekstrapoliacija ----
  # Kannisto nuolydis įvertinamas tik pagal 2015–2019 m. duomenis,
  # todėl visiems COVID scenarijams naudojamas tas pats įvertis.
  # Apskaičiuoja agreguotus centrinius mirtingumo dažnius pagal amžių.
  # sex – lytis, a – amžių vektorius, y – metų vektorius.
  # Grąžina mirčių ir ekspozicijų sumų santykių vektorių.
  pooled_rate <- function(sex, a = 80:92, y = 2015:2019) {
    D <- inputs[[sex]]$D[as.character(a), as.character(y), drop = FALSE]
    E <- inputs[[sex]]$E[as.character(a), as.character(y), drop = FALSE]
    rowSums(D) / rowSums(E)
  }
  ck <- MortCast::cokannisto.estimate(
    mxM = pooled_rate("Vyrai"), mxF = pooled_rate("Moterys"),
    ages = 80:92, fitted = TRUE
  )
  dF <- as.numeric(ck$female$coefficients["d"])
  dM <- as.numeric(ck$male$coefficients["d"])
  if (!is.finite(dF) || !is.finite(dM) ||
      !isTRUE(all.equal(dF, dM, tolerance = 1e-8)) || dF <= 0) {
    stop("Kannisto bendras nuolydis netinkamas")
  }
  kannisto_d <- dF

  # Sudaro ilgalaikį mirtingumo scenarijų su glodinimu ir Kannisto ekstrapoliacija.
  # model – įvertintas PLC modelis, rate – ilgalaikis gerėjimo tempas.
  # target_years – prognozės metai.
  # Grąžina 0–110 metų amžių mirtingumo dažnių matricą.
  build_scenario <- function(model, rate, target_years = future_years) {
    m_raw <- forecast_plc(model, target_years)
    spar <- model_spar(model)
    m_base <- smooth_mortality_rates(m_raw, spar)
    last_rate <- exp(model$ax + model$bx * model$k_last)
    names(last_rate) <- as.character(ages)
    last_rate <- smooth_mortality_rates(matrix(
      last_rate, ncol = 1L,
      dimnames = list(as.character(ages), as.character(model$last_year))
    ), spar)[, 1L]
    check_rw_smoothing(cbind(last_rate, m_base))
    sel <- as.character(ages_plc)
    base <- m_base[sel, , drop = FALSE]
    prev <- as.numeric(last_rate[sel])
    names(prev) <- sel
    u <- pmin(1, (target_years - model$last_year) / 20)
    w <- 3 * u^2 - 2 * u^3
    out <- base
    for (j in seq_along(target_years)) {
      prev_base <- if (j == 1L) last_rate[sel] else base[, j - 1L]
      improvement_plc <- 1 - base[, j] / prev_base
      improvement <- (1 - w[j]) * improvement_plc + w[j] * rate
      if (any(!is.finite(improvement)) || any(improvement >= 1))
        stop("Neteisingas mirtingumo gerejimas")
      prev <- prev * (1 - improvement)
      out[, j] <- prev
    }
    if (any(out <= 0) || any(!is.finite(out))) stop("Negaliojantis mx")
    mx <- matrix(NA_real_, 111L, length(target_years),
                 dimnames = list(as.character(0:110), as.character(target_years)))
    mx[sel, ] <- out
    logit92 <- qlogis(as.numeric(mx["92", ]))
    if (any(!is.finite(logit92))) stop("Kannisto jungties m92 uz 0-1 intervalo")
    for (age in 93:110) {
      mx[as.character(age), ] <- plogis(logit92 + kannisto_d * (age - 92))
    }
    if (any(!is.finite(mx)) || any(mx <= 0) ||
        max(abs(plogis(qlogis(mx["93", ]) - kannisto_d) - mx["92", ])) > 1e-12)
      stop("Kannisto jungties patikra nepraeita")
    mx
  }

  # ---- Vienų metų retrospektyvinės prognozės ----
  # Testavimo metų duomenys nenaudojami modelio parametrams ir poslinkiui įvertinti.
  # Lyginami variantai su 2020–2021 m. duomenimis ir be jų, taikant tas pačias PLC ir glodinimo prielaidas.
  # Apskaičiuoja vienų metų mirtingumo prognozės tikslumo rodiklius.
  # D, E – faktinių mirčių ir ekspozicijų matricos, mx – prognozių matrica.
  # Grąžina Puasono nuokrypį vienam langeliui, logaritminius RMSE ir MAE.
  score <- function(D, E, mx) {
    if (!all(dim(D) == dim(mx)) || !all(dim(E) == dim(mx))) stop("Dimensijos")
    mu <- E * mx
    if (any(!is.finite(mu)) || any(mu <= 0)) stop("Blogi Puasono vidurkiai")
    positive <- D > 0
    term <- matrix(0, nrow(D), ncol(D))
    term[positive] <- D[positive] * log(D[positive] / mu[positive])
    observed <- pmax(D, 0.5) / E
    c(Poisson_deviance_vienam_langeliui = 2 * sum(term - D + mu) / length(D),
      RMSE_logmx = sqrt(mean((log(mx) - log(observed))^2)),
      MAE_logmx = mean(abs(log(mx) - log(observed))))
  }

  check_rows <- list()
  for (sx in names(sexes)) {
    DD <- inputs[[sx]]$D
    EE <- inputs[[sx]]$E
    for (yy in c(2023L, 2024L)) {
      for (method in c("Visi_metai", "Be_2020_2021")) {
        mod <- fit_plc(DD, EE, train_end = yy - 1L,
                       excluded_years = scenarios[[method]])
        # Vienų metų teste vertinama 0–92 metų amžiaus PLC dalis, be Kannisto ekstrapoliacijos.
        p <- smooth_mortality_rates(forecast_plc(mod, yy), model_spar(mod))[as.character(ages_plc), , drop = FALSE]
        d <- DD[as.character(ages_plc), as.character(yy), drop = FALSE]
        e <- EE[as.character(ages_plc), as.character(yy), drop = FALSE]
        value <- score(d, e, p)
        check_rows[[length(check_rows) + 1L]] <- data.frame(
          Lytis = sx, Testo_metai = yy, Scenarijus = method,
          Poisson_deviance_vienam_langeliui = unname(value[1L]),
          RMSE_logmx = unname(value[2L]), MAE_logmx = unname(value[3L])
        )
      }
    }
  }
  backtest <- do.call(rbind, check_rows)
  export_table(backtest, "COVID_retrospektyviniai_testai.csv")

  # ---- Mirtingumo jautrumas pandemijos metams ----
  fits <- lapply(scenarios, function(removed) {
    lapply(names(sexes), function(sx) {
      fit_plc(inputs[[sx]]$D, inputs[[sx]]$E,
              train_end = 2024L, excluded_years = removed)
    }) |> setNames(names(sexes))
  })

  parameter_rows <- list()
  for (sc in names(fits)) {
    for (sx in names(sexes)) {
      f <- fits[[sc]][[sx]]
      parameter_rows[[length(parameter_rows) + 1L]] <- data.frame(
        Scenarijus = sc, Lytis = sx,
        Modeliavimo_metu_skaicius = length(f$fit_years),
        Pasalinti_metai = paste(f$omitted, collapse = ","),
        Paskutiniai_k_metai = f$last_year,
        k_dreifas_per_metus = f$drift,
        RW_inovaciju_dispersija = f$interval_sigma2
      )
    }
  }

  mortality <- lapply(fits, function(bysex) {
    out <- setNames(vector("list", length(scenario_rates)), names(scenario_rates))
    for (sc in names(scenario_rates)) {
      out[[sc]] <- list(
        mx_F = build_scenario(bysex$Moterys, scenario_rates[[sc]]),
        mx_M = build_scenario(bysex$Vyrai, scenario_rates[[sc]])
      )
    }
    out
  })

  # Palyginimui naudojami tie patys amžiai, metai ir mirtingumo scenarijai.
  mort_rows <- list()
  for (sx in names(sexes)) {
    key <- if (sx == "Moterys") "mx_F" else "mx_M"
    base <- mortality$Visi_metai$LT1[[key]]
    for (sc in names(scenarios)) {
      alt <- mortality[[sc]]$LT1[[key]]
      for (year in c(2025L, 2030L, 2050L, 2075L)) {
        for (age in c(0L, 20L, 40L, 65L, 85L, 92L, 100L)) {
          a <- as.character(age); y <- as.character(year)
          mort_rows[[length(mort_rows) + 1L]] <- data.frame(
            Scenarijus = sc, Lytis = sx, Metai = year, Amzius = age,
            mx = as.numeric(alt[a, y]),
            mx_su_COVID = as.numeric(base[a, y]),
            Santykinis_skirtumas_proc = 100 * (alt[a, y] / base[a, y] - 1)
          )
        }
      }
    }
  }

  # ---- Poveikis gyventojų projekcijai ----
  # Taikomi tie patys ASFR, gimusių vaikų pasiskirstymas pagal lytį, Kannisto ekstrapoliacija
  # iki 120 metų ir Hyndman–Booth atviros 110+ grupės formulė.
  {
    saved_pop <- project$population
    needed_fields <- c("mortality", "share_F", "share_M")
    if (!all(needed_fields %in% names(saved_pop)))
      stop("Trūksta gyventojų projekcijos duomenų")
    year_keys <- as.character(future_years)
    age_keys <- as.character(0:110)
    fert_keys <- as.character(15:49)
    base_pop <- saved_pop$mortality$LT1
    ASFR <- project$fertility$ASFR_base
    if (!is.matrix(ASFR) || !all(fert_keys %in% rownames(ASFR)) ||
        !all(year_keys %in% colnames(ASFR))) stop("Netinkamos ASFR matricos dimensijos")
    ASFR <- ASFR[fert_keys, year_keys, drop = FALSE]
    share_F <- as.numeric(saved_pop$share_F)
    share_M <- as.numeric(saved_pop$share_M)
    if (abs(share_F + share_M - 1) > 1e-8) stop("Neteisingos gimimu proporcijos")
    start_F <- as.numeric(base_pop$F[age_keys, "2025"])
    start_M <- as.numeric(base_pop$M[age_keys, "2025"])
    if (length(start_F) != 111L || length(start_M) != 111L ||
        any(!is.finite(c(start_F, start_M)))) stop("Neteisinga 2025 m. populiacija")

    # Skaitmeniškai stabiliai apskaičiuoja koeficientą (1-exp(-m))/m.
    # m – mirtingumo dažniai; grąžina atitinkamų koeficientų reikšmes.
    stable_exposure <- function(m) {
      ifelse(abs(m) < 1e-7, 1 - m/2 + m^2/6, -expm1(-m) / m)
    }
    # Sudaro periodines mirtingumo lenteles ir kohortų išgyvenimo koeficientus.
    # mx – mirtingumo dažnių matrica pagal amžių ir metus.
    # Grąžina uždarų amžiaus grupių, atviros 110+ grupės ir naujagimių koeficientus.
    make_survival <- function(mx) {
      ans <- list(
        S_age = matrix(NA_real_, 109L, length(future_years),
                       dimnames = list(as.character(0:108), year_keys)),
        S_open = setNames(numeric(length(future_years)), year_keys),
        S_birth = setNames(numeric(length(future_years)), year_keys)
      )
      for (yy in year_keys) {
        m <- mx[age_keys, yy]
        senior_logit <- qlogis(m[as.character(107:110)])
        d <- mean(diff(senior_logit))
        if (!is.finite(d) || d <= 0 ||
            max(abs(diff(senior_logit) - d)) > 1e-4)
          stop("Kannisto logit nuolydis nesutampa")
        beyond <- plogis(qlogis(m["110"]) + d * (111:120 - 110))
        mx_all <- c(as.numeric(m), beyond)  # 0..120
        l <- numeric(122L)                 # l0..l121
        l[1L] <- 1
        for (j in seq_along(mx_all)) l[j + 1L] <- l[j] * exp(-mx_all[j])
        L <- l[seq_along(mx_all)] * stable_exposure(mx_all)
        names(L) <- as.character(0:120)
        S_age <- L[as.character(1:109)] / L[as.character(0:108)]
        T110 <- sum(L[as.character(110:120)]) + l[122L] / mx_all[121L]
        T109 <- as.numeric(L["109"]) + T110
        ans$S_age[, yy] <- as.numeric(S_age)
        ans$S_open[yy] <- T110 / T109
        ans$S_birth[yy] <- as.numeric(stable_exposure(m["0"]))
      }
      if (any(!is.finite(unlist(ans))) ||
          any(ans$S_age <= 0) || any(ans$S_age > 1.000001) ||
          any(ans$S_open <= 0) || any(ans$S_open > 1))
        stop("Neteisingi kohortu islikimo koeficientai")
      ans
    }

    # Sudaro gyventojų projekciją pagal pasirinktą mirtingumo scenarijų.
    # mxF, mxM – moterų ir vyrų mirtingumo dažnių matricos.
    # Grąžina metinę bendro gyventojų skaičiaus, 65+ grupės ir rodiklio R lentelę.
    run_projection <- function(mxF, mxM) {
      sF <- make_survival(mxF)
      sM <- make_survival(mxM)
      F <- matrix(0, 111L, length(future_years),
                  dimnames = list(age_keys, year_keys))
      M <- F
      F[, "2025"] <- start_F
      M[, "2025"] <- start_M
      for (year in 2025:2074) {
        yy <- as.character(year); yn <- as.character(year + 1L)
        for (age in 0:108) {
          a <- as.character(age); an <- as.character(age + 1L)
          F[an, yn] <- F[a, yy] * sF$S_age[a, yy]
          M[an, yn] <- M[a, yy] * sM$S_age[a, yy]
        }
        F["110", yn] <- (F["109", yy] + F["110", yy]) * sF$S_open[yy]
        M["110", yn] <- (M["109", yy] + M["110", yy]) * sM$S_open[yy]
        expos <- 0.5 * (F[fert_keys, yy] + F[fert_keys, yn])
        births <- sum(expos * ASFR[, yy])
        F["0", yn] <- births * share_F * sF$S_birth[yy]
        M["0", yn] <- births * share_M * sM$S_birth[yy]
      }
      total <- colSums(F) + colSums(M)
      age65 <- colSums(F[as.character(65:110), , drop = FALSE] +
                       M[as.character(65:110), , drop = FALSE])
      # Pensijų sistemos analizei naudojamas demografinis priklausomybės rodiklis 65+ / 20–64.
      # Vardiklyje naudojama 20–64 metų amžiaus grupė.
      working <- colSums(F[as.character(20:64), , drop = FALSE] +
                          M[as.character(20:64), , drop = FALSE])
      data.frame(Year = future_years, Total = as.numeric(total),
                 Age65plus = as.numeric(age65),
                 R_pct = 100 * as.numeric(age65 / working))
    }

    pop_results <- lapply(mortality, function(s) {
      run_projection(s$LT1$mx_F, s$LT1$mx_M)
    })
    base <- pop_results$Visi_metai
    pop_compare <- do.call(rbind, lapply(names(pop_results), function(sc) {
      p <- pop_results[[sc]]
      data.frame(
        Scenarijus = sc, Year = p$Year, Total = p$Total,
        Age65plus = p$Age65plus, R_pct = p$R_pct,
        Difference_Total = p$Total - base$Total,
        Difference_65plus = p$Age65plus - base$Age65plus,
        Difference_R_pp = p$R_pct - base$R_pct
      )
    }))
    # Tikrinamas bendras gyventojų skaičius, 65+ ir 20–64 metų grupių dydžiai.
    saved_baseline <- saved_pop$mortality$LT1$summary
    if (!all(c("Year", "Total", "Age_65_plus") %in% names(saved_baseline)) ||
        !all(year_keys %in% colnames(base_pop$F)) ||
        !all(year_keys %in% colnames(base_pop$M))) {
      stop("Bazėje trūksta palyginimui reikalingų metų arba stulpelių")
    }
    saved_working <- colSums(
      base_pop$F[as.character(20:64), year_keys, drop = FALSE] +
        base_pop$M[as.character(20:64), year_keys, drop = FALSE]
    )
    saved_reference <- data.frame(
      Year = saved_baseline$Year,
      Total_baseline = saved_baseline$Total,
      Age65plus_baseline = saved_baseline$Age_65_plus,
      Working20_64_baseline = as.numeric(saved_working[as.character(saved_baseline$Year)])
    )
    saved_reference$R_pct_baseline <- 100 *
      saved_reference$Age65plus_baseline / saved_reference$Working20_64_baseline
    chk <- merge(base, saved_reference, by = "Year", all = TRUE, sort = TRUE)
    if (nrow(chk) != length(future_years) ||
        !setequal(chk$Year, future_years) ||
        any(!is.finite(as.matrix(chk[, c("Total", "Age65plus", "R_pct",
                                       "Total_baseline", "Age65plus_baseline", "R_pct_baseline")])))) {
      stop("COVID ir V5 bazes palyginime truksta metu arba yra nebaigtiniu reiksmiu")
    }
    chk$Difference_Total <- chk$Total - chk$Total_baseline
    chk$Difference_65plus <- chk$Age65plus - chk$Age65plus_baseline
    chk$Difference_R_pp <- chk$R_pct - chk$R_pct_baseline
    chk$Absolute_difference <- abs(chk$Difference_Total)

    if (max(abs(chk$Difference_Total)) > 1 ||
        max(abs(chk$Difference_65plus)) > 1 ||
        max(abs(chk$Difference_R_pp)) > 0.001) {
      print(chk)
      stop("COVID scenarijus su visais metais neatkuria bazinės projekcijos.")
    }
    # Pokyčiai nuo visų metų kalibravimo varianto.
    report <- pop_compare[pop_compare$Year == 2075L, ]
    report$Difference_Total_pct <- 100 * report$Difference_Total / base$Total[base$Year == 2075L]
    report$Difference_65plus_pct <- 100 * report$Difference_65plus / base$Age65plus[base$Year == 2075L]
    export_table(report, "COVID_projekciju_jautrumas.csv")
  }
})

# ---- Bendro GCV parametro pasirinkimo retrospektyvinė patikra ----
# Lyginami vienodi PLC/RW modeliai ir amžiai, keičiant tik glodinimą.
# 3 penkerių, 2 dešimties ir 1 penkiolikos metų testai kiekvienai lyčiai.
# Mokymo ir testo laikotarpiai nesikerta konkretaus testo viduje.
local({
  ages <- 0:99L
  ages_eval <- 0:92L
  years <- 1995:2024
  train_ends <- c(2009L, 2014L, 2019L)
  age_groups <- list(`0-19` = 0:19, `20-64` = 20:64,
                     `65-92` = 65:92, `0-92` = 0:92)
  sexes <- c(Moterys = "Female", Vyrai = "Male")
  deaths <- read_hmd_table("Deaths_1x1.txt")
  exposures <- read_hmd_table("Exposures_1x1.txt")
  model <- StMoMo::lc(link = "log", const = "sum")
  rows <- list()
  parameters <- list()
  for (sex in names(sexes)) {
    D <- hmd_matrix(deaths, sexes[[sex]], ages, years)
    E <- hmd_matrix(exposures, sexes[[sex]], ages, years)
    for (te in train_ends) {
      train_years <- 1995:te
      fit <- StMoMo::fit(model, Dxt = D[, as.character(train_years), drop = FALSE],
                         Ext = E[, as.character(train_years), drop = FALSE],
                         ages = ages, years = train_years, verbose = FALSE)
      if (!isTRUE(fit$conv)) stop("Bendro GCV patikros PLC modelis nekonvergavo")
      ax <- as.numeric(fit$ax[ages_eval + 1L])
      bx <- as.numeric(fit$bx[ages_eval + 1L, 1L])
      kt <- as.numeric(fit$kt[1L, ])
      fitted <- plc_fitted_rates(ax, bx, kt, ages_eval, train_years)
      common <- select_common_spar(fitted)
      spar_last <- stats::smooth.spline(
        x = mortality_smooth_ages,
        y = log(fitted[as.character(mortality_smooth_ages), as.character(te)]),
        cv = FALSE)$spar
      parameters[[length(parameters) + 1L]] <- data.frame(
        Lytis = sex, Mokymo_pabaiga = te, Spar_paskutiniu_metu = spar_last,
        Spar_bendras = common$spar, GCV_bendras = common$GCV)
      rw <- forecast::Arima(kt, order = c(0, 1, 0), include.drift = TRUE)
      horizons <- c(5L, 10L, 15L)
      horizons <- horizons[te + horizons <= max(years)]
      hmax <- max(horizons)
      k_future <- as.numeric(forecast::forecast(rw, h = hmax)$mean)
      raw <- plc_fitted_rates(ax, bx, c(tail(kt, 1L), k_future),
                              ages_eval, te:(te + hmax))
      # Kintantis parametras paliekamas tik kaip palyginimo alternatyva.
      variable <- raw
      ix <- as.character(mortality_smooth_ages)
      for (j in seq_len(ncol(raw))) {
        sm <- stats::smooth.spline(x = mortality_smooth_ages,
                                   y = log(raw[ix, j]), cv = FALSE)
        variable[ix, j] <- exp(stats::predict(sm, x = mortality_smooth_ages)$y)
      }
      variants <- list(Neglodintas = raw, Kintantis = variable,
                       Fiksuotas_paskutiniu_metu = smooth_mortality_rates(raw, spar_last),
                       Fiksuotas_bendras = smooth_mortality_rates(raw, common$spar))
      check_rw_smoothing(variants$Fiksuotas_paskutiniu_metu)
      check_rw_smoothing(variants$Fiksuotas_bendras)
      for (h in horizons) {
        test_years <- as.character((te + 1L):(te + h))
        for (method in names(variants)) {
          pred <- variants[[method]][, test_years, drop = FALSE]
          for (group in names(age_groups)) {
            accuracy <- score_mortality_rates(D[, test_years, drop = FALSE],
                                              E[, test_years, drop = FALSE],
                                              pred, age_groups[[group]])
            rows[[length(rows) + 1L]] <- cbind(
              data.frame(Lytis = sex, Mokymo_pabaiga = te, Horizontas = h,
                         Testas = paste0(te + 1L, "-", te + h),
                         Amziaus_grupe = group, Metodas = method), accuracy)
          }
        }
      }
    }
  }
  tests <- dplyr::bind_rows(rows)
  summary <- tests %>%
    group_by(Lytis, Metodas, Horizontas, Amziaus_grupe) %>%
    summarise(RMSE = mean(RMSE_logmx), MAE = mean(MAE_logmx),
              Deviance = mean(Poisson_deviance_vienam_langeliui),
              Testu_sk = n(), .groups = "drop")
  stopifnot(nrow(tests) == 192L, nrow(summary) == 96L)
  export_table(summary, "mirtingumo_glodinimo_parametro_patikra.csv")
  project$common_smoothing_tests <- list(tests = tests, summary = summary,
                                         parameters = dplyr::bind_rows(parameters))
})
