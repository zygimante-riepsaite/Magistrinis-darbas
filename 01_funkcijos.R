# Bendros funkcijos ir projekto nustatymai.
# Šis failas įkeliamas iš 00_main.R.

hmd_dir <- file.path(root, "duomenys", "HMD")
eurostat_dir <- file.path(root, "duomenys", "Eurostat")
tables_dir <- file.path(output_dir, "lenteles")
figures_dir <- file.path(output_dir, "grafikai")
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
project <- new.env(parent = emptyenv())

packages <- c("readr", "dplyr", "tidyr", "ggplot2", "forecast", "StMoMo",
              "MortCast", "stringr", "eurostat")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Trūksta R paketų: ", paste(missing, collapse = ", "))
if (!capabilities("cairo")) stop("PDF grafikams reikalingas R su Cairo palaikymu.")
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(forecast)
  library(StMoMo)
  library(MortCast)
  library(stringr)
})

# Bendra grafikų spalvų paletė ir šriftas.
mif_dark <- "#003B5C"
mif_mid <- "#538EB1"
mif_light <- "#729FB8"
mif_pale <- "#DCECF5"

# Nustato vienodą grafikų temą, naudojamą visuose tyrimo etapuose.
# Argumentų nėra; grąžina ggplot2 temos objektą.
theme_mif <- function() {
  theme_minimal(base_size = 12, base_family = "Calibri") +
    theme(
      axis.title = element_text(size = 13),
      axis.text = element_text(size = 11),
      legend.title = element_text(size = 12),
      legend.text = element_text(size = 11),
      legend.key.width = grid::unit(1.8, "cm"),
      legend.key.height = grid::unit(0.5, "cm"),
      legend.spacing.x = grid::unit(0.15, "cm"),
      plot.title = element_text(size = 14),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(colour = "#D9E1E5", linewidth = 0.35),
      strip.text = element_text(size = 12, face = "bold", colour = mif_dark),
      strip.background = element_rect(fill = mif_pale, colour = NA),
      legend.position = "bottom"
    )
}

# Tiesinių Y ašių padalos parenkamos pagal visas vaizduojamas reikšmes.
# Kraštinės padalos apima duomenų intervalą; papildomas 2 % tarpas
# paliekamas už padalų, kad kreivės nesiliestų prie braižymo lauko krašto.
y_breaks_mif <- function(y, n = 5) {
  y <- y[is.finite(y)]
  stopifnot(length(y) > 0L)
  b <- pretty(range(y), n = n)
  stopifnot(length(b) >= 2L)
  # Apsauga nuo skaitinio apvalinimo ties intervalo riba.
  step <- b[2L] - b[1L]
  if (min(b) > min(y)) b <- c(b[1L] - step, b)
  if (max(b) < max(y)) b <- c(b, tail(b, 1L) + step)
  b
}

scale_y_mif <- function(y, ..., n = 5) {
  b <- y_breaks_mif(y, n)
  ggplot2::scale_y_continuous(
    ...,
    limits = range(b),
    breaks = b,
    expand = ggplot2::expansion(mult = 0.02)
  )
}

# Atskiros padalos facet_wrap(scales = "free_y") grafikams.
# Kiekvienai panelei apskaičiuojamas savas padalų rinkinys.
scale_y_mif_free <- function(y, panel, ..., n = 4) {
  b <- lapply(split(y, panel, drop = TRUE), y_breaks_mif, n = n)
  # ggplot2 padalų funkcijai perduodamos jau išplėstos ribos.
  expanded <- lapply(b, function(z) {
    r <- range(z)
    r + c(-1, 1) * 0.02 * diff(r)
  })
  ggplot2::scale_y_continuous(
    ...,
    limits = function(x) range(y_breaks_mif(x, n)),
    breaks = function(x) {
      distance <- vapply(expanded, function(r) {
        sum(abs(x - r)) / max(diff(r), .Machine$double.eps)
      }, numeric(1))
      b[[which.min(distance)]]
    },
    expand = ggplot2::expansion(mult = 0.02)
  )
}

# Logaritminei ašiai išlaikomos 1 ir 3 kartotinių dešimtainės padalos.
scale_y_log_mif <- function(y, ...) {
  stopifnot(length(y) > 0L, all(is.finite(y)), all(y > 0))
  r <- range(y)
  powers <- seq(floor(log10(r[1L])) - 1L, ceiling(log10(r[2L])) + 1L)
  candidates <- sort(as.vector(outer(c(1, 3), 10^powers)))
  lo <- max(candidates[candidates <= r[1L]])
  hi <- min(candidates[candidates >= r[2L]])
  if (lo == hi) hi <- min(candidates[candidates > hi])
  b <- candidates[candidates >= lo & candidates <= hi]
  ggplot2::scale_y_log10(
    ...,
    limits = c(lo, hi),
    breaks = b,
    expand = ggplot2::expansion(mult = 0.02)
  )
}

# Formatuoja ašių skaičius lietuvišku formatu, apvalindama iki sveikųjų.
# x – skaitinių reikšmių vektorius; grąžina tekstinių žymų vektorių.
number_lt <- function(x) format(round(x), big.mark = " ",
                                decimal.mark = ",", scientific = FALSE, trim = TRUE)

# Išsaugo grafiką PDF formatu rezultatų kataloge.
# p – grafiko objektas; filename – failo pavadinimas.
# height ir width – matmenys coliais; grąžina ggsave rezultatą.
save_plot <- function(p, filename, height = 3.9, width = 6.4) {
  ggplot2::ggsave(file.path(figures_dir, filename), plot = p,
                  width = width, height = height, units = "in",
                  device = grDevices::cairo_pdf)
}

# Nuskaito ir paruošia HMD duomenų lentelę.
# filename – HMD failo pavadinimas; grąžina lentelę su skaitiniais metais ir amžiumi.
read_hmd_table <- function(filename) {
  path <- file.path(hmd_dir, filename)
  if (!file.exists(path)) stop("Nerastas HMD failas: ", path)
  data <- readr::read_table(path, skip = 2L, na = ".", show_col_types = FALSE)
  stopifnot(all(c("Year", "Age", "Female", "Male") %in% names(data)))
  data$Year <- as.integer(data$Year)
  data$Age_num <- suppressWarnings(as.integer(as.character(data$Age)))
  data
}

# Sudaro duomenų matricą; data – HMD lentelė, sex – lyties stulpelis,
# ages ir years – didėjančia tvarka pateikti amžiai ir metai.
# Grąžina matricą (eilutės – amžiai, stulpeliai – metai).
hmd_matrix <- function(data, sex, ages, years) {
  selected <- data[data$Year %in% years & data$Age_num %in% ages,
                   c("Year", "Age_num", sex)]
  if (nrow(selected) != length(ages) * length(years) ||
      anyDuplicated(selected[c("Year", "Age_num")])) {
    stop("Trūksta arba dubliuojasi HMD amžiaus ir metų duomenys: ", sex)
  }
  selected <- selected[order(selected$Year, selected$Age_num), ]
  result <- matrix(as.numeric(selected[[sex]]), nrow = length(ages),
                   ncol = length(years),
                   dimnames = list(as.character(ages), as.character(years)))
  stopifnot(all(is.finite(result)))
  result
}

# Puasono nuokrypis apima ir nulinius mirčių skaičius.
# Tik logaritminėms prognozavimo paklaidoms D pakeičiamas max(D, 0.5).
# D_test, E_test, predicted – mirčių, ekspozicijų ir prognozių matricos.
# age_sel – vertinami amžiai; grąžina tikslumo rodiklius ir stebėjimų skaičius.
score_mortality_rates <- function(D_test, E_test, predicted, age_sel) {
  sel <- as.character(age_sel)
  D <- D_test[sel, , drop = FALSE]
  E <- E_test[sel, , drop = FALSE]
  P <- predicted[sel, , drop = FALSE]
  stopifnot(identical(dim(D), dim(P)), identical(dim(D), dim(E)))
  expected <- E * P
  if (any(expected <= 0) || any(!is.finite(expected)))
    stop("Netinkami Puasono vidurkiai")
  term <- matrix(0, nrow(D), ncol(D))
  positive <- D > 0
  term[positive] <- D[positive] * log(D[positive] / expected[positive])
  deviance <- 2 * sum(term - D + expected)
  log_error <- log(P) - log(pmax(D, 0.5) / E)
  data.frame(Poisson_deviance_vienam_langeliui = deviance / length(D),
             RMSE_logmx = sqrt(mean(log_error^2)), MAE_logmx = mean(abs(log_error)),
             N_lasteliu = length(D), N_nuliniu_mirciu = sum(D == 0))
}

# Bendras glodinimo amžių intervalas visoms mirtingumo patikroms.
# Pakeitus šią ribą, reikia iš naujo paleisti visą projektą.
mortality_smooth_ages <- 1:92L

# PLC įvertintų dažnių matrica (amžiai x modelio vertinimo metai).
plc_fitted_rates <- function(ax, bx, kt, ages, years) {
  stopifnot(length(ax) == length(ages), length(bx) == length(ages),
            length(kt) == length(years))
  out <- exp(sweep(outer(as.numeric(bx), as.numeric(kt)), 1L,
                   as.numeric(ax), "+"))
  dimnames(out) <- list(as.character(ages), as.character(years))
  stopifnot(all(is.finite(out)), all(out > 0))
  out
}

# GCV: Craven ir Wahba (1979), doi:10.1007/BF01404567.
# Bendras kriterijus – vienodai svertinis mokymo metų PLC kreivių GCV vidurkis.
# Tai šiame darbe pritaikytas parametro parinkimo būdas, ne tiesioginis
# cituoto straipsnio algoritmo atkartojimas. Testo metai nenaudojami.
select_common_spar <- function(mx, smooth_ages = mortality_smooth_ages) {
  idx <- as.character(smooth_ages)
  stopifnot(is.matrix(mx), all(idx %in% rownames(mx)),
            all(is.finite(mx[idx, , drop = FALSE])),
            all(mx[idx, , drop = FALSE] > 0))
  pooled_gcv <- function(spar) {
    mean(vapply(seq_len(ncol(mx)), function(j) {
      stats::smooth.spline(x = smooth_ages, y = log(mx[idx, j]),
                           spar = spar, cv = FALSE)$cv.crit
    }, numeric(1)))
  }
  grid <- seq(-0.5, 1.5, by = 0.01)
  scores <- vapply(grid, pooled_gcv, numeric(1))
  stopifnot(all(is.finite(scores)))
  best <- which.min(scores)
  if (best %in% c(1L, length(grid)))
    stop("Bendro GCV minimumas paieškos intervalo krašte")
  opt <- stats::optimize(pooled_gcv, c(grid[best - 1L], grid[best + 1L]),
                         tol = 1e-7)
  candidates <- c(opt$minimum, grid[best])
  values <- vapply(candidates, pooled_gcv, numeric(1))
  i <- which.min(values)
  list(spar = candidates[i], GCV = values[i])
}

# Glodina log(mx) vienodu splaino parametru visiems metams.
# spar privalomas: taip išvengiama netyčinio kasmetinio GCV parinkimo.
smooth_mortality_rates <- function(mx, spar, smooth_ages = mortality_smooth_ages) {
  idx <- as.character(smooth_ages)
  stopifnot(is.matrix(mx), length(spar) == 1L, is.finite(spar),
            all(idx %in% rownames(mx)),
            all(is.finite(mx[idx, , drop = FALSE])),
            all(mx[idx, , drop = FALSE] > 0))
  result <- mx
  for (j in seq_len(ncol(mx))) {
    spline <- stats::smooth.spline(x = smooth_ages, y = log(mx[idx, j]), spar = spar)
    result[idx, j] <- exp(as.numeric(stats::predict(spline, x = smooth_ages)$y))
  }
  result
}

# RW su poslinkiu taškinių prognozių gerėjimo tempai turi būti pastovūs
# kiekviename amžiuje iki ilgalaikio scenarijaus korekcijos.
check_rw_smoothing <- function(mx, tolerance = 1e-10) {
  stopifnot(ncol(mx) >= 2L, all(is.finite(mx)), all(mx > 0))
  g <- 1 - mx[, -1L, drop = FALSE] / mx[, -ncol(mx), drop = FALSE]
  if (max(apply(g, 1L, function(v) diff(range(v)))) >= tolerance)
    stop("Nepastovūs RW gerėjimo tempai po fiksuoto glodinimo")
  invisible(TRUE)
}

# Eksportuoja data lentelę į filename CSV failą ir nematomai grąžina data.
export_table <- function(data, filename) {
  stopifnot(filename %in% expected_tables)
  readr::write_csv(data, file.path(tables_dir, filename))
  invisible(data)
}

# Vykdo filename skriptą atskiroje aplinkoje; nematomai grąžina NULL.
run_stage <- function(filename) {
  message("Vykdoma: ", filename)
  stage <- new.env(parent = environment(run_stage))
  source(file.path(root, filename), local = stage, encoding = "UTF-8")
  invisible(NULL)
}

# Leidžiamas tik magistriniame darbe naudojamų rezultatų eksportas.
expected_tables <- c(
  "121_amziaus_jautrumas.csv",
  "ASFR_duomenu_pilnumas.csv",
  "COVID_projekciju_jautrumas.csv",
  "COVID_retrospektyviniai_testai.csv",
  "Eurostat_projekciju_palyginimas.csv",
  "Kannisto_parametrai.csv",
  "LC_modeliu_palyginimas.csv",
  "PLC_bx_parametrai.csv",
  "PLC_nuokrypio_liekanos.csv",
  "TFR_AR2_parametrai.csv",
  "TFR_modeliu_palyginimas.csv",
  "TFR_prognoze.csv",
  "bazine_gyventoju_projekcija.csv",
  "demografiniu_scenariju_palyginimas.csv",
  "gimimu_ir_mirciu_prognozes.csv",
  "gimstamumo_profiliu_palyginimas.csv",
  "kt_Ljung_Box.csv",
  "kt_informaciniai_kriterijai.csv",
  "kt_prognozavimo_tikslumas.csv",
  "mirtingumo_amziaus_ribu_palyginimas.csv",
  "mirtingumo_gerejimo_tempai.csv",
  "mirtingumo_glodinimo_palyginimas.csv",
  "mirtingumo_glodinimo_parametrai.csv",
  "mirtingumo_glodinimo_parametro_patikra.csv",
  "pensiju_demografiniai_rodikliai.csv",
  "gimstamumo_modeliu_bendras_palyginimas.csv",
  "bendri_demografiniai_scenarijai.csv"
)

expected_figures <- c(
  "01_bx_poisson_lee_carter.pdf",
  "01_kt_arima_prognoze.pdf",
  "01_poisson_lc_nuokrypio_liekanos.pdf",
  "02_mirtingumo_gerejimo_svoris.pdf",
  "02_mirtingumo_gerejimo_scenarijai.pdf",
  "03_poisson_kannisto_sujungimas.pdf",
  "04_istorinis_mirtingumas.pdf",
  "05_asfr_istoriniai_profiliai.pdf",
  "05_mirtingumo_scenariju_tikimybes.pdf",
  "06_tfr_istorija_ir_prognoze.pdf",
  "08_gimimu_prognoze.pdf",
  "08a_mirciu_prognoze.pdf",
  "09_gyventoju_prognoze.pdf",
  "10_gyventojai_pagal_amziaus_grupes.pdf",
  "11_65plus_dalis.pdf",
  "13_gyventoju_mirtingumo_scenarijai.pdf",
  "14_gyventoju_TFR_jautrumas.pdf",
  "29_EUROPOP2025_gyventoju_skaiciaus_palyginimas.pdf",
  "30_EUROPOP2025_OADR_palyginimas.pdf",
  "34_SODRA_demografinio_priklausomybes_rodiklio_indeksas.pdf",
  "38_SODRA_demografiniu_scenariju_palyginimas.pdf",
  "39_bendri_demografiniai_scenarijai.pdf"
)

# Be argumentų tikrina rezultatų failų sąrašus ir dydžius; neatitikęs sustabdo vykdymą.
verify_outputs <- function() {
  actual_tables <- list.files(tables_dir)
  actual_figures <- list.files(figures_dir)
  if (!setequal(actual_tables, expected_tables)) {
    stop("CSV failų sąrašas nesutampa. Trūksta: ",
         paste(setdiff(expected_tables, actual_tables), collapse = ", "),
         "; pertekliniai: ", paste(setdiff(actual_tables, expected_tables), collapse = ", "))
  }
  if (!setequal(actual_figures, expected_figures)) {
    stop("PDF failų sąrašas nesutampa. Trūksta: ",
         paste(setdiff(expected_figures, actual_figures), collapse = ", "))
  }
  stopifnot(all(file.info(file.path(tables_dir, expected_tables))$size > 0),
            all(file.info(file.path(figures_dir, expected_figures))$size > 0))
}
