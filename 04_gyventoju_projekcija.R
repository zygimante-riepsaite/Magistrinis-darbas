# Lietuvos gyventojų projekcijos 2025–2075 m.
# Hyndman ir Booth (2008), https://doi.org/10.1016/j.ijforecast.2008.02.009.
# Grynoji migracija lygi nuliui.

kannisto_max_age <- 120L

population_file <- file.path(hmd_dir, "Population.txt")
ages <- 0:110L
fert_ages <- 15:49L
years <- 2025:2075L
transitions <- 2025:2074L
age_keys <- as.character(ages)
fert_keys <- as.character(fert_ages)
year_keys <- as.character(years)
scenario_keys <- c("LT0", "LT1", "LT15")

# Patikrina matricos struktūrą ir reikšmes, atrenka nurodytas eilutes ir stulpelius.
# M – matrica; rows, cols – eilučių ir stulpelių vardai; name – patikros pavadinimas.
# strict_positive – ar reikalaujama griežtai teigiamų reikšmių.
# Grąžina atrinktą matricą; aptikus neatitikimų, vykdymas sustabdomas.
check_matrix <- function(M, rows, cols, name, strict_positive = FALSE) {
  if (!is.matrix(M) || !is.numeric(M) ||
      !all(rows %in% rownames(M)) || !all(cols %in% colnames(M)))
    stop(name, ": neteisingi matricos matmenys ar vardai")
  M <- M[rows, cols, drop = FALSE]
  if (any(!is.finite(M)) || any(M < 0) ||
      (strict_positive && any(M <= 0)))
    stop(name, ": neteisingos reiksmes")
  M
}

# Patikrina dviejų skaitinių objektų reikšmių sutapimą.
# a, b – lyginami objektai; name – patikros pavadinimas; tol – absoliuti tolerancija.
# Sėkmingai atlikus patikrą grąžina nematomą NULL, kitu atveju sustabdo vykdymą.
assert_close <- function(a, b, name, tol = 1e-5) {
  if (length(a) != length(b) || any(!is.finite(a)) ||
      any(!is.finite(b)) || max(abs(as.numeric(a) - as.numeric(b))) > tol)
    stop("Nesutampa: ", name)
}

# ---- Mirtingumo ir gimstamumo prognozės ----
mo <- project$mortality
mortality <- if (!is.null(mo$scenarios)) mo$scenarios else mo
stopifnot(all(scenario_keys %in% names(mortality)))
for (sc in scenario_keys) for (sx in c("F", "M")) {
  key <- paste0("mx_", sx)
  mortality[[sc]][[key]] <- check_matrix(
    mortality[[sc]][[key]], age_keys, year_keys,
    paste(sc, key), strict_positive = TRUE)
  stopifnot(all(mortality[[sc]][[key]][as.character(107:110), ] < 1))
}

fertility <- project$fertility
stopifnot(all(c("TFR", "ASFR_base", "ASFR_FDM3",
                "PASFR_base", "PASFR_FDM3") %in% names(fertility)))
TFR <- fertility$TFR
stopifnot(length(TFR) == length(years), all(is.finite(TFR)), all(TFR > 0))
if (!is.null(names(TFR))) stopifnot(identical(names(TFR), year_keys))
names(TFR) <- year_keys
if (!is.null(fertility$profile_base_year))
  stopifnot(identical(as.integer(fertility$profile_base_year), 2021L))

# Jeigu PASFR matrica neturi amžiaus ir metų žymų, jos atkuriamos pagal patikrintą tvarką.
P_FDM <- fertility$PASFR_FDM3
stopifnot(is.matrix(P_FDM), is.numeric(P_FDM),
          identical(as.integer(dim(P_FDM)), c(35L, 51L)),
          identical(as.character(fertility$ages), fert_keys),
          identical(as.character(fertility$years), year_keys))
if (!is.null(rownames(P_FDM))) stopifnot(identical(rownames(P_FDM), fert_keys))
if (!is.null(colnames(P_FDM))) stopifnot(identical(colnames(P_FDM), year_keys))
dimnames(P_FDM) <- list(fert_keys, year_keys)
PASFR_base <- check_matrix(fertility$PASFR_base, fert_keys, year_keys, "PASFR_base")
PASFR_FDM3 <- check_matrix(P_FDM, fert_keys, year_keys, "PASFR_FDM3")
ASFR_base <- sweep(PASFR_base, 2, TFR, "*")
ASFR_FDM3 <- sweep(PASFR_FDM3, 2, TFR, "*")
assert_close(colSums(PASFR_base), rep(1, length(years)), "PASFR bazinis", 1e-9)
assert_close(colSums(PASFR_FDM3), rep(1, length(years)), "PASFR FDM3", 1e-9)
assert_close(ASFR_base, check_matrix(fertility$ASFR_base, fert_keys,
                                    year_keys, "ASFR_base"), "ASFR bazinis", 1e-9)
assert_close(ASFR_FDM3, check_matrix(fertility$ASFR_FDM3, fert_keys,
                                    year_keys, "ASFR_FDM3"), "ASFR FDM3", 1e-9)

# ---- Pradinė populiacija ir gimimų pasiskirstymas pagal lytį ----
population_data <- read_table(population_file, skip = 2, na = ".",
                              show_col_types = FALSE)
stopifnot(all(c("Year", "Age", "Female", "Male") %in% names(population_data)))
pop2025 <- population_data %>%
  filter(Year == 2025) %>%
  mutate(Age_num = suppressWarnings(as.integer(gsub("\\+", "", as.character(Age))))) %>%
  filter(Age_num %in% ages) %>% arrange(Age_num)
stopifnot(nrow(pop2025) == length(ages),
          identical(as.integer(pop2025$Age_num), as.integer(ages)),
          all(is.finite(pop2025$Female)), all(is.finite(pop2025$Male)),
          all(pop2025$Female >= 0), all(pop2025$Male >= 0))
start_F <- as.numeric(pop2025$Female)
start_M <- as.numeric(pop2025$Male)

# Eurostat 2015–2024 m. gimimai pagal lytį, išsaugota tyrimo kopija.
birth_sex <- readr::read_csv(file.path(eurostat_dir, "gimimu_lyciu_dalys.csv"),
                            show_col_types = FALSE)
stopifnot(nrow(birth_sex) == 2L, setequal(birth_sex$Sex, c("F", "M")),
          all(is.finite(birth_sex$Births)), all(birth_sex$Births > 0))
share_F <- birth_sex$Births[birth_sex$Sex == "F"] / sum(birth_sex$Births)
share_M <- 1 - share_F

# L_x = l_x (1-exp(-m_x))/m_x; S_x = L_(x+1)/L_x.
# Naujagimiai: S_0 = L_0/l_0 = (1-exp(-m_0))/m_0.
# 110+ pagal Hyndman-Booth: S_open = T_110/T_109.
# Kannisto logit(m_x) tiesės tęsinys nuo 110 iki 120 metų amžiaus.
# Nuo 121 metų amžiaus taikoma pastovi mirtingumo galia, lygi m_120.
# Apskaičiuoja santykį (1 - exp(-m))/m, naudojamą asmens metams įvertinti.
# m – centrinis mirtingumo dažnis arba dažnių vektorius.
# Grąžina koeficientų reikšmes; arti nulio taikomas Teiloro skleidinys.
exposure_factor <- function(m) {
  ifelse(abs(m) < 1e-7, 1 - m/2 + m^2/6, -expm1(-m)/m)
}

# Sudaro vienų metų periodinę mirtingumo lentelę ir išgyvenimo koeficientus.
# mx – 0–110 metų amžiaus mirtingumo dažnių vektorius.
# tail_multiplier – Kannisto nuolydžio daugiklis ekstrapoliuojant nuo 111 metų.
# include_after_120 – ar įtraukti asmens metus nuo tikslaus 121 m. amžiaus.
# Grąžina amžiaus grupių, atviros grupės (dviem metodais) ir naujagimių
# išgyvenimo koeficientų sąrašą.
make_survival_year <- function(mx, tail_multiplier = 1, include_after_120 = TRUE) {
  stopifnot(length(mx) == 111L, all(is.finite(mx)), all(mx > 0))
  names(mx) <- age_keys
  old_logit <- qlogis(mx[as.character(107:110)])
  slope_steps <- diff(old_logit)
  slope <- mean(slope_steps)
  stopifnot(all(mx[as.character(107:110)] < 1), slope > 0,
            max(abs(slope_steps - slope)) < 1e-4,
            is.finite(tail_multiplier), tail_multiplier > 0)
  older <- 111:kannisto_max_age
  mx_all <- c(as.numeric(mx),
              plogis(qlogis(mx["110"]) + slope * tail_multiplier * (older - 110)))
  l <- numeric(kannisto_max_age + 2L)
  l[1] <- 1
  for (i in seq_along(mx_all)) l[i + 1L] <- l[i] * exp(-mx_all[i])
  L <- l[seq_along(mx_all)] * exposure_factor(mx_all)
  names(L) <- as.character(0:kannisto_max_age)
  remaining <- if (include_after_120) {
    l[kannisto_max_age + 2L] / mx_all[kannisto_max_age + 1L]
  } else 0
  T110 <- sum(L[as.character(110:kannisto_max_age)]) + remaining
  T109 <- L["109"] + T110
  T111 <- T110 - L["110"]
  list(age = as.numeric(L[as.character(1:110)] / L[as.character(0:109)]),
       open = as.numeric(T110/T109),
       adapted_open = as.numeric(T111/T110),
       birth = as.numeric(exposure_factor(mx["0"])))
}

# Apskaičiuoja viso projekcijos laikotarpio išgyvenimo koeficientus.
# mx_matrix – mirtingumo dažnių matrica; method – skaičiavimo metodas.
# tail_multiplier – Kannisto ekstrapoliacijos nuolydžio daugiklis.
# include_after_120 – ar įtraukti asmens metus nuo tikslaus 121 m. amžiaus.
# Grąžina amžiaus grupių koeficientų matricą, atviros grupės ir naujagimių
# koeficientų vektorius bei atviros grupės skaičiavimo schemą.
make_survival <- function(mx_matrix, method = "HB_ORIGINAL", tail_multiplier = 1,
                          include_after_120 = TRUE) {
  out <- list(age = matrix(NA_real_, 110L, length(years),
                           dimnames = list(as.character(0:109), year_keys)),
              open = setNames(numeric(length(years)), year_keys),
              birth = setNames(numeric(length(years)), year_keys),
              open_scheme = if (method == "HB_ORIGINAL") "COMBINED" else "SEPARATE")
  stopifnot(method %in% c("HB_ORIGINAL", "L_KANNISTO", "L_BIRTH",
                          "L_ONLY", "LEGACY"))
  for (yy in year_keys) {
    m <- mx_matrix[, yy]
    if (method == "LEGACY") {
      out$age[, yy] <- exp(-m[as.character(0:109)])
      out$open[yy] <- exp(-m["110"])
      out$birth[yy] <- exp(-m["0"] / 2)
    } else {
      s <- make_survival_year(m, tail_multiplier, include_after_120)
      out$age[, yy] <- s$age
      out$open[yy] <- switch(method,
        HB_ORIGINAL = s$open,
        L_KANNISTO = s$adapted_open,
        L_BIRTH = exp(-m["110"]),
        L_ONLY = exp(-m["110"]))
      out$birth[yy] <- if (method == "L_ONLY")
        exp(-m["0"] / 2) else s$birth
    }
  }
  stopifnot(all(out$age > 0 & out$age <= 1 + 1e-9),
            all(out$open > 0 & out$open <= 1),
            all(out$birth > 0 & out$birth <= 1))
  out
}

survival <- setNames(lapply(scenario_keys, function(sc) {
  list(F = make_survival(mortality[[sc]]$mx_F),
       M = make_survival(mortality[[sc]]$mx_M))
}), scenario_keys)

# ---- Kohortų komponentų projekcija ----
# Uždaros amžiaus grupės: N_(x+1,t+1) = N_(x,t) L_(x+1,t)/L_(x,t), x=0,...,108.
# Atvira grupė: N_(110+,t+1) = (N_(109,t)+N_(110+,t)) T_(110,t)/T_(109,t).
# Gimimai: B_t = sum_(x=15)^49 (F_(x,t)+F_(x,t+1))/2 * ASFR_(x,t).
# Sudaro gyventojų projekciją kohortų komponentų metodu be grynosios migracijos.
# name – scenarijaus pavadinimas; surv_F, surv_M – moterų ir vyrų išgyvenimo
# koeficientų sąrašai; ASFR – gimstamumo rodiklių pagal amžių matrica.
# Grąžina moterų ir vyrų populiacijos matricas, suvestinę, gimimų ir mirčių lenteles.
project_population <- function(name, surv_F, surv_M, ASFR) {
  F <- matrix(0, length(ages), length(years),
              dimnames = list(age_keys, year_keys))
  M <- F
  F[, "2025"] <- start_F
  M[, "2025"] <- start_M
  births <- numeric(length(transitions))
  deaths <- numeric(length(transitions))
  for (i in seq_along(transitions)) {
    t <- as.character(transitions[i])
    t1 <- as.character(transitions[i] + 1L)
    for (x in 0:108) {
      ax <- as.character(x)
      ax1 <- as.character(x + 1L)
      F[ax1, t1] <- F[ax, t] * surv_F$age[ax, t]
      M[ax1, t1] <- M[ax, t] * surv_M$age[ax, t]
    }
    if (surv_F$open_scheme == "COMBINED") {
      F["110", t1] <- (F["109", t] + F["110", t]) * surv_F$open[t]
    } else {
      F["110", t1] <- F["109", t] * surv_F$age["109", t] +
        F["110", t] * surv_F$open[t]
    }
    if (surv_M$open_scheme == "COMBINED") {
      M["110", t1] <- (M["109", t] + M["110", t]) * surv_M$open[t]
    } else {
      M["110", t1] <- M["109", t] * surv_M$age["109", t] +
        M["110", t] * surv_M$open[t]
    }
    female_exposure <- 0.5 * (F[fert_keys, t] + F[fert_keys, t1])
    births[i] <- sum(female_exposure * ASFR[, t])
    F["0", t1] <- births[i] * share_F * surv_F$birth[t]
    M["0", t1] <- births[i] * share_M * surv_M$birth[t]
    deaths[i] <- sum(F[, t]) + sum(M[, t]) + births[i] -
      sum(F[, t1]) - sum(M[, t1])
  }
  total <- colSums(F) + colSums(M)
  age014 <- colSums(F[as.character(0:14), , drop = FALSE] +
                       M[as.character(0:14), , drop = FALSE])
  age1564 <- colSums(F[as.character(15:64), , drop = FALSE] +
                        M[as.character(15:64), , drop = FALSE])
  age65 <- colSums(F[as.character(65:110), , drop = FALSE] +
                      M[as.character(65:110), , drop = FALSE])
  summary <- data.frame(Scenario = name, Year = years,
                        Female = colSums(F), Male = colSums(M), Total = total,
                        Age_0_14 = age014, Age_15_64 = age1564,
                        Age_65_plus = age65, Age_110_plus = F["110", ] + M["110", ],
                        Share_65_plus = 100 * age65 / total,
                        Old_age_dependency_ratio = 100 * age65 / age1564)
  births_data <- data.frame(Scenario = name, Year = transitions, Births = births)
  deaths_data <- data.frame(Scenario = name, Year = transitions, Deaths_implied = deaths)
  stopifnot(all(is.finite(total)), all(F >= 0), all(M >= 0),
            all(deaths > -1e-5))
  assert_close(age014 + age1564 + age65, total, paste(name, "age groups"))
  assert_close(diff(total), births - deaths, paste(name, "population balance"))
  list(F = F, M = M, summary = summary, births = births_data,
       deaths = deaths_data)
}

# ---- Bazinis ir alternatyvūs scenarijai ----
mort_runs <- setNames(lapply(scenario_keys, function(sc) {
  project_population(sc, survival[[sc]]$F, survival[[sc]]$M, ASFR_base)
}), scenario_keys)
base <- mort_runs$LT1
mort_summary <- bind_rows(lapply(mort_runs, `[[`, "summary"))
mort_births <- bind_rows(lapply(mort_runs, `[[`, "births"))
mort_deaths <- bind_rows(lapply(mort_runs, `[[`, "deaths"))

# TFR nuokrypis ±0,20 pasiekiamas 2075 m.; tai nėra pasikliautinieji intervalai.
delta <- 0.20 * (years - min(years)) / (max(years) - min(years))
tfr_paths <- list(TFR_zemas = pmax(0.01, as.numeric(TFR) - delta),
                  TFR_bazinis = as.numeric(TFR),
                  TFR_aukstas = as.numeric(TFR) + delta)
tfr_runs <- setNames(lapply(names(tfr_paths), function(nm) {
  ASFR <- sweep(PASFR_base, 2, tfr_paths[[nm]], "*")
  project_population(nm, survival$LT1$F, survival$LT1$M, ASFR)
}), names(tfr_paths))
fdm_run <- project_population("FDM3", survival$LT1$F,
                              survival$LT1$M, ASFR_FDM3)
tfr_summary <- bind_rows(lapply(tfr_runs, `[[`, "summary"))
profile_summary <- bind_rows(
  transform(base$summary, Scenario = "Pastovus_profilis"), fdm_run$summary)
assert_close(tfr_runs$TFR_bazinis$summary$Total, base$summary$Total,
             "TFR bazinis = LT1")



# ---- Bendra 12 demografinių scenarijų analizė ----

fertility_variants <- list(
  
  Zemas_TFR = sweep(
    PASFR_base, 2, tfr_paths$TFR_zemas, "*"
  ),
  
  Bazinis_TFR = ASFR_base,
  
  Aukstas_TFR = sweep(
    PASFR_base, 2, tfr_paths$TFR_aukstas, "*"
  ),
  
  FDM3 = ASFR_FDM3
)

combined_grid <- expand.grid(
  Mortality = scenario_keys,
  Fertility = names(fertility_variants),
  stringsAsFactors = FALSE
)

combined_grid$Scenario <- paste0(
  "S", seq_len(nrow(combined_grid))
)

combined_runs <- setNames(
  lapply(seq_len(nrow(combined_grid)), function(i) {
    
    sc <- combined_grid$Scenario[i]
    mo <- combined_grid$Mortality[i]
    fe <- combined_grid$Fertility[i]
    
    project_population(
      name = sc,
      surv_F = survival[[mo]]$F,
      surv_M = survival[[mo]]$M,
      ASFR = fertility_variants[[fe]]
    )
    
  }),
  combined_grid$Scenario
)

# Apskaičiuojami visų scenarijų demografiniai rodikliai.

combined_summary <- bind_rows(
  lapply(names(combined_runs), function(sc) {
    
    run <- combined_runs[[sc]]
    
    population_20_64 <- colSums(
      run$F[as.character(20:64), , drop = FALSE] +
        run$M[as.character(20:64), , drop = FALSE]
    )
    
    run$summary %>%
      mutate(
        Age_20_64 = as.numeric(population_20_64),
        
        Dependency_20_64 =
          100 * Age_65_plus / Age_20_64
      )
    
  })
) %>%
  left_join(combined_grid, by = "Scenario")

# Skirtumai nuo bazinio S5 scenarijaus

combined_baseline <- combined_summary %>%
  filter(Scenario == "S5") %>%
  select(
    Year,
    Baseline_population = Total,
    Baseline_dependency = Dependency_20_64
  )

combined_summary <- combined_summary %>%
  left_join(combined_baseline, by = "Year") %>%
  mutate(
    Population_difference =
      Total - Baseline_population,
    
    Dependency_difference_pp =
      Dependency_20_64 - Baseline_dependency
  )

# Patikros

stopifnot(
  length(combined_runs) == 12L,
  nrow(combined_summary) == 12L * length(years)
)

assert_close(
  combined_runs$S5$F,
  base$F,
  "S5 moteru populiacija sutampa su bazine"
)

assert_close(
  combined_runs$S5$M,
  base$M,
  "S5 vyru populiacija sutampa su bazine"
)

# Pagrindiniai rezultatai

combined_selected <- combined_summary %>%
  filter(Year %in% c(2050, 2075)) %>%
  select(
    Scenario,
    Mortality,
    Fertility,
    Year,
    Total,
    Age_65_plus,
    Share_65_plus,
    Age_15_64,
    Age_20_64,
    Old_age_dependency_ratio,
    Dependency_20_64,
    Population_difference,
    Dependency_difference_pp
  )

export_table(
  combined_summary,
  "bendri_demografiniai_scenarijai.csv"
)


# Bendras demografinio priklausomybės rodiklio grafikas.

heatmap_data <- combined_summary %>%
  filter(Year %in% c(2050, 2075)) %>%
  mutate(
    Mortality_label = factor(
      Mortality,
      levels = c("LT0", "LT1", "LT15"),
      labels = c("0 %", "1 %", "1,5 %")
    ),
    Fertility_label = factor(
      Fertility,
      levels = c(
        "FDM3",
        "Aukstas_TFR",
        "Bazinis_TFR",
        "Zemas_TFR"
      ),
      labels = c(
        "FDM(3)",
        "Aukštesnis TFR",
        "Bazinis TFR",
        "Žemesnis TFR"
      )
    ),
    Value_label = formatC(
      Dependency_20_64,
      format = "f",
      digits = 1,
      decimal.mark = ","
    )
  )

p_combined <- ggplot(
  heatmap_data,
  aes(
    x = Mortality_label,
    y = Fertility_label,
    fill = Dependency_20_64
  )
) +
  
  geom_tile(
    colour = "white",
    linewidth = 0.7
  ) +
  
  geom_tile(
    data = subset(heatmap_data, Scenario == "S5"),
    colour = mif_dark,
    linewidth = 1.2
  ) +
  
  geom_text(
    aes(
      label = Value_label,
      colour = Dependency_20_64 >= 64
    ),
    size = 3.8
  ) +
  
  scale_colour_manual(
    values = c(
      "FALSE" = "#17365D",
      "TRUE" = "white"
    ),
    guide = "none"
  ) +
  
  scale_fill_gradient(
    low = "#E8F0F8",
    high = "#154F81",
    limits = c(50, 75),
    breaks = seq(50, 75, 5),
    name = "Rodiklis, %"
  ) +
  
  facet_wrap(~ Year, nrow = 1) +
  
  labs(
    x = "Ilgalaikis mirtingumo gerėjimo tempas",
    y = NULL
  ) +
  
  theme_mif() +
  
  theme(
    panel.grid = element_blank(),
    legend.position = "bottom"
  )

save_plot(
  p_combined,
  "39_bendri_demografiniai_scenarijai.pdf",
  4.2,
  width = 8
)

cat("\n12 DEMOGRAFINIU SCENARIJU REZULTATAI\n")

print(
  as.data.frame(combined_selected),
  digits = 7,
  row.names = FALSE
)

cat("\nSCENARIJU PALYGINIMAS 2075 M.\n")

print(
  combined_selected %>%
    filter(Year == 2075) %>%
    arrange(Dependency_20_64) %>%
    select(
      Scenario,
      Mortality,
      Fertility,
      Total,
      Dependency_20_64,
      Dependency_difference_pp
    ) %>%
    as.data.frame(),
  digits = 7,
  row.names = FALSE
)



# Atskirų išgyvenimo koeficientų skaičiavimo metodų palyginimas.
method_keys <- c("LEGACY", "L_ONLY", "L_BIRTH", "L_KANNISTO", "HB_ORIGINAL")
method_runs <- setNames(lapply(method_keys, function(md) {
  sF <- make_survival(mortality$LT1$mx_F, md)
  sM <- make_survival(mortality$LT1$mx_M, md)
  project_population(md, sF, sM, ASFR_base)
}), method_keys)
method_summary <- bind_rows(lapply(method_runs, `[[`, "summary"))
method_summary <- method_summary %>%
  group_by(Year) %>%
  mutate(Difference_from_old_65plus = Age_65_plus -
           Age_65_plus[Scenario == "LEGACY"]) %>% ungroup()
assert_close(method_runs$HB_ORIGINAL$summary$Total, base$summary$Total, "HB metodas")

# Jautrumas Kannisto nuolydžiui, nekeičiant kitų prielaidų.
tail_multipliers <- c(0.8, 1.0, 1.2)
tail_runs <- setNames(lapply(tail_multipliers, function(k) {
  sF <- make_survival(mortality$LT1$mx_F, "HB_ORIGINAL", k)
  sM <- make_survival(mortality$LT1$mx_M, "HB_ORIGINAL", k)
  project_population(paste0("Kannisto_d_x", k), sF, sM, ASFR_base)
}), c("d_80proc", "d_100proc", "d_120proc"))
tail_summary <- bind_rows(lapply(tail_runs, `[[`, "summary"))
assert_close(tail_runs$d_100proc$summary$Total, base$summary$Total,
             "Kannisto bazinis nuolydis")

# ---- Atviros 110+ grupės jautrumas 121+ asmens metams ----
# Keičiama tik T_121 dedamoji: l_121/m_120 pakeičiama nuliu.
# Trys mirtingumo scenarijai, bazinė gimstamumo prognozė.
sensitivity_121 <- bind_rows(lapply(scenario_keys, function(sc) {
  original <- mort_runs[[sc]]
  alt_F <- make_survival(mortality[[sc]]$mx_F, include_after_120 = FALSE)
  alt_M <- make_survival(mortality[[sc]]$mx_M, include_after_120 = FALSE)
  alternative <- project_population(sc, alt_F, alt_M, ASFR_base)
  # Patikrinama, kad pokytis apsiriboja atvira amžiaus grupe.
  assert_close(original$F[as.character(0:109), ],
               alternative$F[as.character(0:109), ], paste(sc, "F 0-109"))
  assert_close(original$M[as.character(0:109), ],
               alternative$M[as.character(0:109), ], paste(sc, "M 0-109"))
  # Skirtumas skaičiuojamas iš 110+ grupės, išvengiant artimų didelių
  # bendro gyventojų skaičiaus reikšmių atimties.
  delta_open <- alternative$summary$Age_110_plus - original$summary$Age_110_plus
  assert_close(alternative$summary$Total - original$summary$Total,
               delta_open, paste(sc, "121+ poveikis"))
  data.frame(Scenario = sc, Year = years,
             Age_110_plus_base = original$summary$Age_110_plus,
             Age_110_plus_no_121 = alternative$summary$Age_110_plus,
             Difference_Total = delta_open)
}))
sensitivity_121_summary <- sensitivity_121 %>%
  group_by(Scenario) %>%
  summarise(Difference_2075 = Difference_Total[Year == 2075L],
            Max_abs_difference = max(abs(Difference_Total)),
            .groups = "drop")
export_table(sensitivity_121, "121_amziaus_jautrumas.csv")
cat("\n121+ AMZIAUS JAUTRUMO ANALIZE\n")
print(as.data.frame(sensitivity_121_summary), digits = 9, row.names = FALSE)

# ---- Gyventojų projekcijos rezultatai ----
export_table(base$summary, "bazine_gyventoju_projekcija.csv")
# 15–49 m. moterų ekspozicija – metų pradžios ir pabaigos skaičių vidurkis.
female_exposure <- (colSums(base$F[fert_keys, as.character(transitions), drop = FALSE]) +
                    colSums(base$F[fert_keys, as.character(transitions + 1L), drop = FALSE])) / 2
birth_death_table <- base$births %>%
  left_join(base$deaths, by = c("Scenario", "Year")) %>%
  mutate(Female_exposure_15_49 = as.numeric(female_exposure))
export_table(birth_death_table, "gimimu_ir_mirciu_prognozes.csv")
scenario_table <- bind_rows(mort_summary,
                            filter(tfr_summary, Scenario != "TFR_bazinis"),
                            fdm_run$summary)
export_table(scenario_table, "demografiniu_scenariju_palyginimas.csv")
project$population <- list(baseline = base, mortality = mort_runs, TFR = tfr_runs,
                           FDM3 = fdm_run, methods = method_runs, tail = tail_runs,
                           share_F = share_F, share_M = share_M,
                           sensitivity_121 = sensitivity_121,
                           sensitivity_121_summary = sensitivity_121_summary)

# ---- Magistrinio darbo grafikai ----
# Lietuviškos diakritinės raidės grafikuose koduojamos Unicode sekomis.

p_births <- ggplot(base$births, aes(Year, Births)) +
  geom_line(colour = mif_dark, linewidth = 0.9) +
  scale_y_mif(base$births$Births, labels = number_lt, n = 5) +
  labs(x = "Metai", y = "Gimim\u0173 skai\u010dius") + theme_mif()
save_plot(p_births, "08_gimimu_prognoze.pdf", 3.7)

p_deaths <- ggplot(base$deaths, aes(Year, Deaths_implied)) +
  geom_line(colour = mif_dark, linewidth = 0.9) +
  scale_y_mif(base$deaths$Deaths_implied, labels = number_lt, n = 5) +
  labs(x = "Metai", y = "Mir\u010di\u0173 skai\u010dius") + theme_mif()
save_plot(p_deaths, "08a_mirciu_prognoze.pdf", 3.7)

p_total <- ggplot(base$summary, aes(Year, Total)) +
  geom_line(colour = mif_dark, linewidth = 0.9) +
  scale_y_mif(base$summary$Total, labels = number_lt, n = 4) +
  labs(x = "Metai", y = "Gyventoj\u0173 skai\u010dius") + theme_mif()
save_plot(p_total, "09_gyventoju_prognoze.pdf", 3.7)

age_groups <- base$summary %>%
  select(Year, Age_0_14, Age_15_64, Age_65_plus) %>%
  pivot_longer(-Year, names_to = "Group", values_to = "Population") %>%
  mutate(Group = factor(Group,
    levels = c("Age_0_14", "Age_15_64", "Age_65_plus"),
    labels = c("0\u201314 m.", "15\u201364 m.", "65+ m.")))
p_age <- ggplot(age_groups, aes(Year, Population, colour = Group,
                                linetype = Group)) +
  geom_line(linewidth = 0.85) +
  scale_colour_manual(values = c(mif_light, mif_dark, mif_mid)) +
  scale_linetype_manual(values = c("dotted", "solid", "dashed")) +
  scale_y_mif(age_groups$Population, labels = number_lt, n = 5) +
  labs(x = "Metai", y = "Gyventoj\u0173 skai\u010dius",
       colour = "Am\u017eiaus grup\u0117", linetype = "Am\u017eiaus grup\u0117") + theme_mif()
save_plot(p_age, "10_gyventojai_pagal_amziaus_grupes.pdf", 4)

p_share <- ggplot(base$summary, aes(Year, Share_65_plus)) +
  geom_line(colour = mif_dark, linewidth = 0.9) +
  scale_y_mif(base$summary$Share_65_plus) +
  labs(x = "Metai", y = "65 met\u0173 ir vyresni\u0173 gyventoj\u0173 dalis, %") +
  theme_mif()
save_plot(p_share, "11_65plus_dalis.pdf", 3.7)

p_mort <- ggplot(mort_summary, aes(Year, Total, colour = Scenario,
                                   linetype = Scenario)) +
  geom_line(linewidth = 0.9) +
  scale_colour_manual(values = c(LT0 = mif_light, LT1 = mif_dark, LT15 = mif_mid),
                      labels = c(LT0 = "0 %", LT1 = "1 % (bazinis)", LT15 = "1,5 %")) +
  scale_linetype_manual(values = c(LT0 = "dotted", LT1 = "solid", LT15 = "dashed"),
                        labels = c(LT0 = "0 %", LT1 = "1 % (bazinis)", LT15 = "1,5 %")) +
  scale_y_mif(mort_summary$Total, labels = number_lt, n = 4) +
  labs(x = "Metai", y = "Gyventoj\u0173 skai\u010dius",
       colour = "Mirtingumo ger\u0117jimas", linetype = "Mirtingumo ger\u0117jimas") +
  theme_mif() + theme(legend.title.position = "top")
save_plot(p_mort, "13_gyventoju_mirtingumo_scenarijai.pdf", 4.2)

p_tfr <- ggplot(tfr_summary, aes(Year, Total, colour = Scenario,
                                 linetype = Scenario)) +
  geom_line(linewidth = 0.9) +
  scale_colour_manual(
    values = c(TFR_zemas = "#D55E00", TFR_bazinis = mif_dark,
               TFR_aukstas = "#009E73"),
    breaks = c("TFR_zemas", "TFR_bazinis", "TFR_aukstas"),
    labels = c(TFR_zemas = "\u017demas TFR (-0,20)",
               TFR_bazinis = "Bazinis TFR", TFR_aukstas = "Auk\u0161tas TFR (+0,20)")) +
  scale_linetype_manual(values = c(TFR_zemas = "dashed", TFR_bazinis = "solid",
                                   TFR_aukstas = "dotted"),
                        breaks = c("TFR_zemas", "TFR_bazinis", "TFR_aukstas")) +
  scale_y_mif(tfr_summary$Total, labels = number_lt, n = 4) +
  labs(x = "Metai", y = "Gyventoj\u0173 skai\u010dius",
       colour = "TFR scenarijus", linetype = "TFR scenarijus") +
  theme_mif() +
  guides(linetype = "none",
         colour = guide_legend(nrow = 2, byrow = TRUE,
             override.aes = list(linetype = c("dashed", "solid", "dotted"),
                                 linewidth = 1.1)))
save_plot(p_tfr, "14_gyventoju_TFR_jautrumas.pdf", 4.3)

cat("\nGYVENTOJU PROJEKCIJA (HYNDMAN--BOOTH) BAIGTA\n")
print(base$summary %>% filter(Year %in% c(2025, 2050, 2075)))
cat("Rezultatu katalogas:", normalizePath(output_dir), "\n")

# Magistrinio darbo grafikų patikra.
required_figures <- c("08_gimimu_prognoze.pdf",
  "08a_mirciu_prognoze.pdf",
  "09_gyventoju_prognoze.pdf",
  "10_gyventojai_pagal_amziaus_grupes.pdf",
  "11_65plus_dalis.pdf",
  "13_gyventoju_mirtingumo_scenarijai.pdf",
  "14_gyventoju_TFR_jautrumas.pdf")
missing_figures <- required_figures[!file.exists(file.path(figures_dir, required_figures))]
if (length(missing_figures)) stop("Truksta grafiku: ", paste(missing_figures, collapse = ", "))
