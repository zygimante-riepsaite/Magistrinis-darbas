# Gyventojų projekcijų palyginimas ir demografinė pensijų sistemos analizė.

if (!exists("project", inherits = TRUE) || is.null(project$population))
  stop("Pirmiausia paleiskite 00_main.R, kad būtų sudarytos gyventojų projekcijos.")
if (!requireNamespace("patchwork", quietly = TRUE))
  stop("Įdiekite patchwork paketą: install.packages('patchwork')")

# ---- Palyginimas su Eurostat ----
local({
  projected <- project$population
  if (is.null(projected$baseline$summary))
    stop("Nėra bazinės gyventojų projekcijos duomenų")

  # Grafikų stilius.

  # Palygina bazinę projekciją su EUROPOP2025 BSL ir NMIGR scenarijais.
  # Argumentų neturi; naudoja projekto rezultatus ir išsaugotą Eurostat duomenų kopiją.
  # Eksportuoja lentelę ir grafikus, nematomai grąžina palyginimo lentelę.
  run_eurostat_comparison <- function() {
    eu_dataset <- "proj_25np"
    eu_scenarios <- c("NMIGR", "BSL")
    eu_years <- 2025:2075

    ours <- projected$baseline$summary %>%
      transmute(Year = as.integer(Year),
                Our_Total = as.numeric(Total),
                Our_0_14 = as.numeric(Age_0_14),
                Our_15_64 = as.numeric(Age_15_64),
                Our_65plus = as.numeric(Age_65_plus),
                Our_Share65 = as.numeric(Share_65_plus),
                Our_OADR = as.numeric(Old_age_dependency_ratio)) %>%
      arrange(Year)
    if (!identical(ours$Year, as.integer(eu_years)) ||
        any(!is.finite(as.matrix(ours[-1]))))
      stop("LT1 bazines projekcijos duomenys netinkami Eurostat palyginimui")

    # Tyrime naudota EUROPOP2025 duomenų kopija: BSL ir NMIGR.
    eu <- readr::read_csv(file.path(eurostat_dir, "EUROPOP2025.csv"), show_col_types = FALSE)
    if (!all(c("Year", "projection", "age", "Value") %in% names(eu)))
      stop("Netinkama EUROPOP2025 duomenų struktūra")
    eu <- eu %>% transmute(Year = as.integer(Year), projection = as.character(projection),
                           age = as.character(age), Value = as.numeric(Value))

    eu <- eu %>%
      filter(projection %in% eu_scenarios, Year %in% eu_years) %>%
      arrange(projection, Year, age)
    if (!nrow(eu) || anyNA(eu[c("Year", "projection", "age", "Value")]) ||
        any(!is.finite(eu$Value)) || any(eu$Value < 0) ||
        anyDuplicated(eu[c("Year", "projection", "age")]))
      stop("Eurostat duomenys nepilni, neigiami ar dubliuojasi")
    if (!setequal(unique(eu$projection), eu_scenarios))
      stop("Negauti abu Eurostat scenarijai: BSL ir NMIGR")

    # Naudojamos oficialios amžiaus grupių reikšmės, jeigu jos pateiktos; kitu atveju sumuojami atskirų amžių duomenys.
    # Atrenka oficialią amžiaus grupės seką arba sumuoja pavienių amžių duomenis.
    # d – scenarijaus duomenys, name – grupės pavadinimas patikros pranešimams.
    # aggregate_code – grupės kodas, single_codes – pavienių amžių kodai.
    # Grąžina pagal metus surikiuotą lentelę su Year ir Value stulpeliais.
    get_age_series <- function(d, name, aggregate_code, single_codes) {
      if (aggregate_code %in% d$age) {
        result <- d %>% filter(age == aggregate_code) %>%
          transmute(Year, Value)
        if (nrow(result) != length(eu_years) ||
            anyDuplicated(result$Year) ||
            !identical(sort(result$Year), as.integer(eu_years)))
          stop("Eurostat agregatas nepilnas: ", name)
      } else {
        if (!all(single_codes %in% unique(d$age)))
          stop("Eurostat truksta amziaus kodu grupei: ", name,
               "; turimi kodai: ", paste(unique(d$age), collapse = ", "))
        result <- d %>% filter(age %in% single_codes) %>%
          group_by(Year) %>%
          summarise(Value = sum(Value), n = n(), .groups = "drop")
        if (nrow(result) != length(eu_years) ||
            !identical(sort(result$Year), as.integer(eu_years)) ||
            any(result$n != length(single_codes)))
          stop("Eurostat vienmeciu amziu duomenys nepilni: ", name)
        result <- result %>% select(Year, Value)
      }
      arrange(result, Year)
    }

    # Apibendrina vieno Eurostat scenarijaus gyventojų projekciją.
    # sc – scenarijaus kodas (BSL arba NMIGR).
    # Grąžina metinę gyventojų skaičiaus, amžiaus grupių, 65+ dalies ir OADR lentelę.
    compile_eurostat <- function(sc) {
      d <- eu %>% filter(projection == sc)
      # Pagalbinė funkcija vieno scenarijaus amžiaus grupės sekai atrinkti.
      # label – grupės pavadinimas, code – agregato kodas, ages – pavienių amžių kodai.
      # Grąžina metų ir gyventojų skaičiaus lentelę.
      get <- function(label, code, ages) get_age_series(d, label, code, ages)
      total <- get("TOTAL", "TOTAL", c("Y_LT1", paste0("Y", 1:99), "Y_GE100")) %>%
        rename(Eurostat_Total = Value)
      young <- get("0-14", "Y_LT15", c("Y_LT1", paste0("Y", 1:14))) %>%
        rename(Eurostat_0_14 = Value)
      working <- get("15-64", "Y15-64", paste0("Y", 15:64)) %>%
        rename(Eurostat_15_64 = Value)
      older <- get("65+", "Y_GE65", c(paste0("Y", 65:99), "Y_GE100")) %>%
        rename(Eurostat_65plus = Value)
      combined <- total %>% inner_join(young, by = "Year") %>%
        inner_join(working, by = "Year") %>%
        inner_join(older, by = "Year") %>%
        mutate(Projection = sc,
               Eurostat_Share65 = 100 * Eurostat_65plus / Eurostat_Total,
               Eurostat_OADR = 100 * Eurostat_65plus / Eurostat_15_64)
      # Visų amžiaus grupių suma turi sutapti su TOTAL, atsižvelgiant į apvalinimo paklaidą.
      discrepancy <- abs(combined$Eurostat_Total - combined$Eurostat_0_14 -
                         combined$Eurostat_15_64 - combined$Eurostat_65plus)
      if (any(discrepancy > pmax(5, combined$Eurostat_Total * 1e-6)) ||
          any(!is.finite(as.matrix(combined[, c("Eurostat_Total", "Eurostat_15_64",
                                                 "Eurostat_65plus", "Eurostat_OADR")]))))
        stop("Eurostat amziaus grupiu suma nesutampa su TOTAL: ", sc)
      combined
    }

    comparison <- bind_rows(lapply(eu_scenarios, compile_eurostat)) %>%
      inner_join(ours, by = "Year") %>%
      mutate(Difference_people = Our_Total - Eurostat_Total,
             Difference_pct = 100 * Difference_people / Eurostat_Total,
             Difference_65plus = Our_65plus - Eurostat_65plus,
             Difference_Share65_pp = Our_Share65 - Eurostat_Share65,
             Difference_OADR_pp = Our_OADR - Eurostat_OADR) %>%
      arrange(Projection, Year)
    if (nrow(comparison) != 2L * length(eu_years) ||
        anyDuplicated(comparison[c("Projection", "Year")]))
      stop("Palyginimas nepilnas: reikalaujama 2 scenariju po 51 metus")

    export_table(comparison, "Eurostat_projekciju_palyginimas.csv")

    legend_keys <- c("Our", "NMIGR", "BSL")
    legend_labels <- c(Our = "\u0160io darbo bazin\u0117",
                       NMIGR = "Eurostat be migracijos",
                       BSL = "Eurostat bazinis")
    legend_colours <- c(Our = mif_dark, NMIGR = "#D55E00", BSL = "#009E73")
    legend_types <- c(Our = "solid", NMIGR = "dashed", BSL = "dotted")
    total_lines <- bind_rows(
      ours %>% transmute(Year, Series = "Our", Value = Our_Total),
      comparison %>% transmute(Year, Series = Projection, Value = Eurostat_Total)) %>%
      mutate(Series = factor(Series, levels = legend_keys))
    p_eu_pop <- ggplot(total_lines, aes(Year, Value, colour = Series,
                                        linetype = Series)) +
      geom_line(linewidth = 0.9) +
      scale_colour_manual(values = legend_colours, breaks = legend_keys,
                          labels = legend_labels[legend_keys]) +
      scale_linetype_manual(values = legend_types, breaks = legend_keys,
                            labels = legend_labels[legend_keys]) +
      scale_y_mif(total_lines$Value, labels = number_lt) +
      labs(x = "Metai", y = "Gyventoj\u0173 skai\u010dius", colour = NULL, linetype = NULL) +
      theme_mif() +
      guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))
    save_plot(p_eu_pop, "29_EUROPOP2025_gyventoju_skaiciaus_palyginimas.pdf",
               width = 6.6, height = 4.4)

    oadr_lines <- bind_rows(
      ours %>% transmute(Year, Series = "Our", Value = Our_OADR),
      comparison %>% transmute(Year, Series = Projection, Value = Eurostat_OADR)) %>%
      mutate(Series = factor(Series, levels = legend_keys))
    p_eu_oadr <- ggplot(oadr_lines, aes(Year, Value, colour = Series,
                                        linetype = Series)) +
      geom_line(linewidth = 0.9) +
      scale_colour_manual(values = legend_colours, breaks = legend_keys,
                          labels = legend_labels[legend_keys]) +
      scale_linetype_manual(values = legend_types, breaks = legend_keys,
                            labels = legend_labels[legend_keys]) +
      scale_y_mif(oadr_lines$Value) +
      labs(x = "Metai", y = "OADR (65+ / 15\u201364 m.), %",
           colour = NULL, linetype = NULL) +
      theme_mif() +
      guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))
    save_plot(p_eu_oadr, "30_EUROPOP2025_OADR_palyginimas.pdf",
               width = 6.6, height = 4.4)

    cat("\nEUROPOP2025 PALYGINIMAS, 2050 IR 2075 M.:\n")
    print(comparison %>% filter(Year %in% c(2050L, 2075L)) %>%
            select(Projection, Year, Our_Total, Eurostat_Total,
                   Difference_pct, Our_OADR, Eurostat_OADR, Difference_OADR_pp))
    message("EUROPOP2025 palyginimas baigtas. Rezultatai: ", output_dir)
    invisible(comparison)
  }

  eurostat_comparison <- run_eurostat_comparison()

  # Magistrinio darbo grafikų patikra.
  required_figures <- c("29_EUROPOP2025_gyventoju_skaiciaus_palyginimas.pdf",
    "30_EUROPOP2025_OADR_palyginimas.pdf")
  missing_figures <- required_figures[!file.exists(file.path(figures_dir, required_figures))]
  if (length(missing_figures)) stop("Truksta grafiku: ", paste(missing_figures, collapse = ", "))
})

# ---- Pensijų sistemos demografiniai rodikliai ----
local({
  projected <- project$population

  # ---- Amžiaus grupių skaičiavimas ----
  ages_work <- as.character(20:64)
  ages_old  <- as.character(65:110)  # 110 zymi 110+ grupe

  years <- as.integer(colnames(projected$baseline$F))
  stopifnot(identical(years, 2025:2075))

  # Apskaičiuoja 65+ ir 20–64 metų gyventojų skaičiaus santykį.
  # run – gyventojų projekcijos rezultatai, scenario – scenarijaus pavadinimas.
  # Grąžina metinę amžiaus grupių skaičių, santykio ir jo procentinės išraiškos lentelę.
  calc_dependency <- function(run, scenario) {
    F <- run$F
    M <- run$M
    stopifnot(is.matrix(F), is.matrix(M),
              identical(dimnames(F), dimnames(M)),
              identical(colnames(F), as.character(years)),
              all(c(ages_work, ages_old) %in% rownames(F)))

    n_work <- colSums(F[ages_work, , drop = FALSE] +
                      M[ages_work, , drop = FALSE])
    n_old <- colSums(F[ages_old, , drop = FALSE] +
                     M[ages_old, , drop = FALSE])
    stopifnot(all(is.finite(n_work)), all(n_work > 0),
              all(is.finite(n_old)), all(n_old >= 0),
              max(abs(n_old - run$summary$Age_65_plus)) < 1e-4)

    data.frame(
      Scenario = scenario,
      Year = years,
      Population_20_64 = as.numeric(n_work),
      Population_65_plus = as.numeric(n_old),
      Dependency_ratio = as.numeric(n_old / n_work),
      Dependency_percent = as.numeric(100 * n_old / n_work)
    )
  }

  runs <- c(
    projected$mortality[c("LT0", "LT1", "LT15")],
    projected$TFR[c("TFR_zemas", "TFR_aukstas")],
    list(FDM3 = projected$FDM3)
  )
  stopifnot(length(runs) == 6L,
            !any(vapply(runs, is.null, logical(1))))

  results <- dplyr::bind_rows(lapply(names(runs), function(s) {
    calc_dependency(runs[[s]], s)
  }))
  stopifnot(nrow(results) == 6L * length(years))

  base <- results[results$Scenario == "LT1", ]
  base_2025 <- base$Dependency_ratio[base$Year == 2025L]
  stopifnot(length(base_2025) == 1L, is.finite(base_2025), base_2025 > 0)
  results$Index_2025_100 <- 100 * results$Dependency_ratio / base_2025
  base <- results[results$Scenario == "LT1", ]

  # Pradinės populiacijos, bazinio TFR ir gimstamumo poveikio patikros.
  stopifnot(max(abs(results$Index_2025_100[
    results$Year == 2025L] - 100)) < 1e-8)
  base_tfr <- calc_dependency(projected$TFR$TFR_bazinis, "TFR_bazinis")
  stopifnot(max(abs(base_tfr$Population_20_64 - base$Population_20_64)) < 1e-4,
            max(abs(base_tfr$Population_65_plus - base$Population_65_plus)) < 1e-4)
  for (s in c("TFR_zemas", "TFR_aukstas", "FDM3")) {
    n_old <- results$Population_65_plus[results$Scenario == s]
    stopifnot(max(abs(n_old - base$Population_65_plus)) < 1e-5)
  }

  # ---- Scenarijų skirtumai nuo bazinės projekcijos ----
  reference <- base[c("Year", "Dependency_percent")]
  names(reference)[2] <- "Baseline_percent"
  differences <- merge(results, reference, by = "Year", sort = FALSE)
  differences$Difference_to_LT1_pp <-
    differences$Dependency_percent - differences$Baseline_percent
  differences <- differences[order(differences$Scenario, differences$Year), ]
  stopifnot(nrow(differences) == 6L * length(years),
            all(is.finite(differences$Difference_to_LT1_pp)),
            max(abs(differences$Difference_to_LT1_pp[
              differences$Scenario == "LT1"])) < 1e-9)

  # ---- Demografinio priklausomybės rodiklio rezultatai ----
  export_table(differences, "pensiju_demografiniai_rodikliai.csv")

  # ---- Magistrinio darbo grafikai ----

  p_index <- ggplot2::ggplot(
    base,
    ggplot2::aes(x = Year, y = Index_2025_100)
  ) +
    ggplot2::geom_line(
      colour = mif_dark,
      linewidth = 0.9
    ) +
    ggplot2::geom_hline(
      yintercept = 100,
      colour = mif_mid,
      linetype = "dotted",
      linewidth = 0.5
    ) +
    ggplot2::scale_x_continuous(
      breaks = seq(2025, 2075, 10)
    ) +
    ggplot2::scale_y_continuous(
      breaks = seq(100, 200, 25),
      limits = c(95, 205)
    ) +
    ggplot2::labs(
      x = "Metai",
      y = "Indeksas (2025 m. = 100)"
    ) +
    theme_mif()
  
  save_plot(
    p_index,
    "34_SODRA_demografinio_priklausomybes_rodiklio_indeksas.pdf",
    3.7
  )

  mort <- results[results$Scenario %in%
                    c("LT0", "LT1", "LT15"), ]
  mort$Panel <- "Mirtingumo scenarijai"
  
  fert <- results[results$Scenario %in%
                    c("LT1", "TFR_zemas", "TFR_aukstas", "FDM3"), ]
  fert$Panel <- "Gimstamumo scenarijai"
  
  mort_levels <- c("LT1", "LT0", "LT15")
  fert_levels <- c("LT1", "TFR_zemas", "TFR_aukstas", "FDM3")
  
  cols <- c(
    LT0 = "#D55E00",
    LT1 = mif_dark,
    LT15 = "#009E73",
    TFR_zemas = "#D55E00",
    TFR_aukstas = "#009E73",
    FDM3 = "#8B5E9F"
  )
  
  lines <- c(
    LT0 = "dashed",
    LT1 = "solid",
    LT15 = "dotted",
    TFR_zemas = "dashed",
    TFR_aukstas = "dotted",
    FDM3 = "dotdash"
  )
  
  labels <- c(
    LT0 = "Gerėjimas 0 %",
    LT1 = "Bazinis scenarijus",
    LT15 = "Gerėjimas 1,5 %",
    TFR_zemas = "Žemesnis TFR",
    TFR_aukstas = "Aukštesnis TFR",
    FDM3 = "FDM(3) profilis"
  )
  
  # Abiem panelėms naudojamos tos pačios Y ašies ribos ir padalos.
  scenario_y <- c(mort$Dependency_percent, fert$Dependency_percent)
  
  scenario_theme <- theme_mif() +
    ggplot2::theme(
      legend.title = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(size = 11),
      legend.key.width = grid::unit(1.0, "cm"),
      legend.position = "bottom"
    )
  
  p_mort <- ggplot2::ggplot(
    mort,
    ggplot2::aes(
      Year, Dependency_percent,
      colour = Scenario,
      linetype = Scenario
    )
  ) +
    ggplot2::geom_line(linewidth = 0.85) +
    ggplot2::facet_wrap(~ Panel) +
    ggplot2::scale_colour_manual(
      name = NULL,
      values = cols,
      breaks = mort_levels,
      labels = labels[mort_levels]
    ) +
    ggplot2::scale_linetype_manual(
      name = NULL,
      values = lines,
      breaks = mort_levels,
      labels = labels[mort_levels]
    ) +
    ggplot2::scale_x_continuous(
      breaks = seq(2025, 2075, 10)
    ) +
    scale_y_mif(scenario_y) +
    ggplot2::labs(x = NULL, y = NULL) +
    scenario_theme +
    ggplot2::guides(
      colour = ggplot2::guide_legend(nrow = 1),
      linetype = ggplot2::guide_legend(nrow = 1)
    ) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank()
    )
  
  p_fert <- ggplot2::ggplot(
    fert,
    ggplot2::aes(
      Year, Dependency_percent,
      colour = Scenario,
      linetype = Scenario
    )
  ) +
    ggplot2::geom_line(linewidth = 0.85) +
    ggplot2::facet_wrap(~ Panel) +
    ggplot2::scale_colour_manual(
      name = NULL,
      values = cols,
      breaks = fert_levels,
      labels = labels[fert_levels]
    ) +
    ggplot2::scale_linetype_manual(
      name = NULL,
      values = lines,
      breaks = fert_levels,
      labels = labels[fert_levels]
    ) +
    ggplot2::scale_x_continuous(
      breaks = seq(2025, 2075, 10)
    ) +
    scale_y_mif(scenario_y) +
    ggplot2::labs(
      x = "Metai",
      y = NULL
    ) +
    scenario_theme +
    ggplot2::guides(
      colour = ggplot2::guide_legend(nrow = 2, byrow = TRUE),
      linetype = ggplot2::guide_legend(nrow = 2, byrow = TRUE)
    )
  
  # Grafikų sujungimas, išlaikant atskiras legendas.
  combined_plots <- patchwork::wrap_plots(
    p_mort, p_fert, ncol = 1, guides = "keep"
  )

  y_title <- patchwork::wrap_elements(
    full = grid::textGrob(
      "Demografinis priklausomybės rodiklis, %",
      rot = 90,
      gp = grid::gpar(fontsize = 12)
    )
  )

  p_scenarios <- patchwork::wrap_plots(
    y_title, combined_plots, ncol = 2,
    widths = c(0.06, 1), guides = "keep"
  )

  save_plot(
    p_scenarios,
    "38_SODRA_demografiniu_scenariju_palyginimas.pdf",
    height = 6.2,
    width = 6.6
  )

  # Magistrinio darbo grafikų patikra.
  required_figures <- c("34_SODRA_demografinio_priklausomybes_rodiklio_indeksas.pdf",
    "38_SODRA_demografiniu_scenariju_palyginimas.pdf")
  missing_figures <- required_figures[!file.exists(file.path(figures_dir, required_figures))]
  if (length(missing_figures)) stop("Truksta grafiku: ", paste(missing_figures, collapse = ", "))
})