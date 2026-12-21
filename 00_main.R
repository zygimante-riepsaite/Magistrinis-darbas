# Visas tyrimas paleidžiamas viena komanda: source("00_main.R", encoding = "UTF-8").
# Darbo katalogas turi būti šio projekto aplankas.
# Skaičiavimai atlikti naudojant R 4.5.2.
# Naudojami paketai ir jų versijos nurodyti README.md faile.

main <- function() {
  root <- normalizePath(getwd(), winslash = "/")
  if (!file.exists(file.path(root, "01_funkcijos.R")))
    stop("Nustatykite darbo katalogą į projekto aplanką.")

  # Rezultatai pakeičiami tik tada, kai sėkmingai baigiami visi etapai.
  staging_dir <- tempfile("demografija_")
  dir.create(staging_dir)
  on.exit(unlink(staging_dir, recursive = TRUE), add = TRUE)
  context <- new.env(parent = globalenv())
  context$root <- root
  context$output_dir <- staging_dir
  source(file.path(root, "01_funkcijos.R"), local = context, encoding = "UTF-8")

  stages <- c("02_mirtingumas.R", "03_gimstamumas.R",
              "04_gyventoju_projekcija.R", "05_projekciju_analize.R",
              "06_mirtingumo_patikros.R")
  for (filename in stages) context$run_stage(filename)
  context$verify_outputs()

  final_dir <- file.path(root, "rezultatai")
  for (folder in c("lenteles", "grafikai")) {
    target <- file.path(final_dir, folder)
    dir.create(target, recursive = TRUE, showWarnings = FALSE)
    files <- list.files(file.path(staging_dir, folder), full.names = TRUE)
    if (!all(file.copy(files, target, overwrite = TRUE)))
      stop("Nepavyko išsaugoti rezultatų kataloge ", target)
  }
  message("Baigta: ", length(context$expected_tables), " CSV ir ",
          length(context$expected_figures), " PDF. Katalogas: ", final_dir)
  invisible(context$project)
}

# Tarpinės prognozės saugomos atmintyje, ne RDS failuose.
project_results <- main()


