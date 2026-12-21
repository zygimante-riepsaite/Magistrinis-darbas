# Lietuvos demografinės raidos modeliavimas

Žygimantė Riepšaitė · Vilniaus universitetas, Matematikos ir informatikos fakultetas · 2026 m.

Magistro baigiamojo darbo „Lietuvos demografinės raidos modeliavimas ir projekcijų taikymas senatvės pensijų sistemos analizei“ R programinis kodas.

Darbe sudaromos Lietuvos gyventojų skaičiaus ir amžiaus struktūros projekcijos 2025–2075 m., atliekama demografinių scenarijų jautrumo analizė ir nagrinėjama demografinių pokyčių reikšmė senatvės pensijų sistemai.

## Taikoma metodika

- Mirtingumo prognozavimas – Puasono Lee–Carter ir koherentinis Kannisto modeliai.
- Gimstamumo prognozavimas – AR(2) modelis ir gimstamumo amžiaus profilio modeliavimas.
- Gyventojų projekcijos – kohortų komponentų metodas, taikant nulinės grynosios migracijos prielaidą.
- Jautrumo analizė – 12 demografinių scenarijų, derinant skirtingas mirtingumo ir gimstamumo prielaidas.

## Projekto struktūra

| Failas | Paskirtis |
|---|---|
| `00_main.R` | Visų skaičiavimų paleidimas |
| `01_funkcijos.R` | Pagalbinės funkcijos ir bendrieji nustatymai |
| `02_mirtingumas.R` | Mirtingumo modeliavimas |
| `03_gimstamumas.R` | Gimstamumo modeliavimas |
| `04_gyventoju_projekcija.R` | Gyventojų projekcijų sudarymas |
| `05_projekciju_analize.R` | Projekcijų ir pensijų sistemos demografinė analizė |
| `06_mirtingumo_patikros.R` | Papildomos mirtingumo modelių patikros |
| `duomenys/` | Duomenys ir jų šaltinių aprašymai |
| `rezultatai/` | Skaičiavimų rezultatų lentelės ir grafikai |

## Duomenų šaltiniai

### Human Mortality Database (HMD)

Mirtingumo modeliams įvertinti naudojami 1995–2024 m. Lietuvos duomenys, o gyventojų projekcijoms sudaryti – pradinė 2025 m. sausio 1 d. populiacija.

HMD duomenų failai saugykloje neplatinami. Norint atkartoti skaičiavimus, iš [Human Mortality Database](https://www.mortality.org/) reikia atsisiųsti Lietuvos duomenų failus ir įkelti juos į katalogą `duomenys/HMD/`:

- `Deaths_1x1.txt`
- `Exposures_1x1.txt`
- `Mx_1x1.txt`
- `Population.txt`

Šaltinis: Human Mortality Database (HMD). Max Planck Institute for Demographic Research, University of California, Berkeley, and French Institute for Demographic Studies. [www.mortality.org](https://www.mortality.org/).

### Eurostat

Naudojami [Eurostat](https://ec.europa.eu/eurostat/databrowser/) duomenų rinkiniai:

| Kodas | Duomenys |
|---|---|
| `demo_find` | Gimstamumo rodikliai |
| `demo_frate` | Gimstamumo rodikliai pagal moters amžių |
| `demo_fasec` | Gyvų gimusių vaikų skaičius pagal motinos amžių ir vaiko lytį |
| `proj_25np` | EUROPOP2025 gyventojų projekcijos |

Skaičiavimams naudojami duomenys pateikti kataloge `duomenys/Eurostat/`.

## Programinė aplinka

Skaičiavimams naudota R 4.5.2 versija.

Naudotų R paketų versijos:

| Paketas | Versija |
|---|---|
| `readr` | 2.2.0 |
| `dplyr` | 1.2.1 |
| `tidyr` | 1.3.2 |
| `ggplot2` | 4.0.2 |
| `forecast` | 9.0.2 |
| `StMoMo` | 0.4.1 |
| `MortCast` | 2.8-0 |
| `stringr` | 1.6.0 |
| `eurostat` | 4.1.1 |
| `gnm` | 1.1-5 |
| `Matrix` | 1.7-4 |

Pagrindinių paketų diegimas:

```r
install.packages(c(
  "readr", "dplyr", "tidyr", "ggplot2",
  "forecast", "StMoMo", "MortCast",
  "stringr", "eurostat"
))
```

PDF grafikams generuoti reikalingas R su Cairo palaikymu ir Calibri šriftas.

## Skaičiavimų paleidimas

1. Atsisiųsti projekto failus.
2. Atsisiųsti HMD duomenis ir įkelti juos į nurodytą katalogą.
3. Įdiegti reikalingus R paketus.
4. Nustatyti darbo katalogą į projekto aplanką.
5. Paleisti:

```r
source("00_main.R", encoding = "UTF-8")
```

## Rezultatai

Skaičiavimų rezultatai pateikiami kataloguose:

- `rezultatai/lenteles/` – CSV lentelės;
- `rezultatai/grafikai/` – PDF grafikai.

Pensijų sistemos analizė grindžiama demografinėmis projekcijomis.