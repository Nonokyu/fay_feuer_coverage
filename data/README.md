# Data

Public aggregated data read by `R/03_realistic_example.R`, `R/03b_higher_levels.R` and `R/05_table2_tau_limit.R`.
No individual-level data are used. All files were obtained on 2026-12-01.

Two files are distributed here: `standard_populations.csv` and `wb_population_2020.csv`. Three files are not
distributed, because the terms of redistribution of their sources were not confirmed: `gho_lifetable_2019.csv`,
`kwt_population_2022.csv` and `fay1997_table2.csv`. The section "Files not distributed" describes how to obtain
them and how to format them. `R/03`, `R/03b` and `R/05` check for them at the start and stop with a message if one is
missing; the recorded outputs of these scripts are in `output/`, and `run_all.sh` skips the three scripts
(and keeps their recorded outputs) when a file is missing.

The distributed files are not covered by the license of the code in this repository (`LICENSE`). Their use is
subject to the terms of their sources, summarized below as read on the sources' web pages on 2026-12-02.

## Files distributed

### `standard_populations.csv`

Columns `age`, `us2000_std_million`, `esp2013_std_million`, `who2000_2025_std_million`: number per million in 19
age groups (00, 01-04, 05-09, ..., 80-84, 85+); each column sums to 1,000,000.

- Source: National Cancer Institute, Surveillance, Epidemiology, and End Results (SEER) Program, "Standard
  Populations - 19 Age Groups", <https://seer.cancer.gov/stdpopulations/stdpop.19ages.html>. Columns "2000 U.S.
  Standard Million" (table "U.S. Standard Population, 1940-2000"), "European (EU-27 plus EFTA 2011-2030) Std
  Million" (European standard population 2013) and "World (WHO 2000-2025) Standard".
- Terms: the NCI copyright and reuse policy (<https://www.cancer.gov/policies/copyright-reuse>) states that the
  text of NCI web sites is free of copyright and may be reused with credit to the National Cancer Institute.
  The European and World standards are reproduced by SEER from Eurostat and the World Health Organization.

### `wb_population_2020.csv`

Columns `iso3`, `sex`, `age`, `year`, `population`: 2020 population by five-year age group (80 and over as one
group) and sex for Qatar (QAT), the United Arab Emirates (ARE), Kuwait (KWT), Bahrain (BHR), Oman (OMN), Saudi
Arabia (SAU), the Maldives (MDV), the United States (USA) and Japan (JPN).

- Source: World Bank, World Development Indicators, API source 40 (Population estimates and projections, based on
  the United Nations World Population Prospects), indicators `SP.POP.0004.MA` to `SP.POP.80UP.FE`, for example
  <https://api.worldbank.org/v2/country/QAT/indicator/SP.POP.80UP.MA?format=json&date=2020>.
- Terms: the World Bank Data Catalog lists the World Development Indicators under the Creative Commons
  Attribution 4.0 International license (CC BY 4.0).

## Files not distributed

Save each file in `data/` under the name given, as a comma-separated file with a header line and the columns in
the order given (R reads them with `read.csv`; `age` is read as text).

### `gho_lifetable_2019.csv`

WHO estimates of the 2019 life tables, from the World Health Organization, Global Health Observatory (GHO)
OData API. Terms: WHO's terms and conditions of use for WHO data compilations
(<https://www.who.int/about/policies/publishing/data-policy/terms-and-conditions>); cite as "WHO, title of
dataset, year, date of access".

1. For each of the nine countries QAT, ARE, KWT, BHR, OMN, SAU, MDV, USA, JPN and each of the two indicators
   `LIFE_0000000029` (nMx, age-specific death rate) and `LIFE_0000000033` (nLx, person-years lived), download
   ```
   https://ghoapi.azureedge.net/api/<indicator>?$filter=SpatialDim eq '<ISO3>' and TimeDim eq 2019
   ```
   (18 requests; the spaces are URL-encoded as `%20`). Each response is JSON with a list `value`; each element
   has `SpatialDim` (country), `TimeDim` (2019), `Dim1` (sex: `SEX_BTSX`, `SEX_MLE`, `SEX_FMLE`), `Dim2` (age
   group: `AGEGROUP_YEARS00-01`, `AGEGROUP_YEARS01-04`, `AGEGROUP_YEARS05-09`, ..., `AGEGROUP_YEARS80-84`,
   `AGEGROUP_YEARS85PLUS`; 19 groups) and `NumericValue`.
2. Write one row per country, sex and age group (9 x 3 x 19 = 513 rows) with the columns
   `iso3,sex,age,year,nMx,nLx`:
   `iso3` = `SpatialDim`; `sex` = `both`, `male`, `female` for `SEX_BTSX`, `SEX_MLE`, `SEX_FMLE`; `age` = `Dim2`
   without the prefix `AGEGROUP_YEARS` (`00-01`, `01-04`, ..., `80-84`, `85PLUS`); `year` = 2019; `nMx` and `nLx` =
   `NumericValue` of the two indicators, written with all digits returned by the API (for example
   `ARE,both,00-01,2019,0.004720697,99576.934694142`). Rows sorted by `iso3`, then `sex` (both, female, male), then
   `age` as listed.
3. Values may differ from those of 2026-12-01 if WHO has revised the estimates since.

### `kwt_population_2022.csv`

Population of Kuwait by age group, nationality and sex. Source: Gulf Labour Markets, Migration and Population
(GLMM) Programme, "Kuwait: Population by nationality (Kuwaiti/non-Kuwaiti), sex and age group (2022)",
<https://gulfmigration.grc.net/?p=9794>; original source: Kuwait Central Statistical Bureau, "Population
Estimates in Kuwait by Age, Nationality and Sex at 1-1-2023". The page gives "Date of reference: December
2022", the date that the scripts print. The page carries the notice "Copyright GLMM & GRC".

1. Open the page and read the table (18 age groups by Kuwaiti/non-Kuwaiti by male/female, with totals).
2. Write 18 rows with the columns `age,kuwaiti_male,kuwaiti_female,nonkuwaiti_male,nonkuwaiti_female`; `age` takes
   the values `<1`, `01-04`, `05-09`, `10-14`, ..., `75-79`, `80+` in this order; the counts are integers without
   thousands separators. The totals of the table are not written.
3. Check the transcription: non-Kuwaiti males plus females equal the non-Kuwaiti total in every row; Kuwaiti plus
   non-Kuwaiti males equal the male total in every row; the four column sums equal the totals of the table
   (744,238; 772,838; 2,188,819; 1,087,673 for 1-1-2023).

### `fay1997_table2.csv`

Table II of Fay, M. P. and Feuer, E. J. (1997), Confidence intervals for directly standardized rates: a method
based on the gamma distribution, *Statistics in Medicine* 16:791-801, p. 800 (cases of Down syndrome and births in
Michigan, 1950-64, by age of the mother; the table cites a textbook of Fleiss as its source).

1. Write 6 rows, one per age group of the mother, with the columns
   `maternal_age,cases_order5plus,births_order5plus,cases_all_orders,births_all_orders` and `maternal_age` =
   `under20`, `20-24`, `25-29`, `30-34`, `35-39`, `40plus` in this order: the number of cases and of births for
   birth order five or higher, and for all birth orders, as printed in the table (integers without separators).
2. Check the transcription: cases divided by births, times 100,000, reproduces every rate printed in the table.

## Processing

The World Bank populations have one group for 80 and over. The standard populations 80-84 and 85+ were added, and
the WHO death rates for 80-84 and 85+ (and for 00-01 and 01-04) were averaged with nLx weights, that is, with the
stationary life-table population rather than the actual population.

## Obtaining the distributed files again

The World Bank files can be downloaded again with any HTTP client, for example

```sh
curl -s "https://api.worldbank.org/v2/country/QAT/indicator/SP.POP.80UP.MA?format=json&date=2020"
```

for each of the nine countries and the 34 population indicators (`SP.POP.0004.MA`, `SP.POP.0004.FE`, ...,
`SP.POP.80UP.FE`); `population` is the field `value` of the response for `date` 2020, `sex` and `age` follow from
the indicator code (`MA` male, `FE` female; `0004` -> `00-04`, ..., `80UP` -> `80+`). The standard populations
are the tables of the SEER page above. Values published later by the sources may differ from those of
2026-12-01 because of revisions.
