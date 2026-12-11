# Pacific hake eDNA qPCR data for the `stdcurve()` family
#
# Source: Shelton, A.O., Ramón-Laca, A., Wells, A., Clemons, J., Chu, D.,
# Feist, B.E., Kelly, R.P., Parker-Stetter, S.L., Thomas, R.E.W., Nichols, K.M.,
# and Park, L. 2022. Environmental DNA provides quantitative estimates of
# Pacific hake abundance and distribution in the open ocean. Proceedings of
# the Royal Society B 289: 20212613. https://doi.org/10.1098/rspb.2021.2613
# Data: https://github.com/nwfsc-cb/eDNA-Hake-public (pinned commit below)
#
# Water samples from the 2019 U.S.-Canada Integrated Ecosystem & Acoustic-Trawl
# Survey, analysed with a hake-specific qPCR assay. Standards (gBlocks of known
# copies/uL) were run on the same plates as the field samples.
#
# Cleaning follows Shelton et al.'s `Scripts/01_qPCR_analysis.R` where it
# applies, simplified:
#   * standards: keep `hake_task == "STANDARD"` (drops 7 mislabelled rows)
#   * field samples: keep `type == "unknowns"` (drops NTC, field negatives,
#     extraction controls); drop plate H31 (no standards)
#   * drop samples flagged as contaminated (`drop.sample` "Y"/"Y?") and the
#     five samples the authors removed by hand
#   * drop inhibited samples: any sample that was re-run diluted, and any
#     reaction flagged `useful == "NO"`; all retained reactions are undiluted
#   * "Undetermined" Ct -> 0 (non-detection)
#   * CTD positions are degrees + decimal minutes (e.g. "4419.7905N"); converted
#     to decimal degrees, averaged per station, then projected to UTM zone 10
#     (EPSG:32610) in km

sha <- "3eba6b6079559400cb8fbc4c2d5d082de8a75b13"
base <- paste0(
  "https://raw.githubusercontent.com/nwfsc-cb/eDNA-Hake-public/", sha,
  "/Data/qPCR/"
)
rd <- function(f) {
  utils::read.csv(paste0(base, utils::URLencode(f)),
    check.names = FALSE, fileEncoding = "UTF-8-BOM",
    stringsAsFactors = FALSE
  )
}
std_raw <- rd("Hake eDNA 2019 qPCR results 2020-01-04 standards.csv")
res_raw <- rd("Hake eDNA 2019 qPCR results 2021-01-04 results.csv")
det_raw <- rd("Hake eDNA 2019 qPCR results 2021-07-15 sample details.csv")
ctd_raw <- rd("CTD_hake_data_10-2019.csv")

ct_num <- function(x) {
  x <- suppressWarnings(as.numeric(x)) # "Undetermined" -> NA
  ifelse(is.na(x), 0, x)
}

# Standards
hake_standards <- std_raw |>
  dplyr::filter(hake_task == "STANDARD") |>
  dplyr::transmute(
    plate = qPCR,
    well,
    ct = ct_num(hake_Ct),
    concentration = hake_copies_ul
  ) |>
  dplyr::arrange(plate, dplyr::desc(concentration), well) |>
  as.data.frame()

# Station locations
ddm <- function(x, deg_digits) {
  x <- sub("[NSEW]$", "", x)
  as.numeric(substr(x, 1, deg_digits)) +
    as.numeric(substr(x, deg_digits + 1, nchar(x))) / 60
}
stations <- ctd_raw |>
  dplyr::rename(station = `Station #`) |>
  dplyr::filter(!is.na(station), station != "") |>
  dplyr::mutate(
    station = sub("^CTD ?", "", station),
    lat = ddm(`SciGPS-Lat`, 2),
    lon = -ddm(`SciGPS-Lon`, 3)
  ) |>
  dplyr::filter(!is.na(lat), !is.na(lon)) |>
  dplyr::group_by(station) |>
  dplyr::summarise(lat = mean(lat), lon = mean(lon), .groups = "drop") |>
  # two stations not associated with CTD casts (from Shelton et al.)
  dplyr::bind_rows(data.frame(
    station = c("78-MT506", "77-MT505"),
    lat = c(47.13849, 47.0382), lon = c(-124.54172, -124.57494)
  ))

# Field samples
details <- det_raw |>
  dplyr::transmute(
    sample = as.character(`Tube #`),
    date = as.Date(`Date UTC`, "%m/%d/%y"),
    station = `CTD cast`,
    niskin = Niskin,
    depth = suppressWarnings(as.numeric(ifelse(depth == "sfc", "0", depth))),
    drop_sample = `drop.sample`,
    volume = `water.filtered.L`
  )

inhibited <- unique(res_raw$sample[!is.na(res_raw$dilution) & res_raw$dilution < 1])
manual_drop <- c("1298", "1622", "1326", "536", "535")

hake_samples <- res_raw |>
  dplyr::filter(type == "unknowns", qPCR %in% hake_standards$plate) |>
  dplyr::filter(dilution == 1, !sample %in% inhibited, !useful %in% "NO") |>
  dplyr::mutate(sample = as.character(sample)) |>
  dplyr::left_join(details, by = "sample") |>
  dplyr::filter(!drop_sample %in% c("Y", "Y?"), !sample %in% manual_drop) |>
  dplyr::inner_join(stations, by = "station") |>
  dplyr::filter(!is.na(depth)) |>
  dplyr::transmute(
    sample, plate = qPCR, well,
    ct = ct_num(hake_Ct),
    date, station, niskin, depth, volume,
    lon, lat
  ) |>
  dplyr::arrange(date, station, depth, sample, plate, well) |>
  as.data.frame()

hake_samples <- sdmTMB::add_utm_columns(hake_samples,
  ll_names = c("lon", "lat"), utm_crs = 32610, units = "km"
)

stopifnot(
  all(hake_samples$plate %in% hake_standards$plate),
  !anyNA(hake_samples$ct), !anyNA(hake_standards$ct),
  all(hake_standards$concentration > 0)
)

usethis::use_data(hake_samples, hake_standards, overwrite = TRUE)

# Example model fits
# Requires the development version of sdmTMB with the `stdcurve()` family.

# Depth bins (most samples are at 0, 50, 100, 150, 300, or 500 m)
hake_samples$depth_f <- cut(hake_samples$depth, c(-1, 40, 75, 125, 200, 600),
  labels = c("0-40", "50", "100", "150", "300-500")
)

# Non-spatial
fit0 <- sdmTMB::sdmTMB(
  ct ~ 0 + depth_f,
  data = hake_samples,
  spatial = "off",
  family = sdmTMB::stdcurve(standards = hake_standards)
)
fit0
sdmTMB::sanity(fit0)

# Spatial
mesh <- sdmTMB::make_mesh(hake_samples, c("X", "Y"), cutoff = 15)
fit1 <- sdmTMB::sdmTMB(
  ct ~ 0 + depth_f,
  data = hake_samples,
  mesh = mesh,
  spatial = "on",
  family = sdmTMB::stdcurve(standards = hake_standards)
)
fit1
sdmTMB::sanity(fit1) # flags ln_std_sigma: the among-plate SD of the Ct slope goes to 0
sdmTMB::get_stdcurve(fit1)$hyper

# Spatial + water-sample random intercept (technical replicates share a sample),
# with the Ct-slope among-plate SD fixed at a small value
hake_samples$sample_f <- factor(hake_samples$sample)
fit2 <- sdmTMB::sdmTMB(
  ct ~ 0 + depth_f + (1 | sample_f),
  data = hake_samples,
  mesh = mesh,
  spatial = "on",
  family = sdmTMB::stdcurve(standards = hake_standards),
  control = sdmTMB::sdmTMBcontrol(
    map = list(ln_std_sigma = factor(c(1, NA, 2, 3))),
    start = list(ln_std_sigma = c(0, log(0.01), 0, 0))
  )
)
fit2
sdmTMB::sanity(fit2)
AIC(fit1, fit2)
