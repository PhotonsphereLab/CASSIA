# Builds data/Hyde_weather_CASSIA.RData (object `data_format`): Hyytiälä daily weather 2005-2023 with
# complete SMEAR II PAR and soil drivers (TSA, TSB, MB). Run from the package root (needs the digest package):
#   Rscript data-raw/Hyde_weather_CASSIA.R
#
# Input: data-raw/Hyde_weather_CASSIA.csv, built outside this package by the TESSERA-AEI framework
# (catalogue dataset `cassia-hyde-weather-smear`, script build_hyde_weather_smear.py, 2026-11-29) from
#   - this package's previous data_format (data-raw/Hyytiala.R): T, Rain, CO2, RH, VPD, fAPAR unchanged;
#   - SMEAR II daily means (Hari and Kulmala 2005, Boreal Env. Res. 10, 315-322):
#       PAR = HYY_RAD.PAR (umol m-2 s-1) x 0.0864 = mol m-2 d-1; days with status missing or poor treated as
#             missing (PAR varies through the day) and filled by linear interpolation;
#       TSA = HYY_SOIL.tsoil_5, TSB = HYY_SOIL.tsoil_10, MB = HYY_SOIL.wsoil_B1 (the mapping of
#             R/Hyytiala_Weather_Fast.R); every measured day used, status poor included (soil temperature
#             and moisture vary slowly). Gaps filled in this order:
#         TSA: regression on tsoil_A   (tsoil_5  = 0.995 tsoil_A  - 0.129, n 3161, r 0.998, residual sd 0.32 degC),
#              then gaps <= 7 days interpolated, then day-of-year mean;
#         TSB: regression on tsoil_B1  (tsoil_10 = 1.019 tsoil_B1 - 0.021, n 2988, r 0.998, residual sd 0.30 degC),
#              then the same;
#         MB:  gaps <= 7 days interpolated, then regression on wsoil_30 (wsoil_B1 = 0.875 wsoil_30 + 0.036,
#              n 2233, r 0.62, residual sd 0.077 m3 m-3; fills 833 days in 2018-2022), then day-of-year mean
#              (42 days); clipped to 0-1.
#     The previous data_format had TSA/TSB missing on 4604 days (2005-2016) and MB on 869 days (2018-2022);
#     CASSIA's root growth is 0 on days with NA soil drivers, so it was switched off in those years.
# data-raw/Hyde_weather_CASSIA_fill.csv records, per day and driver (PAR, TSA, TSB, MB), whether the value
# was measured or how it was filled. Fingerprints (sha256, line endings normalised to LF) are checked below.

files <- c("data-raw/Hyde_weather_CASSIA.csv" = "762bb31a1adb74fadf0a4baa01d869fe41ff3b50fa02ee214e4dd1be54435a14",
           "data-raw/Hyde_weather_CASSIA_fill.csv" = "055d35c0ba7e6cb872f6c541919126e09c4f5ea3fdb0a04fd33e76c709bd44cb")
for (f in names(files)) {
  bytes <- readBin(f, "raw", file.info(f)$size)
  bytes <- bytes[bytes != as.raw(13)]  # LF line endings, whatever git checked out
  if (digest::digest(bytes, algo = "sha256", serialize = FALSE) != files[[f]]) stop(f, ": fingerprint differs")
}

data_format <- read.csv("data-raw/Hyde_weather_CASSIA.csv")
data_format$Date <- as.Date(data_format$Date)
data_format[names(data_format) != "Date"] <- lapply(data_format[names(data_format) != "Date"], as.numeric)
stopifnot(identical(names(data_format), c("Date", "T", "TSA", "TSB", "MB", "Rain", "PAR", "CO2", "RH", "VPD", "fAPAR")),
          nrow(data_format) == as.integer(as.Date("2023-12-31") - as.Date("2005-01-01")) + 1,
          !anyNA(data_format[c("T", "TSA", "TSB", "MB", "Rain", "PAR", "VPD", "fAPAR")]))

save(data_format, file = "data/Hyde_weather_CASSIA.RData")
