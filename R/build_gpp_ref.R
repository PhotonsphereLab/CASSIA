#' Build a site-specific daily GPP reference climatology
#'
#' @description Used as the default \code{GPP_ref_in} for
#'   \code{\link{CASSIA_cpp}()}'s \code{LD_estim} diameter-growth
#'   GPP-scaling term (\code{src/growth.cpp}: \code{LD = LD0 *
#'   diameter_growth_coefficient * S_GPP/S_GPP_ref}). \code{GPP_ref} used to
#'   be a single hardcoded 2009 daily GPP curve, apparently fit for
#'   Lettosuo but reused unchanged for every site and every simulated year
#'   (\code{data-raw/building_data.R:30-39}) - confirmed (2026-11-27) to be
#'   a real, measurable drag on simulated diameter growth (~16% at Hyde).
#'   This builds the reference from whichever site/weather is actually
#'   being run instead: it runs PRELES with the real site-specific
#'   \code{pPREL} over the supplied weather (\code{preles_gpp_series()},
#'   same PRELES physics \code{CASSIA_cpp()} itself uses, just without the
#'   growth/sugar machinery - GPP has no dependency on those), then
#'   averages by day-of-year (29 Feb dropped, so leap and non-leap years
#'   pool together) into a 365-length climatology.
#'
#' @param weather Daily weather dataframe, same format \code{CASSIA_cpp()}
#'   expects - needs \code{PAR}, \code{VPD}, \code{fAPAR}, \code{T},
#'   \code{Rain}, \code{CO2}, and \code{dates}.
#' @param pPREL Numeric vector of PRELES parameters (same as
#'   \code{CASSIA_cpp()}'s own \code{pPREL} argument).
#' @param preles Logical - whether this \code{CASSIA_cpp()} call is actually
#'   using PRELES as its photosynthesis model (its own \code{preles}
#'   argument). Required, not inferred from column presence alone - see the
#'   2026-11-27 bug note below.
#' @return Numeric vector of length 365, daily gC/m2 GPP by day-of-year.
#' @export
build_gpp_ref <- function(weather, pPREL, preles) {
  # Real bug, caught and fixed same-day (2026-11-27): this used to trigger
  # whenever `weather` merely HAD PRELES's column names, regardless of
  # whether PRELES was actually the active photosynthesis model for this
  # call. weather_original (the SPP / photosynthesis_as_input=TRUE built-in
  # dataset) happens to carry those same column names despite growth being
  # driven by its own precomputed `P` column, not PRELES at all - so this
  # function built a GPP_ref climatology from a photosynthesis mechanism
  # that wasn't even running, mismatched against the real driver (`P`).
  # That pushed LD_estim's S_GPP/S_GPP_ref ratio through a near-zero-
  # denominator point that didn't align with when the real GPP was also
  # near zero, confirmed to spike diameter growth to absurd levels (daily
  # wall growth >200, ring width >300mm in 3 years - development_notebooks/
  # phydro_version_comparison.Rmd's SPP/PRELES comparison plot). Gating on
  # `preles` directly, not just column availability, fixes it: confirmed
  # back to sensible values (max ring_width ~1.1mm) once this only builds
  # for runs where PRELES is actually what's driving growth.
  required_cols <- c("PAR", "VPD", "fAPAR", "T", "Rain", "CO2")
  if (!isTRUE(preles) || !all(required_cols %in% names(weather))) {
    return(GPP_ref)
  }

  gpp <- preles_gpp_series(weather, pPREL)
  dates <- as.Date(weather$dates)

  df <- data.frame(gpp = gpp,
                    month = as.integer(format(dates, "%m")),
                    day   = as.integer(format(dates, "%d")))
  df <- df[!(df$month == 2 & df$day == 29), ]

  clim <- aggregate(gpp ~ month + day, data = df, FUN = mean)
  clim <- clim[order(clim$month, clim$day), ]
  clim$gpp
}
