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
#' @return Numeric vector of length 365, daily gC/m2 GPP by day-of-year.
#' @export
build_gpp_ref <- function(weather, pPREL) {
  # preles_gpp_series() needs PRELES's own weather columns - not guaranteed
  # when CASSIA_cpp() is run with photosynthesis_as_input=TRUE or phydro=TRUE,
  # whose weather objects carry a different column set (confirmed real,
  # 2026-11-27: development_notebooks/leaf_mass_correction.Rmd's SPP/p-hydro
  # comparison runs both lack PAR/VPD). Fall back to the original built-in
  # GPP_ref (2009, package data) rather than erroring in those cases - this
  # function only has a real site-specific weather series to build from in
  # the preles=TRUE pathway anyway.
  required_cols <- c("PAR", "VPD", "fAPAR", "T", "Rain", "CO2")
  if (!all(required_cols %in% names(weather))) {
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
