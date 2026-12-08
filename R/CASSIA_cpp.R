#' Run the CASSIA intra-annual tree growth model
#'
#' Simulates daily carbon allocation, organ growth, and optionally sugar
#' dynamics and mycorrhizal interactions for an individual Scots pine in boreal
#' conditions. Built-in parameter sets and weather data are included for
#' Hyytiälä (\code{"Hyde"}) and Lettosuo.
#'
#' @param weather Daily dataframe. Which columns are required depends on the
#'   photosynthesis sub-model selected; columns not needed by the active
#'   sub-model may be \code{NA} or absent. The run stops if a required column
#'   is absent or has \code{NA} (checked before the run by
#'   \code{validate_weather_data()}; out-of-range values give a warning).
#'   Always required:
#'   \describe{
#'     \item{dates}{Date (class \code{Date}, YYYY-MM-DD)}
#'     \item{T}{Air temperature (°C)}
#'     \item{TSA}{Soil temperature, A horizon (°C)}
#'     \item{TSB}{Soil temperature, B horizon (°C)}
#'     \item{MB}{Soil moisture, B horizon (m3 m-3)}
#'     \item{Rain}{Precipitation (mm day-1)}
#'   }
#'   Additional columns required by each sub-model:
#'   \describe{
#'     \item{P}{GPP per tree (g C m-2 day-1) —
#'       \code{photosynthesis_as_input = TRUE} (default)}
#'     \item{PAR, VPD, CO2, fAPAR}{Photosynthetically active radiation
#'       (mol m-2 day-1), vapour pressure deficit (kPa), CO2 concentration
#'       (ppm), fraction of absorbed PAR (0–1) —
#'       \code{preles = TRUE}}
#'     \item{PPFD, PPFD_max, VPD, CO2, Nitrogen, PA, SWP}{Photosynthetic
#'       photon flux density and daily maximum (µmol m-2 s-1), VPD (kPa),
#'       CO2 (ppm), leaf nitrogen (g m-2), atmospheric pressure (Pa),
#'       soil water potential (MPa) —
#'       \code{phydro = TRUE}}
#'   }
#'   Optional regardless of sub-model:
#'   \describe{
#'     \item{AvailableN}{Daily soil N available for root/mycorrhizal uptake,
#'       used only when \code{nitrogen_change = TRUE}. \strong{Units: g N
#'       m\eqn{^{-3}}} - Franklin (2014)'s volumetric soil N availability,
#'       \eqn{N_{av}}, the same quantity \code{uptake_capacity_constant},
#'       \code{root_exploration} and \code{mycelial_exploration} are
#'       copied from (Methods S1, eqs 1-2); \code{nitrogen_uptake()}
#'       converts it to the areal quantity Franklin's final uptake step
#'       needs (\eqn{N_{av}\cdot d}, \eqn{d=0.25} m effective soil depth)
#'       internally. Defaults to a flat \code{0.0507} for every day when
#'       absent - Korhonen et al. (2013)'s own measured N mass-balance for
#'       this exact site (~19 kg N ha\eqn{^{-1}} yr\eqn{^{-1}} net release
#'       of N from decomposition), converted via Franklin's 150-day
#'       growing-season convention and effective soil depth \eqn{d}. A
#'       real measured rate, not the standing soil N concentration the
#'       previous default used; see \code{manuscript/nitrogen_uptake}
#'       Sect. 1, 2, 5 for the derivation and caveats.}
#'   }
#' @param site Site name for built-in parameterisations: \code{"Hyde"}
#'   (Hyytiälä), \code{"Lettosuo"}, or \code{"HF_China"}. Add new sites by
#'   extending the \code{parameters_p} dataframe.
#' @param GPP_ref_in Reference GPP table used by \code{LD_estim}'s
#'   diameter-growth GPP-scaling term (and by \code{LN_estim}, if that's
#'   enabled). Defaults to \code{\link{build_gpp_ref}(weather, pPREL, preles)}
#'   - when \code{preles = TRUE}, a 365-day climatology built from the real
#'   site-specific \code{pPREL} run over the \code{weather} actually
#'   supplied to this call, rather than a fixed reference borrowed from a
#'   different site/year; otherwise (SPP/p-hydro runs) the original
#'   built-in \code{GPP_ref}, since those pathways don't use PRELES to
#'   produce GPP at all - building a PRELES-based reference for them would
#'   compare against a photosynthesis mechanism that isn't actually driving
#'   growth in that call. Pass your own 365-length vector to override either
#'   way.
#' @param ratio_sugar Numeric vector (length 4). Concentration difference ratios
#'   between organs used in the sugar transfer model. Default
#'   \code{c(11, 1/3, 11, 11)}.
#' @param tau.myco Numeric. Time constant for sugar transfer to mycorrhiza (days).
#'   Default \code{3}.
#' @param tau.t.needles Numeric. Time constant for sugar transfer to needles (days).
#'   Default \code{3}.
#' @param tau.t.phloem Numeric. Time constant for sugar transfer via phloem (days).
#'   Default \code{3}.
#' @param tau.t.roots Numeric. Time constant for sugar transfer to roots (days).
#'   Default \code{3}.
#' @param tau.t.xylem.sh Numeric. Time constant for sugar transfer to xylem
#'   shoot (days). Default \code{3}.
#' @param tau.t.xylem.st Numeric. Time constant for sugar transfer to xylem
#'   stem (days). Default \code{3}.
#' @param ratios Dataframe of growth ratio parameters. Defaults to \code{ratios_p}.
#' @param parameters Dataframe of site-specific parameters. Defaults to
#'   \code{parameters_p}. Includes, among others, the pipe-model-family
#'   structural-balance correction exponents and litter-nitrogen
#'   parameters (moved here from being separate \code{CASSIA_cpp()}
#'   arguments, 2026-11-09, so this function's only non-toggle arguments
#'   are the big parameter/common/etc. tables): \code{tau_H}/\code{tau_R}/
#'   \code{tau_N} (Mäkelä 1999 eqn 28 damping exponents for
#'   \code{height_diameter_correction}/\code{root_leaf_correction}/
#'   \code{leaf_mass_correction} respectively, all default \code{5});
#'   \code{sLc_litter} (width of the \code{fS^2}-based needle litter bell
#'   curve, default \code{2.163312}, fitted against 2006-2016 Hyytiala
#'   litter-trap data); \code{theta_N_needles}/\code{theta_N_roots}/
#'   \code{theta_N_myco} (live-tissue N, kg N / kg C, used for growth N
#'   costs, the N balance, the N-capacity thresholds and as gross litter
#'   N, defaults \code{0.024}/\code{0.0154}/\code{0.085}, i.e. 12/7.7/42.5
#'   mg N / g dry mass - needles Palmroth and Hari 2001 and roots Helmisaari
#'   et al. 2007, both as used in Korhonen et al. 2013, Hyytiala; mycorrhiza
#'   Hogberg et al. 2021 via Plant-FATE), with \code{theta_N_wall} and
#'   \code{theta_N_height} (\code{0.00144}, stem wood 0.72 mg N / g,
#'   Malkonen 1974), \code{theta_N_bud} (\code{0.0042}, cones and seeds,
#'   Korhonen et al. 2013) and \code{theta_N_all}; and
#'   \code{retrans_needles}/\code{retrans_roots}/\code{retrans_myco}
#'   (resorption on a concentration basis, litter N =
#'   \code{theta_N} x (1 - \code{retrans}), defaults
#'   \code{0.592}/\code{0.2}/\code{0.0} - needles 1 - 4.9/12 from Korhonen et al.
#'   2013 Tables 1-2, roots from Wojciechowska et al. 2020, \emph{Populus
#'   trichocarpa}; mycorrhiza 0 by default - no clean biological analogue
#'   for a fungal symbiont's own shed tissue). See
#'   \code{data-raw/building_data.R} for full sourcing and
#'   \code{?parameters_p} for the complete row list.
#' @param parameters_R_in Dataframe of R-side parameters. Defaults to
#'   \code{parameters_R}.
#' @param common Dataframe of parameters shared across sites. Defaults to
#'   \code{common_p}.
#' @param sperling Dataframe of sugar model parameters. Defaults to
#'   \code{sperling_p}.
#' @param repo Dataframe of Repola allometric parameters. Defaults to
#'   \code{repo_p}.
#' @param pPREL Numeric vector of PRELES photosynthesis model parameters
#'   (length 32). Only used when \code{preles = TRUE}. Default is the
#'   published Hyytiälä calibration.
#' @param phydro_param Numeric vector. Parameters for the p-hydro photosynthesis
#'   model. Only used when \code{phydro = TRUE}.
#' @param storage_reset Logical. If \code{TRUE} (default), sugar and starch
#'   stores reset to initial values at the start of each year. If \code{FALSE},
#'   carry over from the previous simulated year.
#' @param soil_water_reset Logical. If \code{TRUE} (default), PRELES's
#'   internal soil-water/canopy-water/snowpack/temperature-sum state (only
#'   relevant when \code{preles = TRUE}) resets to its fixed initial values
#'   (\code{pPREL}'s snow-model initials) at the start of each year, mirroring
#'   \code{storage_reset}'s own annual-reset semantics. If \code{FALSE},
#'   this state instead carries over continuously across years - only the
#'   very first day of the whole run resets it. Needed for continuous
#'   multi-year runs (e.g. feeding ORCHIMIC); irrelevant to single-year runs.
#'   Default \code{TRUE} reproduces every existing caller's current output.
#' @param storage_grows Logical. If \code{TRUE}, potential storage space grows
#'   with tree height and diameter. Default \code{FALSE}.
#' @param LN_estim Logical. If \code{TRUE} (default), needle elongation (LN) is
#'   scaled by the previous year's July-August GPP. If \code{FALSE}, a fixed
#'   coefficient is used. Automatically set to \code{FALSE} when
#'   \code{xylogenesis = TRUE}.
#' @param mN_varies Logical. If \code{TRUE} (default), needle mass in
#'   maintenance respiration uses the Repola model. If \code{FALSE}, constant.
#' @param LD_estim Logical. If \code{TRUE} (default), LD is modified by GPP
#'   over the preceding March-August period.
#' @param sD_estim_T_count Logical. If \code{TRUE}, sD is the cumulative count
#'   of days with positive growth. If \code{FALSE} (default), sD is derived
#'   from the temperature-driven growth integral.
#' @param LH_estim Logical. If \code{TRUE} (default), LH is modified by GPP.
#' @param soil_moisture_effect_on_shoot Logical. Enable soil moisture limitation
#'   on shoot growth. Default \code{FALSE}.
#' @param soil_moisture_effect_on_needles Logical. Enable soil moisture
#'   limitation on needle growth. Default \code{FALSE}.
#' @param soil_moisture_effect_on_diameter Logical. Enable soil moisture
#'   limitation on diameter growth. Default \code{FALSE}.
#' @param driver_N Numeric vector of length 2. Scaling parameters controlling
#'   the effect of nitrogen availability on growth. Default \code{c(1, 1)}.
#' @param driver_H Numeric vector of length 2. Scaling parameters controlling
#'   height growth. Default \code{c(0, 2)}.
#' @param driver_D Numeric vector of length 2. Scaling parameters controlling
#'   diameter growth. Default \code{c(1, 1)}.
#' @param growth_decreases Logical. If \code{TRUE}, height and diameter growth
#'   coefficients decline linearly from 1997 to 2020. Default \code{FALSE}.
#' @param needle_mass_grows Logical. If \code{TRUE}, needle mass is updated
#'   dynamically each year via the Repola model. If \code{FALSE} (default),
#'   needle mass is fixed after the first iteration.
#' @param pipe_model_correction Logical. Convenience shortcut: if
#'   \code{TRUE}, ORs \code{height_diameter_correction},
#'   \code{root_leaf_correction}, \code{leaf_mass_correction}, and
#'   \code{leaf_area_from_leaf_mass} all on together - the three Mäkelä
#'   (1999)/Mäkelä & Valentine (2020) pipe-model-family structural-balance
#'   corrections, plus the canopy-feedback toggle that is only meaningful
#'   paired with \code{leaf_mass_correction} anyway. Only ever turns
#'   these ON, never off - setting \code{pipe_model_correction = TRUE}
#'   alongside e.g. \code{leaf_mass_correction = FALSE} still leaves
#'   \code{leaf_mass_correction} active. Each remains fully
#'   independently settable, so existing calls that enable only one of
#'   them in isolation (e.g. \code{height_diameter_correction} alone, as
#'   in \code{height_correction.Rmd}/\code{nitrogen_scenarios.Rmd}) are
#'   unaffected by this argument's default of \code{FALSE}. Does not
#'   affect \code{root_turnover}, which is a separate litter mechanism -
#'   see that argument's own doc. Also forces \code{growth_proxy_height =
#'   FALSE} (the opposite direction from the other three, since
#'   \code{height_diameter_correction} is what makes height an unreliable
#'   needle-growth reference in the first place - see that argument's own
#'   doc and \code{development_notebooks/needle_vigor_signal.Rmd}); this
#'   one similarly can't be forced back to \code{TRUE} by setting
#'   \code{growth_proxy_height = TRUE} alongside \code{pipe_model_correction
#'   = TRUE}. Default \code{FALSE}.
#' @param height_diameter_correction Logical. If \code{TRUE}, height's
#'   growth rate is damped (never boosted - capped at no correction, not
#'   accelerated, so it never exceeds its own calibrated maximum rate)
#'   toward an empirical height:diameter ratio (Mäkelä 1999, Functional
#'   Ecology 13:145-156, eqn 28), correcting the potential growth rate
#'   before the carbon/nitrogen gate is applied. Diameter is the
#'   uncorrected reference, not corrected itself: unlike height, diameter
#'   already has its own within-season carbon feedback
#'   (\code{LD_estim}/Schiestl-Aalto et al. 2015 eqn 19) and the full
#'   cell-enlargement/wall-formation xylogenesis cascade - layering this
#'   correction on top of diameter too was tested and made its fit worse,
#'   not better. Needles, roots and bud are not corrected either (no
#'   data-grounded reference relationship exists for them - see
#'   \code{manuscript/paper_plan.Rmd} Working Notes). Default \code{FALSE}.
#' @param growth_proxy_height Logical. Which one-year-lagged "vigor"
#'   signal needle growth is scaled against (last year's total growth,
#'   relative to a site-average reference). \code{TRUE} (default):
#'   height growth (\code{h_increment}), unchanged behaviour. \code{FALSE}:
#'   ring width/diameter growth instead (\code{d_increment}). Added
#'   because \code{height_diameter_correction} above damps height
#'   directly, so the height-based signal now conflates "a weak year"
#'   with "the correction working as intended" over a multi-year run -
#'   ring width is that correction's own uncorrected reference, so it
#'   doesn't inherit the artifact. See
#'   \code{development_notebooks/needle_vigor_signal.Rmd} for the
#'   investigation behind this switch. Forced to \code{FALSE} whenever
#'   \code{pipe_model_correction = TRUE} (below) - setting this argument
#'   to \code{TRUE} alongside \code{pipe_model_correction = TRUE} does not
#'   override that. Independent of \code{pipe_model_correction}, this
#'   argument is left at its own default. Default \code{TRUE}.
#' @section Spin-up: On the standard path (\code{soil = FALSE}, \code{ecoevolutionary = FALSE}) every
#'   run starts with a spin-up of \code{CASSIA_SPINUP_YEARS} years (20; a constant in
#'   \code{R/CASSIA_cpp.R}, 0 switches it off). The spin-up weather is the first
#'   \code{CASSIA_SPINUP_CYCLE} (10) years of \code{weather}, repeated in calendar order into the
#'   years before it. During the spin-up the tree keeps its initial size: height and diameter are
#'   reset to \code{h0} and \code{D0} at the start of each spin-up year and of the first real
#'   year, while needle cohorts, roots, mycorrhiza, storage and soil water evolve. The GPP
#'   reference (\code{GPP_ref_in}) is built from \code{weather} alone. The outputs cover the
#'   dates of \code{weather} only.
#' @param root_leaf_correction Logical. If \code{TRUE}, root growth is
#'   damped (same Mäkelä 1999 eqn 28 mechanism as
#'   \code{height_diameter_correction}, damping-only) toward a target
#'   root:leaf-MASS ratio - Mäkelä & Valentine (2020, \emph{Models of Tree
#'   and Stand Dynamics}, Ch.4, Eq. 4.13: \eqn{W_r = \alpha_r W_f}, the
#'   pipe model's own fine-root-from-leaf-mass relationship. (An earlier
#'   version of this argument referenced leaf AREA instead; superseded
#'   2026-11-06 - see \code{manuscript/paper_plan.Rmd}'s "Root growth"
#'   section for why: Repola's own root equations predict root mass from
#'   diameter alone, with no leaf link at all, so this pipe-model ratio is
#'   the only formula in CASSIA that ties root mass to leaf mass.) Unlike
#'   the height correction, the target ratio and damping factor are
#'   recomputed only once per year (at the first day of each year) and
#'   held fixed for the rest of that year, rather than daily - leaf mass
#'   has real within-year seasonal swings (growth flush, autumn
#'   senescence) that would make a daily-recomputed target noisy. The
#'   target ratio (\code{alpha_r} in \code{growth.cpp}) is \code{0.47} -
#'   PREBAS/CROBAS's own "alfar3" (Scots pine, site fertility type 3;
#'   \code{external/Rprebasso}, already a submodule of this repo - see
#'   \code{vignettes/Parameters_pCROB.Rmd} and \code{R/parameters.r}'s
#'   \code{pCROB} matrix). CROBAS is Mäkelä's own Finnish-calibrated
#'   implementation of essentially this same pipe-model framework, and
#'   gives \code{alfar} a site-fertility gradient (type 1-5:
#'   0.40/0.44/0.47/0.64/0.84 for Scots pine - full table in
#'   \code{manuscript/paper_plan.Rmd}'s "Root growth" section). Type 3 is
#'   Hyde's best available match - no explicit site-fertility
#'   classification exists anywhere in CASSIA's own data for Hyytiälä to
#'   confirm this against, so treat as a real, sourced value from a
#'   cognate model/site rather than a validated one for this specific
#'   stand, unlike \code{alpha_H} (fit against two independent real
#'   SMEAR height/diameter series). Most useful paired with
#'   \code{leaf_mass_correction = TRUE}, so the leaf_mass it corrects
#'   against is itself a genuinely accumulating pool rather than the
#'   memoryless annually-reset default. Default \code{FALSE}.
#' @param root_turnover Logical. If \code{TRUE}, root and mycorrhiza
#'   biomass (\code{culm_growth_roots}/\code{culm_growth_mycorrhiza}) lose
#'   a daily fraction to litter, logged separately in
#'   \code{culm_growth_root_litter}/\code{culm_growth_mycorrhiza_litter}.
#'   Litter is spread evenly over a fixed day 121-303 (1 May-30 Oct) window
#'   (Ding et al. 2020's Scots pine root-elongation window; no empirical
#'   root-litter *timing* signal exists, see \code{actual_growth.cpp}), zero
#'   outside it. The annual total is \code{1/parameters$root_lifetime} of
#'   the standing root pool and, separately,
#'   \code{1/parameters$mycorrhiza_turnover_years} of the standing
#'   mycorrhiza pool - two independent rates, not one shared rate, since the
#'   fungal partner's own tissue turns over markedly faster than root tissue
#'   (Meyer et al. 2010's extraradical-mycelium turnover; see
#'   \code{data-raw/building_data.R}). \code{root_lifetime} is the same
#'   parameter \code{root_as_Ding = FALSE}'s growth-rate formula uses, so
#'   changing it affects both. When \code{root_leaf_correction} is also
#'   \code{TRUE}, root litter (not mycorrhiza litter - no pipe-model
#'   analogue exists for mycorrhiza) gets an additional symmetric, uncapped
#'   boost/damping toward the same Eq. 4.13 target, mirroring
#'   \code{leaf_mass_correction}'s own needle litter boost - sheds faster
#'   once roots have overgrown the target, slower while undergrown. Default
#'   \code{FALSE}.
#' @param leaf_mass_correction Logical. If \code{TRUE}, needle
#'   \code{leaf_mass} becomes a genuinely accumulating pool (growth via
#'   the existing needle phenology signal, loss via a fS^2-based autumn
#'   litter pulse - see below) instead of being recomputed fresh each day
#'   from Repola's prediction - replacing \code{fAPAR_and_LAI.cpp}'s
#'   memoryless, annually-reset formula for this quantity only.
#'   \code{leaf_area}/sapwood/fAPAR are not part of this and keep using
#'   the old pathway either way. The growth side (Mäkelä 1999 eqn 28,
#'   damping-only) checks the previous year's PEAK \code{leaf_mass}
#'   against Repola's own needle-mass prediction, scaled by
#'   \code{1/n_age} on the growth increment (not the correction factor)
#'   so the comparison stays scope-matched to a single cohort's share -
#'   see \code{growth.cpp}. The litter side uses \code{fS^2} (not
#'   \code{fS}) past day 212, accumulated through a bell-shaped curve
#'   (\code{sLc_litter}) and normalized against the previous year's own
#'   running total - no sticky flag, since \code{fS^2}'s steeper decline
#'   already discriminates a genuine autumn decline from a mid-summer
#'   wobble on its own; see
#'   \code{needle_litter_fS2_implementation_plan.md} for the validation
#'   behind this. Default \code{FALSE}. Note: needle litter's own timing
#'   has since moved to a skew-normal shape over day-of-year, and its
#'   magnitude to real needle-cohort growth rather than Repola's
#'   prediction directly - this doc describes the mechanism as
#'   originally designed; see \code{growth.cpp}/\code{actual_growth.cpp}
#'   for the current formula.
#' @param leaf_area_from_leaf_mass Logical. If \code{TRUE}, \code{leaf_area}
#'   (sapwood/xylem/phloem allocation) is derived from
#'   \code{leaf_mass_correction}'s own accumulating \code{leaf_mass} pool
#'   (the previous day's value, converted from kg C back to dry mass, then
#'   to area via the real, sourced \code{SLA} parameter - ICOS 2018,
#'   \code{data-raw/building_data.R} - rather than the unsourced local
#'   constant the default pathway uses; scoped to this path only, so the
#'   default pathway's sapwood/xylem/phloem outputs are untouched) instead
#'   of from Repola's allometric needle-mass target recomputed fresh each
#'   day. Also redirects \code{fAPAR} itself: instead of
#'   \code{fAPAR_Tian}'s artificial within-year pattern (a fixed LAI
#'   constant smoothed to give it a seasonal shape), fAPAR is computed via
#'   the same Beer-Lambert relation (same \code{0.52} coefficient) from
#'   this real \code{leaf_area} converted to a per-ground-area LAI via
#'   \code{no_trees} - genuine canopy feedback, since \code{leaf_mass}
#'   already carries its own real seasonal growth/senescence signal and
#'   Tian's smoothing would double-count it. \code{LAI} is not doubled to
#'   an "all-sided" convention - the project's own calibration data has
#'   real pine-only \code{LAI_pine_allsided}/\code{LAI_pine_ICOS}
#'   measurements (\code{~/Documents/CASSIA_Calibration}) in the same
#'   half-total convention \code{SLA} already produces; a commonly-quoted
#'   Hyytiälä "all-sided LAI ~8" figure (Peltoniemi et al. 2015) is for
#'   the whole stand including understory, not pine alone, so is not the
#'   right comparison here. Takes priority over
#'   \code{fAPAR_Tian} whenever both are set. Only meaningful when
#'   \code{leaf_mass_correction = TRUE}
#'   (otherwise \code{leaf_mass} is just that same Repola-based value) -
#'   not implied by setting that argument alone, but \code{TRUE}
#'   automatically whenever \code{pipe_model_correction = TRUE} (which
#'   already implies \code{leaf_mass_correction} too - see that
#'   argument's own doc); stays independently settable on top of either.
#'   Also normalizes diameter growth's own GPP-ratio term (\code{LD},
#'   Eqn 19 of Schiestl-Aalto et al. 2015) back to the reference (day-0)
#'   leaf area before it enters the ratio (added 2026-12-07): that ratio
#'   measures weather-driven carbon supply relative to a fixed reference,
#'   which only stays meaningful when GPP is foliage-independent - this
#'   normalization keeps the ratio reading as weather alone instead of
#'   also reflecting the tree's own foliage growth; \code{LN}/\code{LH}
#'   are not affected. Default \code{FALSE}.
#' @param cone_turnover Logical. If \code{TRUE}, cone litter
#'   (\code{cone_litter}/\code{culm_growth_cone_litter}) follows a
#'   masting cycle: standing cone biomass (\code{cone_biomass_standing})
#'   accumulates every year from real bud growth
#'   (\code{culm_growth_bud}), and every \code{n_age}-th simulated year
#'   the whole accumulated stock sheds as litter, spread over a fixed
#'   day 121-273 window (\code{actual_growth.cpp}) - a mature cone is a
#'   discrete unit, not a continuously-turning-over pool, so nothing is
#'   retained fractionally. Split out from \code{leaf_mass_correction}
#'   (2026-11-10) - it only ever depended on \code{culm_growth.bud}
#'   (always tracked) and its own state, not on that mechanism's needle
#'   cohorts. Masting period/shed fraction are both uncalibrated
#'   placeholders (period reuses \code{n_age}; fraction is 100%, not a
#'   dedicated parameter). Default \code{FALSE}.
#' @param phloem_trigger Logical. If \code{TRUE}, bud burst is triggered when
#'   phloem sugar first drops below a threshold (requires
#'   \code{organ_level_sugar = TRUE}). Default \code{FALSE}. Automatically set
#'   to \code{FALSE} when \code{organ_level_sugar = FALSE} or
#'   \code{xylogenesis = TRUE}.
#' @param mycorrhiza Logical. If \code{TRUE} (default), a fungal partner is
#'   present: the day's realized sugar investment (both the phenology-driven
#'   organ-level/whole-tree allocation and, when \code{organ_level_sugar =
#'   TRUE}, any excess sugar exported above per-organ storage capacity) is
#'   routed to the mycorrhiza, ectomycorrhizal N uptake/transfer is computed,
#'   and root N-uptake capacity is reduced to the non-colonized root fraction
#'   (\code{1 - parameters$mycorrhized_fraction}). If \code{FALSE}, that same
#'   carbon is exuded straight to the soil instead (\code{sugar_to_soil}
#'   output) and the full root system does its own direct N uptake.
#' @param root_as_Ding Logical. If \code{TRUE} (default), root growth follows
#'   Ding et al. (2020) with fibrous/non-fibrous root stages.
#' @param organ_level_sugar Logical. If \code{TRUE}, uses the organ-level sugar
#'   model with per-organ concentration pools (requires \code{sperling_p}
#'   parameters). If \code{FALSE} (default), uses the Schiestl-Aalto (2019)
#'   equilibrium approach with a single aggregate pool (this path also reads
#'   \code{sperling_p} - for its equilibrium sugar level and transfer time
#'   constants, not just per-organ pools). Automatically set to \code{TRUE}
#'   when \code{myco_model = TRUE}.
#' @param myco_model Logical. Enable experimental mycorrhizal model. When
#'   \code{TRUE}, forces \code{organ_level_sugar = TRUE} and
#'   \code{preles = TRUE} (with \code{photosynthesis_as_input} and
#'   \code{phydro} set to \code{FALSE}), since PRELES is required to compute
#'   the nitrogen effect this model depends on. Default \code{FALSE}.
#' @param xylogenesis Logical. If \code{TRUE}, xylogenesis controls cell growth
#'   with early/late-wood stages. Default \code{FALSE}.
#' @param environment_effect_xylogenesis Logical. If \code{TRUE}, temperature
#'   affects cell formation during xylogenesis. Default \code{FALSE}.
#' @param photosynthesis_as_input Logical. If \code{TRUE} (default), the
#'   \code{P} column in \code{weather} is used directly as GPP input.
#' @param photoparameters Integer (1-4). PRELES parameter set selector.
#'   Default \code{3}.
#' @param temp_rise Logical. If \code{TRUE} and \code{Rm_acclimation = TRUE},
#'   acclimation factor Rm_accl is set to 0.85. Default \code{FALSE}.
#' @param drought Logical. Currently unused. Default \code{FALSE}.
#' @param Rm_acclimation Logical. Apply maintenance respiration acclimation
#'   when \code{temp_rise = TRUE}. Default \code{TRUE}.
#' @param CASSIA_graphs Logical. Produce diagnostic plots during the run.
#'   Default \code{TRUE}.
#' @param etmodel Logical. If \code{TRUE}, use the Penman-Monteith
#'   evapotranspiration model inside PRELES. Only relevant when
#'   \code{preles = TRUE}. Default \code{FALSE}.
#' @param LOGFLAG Logical. If \code{TRUE}, write internal diagnostic output to
#'   the console. Intended for debugging. Default \code{FALSE}.
#' @param s.D0 Integer. Day-of-year to start the temperature sum for diameter
#'   growth (default 79, approx. March 20; valid for Finland).
#' @param s.H0 Integer. Day-of-year to start shoot growth. Default \code{1}.
#' @param growth_photo_coef Numeric. Direct photosynthesis growth coefficient
#'   override. Default \code{1} (no override).
#' @param needle_mass_in Numeric. Initial needle mass (kg C), overriding the
#'   allometric Repola estimate from \code{D0}/\code{h0}. Default \code{0}
#'   (derive it from Repola instead of using a fixed value).
#' @param Throughfall Numeric. Throughfall fraction. Default \code{1}.
#' @param no_trees Numeric (whole number) or \code{NULL}. Stand density
#'   (trees per hectare), used to convert stand photosynthesis (g C m-2
#'   day-1) into photosynthesis per tree and, with \code{leaf_area_from_leaf_mass},
#'   leaf area per tree into LAI. \code{NULL} (default) uses the parameter
#'   table's \code{no_trees} row (Hyde 650). A value given here overrides that
#'   row, so a caller that also converts per-tree outputs to per area (e.g. a
#'   coupling framework) uses one density for both.
#' @param trenching_year Integer or \code{NA}. Year to apply trenching
#'   (mycorrhiza cut-off). Default \code{NA}.
#' @param nitrogen_change Logical. Enable nitrogen addition/change treatment.
#'   Default \code{FALSE}.
#' @param nitrogen_contrast Logical. Enable nitrogen contrast treatment.
#'   Default \code{FALSE}.
#' @param surplus_c Logical. Enable surplus carbon scenario. Default
#'   \code{FALSE}.
#' @param soil Logical. If \code{TRUE}, runs the soil-coupled variant
#'   \code{CASSIA_soil}. Default \code{FALSE}.
#' @param ecoevolutionary Logical. If \code{TRUE}, runs the eco-evolutionary
#'   variant \code{CASSIA_eeo}. Default \code{FALSE}.
#' @param fAPAR_Tian Logical. Apply the fAPAR correction from Tian et al.
#'   (2021). Default \code{FALSE}.
#' @param phydro Logical. If \code{TRUE}, GPP is calculated via the p-hydro
#'   model. Default \code{FALSE}.
#' @param preles Logical. If \code{TRUE}, GPP is calculated via PRELES.
#'   Default \code{FALSE}. Automatically set to \code{TRUE} (with
#'   \code{photosynthesis_as_input} and \code{phydro} forced to
#'   \code{FALSE}) when \code{myco_model = TRUE}.
#' @param tests Logical. Enable internal diagnostic tests. Default \code{FALSE}.
#' @param .return_run Logical. Internal: return a step-wise run handle instead of running
#'   (used by \code{\link{cassia_init}}). Default \code{FALSE}.
#'
#' @return A named list with three elements:
#'   \describe{
#'     \item{Growth}{Dataframe of daily carbon fluxes and organ growth (bud,
#'       wall, needle, root, height growth; respiration; storage; mycorrhiza).}
#'     \item{Sugar}{Dataframe of daily sugar and starch pool values per organ.
#'       Populated when the sugar model is active.}
#'     \item{Preles}{Dataframe of daily photosynthesis outputs: GPP, ET,
#'       SoilWater.}
#'   }
#'
#' @references
#'   Schiestl-Aalto et al. (2015) CASSIA - a dynamic model for predicting
#'   intra-annual sink demand. \emph{New Phytologist} 206(2):647-659.
#'
#'   Schiestl-Aalto et al. (2019) Analysis of NSC storage dynamics in tree
#'   organs. \emph{Frontiers in Forests and Global Change} 2:17.
#'
#'   Ding et al. (2020) Temperature and moisture dependence of daily growth of
#'   Scots pine roots. \emph{Tree Physiology} 40(2):272-283.
#'
#'   Sperling et al. (2019) Predicting bloom dates by temperature mediated
#'   kinetics of carbohydrate metabolism. \emph{Agricultural and Forest
#'   Meteorology} 276:107643.
#'
#'   Tian et al. (2021) Disaggregating the effects of nitrogen addition on
#'   gross primary production. \emph{Agricultural and Forest Meteorology}
#'   301:108337.
#'
#' @examples
#' \dontrun{
#' weather_original$dates <- as.Date(
#'   strptime(paste(rep(2015:2017, times = c(365, 366, 365)), weather_original$X),
#'            format = "%Y %j"))
#' out <- CASSIA_cpp(weather = weather_original, site = "Hyde")
#' head(out$Growth)
#'
#' # Modify a parameter
#' p_new <- parameters_p
#' p_new["root.lifetime", "Hyde"] <- 2
#' out2 <- CASSIA_cpp(weather_original, site = "Hyde", parameters = p_new)
#' }
#' @export
CASSIA_cpp <- function(
    #####
    ## Weather Inputs - input in a dataframe with date, temperature, Photosynthesis, soil temperature a and b horizon, soil moisture and precipitation
    #####

    weather,

    #####
    ## Site
    #####

    site,

    #####
    ## Parameters
    #####
    GPP_ref_in = build_gpp_ref(weather, pPREL, preles),

    ratio_sugar = c(11, 1/3, 11, 11), # Determines the concentration difference between organs
    tau.myco = 3,
    tau.t.needles = 3,
    tau.t.phloem = 3,
    tau.t.roots = 3,
    tau.t.xylem.sh = 3,
    tau.t.xylem.st = 3,

    ratios = ratios_p,
    parameters = parameters_p,
    parameters_R_in = parameters_R,
    common = common_p,
    sperling = sperling_p,
    repo = repo_p,
    pPREL = c(413.0, 0.450, 0.118, 3.0,
              0.745700, 10.930000, -3.06300, 17.720000, -0.102700, 0.036730, 0.777900, 0.500, -0.364,
              0.271500, 0.835100, 0.073480, 0.999600, 0.442800,
              1.2, 0.33, 4.970496, 0.0, 0.0,
              160.0, 0.0, 0.0, 20.0,
              -999.9, -999.9, -999.9,
              1/0.012, 0.0),
    # phydro_param: [alpha, gamma, infra_translation, kphio, rd, a_jmax, k_light,
    # p50_leaf, K_leaf, b_leaf, cbio, m, n, fg, z_star(4), canopy_openness(4)].
    # Cross-checked 2026-10-29 against the working boreal config in the
    # Plant-FATE/TreeLife companion codebase
    # (~/Documents/Austria/Plant-FATE/vignettes/p_test_boreal_no_obligate.ini).
    # alpha, gamma, rd, k_light, b_leaf, cbio, m all matched exactly. Five did
    # not and are corrected here:
    #   kphio:  0.026263945805926 -> 0.08    (ini has 0.08, with the old value
    #           literally left in a comment: "kphio = 0.08 # 0.026263945805926")
    #   a_jmax: 50 -> 7400                   (ini: 7400; this file's own comment
    #           already flagged it as unresolved: "TODO: 800 or 50?")
    #   K_leaf: 4.1311874912949e17 -> 4.1311874912949e-17 (sign-flipped exponent
    #           on an otherwise-identical calibrated value - off by 1e34)
    #   n:      1.1 -> 1.5                   (ini: 1.5)
    #   fg:     0.1 -> 0.15                  (ini: 0.15)
    # p50_leaf and z_star/canopy_openness were not verifiable against this ini
    # (p50_leaf is coordination-derived in Plant-FATE, not a fixed constant;
    # z_star/canopy_openness were already flagged in structures_read.cpp as
    # "This value is random") - left unchanged.
    phydro_param = c(0.1008, 0.180496537959982, 5, 0.08, 0.011, 7400,
               0.5, -0.857817410110663, 4.1311874912949e-17, 1, 2.45e-2, 2.0, 1.5, 0.15,
               15, 10, 5, 0, 1, exp(-0.5 * 1.8), exp(-0.5 * 3.5), exp(-0.5 * 5.5)),

    #####
    ## Default values of the set up
    #####

    storage_reset = TRUE,			# storage.reset<-TRUE=Same initial storage each year, storage.reset<-False, The storage on the last day of year X is  postponded to the first day of the year X+1
    soil_water_reset = TRUE,		# Same annual-reset semantics as storage_reset, for PRELES's internal soil-water/canopy/snow/temperature-sum state (preles = TRUE only) - FALSE carries it over continuously, needed for ORCHIMIC-style continuous multi-year runs
    storage_grows = FALSE,			# TRUE if the critical storage level increases with tree size.

    LN_estim = TRUE,				# LN depends on the GPP during previous july-august
    mN_varies = TRUE,				# needle mass (in maintenance respiration) is 2/3 of the total during period 1.10 - 31.5.

    LD_estim = TRUE,				# LD depends on the GPP during March-August
    sD_estim_T_count = FALSE,			# sD depends on the number of days when g in growing window - analogue to needles

    LH_estim = TRUE,

    soil_moisture_effect_on_shoot = FALSE,
    soil_moisture_effect_on_needles = FALSE,
    soil_moisture_effect_on_diameter = FALSE,
    driver_N = c(1, 1),
    driver_H = c(0, 2),
    driver_D = c(1, 1),

    growth_decreases = FALSE,			# the height and diameter growth (alfa_S and alfaD) decrease during the simulation
    needle_mass_grows = FALSE,		# Is needle mass dynamic i.e. the modelled growth is also respiring etc and following for some years? If true, note that root mass is related to needle mass
    pipe_model_correction = FALSE,       # Convenience shortcut: TRUE ORs height_diameter_correction, root_leaf_correction, leaf_mass_correction, and leaf_area_from_leaf_mass all on together - the three Makela & Valentine pipe-model-family corrections plus the canopy-feedback toggle that's only meaningful with leaf_mass_correction anyway. Does not turn any of them OFF if already TRUE individually, and leaves them fully independently settable - see roxygen doc
    height_diameter_correction = FALSE,  # Makela (1999) structural-balance control, damping-only, height referenced against diameter (not the reverse - see roxygen doc)
    growth_proxy_height = TRUE,          # Needle growth's lagged vigor signal: TRUE = last year's height growth (h_increment, unchanged), FALSE = last year's ring width growth (d_increment) instead - see roxygen doc
    root_leaf_correction = FALSE,        # Makela & Valentine (2020) pipe-model control (Eq. 4.13, Wr=alpha_r*Wf), damping-only, roots referenced against leaf MASS - recomputed yearly not daily (see roxygen doc); alpha_r=0.47 is PREBAS/CROBAS's alfar3 (Scots pine, site type 3), not yet Hyde-validated
    root_turnover = FALSE,               # Root/mycorrhiza litter, driven by the same fS senescence signal as leaf area's own turnover (not a literal copy - see roxygen doc); turnover-time constant is an uncalibrated placeholder; root litter gets an extra pipe-model boost/damp when root_leaf_correction is also TRUE
    leaf_mass_correction = FALSE,        # Makela (1999) structural-balance control, damping-only, needle leaf_mass referenced against Repola's own prediction - replaces the memoryless annual-reset formula with a genuine accumulating pool, litter via fS^2 bell curve (see roxygen doc)
    leaf_area_from_leaf_mass = FALSE,    # leaf_area (sapwood/xylem/phloem allocation) and fAPAR itself (replacing fAPAR_Tian's artificial pattern) normally track Repola's needle-mass target / a fixed LAI constant instead of leaf_mass_correction's own real pool; TRUE switches both to that pool's (yesterday's) value - only meaningful paired with leaf_mass_correction = TRUE, and automatically TRUE whenever pipe_model_correction = TRUE (see roxygen doc)
    cone_turnover = FALSE,               # Cone litter, masting cycle driven by real bud growth, independent of leaf_mass_correction (split out 2026-11-10 - see roxygen doc); masting period/shed fraction are both uncalibrated placeholders
    # tau_H/tau_R/tau_N, sLc_litter, and theta_N_*/retrans_* all moved into
    # `parameters` (parameters_p), 2026-11-09 - see @param parameters above
    # and data-raw/building_data.R for sourcing.

    phloem_trigger = FALSE,    # Phloem controls bud burst rather than whole tree sugar

    mycorrhiza = TRUE, 			# If allocation to mychorrhiza is taken into account
    root_as_Ding = TRUE,

    organ_level_sugar = FALSE,    # Organ-level sugar model with per-organ concentration pools
    myco_model = FALSE,           # Joanna's mycomodel development!
    xylogenesis = FALSE,

    environment_effect_xylogenesis = FALSE,

    photosynthesis_as_input = TRUE,

    photoparameters = 3,
    temp_rise = FALSE,
    drought = FALSE,
    Rm_acclimation = TRUE,

    CASSIA_graphs = TRUE,

    etmodel = F,
    LOGFLAG = F,

    s.D0 = 79,					# DOY to start the calculation of temperature sum, 1=Jan 1; 69=March 1; 79=March 20 for diameter growth. Valid for Finland
    s.H0 = 1,					# and for shoot grwoth

    growth_photo_coef = 1,
    needle_mass_in = 0,
    Throughfall = 1,
    no_trees = NULL,
    trenching_year = NA,

    nitrogen_change = FALSE,
    nitrogen_contrast = FALSE,
    surplus_c = FALSE,

    soil = FALSE,
    ecoevolutionary = FALSE,
    fAPAR_Tian = FALSE,

    phydro = FALSE,
    preles = FALSE,

    tests = FALSE,
    .return_run = FALSE) {

  ####
  # Testing the input and initial conditions
  ####

  # Is the site is the known sites?
  validate_site(site)

  # Stand density (trees per hectare). Default: the parameter table's `no_trees` row (the author's site
  # values; Hyde 650 since 2026-12-07). Given here, it overrides that row, so a caller (e.g. a coupling
  # framework that also converts per-tree litter to per area) uses one density for both.
  if (!is.null(no_trees)) {
    if (!is.numeric(no_trees) || length(no_trees) != 1 || !is.finite(no_trees) || no_trees <= 0 ||
        no_trees != round(no_trees)) {
      stop("no_trees must be a single positive whole number (trees per hectare)")
    }
    parameters["no_trees", ] <- as.integer(no_trees)
  }

  # pipe_model_correction is a convenience OR, not a replacement: it can
  # only turn height_diameter_correction/root_leaf_correction/
  # leaf_mass_correction ON, never off, and is FALSE by default so every
  # existing caller that sets these three individually (e.g.
  # height_correction.Rmd, nitrogen_scenarios.Rmd testing
  # height_diameter_correction alone) is completely unaffected.
  height_diameter_correction = height_diameter_correction || pipe_model_correction
  root_leaf_correction       = root_leaf_correction       || pipe_model_correction
  leaf_mass_correction       = leaf_mass_correction       || pipe_model_correction

  # leaf_area_from_leaf_mass added to the bundle (2026-12-07): only
  # meaningful paired with leaf_mass_correction = TRUE anyway (just set
  # above), and now validated - see
  # development_notebooks/fapar_leaf_area_comparison.Rmd for the fixes
  # (no_trees, the LD growth-rate normalization) that made it a sound
  # default rather than an experimental opt-in. Same convenience-OR
  # semantics as the other three: only ever turns it on, never off.
  leaf_area_from_leaf_mass = leaf_area_from_leaf_mass || pipe_model_correction

  # growth_proxy_height goes the OTHER direction: pipe_model_correction
  # forces it OFF (diameter), never back on, since
  # height_diameter_correction above is exactly what makes height an
  # unreliable needle-growth reference (development_notebooks/
  # needle_vigor_signal.Rmd) - using the pipe-model family without this
  # would keep feeding needle growth a signal the correction itself is
  # damping.
  growth_proxy_height = growth_proxy_height && !pipe_model_correction

  # make the model settings into a list
  settings = list(
    "storage_reset" = storage_reset,
    "soil_water_reset" = soil_water_reset,
    "storage_grows" = storage_grows,
    "LN_estim" = LN_estim,
    "mN_varies" = mN_varies,
    "LD_estim" = LD_estim,
    "sD_estim_T_count" = sD_estim_T_count,
    "LH_estim" = LH_estim,
    "growth_decreases" = growth_decreases,
    "needle_mass_grows" = needle_mass_grows,
    "height_diameter_correction" = height_diameter_correction,
    "growth_proxy_height" = growth_proxy_height,
    "root_leaf_correction" = root_leaf_correction,
    "root_turnover" = root_turnover,
    "leaf_mass_correction" = leaf_mass_correction,
    "leaf_area_from_leaf_mass" = leaf_area_from_leaf_mass,
    "cone_turnover" = cone_turnover,
    "phloem_trigger" = phloem_trigger,
    "mycorrhiza" = mycorrhiza,
    "root_as_Ding" = root_as_Ding,
    "organ_level_sugar" = organ_level_sugar,
    "myco_model" = myco_model,
    "xylogenesis" = xylogenesis,
    "environment_effect_xylogenesis" = environment_effect_xylogenesis,
    "photosynthesis_as_input" = photosynthesis_as_input,
    "photoparameters" = photoparameters,
    "temp_rise" = temp_rise,
    "drought" = drought,
    "Rm_acclimation" = Rm_acclimation,
    "CASSIA_graphs" = CASSIA_graphs,
    "tests" = tests,
    "etmodel" = etmodel,
    "LOGFLAG" = LOGFLAG,
    "ecoevolutionary" = ecoevolutionary,
    "fAPAR_Tian" = fAPAR_Tian,
    "preles" = preles,
    "phydro" = phydro,
    "soil_moisture_effect_on_shoot" = soil_moisture_effect_on_shoot,
    "soil_moisture_effect_on_needles" = soil_moisture_effect_on_needles,
    "soil_moisture_effect_on_diameter" = soil_moisture_effect_on_diameter,
    "driver_N" = driver_N,
    "driver_H" = driver_H,
    "driver_D" = driver_D
  )

  # Are the model settings valid?
  # If not update them
  updated_settings <- update_model_settings(settings)

  # Is the weather data correct?
  if (sum(c(photosynthesis_as_input, preles, phydro)) > 1) {
    stop("Only one of the photosynthesis models can be use at a time.")
  }

  if (sum(c(photosynthesis_as_input, preles, phydro)) < 1) {
    stop("No photosynthesis model is selected.")
  }

  # Columns and NA in the drivers the selected sub-model reads (stops), value ranges (warnings).
  # Within the model a missing value still propagates as before (e.g. root growth is 0 on a day with NA
  # soil drivers); this check makes such input visible before the run instead of after it.
  validate_weather_data(weather, photosynthesis_as_input, ecoevolutionary, phydro)

  #####
  ## Model conditions derived from model inputs
  #####
  # years from weather data
  date_range = as.numeric(substring(weather$dates[c(1, nrow(weather))], 1, 4))
  if (sum(date_range %in% 0:2500) < 2) {
    stop("Dates are not between 0 and 2500. Is the column called dates?")
  }
  start_year <- date_range[1]
  end_year <- date_range[2]

  # The C++ core sizes the whole simulation (output buffers and the day loop)
  # from start_year/end_year alone, assuming weather runs from 1 Jan of
  # start_year to 31 Dec of end_year with no gaps. If it doesn't, the C++ loop
  # reads past the end of the weather vectors (out-of-bounds, silently
  # returning garbage instead of erroring) for every day beyond the real data.
  expected_start <- as.Date(sprintf("%d-01-01", start_year))
  expected_end <- as.Date(sprintf("%d-12-31", end_year))
  expected_days <- as.integer(expected_end - expected_start) + 1
  if (weather$dates[1] != expected_start ||
      weather$dates[nrow(weather)] != expected_end ||
      nrow(weather) != expected_days) {
    stop(sprintf(
      "weather must cover complete calendar years with no gaps: expected %d rows from %s to %s, got %d rows from %s to %s.",
      expected_days, expected_start, expected_end,
      nrow(weather), weather$dates[1], weather$dates[nrow(weather)]))
  }

  # Spin-up at fixed tree size (CASSIA_SPINUP_YEARS, end of this file; standard path only): the
  # C++ core runs the spin-up years in front of the real weather and resets height and diameter
  # to h0/D0 at the start of each of them and of the first real year (setting spinup_years).
  # GPP_ref_in is forced first, so its default is built from the real weather only.
  force(GPP_ref_in)
  spinup <- if (!soil && !ecoevolutionary) as.integer(CASSIA_SPINUP_YEARS) else 0L
  weather_run <- weather
  run_start <- start_year
  if (spinup > 0) {
    weather_run <- cassia_spinup_weather(weather, spinup, CASSIA_SPINUP_CYCLE)
    run_start <- start_year - spinup
  }
  spinup_days <- nrow(weather_run) - nrow(weather)
  updated_settings$spinup_years <- spinup

  # Step-wise run (cassia_init()): same set-up as CASSIA_yearly, returned as a run handle
  if (.return_run) {
    if (soil || ecoevolutionary) {
      stop("the step-wise run supports the standard CASSIA path only (soil = FALSE, ecoevolutionary = FALSE)")
    }
    ptr <- cassia_init_cpp(run_start, end_year, weather_run, GPP_ref_in,
                           pPREL, t(parameters), common, t(ratios), t(sperling), phydro_param,
                           needle_mass_in,
                           Throughfall, surplus_c, nitrogen_change, nitrogen_contrast,
                           updated_settings)
    if (spinup_days > 0) cassia_step_cpp(ptr, as.integer(spinup_days))   # the handle starts at the real start
    return(structure(list(ptr = ptr, dates = as.Date(weather$dates), offset = spinup_days), class = "cassia_run"))
  }

  if (soil) {
    out <- CASSIA_soil(start_year, end_year, weather, GPP_ref_in,
                       pPREL, t(parameters), common, t(ratios), t(sperling), parameters_R_in, # site,
                       needle_mass_in,
                       Throughfall, surplus_c, nitrogen_change, nitrogen_contrast, trenching_year,
                       updated_settings)
  } else if (ecoevolutionary) {
    out <- CASSIA_eeo(start_year, end_year, weather, GPP_ref_in,
                      pPREL, t(parameters), common, t(ratios), t(sperling), parameters_R_in, phydro_param, # site,
                      needle_mass_in,
                      Throughfall, surplus_c, nitrogen_change, nitrogen_contrast, trenching_year,
                      updated_settings)
  } else {
    out <- CASSIA_yearly(run_start, end_year, weather_run, GPP_ref_in,
                         pPREL, t(parameters), common, t(ratios), t(sperling), phydro_param,
                         needle_mass_in,
                         Throughfall, surplus_c, nitrogen_change, nitrogen_contrast,
                         updated_settings)
    if (spinup_days > 0) out <- cassia_drop_spinup(out, nrow(weather_run), spinup_days)
  }

  return(out)
}

# Spin-up of the standard path (see the Spin-up section of ?CASSIA_cpp; 2026-12-08,
# tested 2026-12-07 against no spin-up and a grow-in design: the pools converge in about 10 years; 20 chosen).
# Change these to change the spin-up; CASSIA_SPINUP_YEARS = 0 switches it off.
CASSIA_SPINUP_YEARS <- 20L   # years of spin-up before the first year of the weather
CASSIA_SPINUP_CYCLE <- 10L   # the spin-up repeats the first CASSIA_SPINUP_CYCLE years of the weather

# Spin-up weather: the first `cycle` years of `weather` repeated in calendar order into the `years` years
# before it (day of year kept; 29 February dropped, or 28 February repeated for a leap year), then `weather`.
cassia_spinup_weather <- function(weather, years, cycle) {
  y0 <- as.integer(format(as.Date(weather$dates[1]), "%Y"))
  n_real <- length(unique(format(as.Date(weather$dates), "%Y")))
  src_years <- y0 + 0:(min(cycle, n_real) - 1)
  out <- vector("list", years)
  for (i in seq_len(years)) {
    target <- y0 - years + i - 1
    src <- weather[format(as.Date(weather$dates), "%Y") == src_years[(i - 1) %% length(src_years) + 1], , drop = FALSE]
    src <- src[format(as.Date(src$dates), "%m-%d") != "02-29", , drop = FALSE]
    days <- seq(as.Date(sprintf("%d-01-01", target)), as.Date(sprintf("%d-12-31", target)), by = "day")
    if (length(days) == 366) src <- src[c(1:59, 59, 60:365), , drop = FALSE]
    src$dates <- days
    out[[i]] <- src
  }
  w <- rbind(do.call(rbind, out), weather)
  rownames(w) <- NULL
  w
}

# Drop the spin-up days from the daily output tables of CASSIA_yearly.
cassia_drop_spinup <- function(out, total_days, spinup_days) {
  keep <- (spinup_days + 1):total_days
  for (n in names(out)) {
    if (is.data.frame(out[[n]]) && nrow(out[[n]]) == total_days) {
      df <- out[[n]][keep, , drop = FALSE]
      rownames(df) <- NULL
      out[[n]] <- df
    }
  }
  out
}

