#include "CASSIA.h"

// Makela (1999) eqn 28: C_j = [X_bal/X_current]^tau, capped at 1. Every
// other growth-rate factor in CASSIA (k(t), g_i(t), f_i(s_i(t)) in
// Schiestl-Aalto et al. 2015 eqn 4; the sugar/nitrogen capacity gates
// elsewhere in this codebase) only ever reduces growth below its
// calibrated maximum rate (L_i), never boosts it above - capping here
// keeps this correction damping-only, consistent with that architecture,
// rather than letting an undergrown organ exceed its calibrated ceiling.
double makela_control_factor(double X_bal, double X_current, double tau) {
  const double epsilon = 1e-6;
  if (X_current < epsilon || X_bal < epsilon) {
    return 1.0;
  }
  return std::min(1.0, std::pow(X_bal / X_current, tau));
}

// Mirror image of makela_control_factor, for LOSS rather than growth -
// but not capped the same damping-only way. Growth (makela_control_factor)
// stays damping-only: it never exceeds the calibrated baseline rate
// (1/n_age of N_repo/year), by design, same as every other growth-rate
// factor in this codebase (see that function's comment). Litter instead
// needs to move BOTH ways, by the reciprocal ratio: BOOSTS (> 1) when
// X_current (the pool) has overgrown past X_bal - shed faster, not just
// grow slower - and REDUCES (< 1) when the pool is undershooting, so an
// already-undergrown pool doesn't keep shedding at the full baseline rate
// while growth (capped, unable to compensate by growing faster) can never
// catch up. The history below (originally about the needle-litter use of
// this same function, `litter_boost_year`/`litter_boost_today` -
// superseded 2026-11-10 by the skew-normal needle-litter redesign, no
// longer a live call site) argued for leaving the ratio fully unbounded;
// this function's only current caller is root_leaf_correction's
// `root_bal_boost_today` (actual_growth.cpp), where that turned out to be
// a real bug, not just a theoretical risk: a ~13x mismatch - the entirely
// ordinary young-stand phase where `culm_growth.roots` (seeded at a fixed
// 2.8 kg C/tree, CASSIA.cpp) is still large relative to a leaf_mass just
// ramping up from near-zero - raised to tau_R=5 gave a ~430,000x boost,
// shedding 734 kg/tree of root litter from a <1 kg standing pool in a
// single day (confirmed 2026-11-16, manuscript/root_litter_fitting/).
// Capped at `max_boost` below as a result - generous enough for a real,
// meaningful boost when genuinely overgrown, bounded well short of a
// power-law blowup. No floor - undershooting still damps toward 0 freely,
// unchanged.
//
// Historical reasoning for the old needle-litter call site, kept for
// context: without this cap, growth and litter both saturate at exactly
// the baseline rate once the pool sits below N_repo, locking the whole
// system into a stable cycle around N_repo/n_age that can never track a
// N_repo target that keeps rising as the tree grows (confirmed via debug
// trace, 1998-2022: peak tracks N_repo/n_age's trend (+0.025/yr), not
// N_repo's own (+0.076/yr) - a gap that widens from -0.12 to +1.18 over
// 25 years). That reasoning no longer has a live call site to apply to.
double makela_loss_boost_factor(double X_bal, double X_current, double tau) {
  const double epsilon = 1e-6;
  if (X_current < epsilon || X_bal < epsilon) {
    return 1.0;
  }
  const double max_boost = 2.0;
  return std::min(max_boost, std::pow(X_current / X_bal, tau));
}

double mycorrhiza_turnover_years_from_age(int stand_age_years) {
  int age = std::max(stand_age_years, 1);
  double mu_per_year = 10.403 * std::exp(-0.033 * age); // Hagenbo et al. (2019)
  return 1.0 / mu_per_year;
}

// Tested uncapped (2026-11-04) and reverted: without makela_control_factor's
// own cap, C_N_year/litter_boost_year together swing the pool between
// exactly 0 and ~1e15 within a few years. That cap on GROWTH stays
// (damping-only, as above). litter_boost_year's own cap was reinstated
// then too - but removing just that cap was retried on 2026-11-05 (see
// that function's comment) and is unstable for a DIFFERENT, more subtle
// reason than the blowup above: computed once per year (day == 0) from
// LAST year's peak, it's a one-year-LAGGED signal - a mild overshoot one
// year triggers a large litter cut the next, which undershoots, which
// triggers almost no litter the year after, which overshoots again -
// confirmed oscillating (pool swinging ~0 to ~7, N_repo ~6) rather than
// converging. The fix actually adopted: keep litter_boost_year's ratio
// uncapped/symmetric (growth.cpp's makela_loss_boost_factor), but stop
// computing it here from last year's frozen peak - actual_growth.cpp
// computes it fresh each day from THIS year's own max_leaf_mass_running
// (updated daily, reset at day == 0 below), so litter reacts to the
// season actually in progress, not a year-old snapshot. No lag, no
// oscillation.

/*
 * Growth Function
 */

void growth(int day,
            int days_gone,
            int year,

            growth_state& state,
            output_vector& out,

            double TAir,
            double TSoil_A,
            double TSoil_B,
            double Soil_Moisture,
            double PF,
            double GPP_ref,
            Settings boolsettings,

            const CASSIA_common& common,
            const CASSIA_parameters& parameters,
            const CASSIA_ratios& ratio,

            double CH,
            double B0,
            double GPP_mean,
            double GPP_previous_sum,

            double last_year_HH,
            double last_year_ring_width,
            int no_day,
            double N_repo)
{

  if (TAir > 0) {
    /*
     * Growth
     */
    state.g = 1 / (1 + exp(-common.a * (TAir - common.b)));
    if (state.g < 0) {
      state.g = 0;
    }
  } else {
    state.g = 0;
  }

  // Makela (1999) structural-balance target: height's potential growth
  // corrects (damping only, see makela_control_factor above) toward
  // H_bal=alpha_H*D. Diameter is the uncorrected reference, not the
  // other way around: unlike height, diameter already has its own
  // within-season carbon-feedback (LD_estim/Eqn 19 of Schiestl-Aalto
  // et al. 2015, the daily current-year-GPP-vs-reference-year ratio
  // below) and the full cell-enlargement/wall-formation xylogenesis
  // cascade (ring_width.cpp) - a cruder external correction on top of
  // that more detailed, already-calibrated mechanism made diameter's
  // fit worse, not better (tested; see manuscript/paper_plan.Rmd
  // Working Notes). Needles/roots/bud were never corrected either (same
  // Working Notes: needle mass resets near-zero each season, blowing up
  // the control ratio; roots genuinely vary with nitrogen availability,
  // not a fixed ratio; bud has no analogous structural variable).
  // alpha_H = 89.45 (mean of two real SMEAR height/diameter series fits,
  // 88.8/90.1). tau_H comes from Settings (R-level, calibratable). Uses
  // yesterday's tracked state (today's culm_growth isn't written yet).
  double H_bal = 0.0, H_current = 0.0;
  if (boolsettings.height_diameter_correction) {
    const double alpha_H = 89.45;

    int idx_ref = days_gone + day - 1;
    if (idx_ref < 0) {
      idx_ref = 0;
    }
    double D_current = out.culm_growth.diameter[idx_ref];
    H_current = out.culm_growth.height[idx_ref];
    H_bal = alpha_H * D_current;
  }

  /*
   * Height
   */
  if (day == 0) {
    state.sH = parameters.sH0 + state.g; // First day that it could have a value is this!
  } else {
    state.sH = state.sH + state.g;
  }
  if ((state.sH > 0) & (state.sH < parameters.sHc)) {
    state.fH = (sin(2 * M_PI/parameters.sHc * (state.sH - parameters.sHc / 4)) + 1) / 2;
  } else {
    state.fH = 0;
  }
  double LH = parameters.LH0 * ratio.height_growth_coefficient;
  if (boolsettings.LH_estim) {
    LH = LH * GPP_previous_sum / parameters.GPP_mean;
  }
  if (boolsettings.tests) {
    if ( year== 2016) {
      LH = 37.70821;
    } else if (year == 2017) {
      LH = 35.35192;
    } else if (year == 2018) {
      LH = 36.93803;
    }
  }
  if (boolsettings.height_diameter_correction) {
    LH = LH * makela_control_factor(H_bal, H_current, parameters.tau_H);
  }
  state.GH = state.g * state.fH * LH;
  state.height = B0 * CH * state.GH / 1000.0 * ratio.form_factor;

  if (day == 0) {
    state.HH = parameters.HH0 + state.GH;
  } else {
    state.HH = state.HH + state.GH;
  }

  /*
   * Needles
   */
  double old_GN = 0.0;
  if (day == 0) {
    state.sN = parameters.sN0 + state.g;
  } else {
    state.sN = state.sN + state.g;
  }
  if ((state.sN > 0) & (state.sN < pow(parameters.sNc, 2))) {
    state.fN = (parameters.sNc * pow(state.sN, 0.5) - state.sN) / (pow(parameters.sNc, 2.0)/4.0);
  } else {
    state.fN = 0.0;
  }
  double LN = parameters.LN0;
  if (boolsettings.LN_estim) {
    LN = parameters.LN0 * GPP_previous_sum / parameters.GPP_mean;
  }
  if (boolsettings.tests) {
    if ( year== 2016) {
      LN = 1.971561;
    } else if (year == 2017) {
      LN = 1.848363;
    } else if (year == 2018) {
      LN = 1.931293;
    }
  }
  state.GN = state.g * state.fN * LN;

  double cumsum_GN = state.GN + old_GN; // TODO: should be initalised properly, but currently really really small values
  double HN = parameters.HN0 + cumsum_GN; // TODO: where does this go?

  // last_year_HH is meant as a one-year-lagged vigor proxy for needle
  // growth (Schiestl-Aalto et al. 2015 eqn 4's lagged sink-demand
  // structure), but height_diameter_correction above now damps HH
  // directly - confirmed (development_notebooks/needle_vigor_signal.Rmd)
  // this isn't just an occasional bad-year/correction-year mixup: over a
  // 25-year Hyde run, the correction makes annual height growth decline
  // monotonically (1.5x -> <0.6x of its 1998 value) with no relation to
  // real inter-annual vigor, which state.needles below inherits
  // wholesale as its own yearly scaling factor. Ring width (the
  // correction's own uncorrected target) doesn't show this trend over
  // the same run - growth_proxy_height (default TRUE, unchanged
  // behaviour) switches between the two: TRUE keeps last_year_HH /
  // h_increment, FALSE uses last_year_ring_width / d_increment instead.
  // See that notebook for the comparison behind this switch.
  if (boolsettings.growth_proxy_height) {
    state.needles = common.m_N * state.GN * last_year_HH / parameters.h_increment;
  } else {
    state.needles = common.m_N * state.GN * last_year_ring_width / parameters.d_increment;
  }

  // Makela (1999) structural-balance correction for needles (C_N_year,
  // damping state.needles directly) - REMOVED (2026-11-27, on request).
  // Needle growth's magnitude is now already tied to the Repola target via
  // common.m_N (refreshed yearly from repola_values.m_N_tot, b4cca14) -
  // a separate, SECOND mechanism comparing the same leaf_mass pool against
  // the same N_repo target was redundant with that, and once growth was
  // large enough (after today's m_N/GPP_ref/LD0 fixes) for C_N_year to
  // actually engage, the combination produced a real lagged-feedback
  // oscillation: this year's peak leaf_mass -> next year's C_N_year
  // (tau_N=5, so even a mild overshoot produces a large correction) ->
  // next year's needle growth -> next year's leaf_mass -> ... Unlike
  // height_diameter_correction and root_leaf_correction (kept - diameter
  // and root growth have no other mechanism tying them back to needles'
  // size at all), needles already had one via m_N, making C_N_year's
  // ceiling genuinely redundant rather than the only constraint in play.
  //
  // n_age_int: shared by both the needle cohorts (leaf_mass_correction)
  // and cone litter's masting cycle (cone_turnover) below - computed
  // once here so neither toggle depends on the other being on too.
  int n_age_int = static_cast<int>(std::round(parameters.n_age));

  if (boolsettings.leaf_mass_correction && day == 0) {
    // xi_litter and sum_degree_fL_last_year (needle litter's skew-normal
    // location/normalizer) are now set upstream in CASSIA.cpp, before this
    // year's day loop even starts, by a pre-pass over this year's own
    // weather - no lagged rollover needed here any more (2026-11-27).

    // Needle age cohorts: n_age age-classes (3 Hyde, 5 Vario). First ever
    // call seeds all of them evenly from this year's Repola target
    // (N_repo/n_age) - no real growth history exists yet to do otherwise,
    // same spirit as the other bootstrap guards above. Every later year:
    // shift everyone up one slot FIRST, THEN read the oldest cohort (last
    // element) as this year's shedding magnitude, THEN insert LAST year's
    // actual real growth (out.culm_growth.needles, the same
    // cumulative-within-year tracker needles_accumulation below already
    // resets to 0 each day==0 - still holding LAST year's final total
    // here, since actual_growth.cpp's reset for THIS year hasn't run yet
    // today) as the new youngest cohort.
    //
    // Shift-then-read (not read-then-shift) matters: reading BEFORE the
    // shift (as this used to) makes a value sit in the array for one
    // extra annual cycle before it's ever actually read, so a cohort
    // grown in year Y0 wasn't shed until year Y0+n_age+1 - a real 4-year
    // lifespan with n_age=3, not the intended 3 (confirmed 2026-11-27 by
    // reconciling needle_litter's annual total against needle_growth:
    // matched to 1e-14 at a 4-year lag, not 3, before this fix).
    if (state.needle_cohort_mass.empty()) {
      state.needle_cohort_mass.assign(n_age_int, N_repo / parameters.n_age);
      // Read back from the cohort itself (same N_repo/n_age every slot,
      // including the oldest, was just seeded with), not a separate
      // hardcoded 0 - otherwise the bootstrap year's needle_litter stays
      // 0 regardless of xi_litter (confirmed real: this was the actual
      // reason 1998 = 0.0 kg/tree persisted even after fixing xi_litter's
      // own bootstrap gap below).
      state.needle_litter_magnitude_this_year = state.needle_cohort_mass.back();
    } else {
      int index_ref_year = days_gone + day - 1;
      if (index_ref_year < 0) index_ref_year = 0;
      double last_year_real_needle_growth = out.culm_growth.needles[index_ref_year];
      for (int i = n_age_int - 1; i > 0; --i) {
        state.needle_cohort_mass[i] = state.needle_cohort_mass[i - 1];
      }
      state.needle_litter_magnitude_this_year = state.needle_cohort_mass.back();
      state.needle_cohort_mass[0] = last_year_real_needle_growth;
    }
  }

  // Cone litter (masting cycle) - own toggle, independent of
  // leaf_mass_correction/needle cohorts above (2026-11-10, split out -
  // this never actually depended on that mechanism, see cone_turnover's
  // own comment, function_structures.h). Standing cone biomass
  // accumulates every year from last year's actual bud growth
  // (out.culm_growth.bud - same per-year running total
  // out.culm_growth.needles is, read the same way needle cohorts do
  // above). Every n_age-th year (years_since_masting resets to 0), the
  // WHOLE accumulated stock sheds as litter (read by actual_growth.cpp's
  // fixed day 121-273 window) and standing drops back to 0 - mature
  // cones are a discrete unit that eventually all fall, unlike needles'
  // continuous age-class turnover, so there's no "retained fraction" to
  // carry forward. Masting period reuses n_age_int (above) rather than
  // its own hardcoded constant - no dedicated masting-period parameter
  // exists, and n_age is already the site-specific multi-year cycle
  // length CASSIA has (3 Hyde, 5 Vario), so this makes the period
  // dynamic per-site instead of a second magic number to keep in sync.
  // years_since_masting starts at 0 and increments here every year from
  // the very first simulated year, so masting lands on simulation year
  // n_age, 2*n_age, 3*n_age, ... unconditionally - no special
  // first-call bootstrap is needed, since the index_ref_year_bud clamp
  // below already yields a correctly-zero (not garbage) contribution
  // for the very first year, when no prior year's bud growth exists yet.
  if (boolsettings.cone_turnover && day == 0) {
    int index_ref_year_bud = days_gone + day - 1;
    if (index_ref_year_bud < 0) index_ref_year_bud = 0;
    double last_year_bud_growth = out.culm_growth.bud[index_ref_year_bud];
    state.cone_biomass_standing += last_year_bud_growth;
    state.years_since_masting += 1;
    if (state.years_since_masting >= n_age_int) {
      state.cone_litter_magnitude_this_year = state.cone_biomass_standing;
      state.cone_biomass_standing = 0.0;
      state.years_since_masting = 0;
    } else {
      state.cone_litter_magnitude_this_year = 0.0;
    }
  }

  state.max_N = std::max(state.needles, state.max_N);

  /*
   * Bud growth
   */

  double fB = 0;
  double sB = day + 1 - parameters.sB0;
  if (day >= parameters.sB0) { // This value should come from the sugar model
    if (sB < parameters.sBc) {
      fB = (sin(2 * M_PI / parameters.sBc * (sB - parameters.sBc / 4)) + 1) / 2;
    }
  }
  state.bud = state.g * fB * parameters.LB;

  /*
   * Diameter
   */

  if (day == 0) {
    state.sD = parameters.sD0_Trad;
  } else if (day <= parameters.diameter_start_day) {
    state.sD = state.sD;
  } else if (day >= parameters.diameter_start_day+1) {
    if (boolsettings.sD_estim_T_count) {
      // TODO: not coded! need to add!
      state.sD = state.sD + state.g;
    } else {
      state.sD = state.sD + state.g;
    }
  }
  if ((state.sD > 0) & (state.sD < pow(parameters.sDc, 2.0))) {
    state.fD = (parameters.sDc*pow(state.sD, 0.5) - state.sD)/(pow(parameters.sDc, 2.0)/4);
  } else {
    state.fD = 0;
  }

  double LD = parameters.LD0 * ratio.diameter_growth_coefficient;
  if (boolsettings.LD_estim) {
    if (day == 0) {
      state.S_GPP = 0.0;
      state.S_GPP_ref = 0.0;
    } else {
      state.S_GPP = state.S_GPP + state.dS_GPP;
      state.S_GPP_ref = state.S_GPP_ref + state.dS_GPP_ref;
    }
    // Eqn 19 (Schiestl-Aalto et al. 2015) defines P(t) as per-tree GPP,
    // not normalized by leaf area - a proxy for weather-driven carbon
    // supply, valid because their validation stand's foliage was
    // explicitly assumed stable ("relatively stable foliage... mass over
    // the period considered" - same paper, Discussion). Under
    // leaf_area_from_leaf_mass, PF grows both from weather AND from the
    // tree's own foliage growth - conflating the two is exactly what
    // caused the runaway (ratio inflating even with constant weather,
    // confirmed via development_notebooks/fapar_leaf_area_comparison.Rmd).
    // Normalizing PF back to what it would have been at the reference
    // (day-0) leaf area removes the foliage-growth component, restoring
    // the ratio's intended weather-only signal - tried capping the ratio
    // itself first (at 1.0, and leaving it uncapped entirely for LD) and
    // both were wrong: 1.0 isn't this ratio's own baseline (~150-190,
    // not ~1 like LN/LH's), so capping there collapsed growth instead of
    // just trimming an excess.
    double pf_for_ld = PF;
    if (boolsettings.leaf_area_from_leaf_mass) {
      double leaf_area_today = out.culm_growth.leaf_area[days_gone + day];
      double leaf_area_ref   = out.culm_growth.leaf_area[0];
      if (leaf_area_today > 1e-6) {
        pf_for_ld = PF * leaf_area_ref / leaf_area_today;
      }
    }

    state.dS_GPP = (pf_for_ld - state.S_GPP) / parameters.tau_GPP;
    state.dS_GPP_ref = (GPP_ref - state.S_GPP_ref) / parameters.tau_GPP;

    // Daily LD depends on the GPP of five previous days:
    if (day > 78) { // TODO: hard coded! Should this be parameter diameter start day?
      LD = parameters.LD0 * ratio.diameter_growth_coefficient * state.S_GPP / state.S_GPP_ref;
    }
  }

  double old_GD = state.GD;
  state.GD = state.g * state.fD * LD;
  double tot_cells_pot = old_GD + state.GD;

  // "Uggla" divides cells to early and late wood
  if (state.sD < pow(parameters.sDc, 2.0) / common.Uggla) {
    state.tau_E = parameters.tau_Ee;
    state.tau_W = parameters.tau_We;
  } else {
    state.tau_E = parameters.tau_El;
    state.tau_W = parameters.tau_Wl;
  }

  // Number of cells in enlargement, wall formation and mature phases on each day
  // TODO: why doesn't this section use the updated variables?
  double n_E_pot{state.n_E_pot}, n_W_pot{state.n_W_pot}, n_M_pot{state.n_M_pot};
  if (day < 1) {
    state.n_E_pot = 0.0;
    state.n_W_pot = 0.0;
    state.n_M_pot = 0.0;
  } else {
    state.n_E_pot = n_E_pot + state.GD - n_E_pot / state.tau_E;
    state.n_W_pot = n_W_pot + n_E_pot / state.tau_E - n_W_pot / state.tau_W;
    state.n_M_pot = n_M_pot + n_W_pot / state.tau_W;
  }

  // Carbon to enlargement of one earlywood/latewood cell per one day and cell (kg C cell-1 day-1)
  double CE_ew = common.osmotic_sugar_conc * M_PI * pow(parameters.cell_d_ew / 2.0, 2.0) * 0.00266 * 342.296 / (common.gas_const * (TAir + common.abs_zero) * 1000.0) * 12.0 * common.M_C / 342.296 / state.tau_E;
  // TODO: should it be tau_W
  double CE_lw = common.osmotic_sugar_conc * M_PI * pow(parameters.cell_d_lw / 2.0, 2.0) * 0.00266 * 342.296 / (common.gas_const * (TAir + common.abs_zero) * 1000.0) * 12.0 * common.M_C / 342.296 / state.tau_E;
  // The number of forming cell rows in the tree

  // TODO: are the cell.l parameters parameters in the original or are they these values
  // TODO: surely this D0 isn't correct
  state.n_rows = ratio.form_factor * parameters.h0 / 0.00266 * M_PI * 0.175 / parameters.cell_d_ew;
  double carbon_enlargement_pot;
  if (state.sD < pow(parameters.sDc, 2.0) / common.Uggla) {
    carbon_enlargement_pot = CE_ew * state.n_E_pot;
  } else {
    carbon_enlargement_pot = CE_lw * state.n_E_pot;
  }

  double tau_Ee_floor = std::ceil(parameters.tau_Ee);
  state.use = state.n_rows * carbon_enlargement_pot;
  state.release = 0.0;

  // Carbon to wall formation
  // Carbon.daily.rate determined in parameters_common.R but NOTE!!!! not used at the moment, replaced by a parameter set to result in density app. 200 kg C m-3!
  double CW;
  if (state.sD < pow(parameters.sDc, 2.0) / common.Uggla) {
    // CW = Carbon.daily.rate.ew;
    CW = 1.8e-11;
  } else {
    // CW = Carbon.daily.rate.lw;
    CW = 1.8e-11;
  }

  // The use of carbon to wall growth kg C per day
  // Wall potential growth in original code
  state.diameter = state.n_rows * CW * state.n_W_pot;
  double cells_pot = state.n_W_pot + state.n_M_pot;

  double ew_cells_pot, lw_cells_pot;
  double ew_cells_pot_max;
  if (state.sD < pow(parameters.sDc, 2.0) / common.Uggla) {
    ew_cells_pot = cells_pot;
    ew_cells_pot_max = std::max(ew_cells_pot, state.ew_cells_pot_max);
  } else {
    ew_cells_pot = 0.0;
    ew_cells_pot_max = std::max(ew_cells_pot, state.ew_cells_pot_max);

  }
  if (state.sD > pow(parameters.sDc, 2.0) / common.Uggla) {
    lw_cells_pot = cells_pot - ew_cells_pot - state.ew_cells_pot_max;
  } else {
    lw_cells_pot = 0.0;
  }
  double ew_width_pot = ew_cells_pot * parameters.cell_d_ew * 1000;
  double lw_width_pot = lw_cells_pot * parameters.cell_d_lw * 1000;

  double ew_mass_pot = ew_cells_pot * parameters.cell_volume_growth_per_day_ew * parameters.cell_wall_density_ew * 1000;
  double lw_mass_pot = lw_cells_pot * parameters.cell_volume_growth_per_day_lw * parameters.cell_wall_density_lw * 1000;

  if (state.sD < pow(parameters.sDc, 2.0) / common.Uggla) {
    state.pot_mm = ew_width_pot;
    state.pot_mm_max = std::max(state.pot_mm, state.pot_mm_max);
    // pot_mass_max = pot_mm_max * parameters.cell_volume_growth_per_day_ew * parameters.cell_wall_density_ew * 1000;
  } else {
    state.pot_mm_max = std::max(state.pot_mm, state.pot_mm_max);
    state.pot_mm = lw_width_pot + state.pot_mm_max;
    // pot_mass_max = lw_width_pot * parameters.cell_volume_growth_per_day_lw * parameters.cell_wall_density_lw * 1000; // TODO: fix this!
  }

  /*
   * Roots
   */

  // Makela & Valentine (2020) pipe-model target for roots, Eq. 4.13:
  // W_r = alpha_r * W_f - fine-root mass proportional to LEAF MASS, not
  // leaf area (the pre-pipe-model design this replaces; see
  // development_notebooks/crown_height.Rmd Sect. 5/6 and
  // manuscript/paper_plan.Rmd's "Root growth" section for the leaf-area
  // version and why it's superseded: Repola's own below-ground equations
  // - Eq. 10/11 - predict root mass from diameter alone, with no link to
  // leaf mass at all, so this is the only formula in CASSIA that actually
  // ties root mass to leaf mass). Unlike height's correction, this is
  // recomputed only once per year (day == 0) and held fixed for the rest
  // of that year via state.C_R_year, rather than chasing leaf_mass's
  // within-year seasonal swings (spring flush, autumn senescence) daily -
  // closer to how LH_estim/LD_estim's own annual terms behave than to
  // height's own daily recorrection.
  //
  // Uses the PREVIOUS YEAR'S MAXIMUM leaf_mass/roots, not its last-day
  // value: state.max_leaf_mass_running_for_roots/max_roots_running are
  // updated daily in actual_growth.cpp and only reset below, so at this
  // point (day == 0, before today's actual_growth() call) they still
  // hold the just-finished year's running max - its peak, not wherever
  // the pool happened to sit at the literal year-end snapshot (which can
  // undershoot the peak once senescence/litter are active).
  //
  // A SEPARATE leaf_mass tracker from needles' own max_leaf_mass_running
  // (function_structures.h) is required, not a simplification choice:
  // this file's needle section above (leaf_mass_correction's day == 0
  // block) already resets max_leaf_mass_running to 0 for the new year
  // BEFORE this root section runs, within the same growth() call - so
  // reading that field here would always see 0, not last year's peak.
  //
  // alpha_r = 0.47: PREBAS/CROBAS's own "alfar3" (Scots pine, site
  // fertility type 3 - external/Rprebasso, already a submodule of this
  // repo; R/parameters.r's pCROB[,1] row 23, documented in
  // vignettes/Parameters_pCROB.Rmd as "Ratio of fine roots to foliage
  // mass"). CROBAS is Mäkelä's own Finnish-calibrated implementation of
  // essentially this same pipe-model framework, and PREBAS/CROBAS gives
  // alfar a site-fertility gradient (type 1, most fertile, to 5, least
  // fertile: 0.40/0.44/0.47/0.64/0.84 for Scots pine - see
  // manuscript/paper_plan.Rmd's "Root growth" section for the full
  // table). Type 3 was chosen as Hyde's best available match (no
  // explicit site-fertility classification exists anywhere in CASSIA's
  // own data for Hyytiälä to confirm this against). Not a substitute for
  // real alpha_H-style calibration against an independent Hyde
  // root-biomass-vs-leaf-mass series (none sourced yet) - treat as a
  // real, sourced value from a cognate model/site, not yet a validated
  // one for this specific stand.
  if (boolsettings.root_leaf_correction && day == 0) {
    const double alpha_r = 0.47; // PREBAS/CROBAS alfar3, Scots pine, site fertility type 3

    // Below this, last year's peak leaf_mass is too small for alpha_r*leaf_mass
    // to be a meaningful pipe-model target - without this guard, a tiny-but-
    // nonzero target (e.g. following a leaf_mass near-collapse) sails straight
    // past makela_control_factor/makela_loss_boost_factor's own epsilon=1e-6
    // guard (meant only to catch literal zero), and the litter boost -
    // deliberately uncapped, unlike the growth-side correction - explodes by
    // many orders of magnitude (confirmed: p-hydro root_litter reached ~5e8
    // kg/tree in one year following a leaf_mass near-collapse the year
    // before). 0.01 kg C/tree ~ 10 g of needle carbon, i.e. effectively no
    // canopy - treat as "no real target this year" (R_bal = 0) instead,
    // which both helper functions' existing epsilon guard already handles
    // safely (returns 1.0 - no correction, rather than an explosive ratio).
    const double leaf_mass_min = 0.01;

    double leaf_mass_max_last_year = state.max_leaf_mass_running_for_roots;
    double roots_max_last_year = state.max_roots_running;
    double R_bal = (leaf_mass_max_last_year > leaf_mass_min) ? alpha_r * leaf_mass_max_last_year : 0.0;
    state.C_R_year = makela_control_factor(R_bal, roots_max_last_year, parameters.tau_R);
    state.R_bal_current = R_bal; // threaded through to actual_growth.cpp's litter boost

    // Start tracking the new year's max fresh.
    state.max_leaf_mass_running_for_roots = 0.0;
    state.max_roots_running = 0.0;
  }

  double gR_fib, gR_pio, gR, LR;
  // Mycorrhiza's own rate scale (2026-12-04) - LM0/mycorrhiza_turnover_years,
  // the same construction as LR = LR0/root_lifetime just below, rather than
  // reusing LR itself. Computed once here (both branches), independent of
  // root_as_Ding, since mycorrhiza doesn't need to replicate root's
  // Ding-branch-specific rate formula either.
  //
  // mycorrhiza_turnover_years itself (2026-12-08, orchimic task #12) is now
  // computed from real stand age via mycorrhiza_turnover_years_from_age()
  // (Hagenbo et al. 2019's empirical ERM turnover-vs-age model) instead of
  // read as a flat, static parameter - the static reading is kept in the
  // parameter table for provenance but no longer used here.
  int stand_age_years = year - (int)std::lround(parameters.stand_planting_year);
  double LM = parameters.LM0 / mycorrhiza_turnover_years_from_age(stand_age_years);

  if (boolsettings.root_as_Ding) {
    double fib_coef = 0.25;                                  // 0.25, 2.3  # Determines the proportion of fibrous roots (1 leads to 37 % of fibrous roots, 0.25 to 13 % of fibrous roots and 2.3 to 63 % of fibrous roots)
    if ((day >= 149) & (day < 319)) {
      state.fR = 1.0/(1.0+exp(-0.038014*(day-148-56.06243)));
    } else {
      state.fR = 0.0;
    }

    // Mycorrhiza's own seasonal window (2026-12-04), independent of
    // root's above, retuned toward a literature-grounded autumn peak -
    // see the lit review in this session (orchimic/TASKS.md task #9's
    // open seasonality question).
    //
    // SHAPE changed too, not just the window: root's calendar-day gate is
    // a plain logistic (ramps 0->1, then plateaus at 1 until the hard
    // day_M_end cutoff) - monotonic, so it cannot itself produce a peak
    // away from the boundary. The sine envelope below is the same
    // peak-at-midpoint formula CASSIA already uses elsewhere for s_i(t)
    // (Schiestl-Aalto et al. 2015 Eqn 16/17; also this file's sD/sN/sH
    // gates and the sM/sMc copy in the root_as_Ding = FALSE branch above),
    // just parameterized by day-of-year instead of thermal development
    // stage, so the peak sits at the window's midpoint by construction.
    //
    // day_M_start = 170 (~19 June), day_M_end = 350 (~16 Dec) -> peak at
    // day 260 (~17 September). Onset later than root's (149, ~29 May):
    // the Pinus strobus mycelial-growth study (2026, Can. J. For. Res.)
    // found temperature explained LESS of fungal growth, with a weaker
    // slope, during the host's leaf-expansion period - i.e. early-season
    // coupling to the host's own (root-timed) growth signal is the
    // weakest part of the year, arguing against an equally-early onset.
    // Cessation much later than root's (319, ~15 Nov): multiple sources
    // (temperate conifer mycelial-production study; boreal Scots pine
    // soil fungal-community study; Lithuanian Scots pine ECM diversity
    // survey) put peak ECM production/diversity in late summer-autumn
    // (Sept-Oct), and mycelial growth has been found temperature-predicted
    // (continuing, slowly) through near-freezing soil in winter - a sine
    // envelope can't hold a nonzero winter floor, but ending the window
    // this late at least lets growth taper off gradually into early
    // winter rather than being cut sharply off in mid-November like root.
    //
    // MAGNITUDE deliberately NOT touched here: growth.myco (0.3 for Hyde)
    // is an exact match to a real reference run (see its own comment,
    // data-raw/building_data.R), and task #9 already found root and
    // mycorrhiza growth TOTALS near-identical with the standing-biomass
    // ratio gap fully explained by mycorrhiza_turnover_years, not a growth-
    // rate difference - rescaling fM's amplitude or growth.myco now would
    // undo an already-validated match without a literature number to
    // justify a specific new target (the literature found here speaks to
    // production TIMING, not a quantified ECM:root growth-RATE ratio).
    // Amplitude is left at the same 0-1 range root's gate uses; realized
    // growth is still capped by the existing carbon/nitrogen-supply logic
    // in actual_growth.cpp, unchanged.
    double day_M_start = 170, day_M_end = 350;
    double width_M = day_M_end - day_M_start;
    if ((day >= day_M_start) & (day < day_M_end)) {
      state.fM = (sin(2 * M_PI / width_M * ((day - day_M_start) - width_M / 4)) + 1) / 2;
    } else {
      state.fM = 0.0;
    }

    gR_fib = -0.84 + 0.13 * TSoil_A - 0.44 + 2.11 * Soil_Moisture;              // growth of fibrous roots from Ding et al. 2019 (model 5)
    if (gR_fib < 0) {gR_fib = 0;}
    gR_pio = -0.84 + 0.13 * TSoil_B + 0.32 - 0.16 + 0.78 * Soil_Moisture;       // growth of pioneer roots from Ding et al. 2019 (model 5)
    if (gR_pio < 0) {gR_pio = 0;}
    gR = fib_coef * gR_fib + gR_pio;                                    // if fib_coef = 1 this leads in year 2018 to 37 % fibrous roots of all roots
    LR = 0.0049 * 1.0 / (0.37 * fib_coef + 0.63);                  // if fib_coef = 1 this leads to (roughly and on average) same total root growth as original. If fib_coef is changed, L is changed accordingly
  } else {
    LR = parameters.LR0 / parameters.root_lifetime;
    if (TSoil_B > common.TR0) {
      gR = (1 / (1 + exp(-common.a * ((TSoil_B - common.TR0) - common.b)))) * (1 - 1 / exp(Soil_Moisture * 10));
    } else {
      gR = 0;
    }

    if (day == 0) {
      state.sR = parameters.sR0 + state.g;
    } else {
      state.sR = state.sR + state.g;
    }
    if ((state.sR > 0) & (state.sR < parameters.sRc)) {
      state.fR = (sin(2 * M_PI / parameters.sRc * (state.sR - parameters.sRc / 4)) + 1) / 2;
    }

    // Mycorrhiza's own copy of the sR/fR mechanism above (2026-12-04),
    // same state.g (air-temperature sigmoid) as the input but its own
    // accumulator (state.sM) and its own onset/cessation thresholds
    // (parameters.sM0/sMc) rather than root's sR0/sRc. sM0/sMc are set to
    // the same values as sR0/sRc by default, so this is a no-op today -
    // the point is to let mycorrhiza's window be retuned independently
    // later (e.g. shifted later to peak in autumn, per the literature
    // review in orchimic/TASKS.md task #9) without touching root's.
    if (day == 0) {
      state.sM = parameters.sM0 + state.g;
    } else {
      state.sM = state.sM + state.g;
    }
    if ((state.sM > 0) & (state.sM < parameters.sMc)) {
      state.fM = (sin(2 * M_PI / parameters.sMc * (state.sM - parameters.sMc / 4)) + 1) / 2;
    }
  }

  double GR = state.fR * LR * gR;
  double GM = state.fM * LM * gR;
  if (boolsettings.root_leaf_correction) {
    GR = GR * state.C_R_year;
    GM = GM * state.C_R_year;
  }
  if (GR > 0) {
    state.roots = GR;
  } else {
    state.roots = 0;
  }
  if (GM > 0) {
    state.ecto = GM;
  } else {
    state.ecto = 0;
  }
  // state.ecto (mycorrhiza's potential growth) is GM, not GR (changed
  // 2026-12-04) - GM shares root's rate terms (LR, gR, the
  // root_leaf_correction factor) but gates on mycorrhiza's own fM/sM
  // instead of root's fR/sR, so the two can be retimed independently.
  // Until sM0/sMc are set to different values than sR0/sRc, GM == GR and
  // this is behaviourally identical to the previous state.ecto = GR
  // (2026-12-03 fix, see git history): that fix's point stands - without
  // *some* seasonal gate here, mycorrhiza's balance-driven release had no
  // timing at all (confirmed on a real Hyde run, 212/271 Dec/Jan/Feb days
  // had nonzero mycorrhiza growth vs. 0/271 for roots).

  /*
   * Save vector output
   */

  log_potential_growth(day, days_gone, state, out);
}

