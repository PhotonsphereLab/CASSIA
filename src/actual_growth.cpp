#include "CASSIA.h"

void actual_growth(int day,
                   int days_gone,
                   int year,
                   const CASSIA_parameters& parameters,
                   const CASSIA_common& common,
                   const carbo_tracker& storage,
                   const photosynthesis_out& photosynthesis,
                   growth_state& tree_state,
                   output_vector& all_out,
                   Settings boolsettings,
                   growth_out nitrogen_capacity,
                   double myco_allocation_today) {

  // Nitrogen content of litter, net of retranslocation (2026-11-05).
  // theta_N_* are LIVE-tissue N concentrations and retrans_* resorption
  // fractions on a concentration basis (2026-11-29), so litter N concentration
  // = theta_N_* x (1 - retrans_*); the resorbed part is credited back to the
  // tree's N balance (N_retranslocated_today). Sources: data-raw/building_data.R.
  double needle_litter_N_retrans = 0.0, root_litter_N_retrans = 0.0, myco_litter_N_retrans = 0.0;

  // day is 0-indexed here (day==0 is Jan 1); day_of_year is converted to
  // the 1-indexed convention (1-366) the R-side fit used - shared by
  // root_turnover's own fixed-window spread, leaf_mass_correction's
  // needle litter, cone_turnover's cone litter, and (2026-12-03) the
  // Mycorrhiza section's own growth-release window below - none of which
  // depend on either of the others being on. Moved to the top of the
  // function so the Mycorrhiza section (which runs before the
  // root/mycorrhiza turnover section below) can use it too.
  double day_of_year = static_cast<double>(day) + 1.0;

  // CASSIA has no standalone branch biomass pool yet (see fAPAR_and_LAI.cpp's
  // form-factor-only branch split) - mass and N populated with 0 so the
  // Turnover data frame already has a slot for both once a pool exists.
  all_out.branch_litter[days_gone + day]   = 0.0;
  all_out.branch_litter_N[days_gone + day] = 0.0;

  double denom = all_out.culm_growth.phloem[day + days_gone] + all_out.culm_growth.xylem_sh[day + days_gone] + all_out.culm_growth.xylem_st[day + days_gone];

  double phloem_share   = denom > 0 ? all_out.culm_growth.phloem[day + days_gone] / denom : 0.0;
  double xylem_st_share = denom > 0 ? all_out.culm_growth.xylem_st[day + days_gone] / denom : 0.0;
  double xylem_sh_share = denom > 0 ? all_out.culm_growth.xylem_sh[day + days_gone] / denom : 0.0;
  /*
   * Height
   */

  double storage_height = 0;
  if (boolsettings.organ_level_sugar) {
    storage_height = (phloem_share * storage.phloem + xylem_st_share * storage.xylem_st + xylem_sh_share * storage.xylem_sh);
  } else {
    storage_height = storage.needles;
  }
  tree_state.height = tree_state.height * std::min(storage_height, nitrogen_capacity.height);

  /*
   * Wall
   */

  double storage_wall = 0;
  if (boolsettings.organ_level_sugar) {
    storage_wall = (phloem_share * storage.phloem + xylem_st_share * storage.xylem_st + xylem_sh_share * storage.xylem_sh);
  } else {
    storage_wall = storage.needles;
  }
  tree_state.wall = tree_state.diameter * std::min(storage_wall, nitrogen_capacity.wall);

  /*
   * Bud
   */
  tree_state.bud = tree_state.bud * std::min(storage.needles, nitrogen_capacity.bud);

  /*
   * Needles
   */
  tree_state.needles = tree_state.needles * std::min(storage.needles, nitrogen_capacity.needles);

  /*
   * Roots
   */
  double storage_roots;
  if (boolsettings.organ_level_sugar) {
    storage_roots = storage.roots;
  } else {
    storage_roots = storage.needles;
  }
  tree_state.roots = tree_state.roots * std::min(storage_roots, nitrogen_capacity.roots);

  /*
   * Mycorrhiza
   *
   * Same two-stage pattern every other organ already uses: growth.cpp
   * sets a potential (tree_state.ecto, copied from root's own GR - not
   * because realized growth should match root's amount, but because GR
   * already carries root's seasonal timing, state.fR, zero outside day
   * 149-319); this section then caps the realized amount by what's
   * actually available, same as storage/nitrogen capacity already does
   * for every other organ above.
   *
   * What mycorrhiza caps its potential by is different from the other
   * organs, though: its own standing carbon account
   * (tree_state.mycorrhiza_carbon_balance, function_structures.h),
   * credited by myco_allocation_today (sugar_model.cpp's myco_allocation,
   * an explicit argument since it's an absolute realized carbon amount,
   * not a 0-1 ratio like the storage struct's other per-organ fields) and
   * released at a genuine carbon-availability rate
   * (1/mycorrhiza_turnover_years in days - the same role root.lifetime
   * plays for roots' own growth-rate formula) rather than all at once.
   * Flooring the balance at 0 before computing growth (rather than
   * flooring the growth itself) means a single day's negative
   * myco_allocation_today (PF, the photosynthesis flux it is derived
   * from, is not always non-negative) just draws the standing balance
   * down instead of ever producing negative growth.
   *
   * Without the potential-growth ceiling (2026-12-03, real bug fix): the
   * balance-driven release had no seasonal gate at all - confirmed on a
   * real Hyde run, 212 of 271 Dec/Jan/Feb days had nonzero mycorrhiza
   * growth (vs. 0 of 271 for roots), since carbon credited in summer just
   * kept trickling out as "growth" all through winter. Crediting
   * (myco_allocation_today into the balance) still happens unconditionally
   * year-round - only the realized-growth step is capped by the ceiling.
   *
   * Nitrogen capacity (nitrogen_capacity.ecto, driven by its own standing
   * account, tree_state.mycorrhiza_nitrogen_balance - see sugar_model.cpp)
   * applies on top, same as every other organ.
   */
  // Carbon-balance release (2026-12-04): the labile reserve itself is the
  // day's supply, not rate-limited by mycorrhiza_turnover_years - that
  // parameter is the STRUCTURAL litter/death rate of the standing biomass
  // pool (below, the root_turnover block), a different physical quantity
  // from how fast a non-structural carbon reserve can be drawn down into
  // growth. Reusing it here (as a "myco_daily_release_rate" throttle,
  // 2026-12-03 - 2026-12-04) coupled the two: with turnover_years at
  // Meyer et al. (2010)'s fast ERM reading (50 days), the resulting
  // ~2%/day release cap made growth.myco-credited carbon pile up in the
  // reserve unconverted regardless of its value (confirmed empirically -
  // sweeping growth.myco from 0.3 to 12.4 left realized growth completely
  // unchanged, only mycorrhiza_carbon_balance grew). Every other organ's
  // own potential-then-actual pattern (growth.cpp sets a potential;
  // this file caps it by storage/nitrogen) has no such extra rate-limiting
  // step either - this now matches that.
  // Law of the minimum (2026-12-08 follow-on, orchimic task #1/#17): every
  // other organ expresses each limiting factor as a 0-1 RATIO (storage,
  // nitrogen_capacity) and takes min() of those ratios before multiplying
  // potential - e.g. GD below: tree_state.GD * min(storage_GD,
  // nitrogen_capacity.wall). Mycorrhiza previously took
  // min(potential, carbon_supply_AMOUNT) first, then multiplied the result
  // by the nitrogen RATIO afterward - compounding both constraints instead
  // of applying only the more-limiting one, double-penalising growth
  // whenever nitrogen was already the dominant constraint (which is most
  // days - see mycorrhiza_nitrogen_balance below). carbon_capacity_ecto
  // puts carbon on the same 0-1 ratio footing as every other organ's
  // "storage" so the two can be compared like-for-like.
  double myco_potential = tree_state.ecto;
  tree_state.mycorrhiza_carbon_balance = std::max(0.0, tree_state.mycorrhiza_carbon_balance + myco_allocation_today);
  double myco_supply = tree_state.mycorrhiza_carbon_balance;
  double carbon_capacity_ecto = myco_potential > 0.0 ? std::min(myco_supply / myco_potential, 1.0) : 1.0;
  tree_state.ecto = myco_potential * std::min(carbon_capacity_ecto, nitrogen_capacity.ecto);
  tree_state.mycorrhiza_carbon_balance -= tree_state.ecto;

  // Debit mycorrhiza's own nitrogen account for today's growth (credited
  // in sugar_model.cpp from what the fungus keeps of its own uptake) -
  // same theta_N_myco-based per-unit-growth cost every other organ's own
  // nitrogen_balance debit uses (theta_N_* is kg N/kg C, 2026-12-03 - see
  // data-raw/building_data.R). Not gated on nitrogen_change - unlike that
  // debit, this one is harmless to leave unconditional: the balance is
  // only ever read (sugar_model.cpp's nitrogen_capacity.ecto) when
  // nitrogen_change is true, since nitrogen_change = false forces
  // nitrogen_capacity.ecto to 1.0 unconditionally either way.
  //
  // Floored at 0 (2026-12-08), matching mycorrhiza_carbon_balance's own
  // flooring just above: a real standing N pool can be depleted to zero,
  // not go into debt. Previously unfloored, this balance ran chronically
  // negative (confirmed: mean -0.20 kg N, negative on 97% of days over a
  // real 19-year Hyde run) - every subsequent credit had to climb back out
  // of that hole before nitrogen_capacity.ecto could rise above ~0 at all,
  // not just stop the debit outpacing the credit (theta_N_myco = 0.085
  // kg N/kg C is ~11x roots' own rate, so even modest realized growth is
  // N-expensive). Flooring doesn't change today's capacity when already
  // fully depleted (0 either way) but fixes the recovery dynamics - a
  // credit counts immediately instead of first repaying an artificial debt.
  tree_state.mycorrhiza_nitrogen_balance = std::max(0.0,
    tree_state.mycorrhiza_nitrogen_balance - parameters.theta_N_myco * tree_state.ecto);

  /*
   * GD
   */
  double storage_GD;
  if (boolsettings.organ_level_sugar) {
    storage_GD = (phloem_share * storage.phloem + xylem_st_share * storage.xylem_st + xylem_sh_share * storage.xylem_sh);
  } else {
    storage_GD = storage.needles;
  }
  tree_state.GD = tree_state.GD * std::min(storage_GD, nitrogen_capacity.wall);

  /*
   * Save the output to a vector
   */
  log_actual_growth(day, days_gone, tree_state, all_out);

  /*
   * Culmative Log Manual
   */
  int index_ref = days_gone + day - 1;
  if (index_ref < 0) {
    index_ref = 0;
  }

  // Culmulative
  all_out.culm_growth.height[days_gone + day]   = all_out.culm_growth.height[index_ref] + tree_state.height;

  // Root/mycorrhiza turnover (litter): per-day rate is a flat
  // (1/root_lifetime)/183 fraction of the standing root pool within a
  // fixed day 121-303 (1 May - 30 Oct) window, zero outside - mirrors
  // cone_turnover's own fixed-window spread below. Previously scaled by
  // a senescence DEGREE derived from photosynthesis.fS (leaf area's own
  // cohort-turnover signal, fAPAR_and_LAI.cpp); replaced (2026-11-16)
  // because that borrowed signal had no empirical support for root
  // litter *timing* specifically - the one study found that measured
  // Scots pine fine-root necromass seasonally (Makkonen & Helmisaari
  // 1998, For. Ecol. Manage. 102:283-290) found no distinct within-year
  // pattern across four growing seasons, the same "fitting a shape just
  // chases noise" conclusion cone_turnover's own window already reached
  // for masting. The 121-303 window instead comes from Ding et al.
  // (2020, Tree Physiology 40:272-283, same site network): measured
  // Scots pine root elongation starts May-Aug and stops by day 303 every
  // year - a growth-phenology window, not a death-phenology one (no
  // paper measured that directly), so this is still a simplification,
  // not a validated shape; see manuscript/root_litter_fitting/
  // root_litter_fitting.Rmd for the full literature write-up and
  // caveats. Spreading the annual total (1/root_lifetime) evenly over
  // the window also matches how the source literature itself defines
  // fine-root litter production (FRB / longevity-in-years), see that
  // notebook's Sect. 3.1.
  //
  // root_lifetime (2026-12-03): this rate used to be a separate parameter,
  // root_turnover_years (3 years for Hyde, NA for Lettosuo/Väriö),
  // introduced 2026-11-16 specifically because root_lifetime - despite
  // being the natural rate to reuse here, same role n_age plays for
  // needles - was only ever read by growth.cpp's root_as_Ding == FALSE
  // branch (dead by default; root_as_Ding defaults TRUE) and using it
  // directly would have risked an unvalidated value silently changing
  // live output. That constraint no longer applies - root_turnover_years
  // was a placeholder (3) pending exactly the real fit root_lifetime
  // already had (Leppälammi-Kujansuu et al. 2014: 1.7/2.01/2 years for
  // Hyde/Lettosuo/Väriö) - so the two were merged into root_lifetime
  // alone, which also fills in the previously-NA Lettosuo/Väriö rates.
  //
  // Mycorrhiza has its own, genuinely faster rate
  // (mycorrhiza_turnover_years, final_parameters.h) rather than sharing
  // root_lifetime - Meyer et al. (2010)'s extraradical mycelium (ERM)
  // turnover of 10-100 days, not root tissue's own multi-year turnover;
  // see data-raw/building_data.R for the citation.
  //
  // Litter window (2026-12-06, task #13): mycorrhiza's litter used to
  // share root's exact 121-303 window, but growth.cpp's own mycorrhiza
  // growth window (day_M_start/day_M_end) runs 170-350 - so days 304-350
  // could grow with litter already switched off for the year. Extended
  // the litter window's END day to 350 to match growth.cpp's day_M_end;
  // the START day is left at 121 (shared with root) since there's no
  // independent timing evidence for mycorrhiza's litter onset either -
  // this only closes the mismatch on the late side.
  if (boolsettings.root_turnover) {
    double daily_turnover_fraction = 0.0;
    double myco_daily_turnover_fraction = 0.0;
    if (day_of_year >= 121.0 && day_of_year <= 303.0) {
      daily_turnover_fraction = (1.0 / parameters.root_lifetime) / 183.0;
    }
    if (day_of_year >= 121.0 && day_of_year <= 350.0) {
      // mycorrhiza_turnover_years_from_age() (2026-12-08, orchimic task
      // #12) - real stand age via Hagenbo et al. (2019)'s empirical ERM
      // turnover-vs-age model, same as growth.cpp's LM - see that file's
      // comment. The static mycorrhiza_turnover_years parameter is kept
      // for provenance but no longer read here.
      int stand_age_years = year - (int)std::lround(parameters.stand_planting_year);
      myco_daily_turnover_fraction = (1.0 / mycorrhiza_turnover_years_from_age(stand_age_years)) / 230.0;
    }

    // Pipe-model litter boost (mirrors needle litter's litter_boost_today,
    // growth.cpp's makela_loss_boost_factor): symmetric, uncapped ratio of
    // this year's running root peak (tree_state.max_roots_running) to this
    // year's fixed alpha_r*leaf_mass target (tree_state.R_bal_current, set
    // in growth.cpp's root_leaf_correction block) - > 1 sheds roots faster
    // once the pool has overgrown past the pipe-model target, < 1 sheds
    // slower while undergrown, same reasoning as needles' own correction.
    // Naturally stays 1.0 whenever root_leaf_correction has never run
    // (R_bal_current still 0 - makela_loss_boost_factor's own epsilon
    // guard), so this is safe to leave unconditional here. Scoped to roots
    // only, not mycorrhiza - Eq. 4.13 is a fine-root relationship (Makela
    // & Valentine 2020, Ch.4); mycorrhiza has no pipe-model analogue, so
    // myco_litter_today stays on the base senescence-driven fraction
    // alone, same as before this change.
    double root_bal_boost_today = makela_loss_boost_factor(
      tree_state.R_bal_current, tree_state.max_roots_running, parameters.tau_R);

    double root_litter_today = all_out.culm_growth.roots[index_ref] * daily_turnover_fraction * root_bal_boost_today;
    double myco_litter_today = all_out.culm_growth.mycorrhiza[index_ref] * myco_daily_turnover_fraction;

    all_out.culm_growth.roots[days_gone+day]      = std::max(0.0, all_out.culm_growth.roots[index_ref]      - root_litter_today + tree_state.roots);
    all_out.culm_growth.mycorrhiza[days_gone+day] = std::max(0.0, all_out.culm_growth.mycorrhiza[index_ref] - myco_litter_today + tree_state.ecto);

    all_out.culm_growth.root_litter[days_gone+day]       = all_out.culm_growth.root_litter[index_ref]       + root_litter_today;
    all_out.culm_growth.mycorrhiza_litter[days_gone+day] = all_out.culm_growth.mycorrhiza_litter[index_ref] + myco_litter_today;

    // Daily (non-cumulative) flux - see "Turnover" output dataframe.
    all_out.root_litter[days_gone+day]       = root_litter_today;
    all_out.mycorrhiza_litter[days_gone+day] = myco_litter_today;

    // theta_N_* are kg N / kg C (2026-12-03 - see data-raw/building_data.R),
    // directly multipliable against litter_today (kg C) for kg N. Previously
    // stored as mg N / g dry mass, needing /1000/carbon_share here - missing
    // that conversion once inflated all litter N output 1000x (found
    // 2026-11-18, manuscript/nitrogen_uptake Sect. "Open items").
    double root_litter_N_gross = parameters.theta_N_roots * root_litter_today;
    double myco_litter_N_gross = parameters.theta_N_myco  * myco_litter_today;
    root_litter_N_retrans = root_litter_N_gross * parameters.retrans_roots;
    myco_litter_N_retrans = myco_litter_N_gross * parameters.retrans_myco;
    all_out.root_litter_N[days_gone+day]       = root_litter_N_gross - root_litter_N_retrans;
    all_out.mycorrhiza_litter_N[days_gone+day] = myco_litter_N_gross - myco_litter_N_retrans;
  } else {
    all_out.culm_growth.roots[days_gone+day]      = all_out.culm_growth.roots[index_ref]      + tree_state.roots;
    all_out.culm_growth.mycorrhiza[days_gone+day] = all_out.culm_growth.mycorrhiza[index_ref] + tree_state.ecto;

    all_out.root_litter[days_gone+day]       = 0.0;
    all_out.mycorrhiza_litter[days_gone+day] = 0.0;
    all_out.root_litter_N[days_gone+day]       = 0.0;
    all_out.mycorrhiza_litter_N[days_gone+day] = 0.0;
  }

  // leaf_mass_correction: leaf_mass becomes a genuinely accumulating pool
  // (growth.cpp's tree_state.needles in - the real, Makela-reduced and
  // sugar/nitrogen-gated needle growth demand, see that file's comment -
  // senescence-driven litter out) instead of fAPAR_and_LAI.cpp's
  // memoryless, annually-reset formula. Litter timing is a skew-normal
  // density over day-of-year (2026-11-10, replacing the earlier
  // fS^2-accumulator-plus-Makela-bell design) - see
  // development_notebooks/leaf_mass_correction.Rmd Sect. 5.1 for the
  // comparison behind this choice (validation RMSE 0.068 vs. 0.153 for
  // the old mechanism) and needle_litter_fS2_implementation_plan.md for
  // why that older mechanism itself existed (fixed a 124-day
  // dormant-season smear and mid-summer-wobble false triggers in an even
  // earlier, pre-fS^2 formula).
  if (boolsettings.leaf_mass_correction) {

    // Skew-normal density: xi_litter and its normalizer
    // sum_degree_fL_last_year are both set upstream in CASSIA.cpp, before
    // this year's day loop starts, from a pre-pass over THIS year's own
    // weather (2026-11-27 - previously a one-year-lagged approximation
    // computed day-by-day here instead; see CASSIA.cpp for why that lag
    // wasn't actually necessary). omega_litter/alpha_litter fixed (fitted
    // once against 2006-2016 Hyytiala litter-trap data, see the Rmd
    // Sect. 5.1). xi_litter stays -1 only if fS never actually crosses
    // 0.5 this year, giving 0 litter that year.
    double rate_unnormalized = 0.0;
    if (tree_state.xi_litter > 0) {
      double z = (day_of_year - tree_state.xi_litter) / parameters.omega_litter;
      double skew_density = (2.0 / parameters.omega_litter)
                             * (1.0 / std::sqrt(2.0 * M_PI)) * std::exp(-0.5 * z * z)
                             * 0.5 * (1.0 + std::erf(parameters.alpha_litter * z / std::sqrt(2.0)));
      rate_unnormalized = skew_density;
    }

    // sum_degree_fL_last_year now holds THIS year's true full-season
    // total (name kept for minimal disruption - see CASSIA.cpp), so this
    // makes the day-by-day amounts sum to exactly
    // needle_litter_magnitude_this_year over the year, not an
    // approximation of it. Guard kept for the edge case where fS never
    // crosses (sum stays 0).
    //
    // Magnitude (2026-11-10): the oldest needle cohort's real, tracked
    // mass (growth.cpp - the actual sugar/N-gated growth from n_age years
    // ago, not the N_repo allometric target), frozen at this year's
    // day==0 into needle_litter_magnitude_this_year. Replaces the old
    // N_repo_current/n_age * litter_boost_today correction entirely - the
    // cohort mass is already a real, bounded quantity (it can't shed more
    // than was actually grown that year), so the over/undershoot
    // correction that target-based approach needed no longer applies.
    double needle_litter_today = 0.0;
    if (tree_state.sum_degree_fL_last_year > 1e-6) {
      needle_litter_today = tree_state.needle_litter_magnitude_this_year
                             * rate_unnormalized / tree_state.sum_degree_fL_last_year;
    }

    all_out.culm_growth.leaf_mass[days_gone+day] = std::max(0.0, all_out.culm_growth.leaf_mass[index_ref] - needle_litter_today + tree_state.needles);

    all_out.culm_growth.needle_litter[days_gone+day] = all_out.culm_growth.needle_litter[index_ref] + needle_litter_today;
    all_out.needle_litter[days_gone+day] = needle_litter_today;

    // theta_N_needles is kg N / kg C (2026-12-03) - same as root/myco above.
    double needle_litter_N_gross = parameters.theta_N_needles * needle_litter_today;
    needle_litter_N_retrans = needle_litter_N_gross * parameters.retrans_needles;
    all_out.needle_litter_N[days_gone+day] = needle_litter_N_gross - needle_litter_N_retrans;
  }

  // Cone litter (masting cycle) - own toggle, independent of
  // leaf_mass_correction above (2026-11-10, split out - see
  // cone_turnover's own comment, function_structures.h). Magnitude set
  // in growth.cpp's day==0 block: this year's whole
  // cone_litter_magnitude_this_year (0 except masting years) spread
  // evenly over a fixed day 121-273 window, not a fitted continuous
  // shape - RMSE-fitting a cone window was found to be meaningless for a
  // masting process (leaf_mass_correction.Rmd Sect. 5.2: it just
  // inflates duration chasing masting noise), so this reuses that
  // section's own fixed-window choice directly.
  if (boolsettings.cone_turnover) {
    double cone_litter_today = 0.0;
    if (day_of_year >= 121.0 && day_of_year <= 273.0) {
      cone_litter_today = tree_state.cone_litter_magnitude_this_year / 153.0;
    }
    all_out.cone_litter[days_gone+day] = cone_litter_today;
    all_out.cone_litter_N[days_gone+day] = 0.0;  // no N model for cones yet
    all_out.culm_growth.cone_litter[days_gone+day] = all_out.culm_growth.cone_litter[index_ref] + cone_litter_today;
  }

  // Credit for sugar_model.cpp's nitrogen_balance update, read on the
  // NEXT day's call (same one-day lag uptake.total_uptake already uses -
  // this function runs after sugar_model() each day, so today's litter
  // can't be credited into today's own balance). Always on, like
  // needle_litter itself - retranslocation isn't an alternate/
  // experimental mechanism to toggle, it's just how real litter N
  // accounting works.
  tree_state.N_retranslocated_today =
    needle_litter_N_retrans + root_litter_N_retrans + myco_litter_N_retrans;

  // Running within-year max of leaf_mass/roots, for root_leaf_correction's
  // yearly C_R and root_turnover's daily litter boost (see growth.cpp) -
  // tracked unconditionally since it's negligible cost and keeps it ready
  // if either setting is toggled on. max_leaf_mass_running_for_roots is a
  // dedicated second tracker, not a reuse of needles' own
  // max_leaf_mass_running - see that field's comment
  // (function_structures.h) for why reuse would read as already-reset 0.
  tree_state.max_leaf_mass_running_for_roots = std::max(tree_state.max_leaf_mass_running_for_roots, all_out.culm_growth.leaf_mass[days_gone+day]);
  tree_state.max_roots_running               = std::max(tree_state.max_roots_running,               all_out.culm_growth.roots[days_gone+day]);

  // Needles accumulation (potentially include drop logic later)

  if (day == 0) {
    all_out.culm_growth.needles[days_gone+day] = 0.0;
  } else {
    all_out.culm_growth.needles[days_gone+day] = all_out.culm_growth.needles[index_ref] + tree_state.needles;
  }

  // Bud accumulation - same lifetime-running-total pattern as needles
  // above, of the day's actual (resource-gated, line 58) bud growth.
  // culm_growth.bud was declared but never written anywhere until now.
  if (day == 0) {
    all_out.culm_growth.bud[days_gone+day] = 0.0;
  } else {
    all_out.culm_growth.bud[days_gone+day] = all_out.culm_growth.bud[index_ref] + tree_state.bud;
  }

  /*
   * Ring width and log
   */

  ring_width_generator(day,
                       days_gone,
                       tree_state,
                       all_out,
                       parameters);

}

