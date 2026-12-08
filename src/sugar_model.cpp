#include "CASSIA.h"

/*
 * == Check for NaN ==
 */

void check_tracker_for_nan(const carbo_tracker& tracker, const std::string& name, int day) {
  auto check_value = [&](double val, const std::string& label) {
    if (std::isnan(val) || std::isinf(val)) {
      std::cout << "⚠️ Day " << day << " - " << name << "." << label
                << " is NaN or Inf! Value: " << val << "\n";
    } else if (val == 0.0) {
      std::cout << "⚠️ Day " << day << " - " << name << "." << label
                << " is ZERO. Value: " << val << "\n";
    } else if (val < 0.0) {
      std::cout << "⚠️ Day " << day << " - " << name << "." << label
                << " is NEGATIVE! Value: " << val << "\n";
    }
  };

  check_value(tracker.needles,  " needles");
  check_value(tracker.phloem,   " phloem");
  check_value(tracker.roots,    " roots");
  check_value(tracker.xylem_sh, " xylem_sh");
  check_value(tracker.xylem_st, " xylem_st");
}

/*
 * === Winter stroage ===
 */

double winter_factor(double& w,
                     double T,
                     double PAR,
                     double tau = 7.0,
                     double T_crit = 5.0,
                     double PAR_crit = 30.0,
                     double kT = 2.0,
                     double kPAR = 10.0) {

  auto logistic = [](double x) {
    return 1.0 / (1.0 + std::exp(-x));
  };

  double w_star = 1.0 - logistic((T - T_crit)  / kT) * logistic((PAR - PAR_crit) / kPAR);

  w += (w_star - w) / tau;
  w = std::clamp(w, 0.0, 1.0);

  return w;
}

/*
 * === Sugar Storage ===
 */

double storage_update_organs(double growth, double sugar, double lower_limit, bool tree_alive) {
  if (!tree_alive || std::isnan(sugar)) return 0.0;

  if (growth <= 0.0) return 0.0; // avoid division by zero or negative growth

  // Sugar available beyond the minimum survival level
  double available = sugar - lower_limit;

  // fraction of growth that can be satisfied
  double fraction = 0.0;
  if (available > 0.0) {
    fraction = available / growth;
    fraction = std::min(fraction, 1.0);   // cap at 1
  }

  fraction = std::max(fraction, 0.0);       // ensure non-negative if small negative floating point

  return fraction;
}


/*
 * === Respiration sugar check, capped at a lower bound ===
 */

double respiration_check(double storage_term, double lower_bound) {
  double out = storage_term;
  if (storage_term < lower_bound) {
    out = 0;
  }
  return(out);
}

/*
 * === Nitrogen Storage ===
 */

// available_N, required_N: both kg N - available_N is the organ's share of
// the standing nitrogen balance, required_N is what today's potential
// growth would actually cost (theta_N_X * the same kg-C growth amount the
// debit formula below charges that cost against). 2026-12-03: previously
// compared the raw balance directly against theta_N_X itself (a kg N/kg C
// rate, not an amount) - dimensionally meaningless, masked only because
// the default balance happened to land in a similar numeric range.
double nitrogen_storage(
    double available_N,
    double required_N
) {
  double out;

  if (required_N <= 1e-12) {
    // No growth demanded - nothing to be short of, not nitrogen-limited.
    out = 1.0;
  } else if (available_N > required_N) {
    out = 1.0;
  } else {
    // Floored at 0, not just capped at 1 - a negative available_N would
    // otherwise return a negative capacity ratio, turning into negative
    // growth wherever it's multiplied against a potential growth amount.
    out = std::max(0.0, std::min(available_N/required_N, 1.0));
  }

  return(out);
}

/*
 *  === To Starch ===
 */

double sigma(double input, double zeta) {
  double out = 1.0/(1.0 + std::exp(-zeta*input));
  return out;
}

double safe_to_starch_transfer(
    double sugar,
    double winter,
    double starch,
    double Ad0,
    double delta,
    double max_capacity
) {
  double S = std::max(sugar - winter, 0.0);

  // Remaining storage capacity
  double capacity_free = std::max(max_capacity - starch, 0.0);

  // --- Synthesis: sugar -> starch ---
  double synthesis = 0.3 * S; // std::min(S, capacity_free) * 0.3;

  // --- Remobilization: only if sugar below minimum ---
  double remobilization = 0.0;
  if (sugar < winter) {
    remobilization = std::min(starch, 0.3 * (winter - sugar)); // bring sugar up to minimum
  }

  // --- Net flux ---
  double flux = synthesis - remobilization;

  // Clamp to physical limits
  flux = std::min(flux, S);             // cannot store more than sugar available
  flux = std::min(flux, capacity_free); // cannot exceed capacity
  flux = std::max(flux, -starch);       // cannot remove more starch than exists

  return flux;
}

/*
 * === Filter for Nitrogen uptake to Roots ===
 */

// Nitrogen-based, not sugar-based (2026-12-08, orchimic task #17 fix,
// corrected twice same day): Franklin (2014)'s own eq. 13 defines
// mycorrhizal N export as uptake minus the fungus's own growth-N-cost (a
// pure N residual, no sugar-payment term at all) - CASSIA's original
// sugar-gated mechanism didn't match that. Rather than a hard residual,
// kept the same saturating-ratio SHAPE as before (self-regulating: more
// available N -> more exported, same mathematical form Franklin himself
// uses for uptake, eq. 1-2) but applied to the standing N balance
// (available_nitrogen = mycorrhiza_nitrogen_balance_current + today's
// fresh uptake) instead of sugar. A first attempt fed this same available
// amount through the OLD sugar-calibrated half-saturation constant
// (0.00005 kg C) - wrong, since that constant's scale was never meant to
// describe nitrogen at all. nitrogen_half_saturation (kg N) is its own,
// separately-fitted replacement - see data-raw/building_data.R.
double nitrogen_transfer_from_mycorrhiza(double available_nitrogen,
                                         double nitrogen_half_saturation) {
  available_nitrogen = std::max(available_nitrogen, 0.0);

  // Saturating function: more available N -> more N transferred
  double transfer_fraction = available_nitrogen / (available_nitrogen + nitrogen_half_saturation);

  return transfer_fraction;
}

/*
 * === Nitrogen Uptake ===
 */

uptake_structre nitrogen_uptake(double N,
                                double sugar_to_mycorrhiza,
                                double surplus_sugar,
                                double mycorrhizal_biomass,
                                double root_biomass,
                                double mycorrhizal_nitrogen_balance_current,
                                bool mycorrhiza_passive,
                                bool mycorrhiza_on,
                                double mycorrhized_fraction,
                                double no_trees,
                                double mycorrhiza_N_half_saturation) {

  double uptake_capacity_constant = 0.1;
  double root_exploration = 0.0017;
  double mycelial_exploration = 0.5; // TODO: check numbers

  /*
   * Equations from Franklin 2014 (eqs 1-2, Methods S1). N here is Nav,
   * soil N availability in g N m-3 (volumetric - a soil-volume basis,
   * not an areal one), used as-is in the capacity equations below
   * (matches Franklin's Nav exactly, no conversion needed). The final
   * saturating step needs the *areal* quantity Nav*effective_soil_depth
   * instead (Franklin's own d=0.25 m, boreal pine forest) - CASSIA used
   * to drop this conversion entirely and reuse bare N there too (a real
   * dimensional bug, found 2026-11-16 while checking these equations
   * against the SI PDF - see manuscript/nitrogen_uptake Sect. 1/5).
   */
  double effective_soil_depth = 0.25; // m, Franklin (2014) SI Table S1

  /*
   * Franklin (2014)'s B (root/EMF biomass) is per unit GROUND area (gC
   * m-2, SI Table S1), not CASSIA's native per-tree standing biomass (kg
   * C/tree) - converted here via stand density (no_trees, trees/ha) before
   * applying the areal uptake-capacity formula, then the resulting areal
   * rate (gN m-2 d-1) is converted back to a per-tree rate (kg N tree-1
   * d-1) afterwards. Same per-tree <-> per-ground-area conversion already
   * required for fAPAR/LAI (leaf_area_from_leaf_mass) and no_trees itself
   * elsewhere in this codebase - missing it here inflated total uptake
   * ~8-9x above Korhonen (2013)'s real per-tree range while leaving
   * root-only uptake ~2 orders of magnitude below it (orchimic task #1):
   * because the second saturating step (eq. 1, N availability) is
   * nonlinear in B, feeding in the wrong-scale biomass doesn't just scale
   * uptake by a constant factor, it puts the model in the wrong regime
   * (biomass-limited instead of N-limited). Confirmed on a real 1998-2016
   * Hyde run - see manuscript/nitrogen_uptake/nitrogen_uptake.Rmd.
   */
  double trees_per_m2 = no_trees / 10000.0;
  double kgC_tree_to_gC_m2 = 1000.0 * trees_per_m2;
  double mycorrhizal_biomass_areal = mycorrhizal_biomass * kgC_tree_to_gC_m2;
  double root_biomass_areal = root_biomass * kgC_tree_to_gC_m2;

  // mycorrhiza_on (2026-12-07, Settings.mycorrhiza - previously read but
  // never actually checked anywhere in src/*.cpp, a dead toggle): when
  // FALSE, there is no fungal partner at all, so ectomycorrhizal uptake/
  // transfer are both zero and the full root system does its own direct
  // uptake. When TRUE, only the non-colonized (1 - mycorrhized_fraction)
  // share of root_biomass does its own uptake - the colonized share
  // relies on the fungus instead (Helmisaari et al. 2009, see
  // final_parameters.h's mycorrhized_fraction comment).
  double ectomycorrhizal_uptake_capacity_areal = mycorrhiza_on
    ? mycorrhizal_biomass_areal * (uptake_capacity_constant * N * mycelial_exploration)/(uptake_capacity_constant + N * mycelial_exploration)
    : 0.0;
  double ectomycorrhizal_uptake_areal = mycorrhiza_on
    ? ectomycorrhizal_uptake_capacity_areal * (N * effective_soil_depth) / (ectomycorrhizal_uptake_capacity_areal + N * effective_soil_depth)
    : 0.0;

  // mycorrhized_fraction (2026-12-08 follow-on, orchimic task #1): now a
  // ceiling, not a fixed value - 90% colonization (Helmisaari et al. 2009)
  // assumes a functioning fungal partner actually exists at that scale.
  // When standing mycorrhizal_biomass can't support that (e.g. after the
  // collapse found in task #17 - mycorrhiza_biomass << root_biomass),
  // capping the colonized share gives root back its own direct uptake
  // capacity rather than assuming 90% is handled by a fungal partner that
  // barely exists - previously left root_uptake_fraction pinned at 0.1
  // regardless, making total uptake too low exactly when the tree could
  // least afford it (part of the root-biomass death-spiral found the
  // same day). First version of this cap used the raw mycorrhizal:root
  // BIOMASS ratio, which ignores Franklin (2014)'s own ~294x exploration-
  // efficiency advantage for mycorrhiza (mycelial_exploration/
  // root_exploration) - a thin-but-nonzero myco biomass could still be
  // outcompeted by root's much larger raw biomass at its far lower
  // per-unit efficiency, making root uptake dominant with no real
  // dependence on mycorrhizal biomass (confirmed: 67% root/33% myco over
  // a real 19-year run, the wrong way round for Franklin's low-N regime).
  // Capping by each pathway's uptake-capacity-equivalent instead (biomass
  // x its own exploration efficiency - literally the soil volume each
  // pathway can explore) keeps mycorrhiza's efficiency advantage intact:
  // root only reclaims capacity once mycorrhiza's biomass is genuinely too
  // small to matter, not just smaller than root's own.
  double root_capacity_equivalent = root_biomass * root_exploration;
  double mycorrhized_fraction_effective = mycorrhiza_on
    ? std::min(mycorrhized_fraction,
               root_capacity_equivalent > 0.0
                 ? (mycorrhizal_biomass * mycelial_exploration) / root_capacity_equivalent
                 : 0.0)
    : 0.0;
  double root_uptake_fraction = mycorrhiza_on ? (1.0 - mycorrhized_fraction_effective) : 1.0;
  double root_uptake_capacity_areal = root_uptake_fraction * root_biomass_areal * (uptake_capacity_constant * N * root_exploration)/(uptake_capacity_constant + N * root_exploration);
  double root_uptake_areal = root_uptake_capacity_areal * (N * effective_soil_depth) / (root_uptake_capacity_areal + N * effective_soil_depth);

  // gN m-2 d-1 -> kg N tree-1 d-1
  double gN_m2_to_kgN_tree = 1.0 / trees_per_m2 / 1000.0;
  double ectomycorrhizal_uptake = ectomycorrhizal_uptake_areal * gN_m2_to_kgN_tree;
  double root_uptake = root_uptake_areal * gN_m2_to_kgN_tree;

  // Nitrogen-based transfer (2026-12-08, orchimic task #17 fix, third and
  // final version same day): Franklin (2014) eq. 13 defines mycorrhizal N
  // export as a pure N residual (uptake minus the fungus's own growth-N-
  // cost), no sugar-payment term - two earlier attempts today (sugar-gated
  // flow only; then naively feeding balance+uptake through the sugar-
  // calibrated saturation constant) are both replaced. available_nitrogen
  // (today's fresh capture plus whatever's accumulated from previous days
  // - previously, 55% of all captured N over a real 19-year run never
  // reached the tree this way) is passed through the SAME saturating-ratio
  // shape Franklin uses throughout (eq. 1-2), but now against a real,
  // separately-fitted nitrogen half-saturation constant instead of the old
  // sugar-scaled one - self-regulating: a healthy reserve exports nearly
  // all of itself, a thin one disproportionately protects itself, with no
  // separate backlog/mobilisation-rate mechanism needed at all.
  double ectomycorrhizal_transfer = 0.0;
  if (mycorrhiza_on) {
    if (mycorrhiza_passive) {
      double available_nitrogen = mycorrhizal_nitrogen_balance_current + ectomycorrhizal_uptake;
      double transfer_fraction = nitrogen_transfer_from_mycorrhiza(available_nitrogen, mycorrhiza_N_half_saturation);
      ectomycorrhizal_transfer = transfer_fraction * available_nitrogen;
    } else {
      std::cout << "Write this :)\n";
    }
  }

  double free_sugar_percentage = surplus_sugar/(surplus_sugar + sugar_to_mycorrhiza + 1e-10);

  double total_uptake = ectomycorrhizal_transfer + free_sugar_percentage * root_uptake;

  uptake_structre out;
  out.ectomycorrhizal_transfer = ectomycorrhizal_transfer;
  out.root_uptake = root_uptake;
  out.ectomycorrhizal_uptake = ectomycorrhizal_uptake;
  out.total_uptake = total_uptake;

  return(out);
}

/*
 * === Sugar transfer to mycorrhiza if the excess sugar transfer is worked out earlier ===
 */

double constant_excess(double N_T, double N_r, double N_m,
                       double excess, double beta_m) {
  // Quadratic coefficients
  double A = N_T - N_m;
  double B = N_T * (excess + beta_m + 1e-6) - excess * N_r - excess * N_m - N_m * 1e-6;
  double C = N_T * beta_m * (excess + 1e-6) - excess * N_r * beta_m;

  // Calculate discriminant
  double discriminant = B*B - 4*A*C;
  if (discriminant < 0) {
    std::cerr << "No real solution exists.\n";
    return 0.0;
  }

  double sqrt_disc = std::sqrt(discriminant);
  double x1 = (-B + sqrt_disc) / (2*A);
  double x2 = (-B - sqrt_disc) / (2*A);

  // Return only the positive solution
  if (x1 > 0 && x2 > 0) {
    std::cout << "Two positive solutions returned the minimum.";
    return std::min(x1, x2);
  }
  if (x1 > 0) return x1;
  if (x2 > 0) return x2;

  std::cerr << "No positive solution exists.\n";
  return 0.0;
}

/*
 * === Emergency sugar transfer ===
 */

double emergency(double sugar, double starch, double tau_emergency, double lower_bound) {
  double out;
  if (starch > 0) {
    if (sugar < lower_bound) {
      double comparison = std::max((lower_bound - sugar) / tau_emergency, 0.0);
      out = std::min(starch, comparison);
    } else {
      out = 0;
    }
  } else {
    out = 0;
  }

  return out;
}

/*
 * === Calculate Movement ===
 */

// double calculate_movement(double source_sugar, double source_starch, double source_min,
//                           double source_capacity, double source_mass,
//                           double target_sugar, double target_starch, double target_min,
//                           double target_capacity, double target_mass) {
//
//   if (source_mass <= 0.0 || target_mass <= 0.0) return 0.0;
//
//   double source_relative = (source_sugar + source_starch - source_min) / (source_capacity * source_mass);
//   double target_relative = (target_sugar + target_starch - target_min) / (target_capacity * target_mass);
//
//   // Clamp both within [0,1]
//   source_relative = std::min(std::max(source_relative, 0.0), 1.0);
//   target_relative = std::min(std::max(target_relative, 0.0), 1.0);
//
//   // Movement is the surplus in the source vs need in the target
//   return std::max(source_relative - target_relative, 0.0);
// }


/*
 * ============================= SUGAR MODEL ===============================
 */

void sugar_model(int day,
                 int days_gone,

                 double TAir,
                 double PAR,
                 double PF,
                 double AvailableN,

                 CASSIA_parameters parameters,
                 CASSIA_common common,

                 bool nitrogen_change,
                 bool nitrogen_contrast,
                 bool mycorrhiza_passive,
                 bool mycorrhiza_on,
                 bool surplus_c,
                 bool tree_alive,
                 bool new_sugar_model,
                 bool storage_reset,

                 growth_state& tree_state,
                 double& nitrogen_balance,
                 double& winter_state,
                 uptake_structre& uptake,
                 carbo_tracker& sugar,
                 carbo_tracker& starch,
                 carbo_tracker& storage_term,
                 growth_out& nitrogen_capacity,
                 output_vector& out) {

  double respiration_growth = 0.0;
  double respiration_maintainence = 0.0;

  if (new_sugar_model) {
    check_tracker_for_nan(sugar, "Sugar, before anything", day + days_gone + 1);
    check_tracker_for_nan(starch, "Starch, before anything", day + days_gone + 1);

    double denom = out.culm_growth.phloem[day + days_gone] + out.culm_growth.xylem_sh[day + days_gone] + out.culm_growth.xylem_st[day + days_gone];

    double phloem_share   = denom > 0 ? out.culm_growth.phloem[day + days_gone] / denom : 0.0;
    double xylem_st_share = denom > 0 ? out.culm_growth.xylem_st[day + days_gone] / denom : 0.0;
    double xylem_sh_share = denom > 0 ? out.culm_growth.xylem_sh[day + days_gone] / denom : 0.0;

    /*
     * Wintering
     */

    // 12% to 22% of water content reduces the freezing rate of water
    // Just using the values from autumn at the moment.
    // Temperature and PAR average used to control the decrease / increase in allocation.

    double winter = winter_factor(winter_state, TAir, PAR);

    carbo_tracker winter_costs{};
    winter_costs.needles  = 0.0; // 0.1 * winter;
    winter_costs.phloem   = 0.0; // 0.2736 * winter;
    winter_costs.roots    = 0.0; // 0.05 * winter;
    winter_costs.xylem_st = 0.0; // 0.05 * winter;
    winter_costs.xylem_sh = 0.0; // 0.03 * winter;

    /*
     * Storage - Nitrogen
     */

    // MAKING A BALANCE RELATIONSHIP

    // Note the relationship now is using the all component as the all reference for the N:C balance is a weight based average of the different components.
    // The storage is in different compartments, however so there could be an expansion here!
    // When nitrogen tracking is off, capacity must not limit growth (matches the non-organ-level path below).
    if (nitrogen_change) {
      // Evenly split across the 5 pools (same convention as the whole-tree
      // branch below) - each organ's available share of the balance (kg N)
      // against what today's potential growth would actually cost it (kg
      // N, theta_N_X times the same kg-C growth amount the debit formula
      // below charges that cost against) - instead of the shared "all"
      // placeholder.
      nitrogen_capacity.needles = nitrogen_storage(nitrogen_balance/5.0, parameters.theta_N_needles * tree_state.needles);
      nitrogen_capacity.bud     = nitrogen_storage(nitrogen_balance/5.0, parameters.theta_N_bud * tree_state.bud);
      nitrogen_capacity.wall    = nitrogen_storage(nitrogen_balance/5.0, parameters.theta_N_wall * tree_state.wall);
      nitrogen_capacity.height  = nitrogen_storage(nitrogen_balance/5.0, parameters.theta_N_height * tree_state.height);
      nitrogen_capacity.roots   = nitrogen_storage(nitrogen_balance/5.0, parameters.theta_N_roots * tree_state.roots);
      // Own standing account (2026-12-03), not a slice of the tree's
      // nitrogen_balance - mycorrhiza used to reuse nitrogen_capacity.roots
      // outright, then briefly a 1/5 share of the tree's own balance;
      // tree_state.mycorrhiza_nitrogen_balance (function_structures.h) is
      // credited/debited independently (credited just below from what the
      // fungus keeps of its own uptake; debited in actual_growth.cpp).
      // Required N is theta_N_myco x TODAY'S potential growth
      // (tree_state.ecto), the same flow-based required_N every other
      // organ's own nitrogen_capacity uses just above (theta_N_X x today's
      // growth, not a standing pool) - 2026-12-08 fix, orchimic task #1/#17
      // follow-on. Previously priced the entire standing carbon reserve
      // (mycorrhiza_carbon_balance, ~20-30 kg C) instead of today's actual
      // growth draw (~0.01-0.1 kg C/day) - a ~100-300x overstatement of
      // required_N that kept n_M_pot pinned near 0 on 92% of days even
      // after the nitrogen-balance floor fix (same day) stopped it going
      // negative. tree_state.ecto is genuinely today's potential here, not
      // stale - growth.cpp sets it (state.ecto = GM) before sugar_model()
      // runs (CASSIA.cpp's day loop: growth() -> sugar_model() ->
      // actual_growth()), confirmed 2026-12-08; the comment this replaces
      // predates growth.cpp's 2026-12-04 GM assignment and was stale.
      nitrogen_capacity.ecto    = nitrogen_storage(tree_state.mycorrhiza_nitrogen_balance, parameters.theta_N_myco * tree_state.ecto);
    } else {
      nitrogen_capacity.needles = nitrogen_capacity.bud = nitrogen_capacity.wall =
        nitrogen_capacity.height = nitrogen_capacity.roots = nitrogen_capacity.ecto = 1.0;
    }

    /*
     * Carbon allocation plan growth vs allocation
     *
     * Note the allocation is here as this means that the growth and allocation are worked out before the growth is applied.
     * Although the nitrogen uptake affect will be seen only in the next iteration thanks to the uptake of storage being calculated before this stage and nitrogen as the last stage in the algorithm
     */

    // A FIXED ALLOCATION ASSUMED
    double total_sugar = sugar.needles + sugar.phloem + sugar.xylem_sh + sugar.xylem_st + sugar.roots + PF;

    double start = 130;
    if (TAir > 5) {
      // start = day;
    }
    double spring = 1.0 / (1.0 + exp(-0.075 * (day - start)));
    double autumn = 1.0 / (1.0 + exp(0.075 * (day - 220)));
    double allocation = spring * autumn;

    double myco_allocation = allocation * parameters.mycorrhiza_threshold * total_sugar;
    if (myco_allocation < 0.0001) {
      myco_allocation = 0.0;
    }

    if (surplus_c) {
      // STRATEGY 1: This strategy assumes that only the surplus is given to the mycorrhiza.
      myco_allocation = 0.0;
    } else if (nitrogen_contrast) {
      // Calculate the difference
      double growth_deficit = storage_term.needles - nitrogen_capacity.needles +
        storage_term.needles - nitrogen_capacity.bud +
        storage_term.roots - nitrogen_capacity.roots +
        phloem_share * (storage_term.phloem - nitrogen_capacity.wall) + xylem_sh_share * (storage_term.xylem_sh - nitrogen_capacity.wall) + xylem_st_share * (storage_term.xylem_st - nitrogen_capacity.wall) +
        phloem_share * (storage_term.phloem - nitrogen_capacity.height) + xylem_sh_share * (storage_term.xylem_sh - nitrogen_capacity.height) + xylem_st_share * (storage_term.xylem_st - nitrogen_capacity.height);

      if (growth_deficit <= 0.0) {
        // Less sugar, so sugar is limiting the growth
        myco_allocation = 0.0;
      } else if (growth_deficit > 0.0) {
        // More sugar so nitrogen is limiting growth

        // The missing nitrogen as the capacity difference is multiplied by the nitrogen needed for the growth
        // theta_N_* are kg N/kg C (2026-12-03, data-raw/building_data.R) -
        // nitrogen_target is already in kg N, comparable to
        // uptake.root_uptake/ectomycorrhizal_uptake just below.
        double nitrogen_target = parameters.theta_N_needles * (storage_term.needles - nitrogen_capacity.needles) * tree_state.needles -
          parameters.theta_N_bud * (storage_term.needles - nitrogen_capacity.bud) * tree_state.bud -
          phloem_share * (parameters.theta_N_wall * (storage_term.phloem - nitrogen_capacity.wall) * tree_state.wall +
          parameters.theta_N_height * (storage_term.phloem - nitrogen_capacity.height) * tree_state.height) -
          xylem_sh_share * (parameters.theta_N_wall * (storage_term.xylem_sh - nitrogen_capacity.wall) * tree_state.wall +
          parameters.theta_N_height * (storage_term.xylem_sh - nitrogen_capacity.height) * tree_state.height) -
          xylem_st_share * (parameters.theta_N_wall * (storage_term.xylem_st - nitrogen_capacity.wall) * tree_state.wall +
          parameters.theta_N_height * (storage_term.xylem_st - nitrogen_capacity.height) * tree_state.height) -
          parameters.theta_N_roots * (storage_term.roots - nitrogen_capacity.roots) * tree_state.roots;

        // The sugar that could have gone into growth is seen as the investment pool
        double sugar_to_invest = (1 + common.Rg_N) * ((storage_term.needles - nitrogen_capacity.needles) * tree_state.needles + (storage_term.needles - nitrogen_capacity.bud) * tree_state.bud) +
          (1 + common.Rg_R) * (storage_term.roots - nitrogen_capacity.roots) * tree_state.roots +
          phloem_share * (1 + common.Rg_S) * ((storage_term.phloem - nitrogen_capacity.wall) * tree_state.wall + (storage_term.phloem - nitrogen_capacity.height) * tree_state.height) +
          xylem_st_share * (1 + common.Rg_S) * ((storage_term.xylem_st - nitrogen_capacity.wall) * tree_state.wall + (storage_term.xylem_st - nitrogen_capacity.height) * tree_state.height) +
          xylem_sh_share * (1 + common.Rg_S) * ((storage_term.xylem_sh - nitrogen_capacity.wall) * tree_state.wall + (storage_term.xylem_sh - nitrogen_capacity.height) * tree_state.height);

        // Excess is consisted constant here and the same as the previous iteration.
        double half_sat_myco = 0.5;
        // TODO: this should be possible, because the uptake is given as an output to the model
        myco_allocation = std::min(constant_excess(nitrogen_target, uptake.root_uptake, uptake.ectomycorrhizal_uptake, sugar.surplus, half_sat_myco), sugar_to_invest);
      }
    }

    // Carries today's realized sugar investment through to actual_growth.cpp
    // (passed on as its own myco_allocation_today argument, not through
    // storage_term/nitrogen_capacity - those stay pure per-organ ratios).
    // mycorrhiza_on (2026-12-07): this carbon still leaves the tree (root
    // exudation) regardless of the toggle - when there's no fungal partner
    // to receive it, it is exuded straight to the soil instead.
    if (mycorrhiza_on) {
      sugar.mycorrhiza = myco_allocation;
      sugar.soil = 0.0;
    } else {
      sugar.mycorrhiza = 0.0;
      sugar.soil = myco_allocation;
    }

    /*
     * Myco Allocation
     */

    // APPLY THE ALLOCATION
    double before_allocation = sugar.needles + sugar.phloem + sugar.xylem_sh + sugar.xylem_st + sugar.roots + PF;

    if (sugar.needles < myco_allocation * (sugar.needles + PF) / total_sugar) {
      std::cout << "Day " << day + days_gone + 1 << ": Allocation more than pool " << myco_allocation * sugar.needles / total_sugar  << " sugar.needles " << sugar.needles << "\n";
    }
    double alloc_needles = myco_allocation * (sugar.needles + PF) / total_sugar;
    sugar.needles = sugar.needles + PF - alloc_needles;

    if (sugar.phloem < myco_allocation * sugar.phloem / total_sugar) {
      std::cout << "Day " << day + days_gone + 1 << ": Allocation more than pool " << myco_allocation * sugar.phloem / total_sugar  << " sugar.phloem " << sugar.phloem << "\n";
    }
    double alloc_phloem = myco_allocation * sugar.phloem / total_sugar;
    sugar.phloem = sugar.phloem - alloc_phloem;

    if (sugar.roots < myco_allocation * sugar.roots / total_sugar) {
      std::cout << "Day " << day + days_gone + 1 << ": Allocation more than pool " << myco_allocation * sugar.roots / total_sugar  << " sugar.roots " << sugar.roots << "\n";
    }
    double alloc_roots = myco_allocation * sugar.roots / total_sugar;
    sugar.roots = sugar.roots - alloc_roots;

    if (sugar.xylem_sh < myco_allocation * sugar.xylem_sh / total_sugar) {
      std::cout << "Day " << day + days_gone + 1 << ": Allocation more than pool " << myco_allocation * sugar.xylem_sh / total_sugar  << " sugar.xylem_sh " << sugar.xylem_sh << "\n";
    }
    double alloc_xylem_sh = myco_allocation * sugar.xylem_sh / total_sugar;
    sugar.xylem_sh = sugar.xylem_sh - alloc_xylem_sh;

    if (sugar.xylem_st < myco_allocation * sugar.xylem_st / total_sugar) {
      std::cout << "Day " << day + days_gone + 1 << ": Allocation more than pool " << myco_allocation * sugar.xylem_st / total_sugar  << " sugar.xylem_st " << sugar.xylem_st << "\n";
    }
    double alloc_xylem_st = myco_allocation * sugar.xylem_st / total_sugar;
    sugar.xylem_st = sugar.xylem_st - alloc_xylem_st;

    // CHECKS
    double after_allocation = sugar.needles + sugar.phloem + sugar.xylem_sh + sugar.xylem_st + sugar.roots +
      alloc_needles + alloc_phloem + alloc_roots + alloc_xylem_sh + alloc_xylem_st;

    if (before_allocation - after_allocation > 1e-7) {
      std::cout << "Warning: Allocation pools are not consistent, after allocation is more than before!\n";
    } else if (before_allocation - after_allocation < -1e-7) {
      std::cout << "Warning: Allocation pools are not consistent, before allocation is more than after!\n";
    }

    check_tracker_for_nan(sugar, "Sugar, Myco Allocation", day + days_gone + 1);
    check_tracker_for_nan(starch, "Starch, Myco Allocation", day + days_gone + 1);

    /*
     * Growth, respiration and storage updated after allocation
     */

    // STORAGE

    storage_term.needles  = storage_update_organs(tree_state.RmN + (1 + common.Rg_N) * (tree_state.needles + tree_state.bud), sugar.needles, parameters.lower_bound_needles, tree_alive);
    storage_term.phloem   = storage_update_organs(phloem_share * tree_state.RmS + phloem_share * (1 + common.Rg_S) * (tree_state.wall + tree_state.height) + std::min(storage_term.phloem, nitrogen_capacity.height) * (tree_state.use - tree_state.release), sugar.phloem, parameters.lower_bound_phloem, tree_alive);
    storage_term.xylem_sh = storage_update_organs(xylem_sh_share * tree_state.RmS + xylem_sh_share * (1 + common.Rg_S) * (tree_state.wall + tree_state.height), sugar.xylem_sh, parameters.lower_bound_xylem_sh, tree_alive);
    storage_term.xylem_st = storage_update_organs(xylem_st_share * tree_state.RmS + xylem_st_share * (1 + common.Rg_S) * (tree_state.wall + tree_state.height), sugar.xylem_st, parameters.lower_bound_xylem_st, tree_alive);
    storage_term.roots    = storage_update_organs(tree_state.RmR + (1 + common.Rg_R) * tree_state.roots, sugar.roots, parameters.lower_bound_roots, tree_alive);

    // CALCULATE THE GROWTH WITH THE LAST ITERATIONS SUGAR AND NITROGEN

    carbo_tracker growth_resp{};
    growth_resp.needles =                   tree_state.RmN * storage_term.needles  +                  (1 + common.Rg_N) * (std::min(storage_term.needles, nitrogen_capacity.needles)  * tree_state.needles + std::min(storage_term.needles, nitrogen_capacity.bud) * tree_state.bud);
    growth_resp.roots =                     tree_state.RmR * storage_term.roots    +                  (1 + common.Rg_R) * std::min(storage_term.roots, nitrogen_capacity.roots)       * tree_state.roots;
    growth_resp.phloem =     phloem_share * tree_state.RmS * storage_term.phloem   + phloem_share   * (1 + common.Rg_S) * (std::min(storage_term.phloem, nitrogen_capacity.wall)      * tree_state.wall    + std::min(storage_term.phloem, nitrogen_capacity.height) * tree_state.height) + std::min(storage_term.phloem, nitrogen_capacity.height) * (tree_state.use - tree_state.release);
    growth_resp.xylem_st = xylem_st_share * tree_state.RmS * storage_term.xylem_st + xylem_st_share * (1 + common.Rg_S) * (std::min(storage_term.xylem_st, nitrogen_capacity.wall)    * tree_state.wall    + std::min(storage_term.xylem_st, nitrogen_capacity.height) * tree_state.height);
    growth_resp.xylem_sh = xylem_sh_share * tree_state.RmS * storage_term.xylem_sh + xylem_sh_share * (1 + common.Rg_S) * (std::min(storage_term.xylem_sh, nitrogen_capacity.wall)    * tree_state.wall    + std::min(storage_term.xylem_sh, nitrogen_capacity.height) * tree_state.height);

    // APPLY THE GROWTH

    double before_growth = sugar.needles + sugar.phloem + sugar.xylem_sh + sugar.xylem_st + sugar.roots;

    // TODO: problem, this is the last iteration of the sugar and the new iteration in the nitrogen
    if (sugar.needles < growth_resp.needles) {
      std::cout << "Day " << day + days_gone + 1 << ": Storage term is not capping growth enough needles. Needles storage " << storage_term.needles << " sugar.needles " << sugar.needles << " growth_resp.needles " << growth_resp.needles << "\n";
    }
    sugar.needles = sugar.needles - growth_resp.needles;

    if (sugar.phloem < growth_resp.phloem) {
      std::cout << "Day " << day + days_gone + 1 << ": Storage term is not capping growth enough phloem. Phloem storage " << storage_term.phloem << " sugar.phloem " << sugar.phloem << " growth_resp.phloem " << growth_resp.phloem << "\n";
    }
    sugar.phloem = sugar.phloem - growth_resp.phloem;

    if (sugar.roots < growth_resp.roots) {
      std::cout << "Day " << day + days_gone + 1 << ": Storage term is not capping growth enough roots. Root storage " << storage_term.roots << " sugar.roots " << sugar.roots << " growth_resp.roots " << growth_resp.roots << "\n";
    }
    sugar.roots = sugar.roots - growth_resp.roots;

    if (sugar.xylem_sh < growth_resp.xylem_sh) {
      std::cout << "Day " << day + days_gone + 1 << ": Storage term is not capping growth enough xylem sh. Xylem Sh storage " << storage_term.xylem_sh  << " sugar.xylem_sh " << sugar.xylem_sh << " growth_resp.xylem_sh " << growth_resp.xylem_sh << "\n";
    }
    sugar.xylem_sh = sugar.xylem_sh - growth_resp.xylem_sh;

    if (sugar.xylem_st < growth_resp.xylem_st) {
      std::cout << "Day " << day + days_gone + 1 << ": Storage term is not capping growth enough xylem st. Xylem St storage " << storage_term.xylem_st  << " sugar.xylem_st " << sugar.xylem_st << " growth_resp.xylem_st " << growth_resp.xylem_st << "\n";
    }
    sugar.xylem_st = sugar.xylem_st - growth_resp.xylem_st;

    // CHECKS
    double after_growth = sugar.needles + sugar.phloem + sugar.xylem_sh + sugar.xylem_st + sugar.roots +
      growth_resp.needles + growth_resp.roots + growth_resp.phloem + growth_resp.xylem_st + growth_resp.xylem_sh;

    if (after_growth - before_growth > 1e-7) {
      std::cout << "Warning: Growth pools are not consistent, after growth is more than before!\n";
    } else if (after_growth - before_growth < -1e-7) {
      std::cout << "Warning: Growth pools are not consistent, before growth is more than after!\n";
    }

    check_tracker_for_nan(sugar, "Sugar, after growth", day + days_gone + 1);
    check_tracker_for_nan(starch, "Starch, after growth", day + days_gone + 1);

    // NITROGEN BALANCE CHANGE IF LINKED WITH GROWTH

    if (nitrogen_change) {
      // UPDATE THE NITROGEN BALANCE
      // C:N ratios are from the Korhonen 2013 paper
      // TODO: real value for the roots
      // The parameters here are the nitrogen content of each organ per biomass divided by 0.5 to get N:C
      // Retranslocation (2026-11-05): tree_state.N_retranslocated_today
      // credits back the resorbed fraction of today's needle/root/
      // mycorrhiza litter N (actual_growth.cpp), always on - same
      // one-day lag as uptake.total_uptake just above: actual_growth()
      // runs after this function each day, so it's today's value that
      // gets read on tomorrow's call.
      // theta_N_* are kg N/kg C (2026-12-03, data-raw/building_data.R) -
      // directly multipliable against a kg C growth amount for kg N.
      nitrogen_balance = nitrogen_balance + uptake.total_uptake + tree_state.N_retranslocated_today -
        parameters.theta_N_needles * std::min(storage_term.needles, nitrogen_capacity.needles) * tree_state.needles -
        parameters.theta_N_bud * std::min(storage_term.needles, nitrogen_capacity.bud) * tree_state.bud -
        phloem_share * (parameters.theta_N_wall * std::min(storage_term.phloem, nitrogen_capacity.wall) * tree_state.wall +
        parameters.theta_N_height * std::min(storage_term.phloem, nitrogen_capacity.height) * tree_state.height) -
        xylem_st_share * (parameters.theta_N_wall * std::min(storage_term.xylem_st, nitrogen_capacity.wall) * tree_state.wall +
        parameters.theta_N_height * std::min(storage_term.xylem_st, nitrogen_capacity.height) * tree_state.height) -
        xylem_sh_share * (parameters.theta_N_wall * std::min(storage_term.xylem_sh, nitrogen_capacity.wall) * tree_state.wall +
        parameters.theta_N_height * std::min(storage_term.xylem_sh, nitrogen_capacity.height) * tree_state.height) -
        parameters.theta_N_roots * std::min(storage_term.roots, nitrogen_capacity.roots) * tree_state.roots;

      // Mycorrhiza's own nitrogen account (2026-12-03): credited by what
      // the fungus keeps of its own uptake rather than transfers to the
      // tree (uptake.ectomycorrhizal_uptake - uptake.ectomycorrhizal_transfer,
      // nitrogen_uptake() above) - same one-day lag as uptake.total_uptake
      // just above. Debited in actual_growth.cpp once today's growth is known.
      // Floored at 0 (2026-12-08, task #17 transfer fix follow-on): transfer
      // is now sized against the balance at the moment nitrogen_uptake() was
      // called (one day before this credit applies, same pre-existing lag
      // as uptake.total_uptake), but a real debit (actual_growth.cpp) can
      // land in between - occasionally overshooting this credit slightly
      // negative (confirmed: max -0.0062 kg N, tiny relative to the balance's
      // own scale). Same floor mycorrhiza_carbon_balance already uses.
      tree_state.mycorrhiza_nitrogen_balance = std::max(0.0,
        tree_state.mycorrhiza_nitrogen_balance + uptake.ectomycorrhizal_uptake - uptake.ectomycorrhizal_transfer);
    }

    /*
     * Starch strategy
     */

    double star = 1.0 / (1.0 + exp(-0.075 * (day - 130))) * 1.0 / (1.0 + exp(0.075 * (day - 200)));

    // The starch is assumed to have the same pattern for all organs
    // Same spring as the myco as the same logic is here
    carbo_tracker starch_demand;
    starch_demand.needles = 0.4 * star;
    starch_demand.phloem = 0.55 * star;
    starch_demand.xylem_sh = 0.1 * star;
    starch_demand.xylem_st = 0.35 * star;
    starch_demand.roots =  0.2 * star;

    /*
     * Allocation based on growth sink and starch demand
     */
    // Check
    double before_transfer = sugar.needles + sugar.phloem + sugar.xylem_sh + sugar.xylem_st + sugar.roots +
      starch.needles + starch.phloem + starch.xylem_sh + starch.xylem_st + starch.roots;

    // --- STEP 1: Compute sink demands and capacities ---

    // ROOTS
    double root_storage_total = sugar.roots + starch.roots;
    double root_capacity_max = parameters.percentage_roots_storage * out.culm_growth.roots[day + days_gone - 1];
    double root_capacity_remaining = std::max(root_capacity_max - root_storage_total, 0.0);
    double root_sink = growth_resp.roots + starch_demand.roots;
    double actual_root_demand = std::min(root_sink, root_capacity_remaining);

    // XYLEM ST
    double xylem_st_storage_total = sugar.xylem_st + starch.xylem_st;
    double xylem_st_capacity_max = parameters.percentage_xylem_st_storage * out.culm_growth.xylem_st[day + days_gone];
    double xylem_st_capacity_remaining = std::max(xylem_st_capacity_max - xylem_st_storage_total, 0.0);
    double xylem_st_sink = growth_resp.xylem_st + starch_demand.xylem_st;
    double actual_xylem_st_demand = std::min(xylem_st_sink, xylem_st_capacity_remaining);

    // XYLEM SH
    double xylem_sh_storage_total = sugar.xylem_sh + starch.xylem_sh;
    double xylem_sh_capacity_max = parameters.percentage_xylem_sh_storage * out.culm_growth.xylem_sh[day + days_gone];
    double xylem_sh_capacity_remaining = std::max(xylem_sh_capacity_max - xylem_sh_storage_total, 0.0);
    double xylem_sh_sink = growth_resp.xylem_sh + starch_demand.xylem_sh;
    double actual_xylem_sh_demand = std::min(xylem_sh_sink, xylem_sh_capacity_remaining);

    // PHLOEM SELF-DEMAND
    double phloem_storage_total = sugar.phloem + starch.phloem;
    double phloem_sink = growth_resp.phloem + starch_demand.phloem;

    // Compute total effective (capacity-limited + flow-through + phloem) demand
    double capacity_limited_demand = actual_root_demand + actual_xylem_st_demand + actual_xylem_sh_demand;
    double total_effective_demand = capacity_limited_demand + phloem_sink;

    // --- STEP 2: Compute phloem gap to meet demands ---
    double available_phloem = std::max(sugar.phloem - winter_costs.phloem, 0.0);
    double phloem_to_cover_sinks = std::max(total_effective_demand - available_phloem, 0.0);

    // --- STEP 3: Determine needle-to-phloem transfer (capped by reserve and phloem need) ---
    double needle_reserve = std::max(sugar.needles - winter_costs.needles - growth_resp.needles, 0.0);
    double needle_to_phloem = std::min(needle_reserve, phloem_to_cover_sinks);

    // Apply transfer
    conc_gradient concentration_gradient;
    concentration_gradient.needles_to_phloem = needle_to_phloem;

    sugar.needles -= needle_to_phloem;
    sugar.phloem  += needle_to_phloem;

    if (sugar.needles < 0.0) std::cout << "sugar.needles is negative after needle concentration!\n";
    if (sugar.phloem  < 0.0) std::cout << "sugar.phloem is negative after needle concentration!\n";

    // === STEP 4: Redistribute sugar in phloem to sinks (roots, mycorrhiza, xylem) ===

    // Maintain reserve in phloem for its own costs
    double phloem_min_reserve = phloem_sink;
    double phloem_available_for_transfer = std::max(sugar.phloem - phloem_min_reserve, 0.0);

    // === ROOTS ===
    double root_storage_transfer = std::min(phloem_available_for_transfer, 0.3 * actual_root_demand);
    sugar.phloem -= root_storage_transfer;
    sugar.roots += root_storage_transfer;
    phloem_available_for_transfer -= root_storage_transfer;
    concentration_gradient.phloem_to_roots = root_storage_transfer;

    // === XYLEM ST ===
    double xylem_st_transfer = std::min({phloem_available_for_transfer, 0.3 * actual_xylem_st_demand});
    sugar.phloem -= xylem_st_transfer;
    sugar.xylem_st += xylem_st_transfer;
    phloem_available_for_transfer -= xylem_st_transfer;
    concentration_gradient.phloem_to_xylem_st = xylem_st_transfer;

    // === XYLEM SH ===
    double xylem_sh_transfer = std::min({phloem_available_for_transfer, 0.3 * actual_xylem_sh_demand});
    sugar.phloem -= xylem_sh_transfer;
    sugar.xylem_sh += xylem_sh_transfer;
    phloem_available_for_transfer -= xylem_sh_transfer;
    concentration_gradient.phloem_to_xylem_sh = xylem_sh_transfer;

    // --- BALANCE CHECK ---
    double after_transfer = sugar.needles + sugar.phloem + sugar.xylem_sh + sugar.xylem_st + sugar.roots +
      starch.needles + starch.phloem + starch.xylem_sh + starch.xylem_st + starch.roots;

    double difference_2 = before_transfer - after_transfer;

    if (difference_2 > 1e-8) {
      std::cout << "Day " << day + days_gone + 1 << ": More carbs before internal transfer. Difference: " << difference_2 << "\n";
    } else if (difference_2 < -1e-8) {
      std::cout << "Day " << day + days_gone + 1 << ": More carbs after internal transfer: " << difference_2 << "\n";
    }

    check_tracker_for_nan(sugar, "Sugar, after transfer", day + days_gone + 1);
    check_tracker_for_nan(starch, "Starch, after transfer", day + days_gone + 1);

    /*
     * Starch
     */
    carbo_tracker to_starch{};

    // === NEEDLES ===
    {
      // TODO: leaf mass rather than needles
      double capacity = parameters.percentage_needle_storage * out.culm_growth.leaf_mass[day + days_gone];

      to_starch.needles = safe_to_starch_transfer(
       sugar.needles, winter_costs.needles, starch.needles,
       parameters.Ad0_needles, parameters.delta_needles, capacity
      );

      sugar.needles -= to_starch.needles;
      starch.needles += to_starch.needles;

      if (sugar.needles < 0.0) std::cout << "Day " << day + days_gone + 1 << " sugar.needles is negative after starch. Sugar " << sugar.needles << " to_starch.needles " << to_starch.needles << "\n";
      if (starch.needles < 0.0) std::cout << "Day " << day + days_gone + 1 << " starch.needles is negative after starch. Starch " << starch.needles << " to_starch.needles " << to_starch.needles << "\n";
    }

    // === PHLOEM ===
    {
      double capacity = parameters.percentage_phloem_storage * out.culm_growth.phloem[day + days_gone];

      to_starch.phloem = safe_to_starch_transfer(
        sugar.phloem, winter_costs.phloem, starch.phloem,
        parameters.Ad0_phloem, parameters.delta_phloem, capacity
      );

      sugar.phloem -= to_starch.phloem;
      starch.phloem += to_starch.phloem;

      if (sugar.phloem < 0.0) std::cout << "Day " << day + days_gone + 1 << " sugar.phloem is negative after starch. Sugar " << sugar.phloem << " to_starch.phloem " << to_starch.phloem << "\n";
      if (starch.phloem < 0.0) std::cout << "Day " << day + days_gone + 1 << " starch.phloem is negative after starch. Starch " << starch.phloem << " to_starch.phloem " << to_starch.phloem << "\n";
    }

    // === ROOTS ===
    {
      double capacity = parameters.percentage_roots_storage * out.culm_growth.roots[day + days_gone];

      to_starch.roots = safe_to_starch_transfer(
        sugar.roots, winter_costs.roots, starch.roots,
        parameters.Ad0_roots, parameters.delta_roots, capacity
      );

      sugar.roots -= to_starch.roots;
      starch.roots += to_starch.roots;

      if (sugar.roots < 0.0) std::cout << "Day " << day + days_gone + 1 << " sugar.roots is negative after starch. Sugar " << sugar.roots << " to_starch.roots " << to_starch.roots << "\n";
      if (starch.roots < 0.0) std::cout << "Day " << day + days_gone + 1 << " starch.roots is negative after starch. Starch " << starch.roots << " to_starch.roots " << to_starch.roots << "\n";
    }

    // === XYLEM SH ===
    {
      double capacity = parameters.percentage_xylem_sh_storage * out.culm_growth.xylem_sh[day + days_gone];

      to_starch.xylem_sh = safe_to_starch_transfer(
        sugar.xylem_sh, winter_costs.xylem_sh, starch.xylem_sh,
        parameters.Ad0_xylem_sh, parameters.delta_xylem_sh, capacity
      );

      sugar.xylem_sh -= to_starch.xylem_sh;
      starch.xylem_sh += to_starch.xylem_sh;

      if (sugar.xylem_sh < 0.0) std::cout << "Day " << day + days_gone + 1 << " sugar.xylem_sh is negative after starch. Sugar " << sugar.xylem_sh << " to_starch.xylem_sh " << to_starch.xylem_sh << "\n";
      if (starch.xylem_sh < 0.0) std::cout << "Day " << day + days_gone + 1 << " starch.xylem_sh is negative after starch. Starch " << starch.xylem_sh << " to_starch.xylem_sh " << to_starch.xylem_sh << "\n";
    }

    // === XYLEM ST ===
    {
      double capacity = parameters.percentage_xylem_st_storage * out.culm_growth.xylem_st[day + days_gone];

      to_starch.xylem_st = safe_to_starch_transfer(
        sugar.xylem_st, winter_costs.xylem_st, starch.xylem_st,
        parameters.Ad0_xylem_st, parameters.delta_xylem_st, capacity
      );

      sugar.xylem_st -= to_starch.xylem_st;
      starch.xylem_st += to_starch.xylem_st;

      if (sugar.xylem_st < 0.0) std::cout << "Day " << day + days_gone + 1 << " sugar.xylem_st is negative after starch. Sugar " << sugar.xylem_st << " to_starch.xylem_st " << to_starch.xylem_st << "\n";
      if (starch.xylem_st < 0.0) std::cout << "Day " << day + days_gone + 1 << " starch.xylem_st is negative after starch. Starch " << starch.xylem_st << " to_starch.xylem_st " << to_starch.xylem_st << "\n";
    }

    check_tracker_for_nan(sugar, "Sugar, after starch", day + days_gone + 1);
    check_tracker_for_nan(starch, "Starch, after starch", day + days_gone + 1);

    /*
     * === Excess sugar export beyond capacity ===
     */

    // --- STEP 1: Compute per-organ storage capacities ---
    double needle_capacity = parameters.percentage_needle_storage * out.culm_growth.leaf_mass[day + days_gone];
    double phloem_capacity = parameters.percentage_phloem_storage * out.culm_growth.phloem[day + days_gone];

    // --- STEP 2: Compute per-organ excess (above storage limits) ---
    double excess_needles = std::max(sugar.needles - needle_capacity, 0.0);
    double excess_phloem  = std::max(sugar.phloem  - phloem_capacity, 0.0);

    // --- STEP 3: Total excess available for export ---
    double total_excess_available = excess_needles + excess_phloem;

    // --- STEP 4: Apply export rate ---
    double export_rate = 0.3;
    double export_target = export_rate * total_excess_available;

    // --- STEP 5: Export from needles first ---
    double export_from_needles = std::min(sugar.needles, std::min(excess_needles, export_target));
    sugar.needles -= export_from_needles;
    export_target -= export_from_needles;

    // --- STEP 6: Export remaining from phloem (if needed) ---
    double export_from_phloem = std::min(sugar.phloem, std::min(excess_phloem, export_target));
    sugar.phloem -= export_from_phloem;
    export_target -= export_from_phloem;

    // --- STEP 7: Finalize export ---
    double total_exported = export_from_needles + export_from_phloem;
    sugar.surplus = total_exported;  // For tracking in output

    // Routed the same way as the myco_allocation flux above (2026-12-07):
    // to the mycorrhiza when a fungal partner is present, to the soil
    // otherwise. Additive since myco_allocation was already assigned to
    // sugar.mycorrhiza/sugar.soil earlier this day.
    if (mycorrhiza_on) {
      sugar.mycorrhiza += total_exported;
    } else {
      sugar.soil += total_exported;
    }

    check_tracker_for_nan(sugar, "Sugar, after export", day + days_gone + 1);
    check_tracker_for_nan(starch, "Starch, after export", day + days_gone + 1);

    /*
     * Uptake
     */
    if (nitrogen_change) {
      // UPTAKAE: TODO: root_biomass and mycorrhizal_biomass from last iteration

      double N = AvailableN;

      uptake = nitrogen_uptake(N,
                               myco_allocation,
                               sugar.surplus,
                               out.culm_growth.mycorrhiza[day + days_gone -1],
                               out.culm_growth.roots[day + days_gone -1],
                               tree_state.mycorrhiza_nitrogen_balance,
                               mycorrhiza_passive,
                               mycorrhiza_on,
                               parameters.mycorrhized_fraction,
                               parameters.no_trees,
                               parameters.mycorrhiza_N_half_saturation);

    }
  } else {
    // Model
    double ak = 1 / (1 - 1/exp(parameters.alfa * (parameters.sugar00 + parameters.starch00 - parameters.Wala)));
    double storage{}, storage_term_Rm{}, sugar_all{}, starch_all{}, to_sugar{}, to_starch{};
    double nitrogen_capacity_all{};
    double myco_allocation{};
    // sugar_model() is only ever reached with day==0 on a year AFTER the
    // first (CASSIA.cpp skips calling it on day==0 of start_year - that
    // day is pre-populated directly from parameters.sugar0/starch0 instead,
    // see CASSIA.cpp's year-loop setup). So this branch is purely the
    // ANNUAL reset, gated by storage_reset (2026-11-09; previously
    // unconditional - storage_reset was read from R but never actually
    // used anywhere in the C++, a dead no-op despite its roxygen doc
    // already describing this exact carry-over behavior for FALSE). When
    // storage_reset is FALSE, falling through to the day>0 formula below
    // is correct as-is: sugar.needles/starch.needles already hold the
    // previous year's last day's real value at this point, nothing else
    // in that formula assumes day>0 specifically.
    if (day == 0 && storage_reset) {
      sugar_all = parameters.sugar0;
      starch_all = parameters.starch0;
      to_sugar = 0;
      to_starch = 0;
      storage = storage_term.respiration = 1;
      storage_term.needles = storage_term.phloem = storage_term.roots =
        storage_term.xylem_sh = storage_term.xylem_st = 1;
      nitrogen_capacity_all = 1;
    } else {
      storage = std::max(0.0 , std::min(1.0 , ak * (1.0 - 1.0 / exp(parameters.alfa * (sugar.needles + starch.needles - parameters.Wala)))));
      // Without nitrogen model, capacity is always 1 (matches original R model)
      // theta_N_all is an average N:C rate across all organs (not a
      // per-organ one) - required_N is that rate times the total kg-C
      // growth being built today across every organ the debit formula
      // below charges against, so both sides of the ratio stay kg N.
      nitrogen_capacity_all = nitrogen_change
        ? nitrogen_storage(nitrogen_balance/5.0, parameters.theta_N_all * (tree_state.needles + tree_state.bud + tree_state.height + tree_state.diameter + tree_state.roots))
        : 1.0;
      if ((sugar.needles + starch.needles) < 0.1) {
        storage_term.respiration = 0.0;
      } else {
        storage_term.respiration = 1.0;
      }

      // Myco allocation: only when pool exceeds optimal + threshold (matches original R model)
      double optimal_level_myco = parameters.sugar00 + parameters.starch00 + parameters.mycorrhiza_threshold;
      if ((tree_state.sH > parameters.sHc) && (sugar.needles + starch.needles > optimal_level_myco)) {
        myco_allocation = PF * parameters.growth_myco;
      } else {
        myco_allocation = 0.0;
      }

      if (nitrogen_change) {
        // Uses uptake.total_uptake from the previous day (computed below,
        // after sugar_all is known) - same one-day lag the organ-level
        // pathway uses, since this day's uptake needs sugar_all's surplus,
        // which isn't known yet at this point in the day's processing.
        // Retranslocation (2026-11-05): tree_state.N_retranslocated_today
        // credits back the resorbed fraction of today's needle/root/
        // mycorrhiza litter N (actual_growth.cpp), always on - same
        // one-day lag as uptake.total_uptake above.
        // theta_N_* are kg N/kg C (2026-12-03, data-raw/building_data.R) -
        // same unit fix as the organ-level pathway above and
        // actual_growth.cpp's litter N.
        nitrogen_balance = nitrogen_balance + uptake.total_uptake + tree_state.N_retranslocated_today -
          parameters.theta_N_needles * std::min(storage, nitrogen_capacity_all) * tree_state.needles -
          parameters.theta_N_bud * std::min(storage, nitrogen_capacity_all) * tree_state.bud -
          parameters.theta_N_height * std::min(storage, nitrogen_capacity_all) * tree_state.height -
          parameters.theta_N_wall * std::min(storage, nitrogen_capacity_all) * tree_state.diameter -
          parameters.theta_N_roots * std::min(storage, nitrogen_capacity_all) * tree_state.roots;

        // Mycorrhiza's own nitrogen account (2026-12-03) - see the
        // organ-level branch's identical comment above.
        // Floored at 0 (2026-12-08, task #17 transfer fix follow-on): transfer
      // is now sized against the balance at the moment nitrogen_uptake() was
      // called (one day before this credit applies, same pre-existing lag
      // as uptake.total_uptake), but a real debit (actual_growth.cpp) can
      // land in between - occasionally overshooting this credit slightly
      // negative (confirmed: max -0.0062 kg N, tiny relative to the balance's
      // own scale). Same floor mycorrhiza_carbon_balance already uses.
      tree_state.mycorrhiza_nitrogen_balance = std::max(0.0,
        tree_state.mycorrhiza_nitrogen_balance + uptake.ectomycorrhizal_uptake - uptake.ectomycorrhizal_transfer);
      }

      sugar_all = sugar.needles + PF - tree_state.use + tree_state.release - std::min(storage_term.respiration, nitrogen_capacity_all) * tree_state.Rm_a -
        (1 + common.Rg_S) * std::min(storage, nitrogen_capacity_all) * tree_state.height -
        (1 + common.Rg_S) * std::min(storage, nitrogen_capacity_all) * tree_state.diameter -
        (1 + common.Rg_N) * std::min(storage, nitrogen_capacity_all) * tree_state.needles -
        (1 + common.Rg_R) * std::min(storage, nitrogen_capacity_all) * tree_state.roots -
        (1 + common.Rg_N) * std::min(storage, nitrogen_capacity_all) * tree_state.bud -
        myco_allocation;

      // Whole-tree analogue of the organ-level branch's "excess above
      // per-organ storage capacity" export: there's no per-organ storage
      // cap here, so use sugar above the sugar_level target instead -
      // computed before the to_sugar/to_starch redistribution below
      // consumes it, same quantity that decides to_starch just below.
      double surplus_sugar_all = std::max(sugar_all - parameters.sugar_level, 0.0);

      if (sugar_all < parameters.sugar_level) {
        to_sugar = std::min(starch.needles, (parameters.sugar_level - sugar_all) / parameters.tau_t);
        to_starch = 0;
      } else if (sugar_all > parameters.sugar_level) {
        to_sugar = 0;
        to_starch = (sugar_all - parameters.sugar_level) / parameters.tau_s;
      } else {
        to_sugar = 0;
        to_starch = 0;
      }
      starch_all = starch.needles + to_starch - to_sugar;
      sugar_all = sugar_all + to_sugar - to_starch;

      storage_term.needles = storage;
      storage_term.phloem = storage;
      storage_term.roots = storage;
      storage_term.xylem_sh = storage;
      storage_term.xylem_st = storage;

      if (nitrogen_change) {
        // Credits uptake back for the *next* day's balance update above
        // (same one-day lag the organ-level branch uses). Mirrors that
        // branch's own nitrogen_uptake() call exactly - same placeholder
        // soil-N value - using surplus_sugar_all (computed above) in place
        // of the organ-level branch's per-organ export, since this pathway
        // has nothing equivalent to export from.
        double N = AvailableN;

        uptake = nitrogen_uptake(N,
                                 myco_allocation,
                                 surplus_sugar_all,
                                 out.culm_growth.mycorrhiza[day + days_gone - 1],
                                 out.culm_growth.roots[day + days_gone - 1],
                                 tree_state.mycorrhiza_nitrogen_balance,
                                 mycorrhiza_passive,
                                 mycorrhiza_on,
                                 parameters.mycorrhized_fraction,
                                 parameters.no_trees,
                                 parameters.mycorrhiza_N_half_saturation);
      }
    }

    // Write nitrogen capacity back to the struct so actual_growth() can use it.
    // (The organ-level sugar model path does this already; the non-organ-level-sugar path uses a
    // local scalar that was never propagated to the struct.)
    nitrogen_capacity.needles = nitrogen_capacity_all;
    nitrogen_capacity.bud     = nitrogen_capacity_all;
    nitrogen_capacity.wall    = nitrogen_capacity_all;
    nitrogen_capacity.height  = nitrogen_capacity_all;
    nitrogen_capacity.roots   = nitrogen_capacity_all;
    // Own standing account (2026-12-03), not nitrogen_capacity_all - see
    // the organ-level branch's identical comment above (2026-12-08 fix:
    // required N is theta_N_myco x today's potential growth,
    // tree_state.ecto, not the standing carbon reserve).
    nitrogen_capacity.ecto    = nitrogen_change
      ? nitrogen_storage(tree_state.mycorrhiza_nitrogen_balance, parameters.theta_N_myco * tree_state.ecto)
      : 1.0;

    if ((sugar.needles <= 0) && (starch.needles <= 0)) {
      std::cout << "Day: " << day << " No Storage! Plant died" << "\n";
      tree_alive = false;
    }

    // I don't want to change the structure too much from the original sugar model
    // so the average sugar is reported as sugar needles
    sugar.needles = sugar_all;
    sugar.phloem = 0.0;
    sugar.roots = 0.0;
    sugar.xylem_sh = 0.0;
    sugar.xylem_st = 0.0;
    // Carries today's realized sugar investment through to actual_growth.cpp
    // (passed on as its own myco_allocation_today argument there).
    // mycorrhiza_on (2026-12-07): see the organ-level branch's identical
    // comment above - no fungal partner means this is exuded to soil instead.
    if (mycorrhiza_on) {
      sugar.mycorrhiza = myco_allocation;
      sugar.soil = 0.0;
    } else {
      sugar.mycorrhiza = 0.0;
      sugar.soil = myco_allocation;
    }

    starch.needles = starch_all;
    starch.phloem = 0.0;
    starch.roots = 0.0;
    starch.xylem_sh = 0.0;
    starch.xylem_st = 0.0;

    nitrogen_capacity.needles = nitrogen_capacity_all;
    nitrogen_capacity.bud = nitrogen_capacity_all;
    nitrogen_capacity.roots = nitrogen_capacity_all;
    nitrogen_capacity.wall = nitrogen_capacity_all;
    nitrogen_capacity.height = nitrogen_capacity_all;

    respiration_growth = (common.Rg_S) * std::min(storage, nitrogen_capacity_all) * tree_state.height +
      (common.Rg_S) * std::min(storage, nitrogen_capacity_all) * tree_state.diameter +
      (common.Rg_N) * std::min(storage, nitrogen_capacity_all) * tree_state.needles +
      (common.Rg_R) * std::min(storage, nitrogen_capacity_all) * tree_state.roots +
      (common.Rg_N) * std::min(storage, nitrogen_capacity_all) * tree_state.bud;
    respiration_maintainence = storage_term.respiration * tree_state.Rm_a;
  }

  /*
   * OUTPUT!
   */

  log_sugar(day,
            days_gone,
            sugar,
            starch,
            storage_term,
            nitrogen_capacity,
            respiration_growth,
            respiration_maintainence,
            nitrogen_balance,
            tree_state.mycorrhiza_carbon_balance,
            tree_state.mycorrhiza_nitrogen_balance,
            uptake,
            tree_alive,
            out);
}
