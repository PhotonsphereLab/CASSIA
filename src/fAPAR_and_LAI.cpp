#include "CASSIA.h"

// The function definition
void compute_fAPAR_used(int day,
                        int days_gone,
                        double LAI,
                        double max_needles,
                        bool& fS_reached_one,
                        bool& fN_reached_one,
                        repola_out repola,
                        const Settings& boolsettings,
                        const CASSIA_parameters& parameters,
                        const growth_state& tree_state,
                        const photosynthesis_out& photosynthesis,
                        const weather_all& climate,
                        output_vector& all_out
) {

  /*
   * Indexes
   */

  int index_ref = days_gone + day - 1;
  if (index_ref < 0) {
    index_ref = 0;
  }

  /*
   * Parameters
   */

  double fAPAR_used = 0.0;
  double LAI_within_year = 0.0;
  double LMA = 0.06; // 0.086; // kg / m-2
  double leaf_to_sapwood = 1.0 / 1400.0; // m2 m-2
  double needle_mass = repola.needle_mass; // TODO units?
  double needle_mass_sapwood = repola.needle_mass;

  // Logging
  all_out.LAI[days_gone + day] = LAI_within_year;
  all_out.fAPAR[days_gone + day] = fAPAR_used;

  // Tian 2021 method
  double culm_needle = 0.0;
  if (day > 0) {
    culm_needle = all_out.culm_growth.needles[index_ref];
  }
  double f_modifer = culm_needle/max_needles;
  if (f_modifer > 0.99) fN_reached_one = true;
  if (fN_reached_one) f_modifer = 1.0;

  double senescence = 1.0;
  // Day 50 added below as the first few days can give 1 which ruins the logic!
  if (photosynthesis.fS >= 1.0 && day > 50) fS_reached_one = true;
  if (fS_reached_one) senescence = photosynthesis.fS;

  // Calculated first as needle_mass changed otherwise
  needle_mass_sapwood = needle_mass * (parameters.n_age - 1.0) / parameters.n_age + (1.0 / parameters.n_age) * needle_mass * f_modifer;
  needle_mass         = needle_mass * (parameters.n_age - 1.0) / parameters.n_age + (1.0 / parameters.n_age) * needle_mass * f_modifer * senescence;

  // leaf_area_from_leaf_mass (2026-12-06, task #10): leaf_area normally
  // tracks needle_mass_sapwood - Repola's allometric target, recomputed
  // fresh each day, independent of leaf_mass_correction's own real,
  // accumulating leaf_mass pool. When that pool is stable (paired with
  // leaf_mass_correction = TRUE), use it instead - YESTERDAY's value
  // (index_ref), since actual_growth.cpp sets today's only after this
  // function returns. leaf_mass is kg C, so divide by carbon_share first
  // to get dry mass. Computed here (before the fAPAR branch below) so
  // both leaf_area and fAPAR can use the same day's value.
  //
  // Uses parameters.SLA (specific leaf area, ICOS 2018 - "half of total
  // needle area / needle mass", data-raw/building_data.R), NOT the local
  // LMA constant below - SLA is a real, sourced parameter already in
  // CASSIA_parameters but otherwise unused anywhere in src/*.cpp (task
  // #10's own earlier finding). Scoped to this path only: the default
  // (needle_mass_sapwood) pathway below keeps its existing LMA = 0.06 -
  // changing that would also move the long-validated default
  // sapwood/xylem_sh/xylem_st/phloem outputs, a separate question from
  // this toggle. SLA = 13 (Hyde) vs. LMA = 0.06's implied SLA of 16.7 -
  // using the real value brought day-1 LAI from ~5.0 down to ~3.9 on a
  // real test run, confirmed too large on the unsourced constant.
  double leaf_mass_dry = all_out.culm_growth.leaf_mass[index_ref] / parameters.carbon_share;
  double leaf_area_today = boolsettings.leaf_area_from_leaf_mass
    ? leaf_mass_dry * parameters.SLA
    : needle_mass_sapwood / LMA;

  if (!boolsettings.photosynthesis_as_input && boolsettings.leaf_area_from_leaf_mass) {
    // fAPAR from the tree's own grown leaf area, not Tian's artificial
    // within-year pattern (2026-12-06): Tian's f_modifer/senescence
    // smoothing exists only to give a fixed LAI constant a seasonal
    // shape - leaf_mass_correction's real leaf_mass already carries its
    // own genuine seasonal growth/senescence signal (growth.cpp/
    // actual_growth.cpp), so re-applying Tian's smoothing on top would
    // double-count it. leaf_area_today is per-stem (m2/tree); convert to
    // a true LAI (m2 leaf/m2 ground) via no_trees before the same
    // Beer-Lambert relation Tian's branch uses (extinction coefficient
    // 0.52). Takes priority over fAPAR_Tian whenever both are set.
    //
    // No doubling (reverted 2026-12-07): Peltoniemi et al. (2015)'s
    // "total (all-sided) LAI ~8" for Hyytiälä is for the WHOLE STAND
    // ("including both the main canopy and understory" - their own
    // words), not pine alone, so it isn't the right comparison target
    // for this single-pine-tree model. The project's own calibration
    // data (smearII_data, load_data()) has real pine-only measurements
    // in both conventions - LAI_pine_allsided (2001-2015: 3.63-4.70) and
    // LAI_pine_ICOS (2008-2018: 4.23-5.18, almost certainly computed
    // with this same SLA parameter and source). leaf_area_today's
    // un-doubled, half-total value already lands in that real range
    // (~3.9 on day 1) - doubling against the wrong, stand-wide reference
    // made the comparison worse, not better.
    LAI_within_year = leaf_area_today * parameters.no_trees / 10000.0;
    fAPAR_used = 1.0 - std::exp(-0.52 * LAI_within_year);

    if (std::isnan(fAPAR_used)) {
      std::cout << "Day " << day << " fAPAR_used was NaN so replaced. TODO: fix\n";
      fAPAR_used = 0.7;
    }

  } else if (!boolsettings.photosynthesis_as_input && boolsettings.fAPAR_Tian) {
    LAI_within_year = LAI * (parameters.n_age - 1.0) / parameters.n_age + (1.0 / parameters.n_age) * f_modifer * LAI - (1.0 / parameters.n_age) * senescence * LAI;

    fAPAR_used = 1.0 - std::exp(-0.52 * LAI_within_year);

    if (std::isnan(LAI_within_year)) {
      std::cout << "Day " << day << " LAI_within_year was NaN so replaced. TODO: fix\n";
      fAPAR_used = 0.7;
    }

    if (std::isnan(fAPAR_used)) {
      std::cout << "Day " << day << " fAPAR_used was NaN so replaced. TODO: fix\n";
      fAPAR_used = 0.7;
    }

  } else if (!boolsettings.photosynthesis_as_input && !boolsettings.fAPAR_Tian && boolsettings.preles) {
    fAPAR_used = climate.fAPAR[day + days_gone];
  } else {
    fAPAR_used = 0.0;
  }

  /*
   * Logging
   */

  // Leaf

  all_out.LAI[days_gone + day] = LAI_within_year;
  all_out.fAPAR[days_gone + day] = fAPAR_used;

  // leaf_mass/needle_litter: when leaf_mass_correction = TRUE,
  // actual_growth.cpp owns this pool instead (a genuinely accumulating
  // one, referenced against Repola directly - see growth.cpp) - this
  // memoryless, annually-reset formula stays as the default (FALSE)
  // pathway only, unchanged. leaf_area (sapwood/fAPAR driver, below)
  // keeps using needle_mass_sapwood unless leaf_area_from_leaf_mass is
  // also TRUE, in which case it (and fAPAR) switch to this real pool -
  // see that toggle's own comment above.
  if (!boolsettings.leaf_mass_correction) {
    all_out.culm_growth.leaf_mass[day + days_gone] = needle_mass;

    // Needle litter: read directly off leaf_mass's already-existing
    // senescence decline (the "(1/n_age)*senescence" term above already
    // makes needle_mass fall once fS starts dropping in autumn) rather than
    // introducing a separate rate constant, unlike root/mycorrhiza turnover
    // (actual_growth.cpp) which had no comparable existing signal to read
    // from. NOTE: leaf_area (unlike leaf_mass) has no senescence term at
    // all - it is driven by f_modifer only - so it is not a usable litter
    // signal on its own.
    double needle_litter_today = std::max(0.0, all_out.culm_growth.leaf_mass[index_ref] - all_out.culm_growth.leaf_mass[day + days_gone]);
    all_out.culm_growth.needle_litter[day + days_gone] = all_out.culm_growth.needle_litter[index_ref] + needle_litter_today;
    all_out.needle_litter[day + days_gone] = needle_litter_today;
  }

  // leaf_area_today computed above, alongside the fAPAR branch that also
  // needs it.
  all_out.culm_growth.leaf_area[day + days_gone] = leaf_area_today;

  double sapwood_area = leaf_to_sapwood * all_out.culm_growth.leaf_area[day + days_gone];

  // Wood growth

  // (Scheistl Aalto, 2019): Mean wood density 200 kg C m−3
  all_out.culm_growth.sapwood[day + days_gone] = std::max(sapwood_area * all_out.culm_growth.height[index_ref] * 200.0, all_out.culm_growth.sapwood[index_ref]);

  // (Scheistl Aalto, 2019): "Sapwood was further divided to
  // 1) smaller branches and 2) bigger branches and trunk with ratio 1/9"
  all_out.culm_growth.xylem_sh[day + days_gone] = (1.0 / 9.0) * all_out.culm_growth.sapwood[day + days_gone];

  all_out.culm_growth.xylem_st[day + days_gone] = (8.0 / 9.0) * all_out.culm_growth.sapwood[day + days_gone];

  all_out.culm_growth.phloem[day + days_gone] = 0.1 * all_out.culm_growth.sapwood[day + days_gone];
}
