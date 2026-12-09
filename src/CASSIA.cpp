#include "CASSIA.h"

int leap_year(int year) {
  if ((year % 4 == 0 && year % 100 != 0) || year % 400 == 0) {
    return 366;
  } else {
    return 365;
  }
};

#include <iostream>

bool is_leap_year(int year) {
  return (year % 4 == 0 && (year % 100 != 0 || year % 400 == 0));
}

int days_in_month(int year, int month) {
  switch(month) {
  case 1: case 3: case 5: case 7: case 8: case 10: case 12:
    return 31;
  case 4: case 6: case 9: case 11:
    return 30;
  case 2:
    return is_leap_year(year) ? 29 : 28;
  default:
    return 0; // invalid month
  }
}

int days_from_start_of_year(int year, int month, int day) {
  int days = 0;
  for (int m = 1; m < month; ++m) {
    days += days_in_month(year, m);
  }
  days += day;
  return days;
}

int days_in_year(int year) {
  return is_leap_year(year) ? 366 : 365;
}

// Inclusive days between two dates: start and end (year, month, day)
int days_inclusive(int start_year, int start_month, int start_day,
                   int end_year, int end_month, int end_day) {
  if (start_year == end_year) {
    return days_from_start_of_year(end_year, end_month, end_day) - days_from_start_of_year(start_year, start_month, start_day) + 1;
  }

  int days = days_in_year(start_year) - days_from_start_of_year(start_year, start_month, start_day) + 1;
  for (int year = start_year + 1; year < end_year; ++year) {
    days += days_in_year(year);
  }
  days += days_from_start_of_year(end_year, end_month, end_day);
  return days;
}


/*
 * Step-wise run (step API, 2026-11)
 *
 * Everything CASSIA_yearly kept in local variables between days lives in one CassiaRun, so the
 * run can be advanced a day at a time: cassia_init (set-up), cassia_step (one day: the start-of-
 * year block on the first day of a year, the day-loop body, the end-of-year block after the last
 * day), cassia_outputs (data frames). The statements are those of the former CASSIA_yearly, in
 * the same order; CASSIA_yearly is now init + step until the end + outputs. PRELES's state, held
 * before in static variables of preles_cpp, is part of the run (no state shared between runs).
 */

struct CassiaRun {
  int start_year{};
  int end_year{};
  std::vector<double> GPP_ref{};
  int no_trees{};
  double needle_mass_in{};
  double Throughfall{};
  bool surplus_c{};
  bool nitrogen_change{};
  bool nitrogen_contrast{};
  double nitrogen_balance{};
  p1 parSite{};
  p2 parGPP{};
  p3 parET{};
  p4 parSnowRain{};
  p5 parWater{};
  p7 parN{};
  CASSIA_common common{};
  CASSIA_parameters parameters{};
  CASSIA_ratios ratios{};
  Settings boolsettings{};
  phydro_canopy_parameters parPhydro{};
  weather_all climate{};
  int simulation_time{};
  output_vector all_out{};
  double last_year_HH{};
  double last_year_ring_width{};
  double ring_width_total{};
  double last_year_maxN{};
  double GPP_mean{};
  double HH{};
  double GPP_sum_yesterday{};
  double GPP_sum{};
  double needles_last{};
  double winter_state{};
  std::vector<double> GPP_previous_sum{};
  std::vector<double> potenital_growth_use{};
  std::vector<double> release{};
  photosynthesis_out photosynthesis{};
  growth_state tree_state{};
  carbo_tracker sugar{};
  carbo_tracker starch{};
  carbo_tracker storage_term{};
  growth_out nitrogen_capacity{};
  uptake_structre uptake{};
  bool tree_alive{};
  double CH{};
  double M_suc{};
  double max_needles{};
  repola_out repola_values{};
  int days_gone{};
  double LAI{};
  bool fS_reached_one{};
  bool fN_reached_one{};
  double B0{};
  double D00{};
  double h00{};
  int days_per_year{};
  preles_state preles{};
  int year{};          // year of the next day to simulate
  int day{};           // 0-based day of that year
};

static void cassia_init(CassiaRun& run,
  int start_year,
                         int end_year,

                         Rcpp::DataFrame weather,
                         std::vector<double> GPP_ref,

                         std::vector<double> pPREL,
                         Rcpp::DataFrame pCASSIA_parameters,
                         Rcpp::DataFrame pCASSIA_common,
                         Rcpp::DataFrame pCASSIA_ratios,
                         Rcpp::DataFrame pCASSIA_sperling,

                         std::vector<double> pPhydro,

                         double needle_mass_in, // The value of this should be 0 if you want the needle value to be calculated
                         double Throughfall,

                         bool surplus_c,
                         bool nitrogen_change,
                         bool nitrogen_contrast,

                         Rcpp::List settings) {
  /*
   * Read into structures
   */

  p1 parSite = make_p1(pPREL);
  p2 parGPP = make_p2(pPREL);
  p3 parET = make_p3(pPREL);
  p4 parSnowRain = make_p4(pPREL);
  p5 parWater = make_p5(pPREL);
  p7 parN = make_p7(pPREL);

  CASSIA_common common = make_common(pCASSIA_common);
  CASSIA_parameters parameters = make_CASSIA_parameters(pCASSIA_parameters, pCASSIA_sperling);
  CASSIA_ratios ratios = make_ratios(pCASSIA_ratios);

  Settings boolsettings = parseSettings(settings);
  phydro_canopy_parameters parPhydro = parPhydro_initalise(pPhydro);

  /*
   * Weather input made into vectors
   */

  weather_all climate = readWeatherVariables(weather, boolsettings.photosynthesis_as_input, boolsettings.preles, boolsettings.phydro);

  /*
   * Output structure set up
   */
  int simulation_time = days_inclusive(start_year, 1, 1, end_year, 12, 31);
  output_vector all_out{};
  initialize_output_vector(all_out, simulation_time);

  // TODO: add / change the original initialization!
  // Set up the initial conditions
  // days_per_year not defined as is later

  // Old
  double last_year_HH{275.4137};
  // growth_proxy_height = FALSE's lagged vigor proxy (see growth.cpp's
  // state.needles) - mirrors last_year_HH's own tracking exactly, just
  // for tree_state.tot_mm (ring_width.cpp's cumulative-within-year ring
  // width) instead of tree_state.HH. Bootstrap year-1 value is
  // parameters.d_increment itself (ratio = 1), since unlike last_year_HH
  // there is no real first-year observation to seed it with.
  double last_year_ring_width{parameters.d_increment};
  double ring_width_total = 0.0;
  double last_year_maxN = 0.0;
  double GPP_mean = 0.0;
  double HH = 0.0;
  double GPP_sum_yesterday = 0.0;
  double GPP_sum = 0.0;
  double needles_last = 0.0;
  double winter_state = 1.0;
  std::vector<double> GPP_previous_sum(end_year - start_year + 2, parameters.GPP_initial);
  std::vector<double> potenital_growth_use(simulation_time, 0.0);
  std::vector<double> release(simulation_time, 0.0);

  /*
   * Structures set up
   */

  photosynthesis_out photosynthesis{};
  growth_state tree_state{};
  carbo_tracker sugar{};
  carbo_tracker starch{};
  carbo_tracker storage_term{};
  growth_out nitrogen_capacity{};
  uptake_structre uptake{};
  bool tree_alive = true;

  // Forward init values (previous day values) as first values of result vectors
  double CH = parameters.density_tree * parameters.carbon_share;
  double M_suc = 12 * common.M_C + 22 * common.M_H + 11 * common.M_O;
  double max_needles = 0.22;

  all_out.culm_growth.height[0] = parameters.h0;
  all_out.culm_growth.diameter[0] = parameters.D0;
  all_out.culm_growth.diameter_potential[0] = parameters.D0;
  all_out.culm_growth.roots[0] = 2.8; // Pauliina, 2019
  // Seeded at the same value as roots[0] (ECM:root ratio = 1.0 on day 1),
  // rather than a bare 2.0 - Wallander et al. (2001) observed a standing
  // ECM:fine-root biomass ratio of 1-2 in the field, so 1.0 sits inside
  // that range instead of an unsourced guess. Still a fixed initial
  // condition, not a spin-up - orchimic/TASKS.md task #11.
  all_out.culm_growth.mycorrhiza[0] = all_out.culm_growth.roots[0];

  repola_out repola_values{};
  if (needle_mass_in == 0) { // The value of this should be 0 if you want the needle value to be calculated
    repola_values = repola(all_out.culm_growth.diameter[0], all_out.culm_growth.height[0], parameters);
  } else {
    // needle_mass_in is documented (CASSIA_cpp.R roxygen) as kg C, so it
    // sets m_N_tot directly - needle_mass (dry mass) is derived from it
    // the same way repola() itself derives it (divide by carbon_share,
    // the inverse of repola.cpp's own needle_mass*carbon_share), keeping
    // both fields consistent regardless of which branch ran. needle_mass
    // is still read elsewhere as dry mass (fAPAR_and_LAI.cpp's LAI calc).
    repola_values.m_N_tot = needle_mass_in;
    repola_values.needle_mass = needle_mass_in / parameters.carbon_share;
  }

  // common.m_N was previously a single fixed value read once from the
  // parameter table (structures_read.cpp) and never updated - meaning
  // growth.cpp's state.needles = common.m_N * state.GN * vigor_ratio never
  // reflected the tree's growing crown size. m_N is really (needle count)
  // x (mass per needle): m_N_tot (Repola, scales with D/H i.e. crown size)
  // divided by n_length (one needle's fixed length) leaves the needle-count
  // factor, with per-needle density left implicitly constant - confirmed
  // (2026-11-27) this is the same formula repola.cpp's own (unused) m_N
  // field already computes, just never wired through until now.
  common.m_N = repola_values.m_N_tot / (parameters.n_age * parameters.n_length);

  // Seed leaf_mass_correction's accumulating pool (actual_growth.cpp) at
  // the tree's initial Repola prediction, scaled by (n_age-1)/n_age - NOT
  // the full N_repo. Day 0 represents the state BEFORE this year's growth
  // has happened, same as any other day == 0: the fAPAR_and_LAI.cpp
  // formula itself reduces to exactly N_repo*(n_age-1)/n_age when
  // f_needle = 0 (no growth yet) - just the carryover of older retained
  // cohorts, before the newest one has grown in. Seeding at the full
  // N_repo overstated the tree's starting foliage. Mirrors height/
  // diameter's own explicit day-0 seeding (h0/D0 above) rather than
  // starting from an unseeded 0.0. Harmless when leaf_mass_correction =
  // FALSE: the old fAPAR_and_LAI.cpp pathway never reads index 0 (it is
  // memoryless).
  // m_N_tot (carbon), not needle_mass (dry mass, repola.cpp) - leaf_mass
  // is a carbon pool (confirmed via theta_N_needles/carbon_share's own
  // unit logic, actual_growth.cpp), so its seed needs to match (2026-11-10
  // fix - needle_mass is ~2x too large here, the Repola/N_repo unit bug).
  all_out.culm_growth.leaf_mass[0] = repola_values.m_N_tot * (parameters.n_age - 1.0) / parameters.n_age;

  // sum_degree_fL_last_year/xi_litter no longer need a bootstrap default
  // here (previously a bare empirical constant, 3.0 - mean of 24 real
  // simulated years) - the per-year pre-pass below (now run for every
  // year, including this one) computes both directly from that year's
  // own weather before its day loop starts.

  // Organ-level sugar model uses per-organ initial values.
  // Non-organ-level-sugar model uses a single needle pool seeded from the aggregate sugar0/starch0.
  if (boolsettings.organ_level_sugar) {
    all_out.starch_vector.needles[0] = starch.needles = parameters.starch_needles00 = parameters.starch_needles0;
    all_out.sugar_vector.needles[0]  = sugar.needles  = parameters.sugar_needles00  = parameters.sugar_needles0;
    all_out.starch_vector.phloem[0]  = starch.phloem  = parameters.starch_phloem00  = parameters.starch_phloem0;
    all_out.sugar_vector.phloem[0]   = sugar.phloem   = parameters.sugar_phloem00   = parameters.sugar_phloem0;
    all_out.starch_vector.roots[0]   = starch.roots   = parameters.starch_roots00   = parameters.starch_roots0;
    all_out.sugar_vector.roots[0]    = sugar.roots    = parameters.sugar_roots00    = parameters.sugar_roots0;
    all_out.starch_vector.xylem_sh[0] = starch.xylem_sh = parameters.starch_xylem_sh00 = parameters.starch_xylem_sh0;
    all_out.sugar_vector.xylem_sh[0]  = sugar.xylem_sh  = parameters.sugar_xylem_sh00  = parameters.sugar_xylem_sh0;
    all_out.starch_vector.xylem_st[0] = starch.xylem_st = parameters.starch_xylem_st00 = parameters.starch_xylem_st0;
    all_out.sugar_vector.xylem_st[0]  = sugar.xylem_st  = parameters.sugar_xylem_st00  = parameters.sugar_xylem_st0;
  } else {
    // Single-pool model: total sugar and starch live in the needles slot
    all_out.sugar_vector.needles[0]  = sugar.needles  = parameters.sugar00  = parameters.sugar0;
    all_out.starch_vector.needles[0] = starch.needles = parameters.starch00 = parameters.starch0;
    // Pre-populate scalar totals for day 0 (sugar_model is skipped that day)
    all_out.sugar[0]  = sugar.needles;
    all_out.starch[0] = starch.needles;
  }

  // Nitrogen capacity and storage term start at 1 (non-limiting) before the
  // sugar model has run for the first time.
  nitrogen_capacity.needles = nitrogen_capacity.bud = nitrogen_capacity.wall =
    nitrogen_capacity.height = nitrogen_capacity.roots = 1.0;
  storage_term.needles = storage_term.phloem = storage_term.roots =
    storage_term.xylem_sh = storage_term.xylem_st = 1.0;

  // log_sugar() (and therefore storage_term_vector) is never reached on day 0
  // of the first year, since sugar_model() is skipped that day (see below) -
  // pre-populate it here so the "storage" output starts at 1, not 0.
  all_out.storage_term_vector.needles[0] = all_out.storage_term_vector.phloem[0] =
    all_out.storage_term_vector.roots[0] = all_out.storage_term_vector.xylem_sh[0] =
    all_out.storage_term_vector.xylem_st[0] = 1.0;

  all_out.nitrogen_capacity_vector.needles[0] = 1;
  all_out.nitrogen_capacity_vector.diameter[0] = 1;
  all_out.nitrogen_capacity_vector.height[0] = 1;
  all_out.nitrogen_capacity_vector.bud[0] = 1;
  all_out.nitrogen_capacity_vector.roots[0] = 1;

  /*
   * YEAR LOOP
   */
  int days_gone = 0;
  double LAI = 5; // TODO: check value

  /*
   * Keep everything in the run
   */
  run.start_year = start_year;
  run.end_year = end_year;
  run.GPP_ref = GPP_ref;
  run.no_trees = (int) std::round(parameters.no_trees);
  run.needle_mass_in = needle_mass_in;
  run.Throughfall = Throughfall;
  run.surplus_c = surplus_c;
  run.nitrogen_change = nitrogen_change;
  run.nitrogen_contrast = nitrogen_contrast;
  // nitrogen_change = FALSE: seed at the original flat nitrogen_balance0
  // (still 25 in the parameter table) - deliberately far above anything
  // nitrogen_storage() could ever compare it against, so it can never
  // throttle growth or read as a misleadingly small number in output when
  // the N system isn't even engaged.
  //
  // nitrogen_change = TRUE (2026-12-08, orchimic task #1 follow-on):
  // the first attempt here (1.1 * theta_N_all * (sugar0+starch0), tied to
  // the tree's own tiny day-0 carbon reserve) was directionally right -
  // it made the capacity gate genuinely bind for the first time - but
  // starved the tree outright at some AvailableN values, since that
  // reserve doesn't scale with what growth can actually draw on once
  // unthrottled. Reseeded instead from Korhonen et al. (2013)'s own
  // measured annual N retranslocation flux at this exact site (Sect.
  // 3.6.2-3.6.3, ~24 kg N/ha/yr resorbed from senescing needles/leaves
  // before litterfall and carried into storage) - the real biological
  // analogue of "the N buffer carried over winter and spent on next
  // year's growth", not the mostly-immobile standing biomass N pool
  // (wood/bark N has multi-decade to centuries residence times per the
  // same paper). Same table retrans_needles = 0.73 already comes from.
  // Converted to per-tree via no_trees, same conversion task #1's own fix
  // uses for nitrogen_uptake().
  double annual_N_retranslocation_per_ha = 24.0; // kg N/ha/yr, Korhonen et al. (2013)
  run.nitrogen_balance = nitrogen_change
    ? annual_N_retranslocation_per_ha / parameters.no_trees
    : parameters.nitrogen_balance0;
  run.parSite = std::move(parSite);
  run.parGPP = std::move(parGPP);
  run.parET = std::move(parET);
  run.parSnowRain = std::move(parSnowRain);
  run.parWater = std::move(parWater);
  run.parN = std::move(parN);
  run.common = std::move(common);
  run.parameters = std::move(parameters);
  run.ratios = std::move(ratios);
  run.boolsettings = std::move(boolsettings);
  run.parPhydro = std::move(parPhydro);
  run.climate = std::move(climate);
  run.simulation_time = std::move(simulation_time);
  run.all_out = std::move(all_out);
  run.last_year_HH = std::move(last_year_HH);
  run.last_year_ring_width = std::move(last_year_ring_width);
  run.ring_width_total = std::move(ring_width_total);
  run.last_year_maxN = std::move(last_year_maxN);
  run.GPP_mean = std::move(GPP_mean);
  run.HH = std::move(HH);
  run.GPP_sum_yesterday = std::move(GPP_sum_yesterday);
  run.GPP_sum = std::move(GPP_sum);
  run.needles_last = std::move(needles_last);
  run.winter_state = std::move(winter_state);
  run.GPP_previous_sum = std::move(GPP_previous_sum);
  run.potenital_growth_use = std::move(potenital_growth_use);
  run.release = std::move(release);
  run.photosynthesis = std::move(photosynthesis);
  run.tree_state = std::move(tree_state);
  run.sugar = std::move(sugar);
  run.starch = std::move(starch);
  run.storage_term = std::move(storage_term);
  run.nitrogen_capacity = std::move(nitrogen_capacity);
  run.uptake = std::move(uptake);
  run.tree_alive = std::move(tree_alive);
  run.CH = std::move(CH);
  run.M_suc = std::move(M_suc);
  run.max_needles = std::move(max_needles);
  run.repola_values = std::move(repola_values);
  run.days_gone = std::move(days_gone);
  run.LAI = std::move(LAI);
  run.year = start_year;
  run.day = 0;
}

static bool cassia_done(const CassiaRun& run) {
  return run.year > run.end_year;
}

static void cassia_step(CassiaRun& run) {
  int& start_year = run.start_year;
  int& end_year = run.end_year;
  std::vector<double>& GPP_ref = run.GPP_ref;
  int& no_trees = run.no_trees;
  double& needle_mass_in = run.needle_mass_in;
  double& Throughfall = run.Throughfall;
  bool& surplus_c = run.surplus_c;
  bool& nitrogen_change = run.nitrogen_change;
  bool& nitrogen_contrast = run.nitrogen_contrast;
  double& nitrogen_balance = run.nitrogen_balance;
  p1& parSite = run.parSite;
  p2& parGPP = run.parGPP;
  p3& parET = run.parET;
  p4& parSnowRain = run.parSnowRain;
  p5& parWater = run.parWater;
  p7& parN = run.parN;
  CASSIA_common& common = run.common;
  CASSIA_parameters& parameters = run.parameters;
  CASSIA_ratios& ratios = run.ratios;
  Settings& boolsettings = run.boolsettings;
  phydro_canopy_parameters& parPhydro = run.parPhydro;
  weather_all& climate = run.climate;
  int& simulation_time = run.simulation_time;
  output_vector& all_out = run.all_out;
  double& last_year_HH = run.last_year_HH;
  double& last_year_ring_width = run.last_year_ring_width;
  double& ring_width_total = run.ring_width_total;
  double& last_year_maxN = run.last_year_maxN;
  double& GPP_mean = run.GPP_mean;
  double& HH = run.HH;
  double& GPP_sum_yesterday = run.GPP_sum_yesterday;
  double& GPP_sum = run.GPP_sum;
  double& needles_last = run.needles_last;
  double& winter_state = run.winter_state;
  std::vector<double>& GPP_previous_sum = run.GPP_previous_sum;
  std::vector<double>& potenital_growth_use = run.potenital_growth_use;
  std::vector<double>& release = run.release;
  photosynthesis_out& photosynthesis = run.photosynthesis;
  growth_state& tree_state = run.tree_state;
  carbo_tracker& sugar = run.sugar;
  carbo_tracker& starch = run.starch;
  carbo_tracker& storage_term = run.storage_term;
  growth_out& nitrogen_capacity = run.nitrogen_capacity;
  uptake_structre& uptake = run.uptake;
  bool& tree_alive = run.tree_alive;
  double& CH = run.CH;
  double& M_suc = run.M_suc;
  double& max_needles = run.max_needles;
  repola_out& repola_values = run.repola_values;
  int& days_gone = run.days_gone;
  double& LAI = run.LAI;
  bool& fS_reached_one = run.fS_reached_one;
  bool& fN_reached_one = run.fN_reached_one;
  double& B0 = run.B0;
  double& D00 = run.D00;
  double& h00 = run.h00;
  int& days_per_year = run.days_per_year;
  preles_state& preles = run.preles;
  const int year = run.year;
  const int day = run.day;

  if (day == 0) {
    /*
     * Daily output
     */

    // photosynthesis.fS itself is no longer reset here (2026-11-10) - it's
    // now computed fresh every day inside the day loop below, before the
    // photosynthesis dispatch, regardless of which model is active (see
    // fS_decoupled_from_preles_implementation_plan.md). The persistent
    // state behind it (tree_state.fS_temp_sum) carries its own reset
    // logic there, tied to soil_water_reset - so nothing here needs to
    // zero it first.
    fS_reached_one = false;
    fN_reached_one = false;

    /*
     * Yearly initialization
     */

    // B0, D00 and h00
    B0 = M_PI/4.0 * pow(parameters.D0, 2.0);

    // TODO: should make this before the yearly thing?
    D00 = parameters.D0; // Used to make the storage things in CASSIA
    h00 = parameters.h0; // TODO: this has never been used
    if (boolsettings.xylogensis_option) {
      double LH0 = parameters.h_increment / (0.5 * parameters.sHc);
      double LN0 = parameters.n_length / (0.5 * parameters.sNc); // TODO: check the 2.64 which is in CASSIA_soil
      double LR0 = 2.0 * parameters.m_R_tot / parameters.sRc; // TODO: check if these parameters are updated somewhere
    }

    /*
     * NEEDLE MASS CALCULATION
     *
     * If it is the first year, then there is no needle mass initialized,
     * after this if there is growth in the model the needle mass is calculated based on last year
     * if there is no growth then the needle mass stays at the originally calculated value
     */

    /*
     * Indexes
     */

    int index = days_gone - 1;
    if (index < 0) {
      index = 0;
    }

    // Spin-up at fixed tree size (Settings::spinup_years): during the spin-up
    // years and at the first real year, start the year from h0 / D0 again.
    if (boolsettings.spinup_years > 0 && index > 0 && year <= start_year + boolsettings.spinup_years) {
      all_out.culm_growth.height[index] = parameters.h0;
      all_out.culm_growth.diameter[index] = parameters.D0;
      all_out.culm_growth.diameter_potential[index] = parameters.D0;
    }

    if (boolsettings.needle_mass_grows) {
      repola_values = repola(all_out.culm_growth.diameter[index],
                             all_out.culm_growth.height[index], parameters); // Needle mass is then calculated on the net D and h values
    } else if (needle_mass_in == 0) {
      // needle_mass_grows == FALSE means needle mass stays at the
      // originally calculated value (see this block's own header
      // comment) - not "use needle_mass_in literally regardless of its
      // value". With no manual override, that original value is Repola
      // at the tree's fixed initial size (diameter[0]/height[0], same
      // every year since they never change here), matching the day-0
      // setup above exactly rather than silently zeroing m_N_tot out
      // when needle_mass_in's default (0) reaches this branch.
      repola_values = repola(all_out.culm_growth.diameter[0],
                             all_out.culm_growth.height[0], parameters);
    } else {
      // Same dual-field consistency as the day-0 setup above - needle_mass_in
      // is kg C (sets m_N_tot directly); needle_mass (dry mass) derived
      // from it for fAPAR_and_LAI.cpp's own LAI calc.
      repola_values.m_N_tot = needle_mass_in;
      repola_values.needle_mass = needle_mass_in / parameters.carbon_share;
    }

    // Refresh common.m_N each year from the current year's Repola target -
    // see the day-0 setup above for why.
    common.m_N = repola_values.m_N_tot / (parameters.n_age * parameters.n_length);

    // Needle litter's skew-normal xi_litter and its normalizing
    // sum_degree_fL need THIS year's own fS<0.5 crossing day - previously
    // approximated with a one-year lag (xi_litter from LAST year's
    // crossing day, normalized against LAST year's accumulated shape
    // total) on the reasoning that this year's own crossing day "can't be
    // known yet this early in a forward, day-by-day simulation". That's
    // not actually true: fS only ever depends on TAir and its own running
    // state (fS_model(), gpp.c), never on growth/sugar/nitrogen state, and
    // the weather driving it for the WHOLE run is already fully loaded
    // into climate.TAir before this loop starts - so a cheap, throwaway
    // pre-pass over this year's own days gets the real answer directly
    // (2026-11-27, generalising what was previously a start_year-only
    // bootstrap trick to every year, removing the lag entirely instead of
    // just bootstrapping year 1). Seeded from the REAL running
    // tree_state.fS_temp_sum (same reset condition the actual fS_model()
    // call below uses) via a local copy, so this lookahead can't disturb
    // the real simulation state.
    if (boolsettings.leaf_mass_correction) {
      int days_this_year = leap_year(year);
      double fS_temp_sum_prepass = (year == start_year || boolsettings.soil_water_reset)
                                      ? 20.0 : tree_state.fS_temp_sum;
      double crossing_day_this_year = -1.0;
      for (int d = 0; d < days_this_year; d++) {
        double TAir_d = climate.TAir[days_gone + d];
        if (boolsettings.preles && d > 0 && TAir_d < -900) {
          TAir_d = climate.TAir[days_gone + d - 1];
        }
        double fS_prepass = fS_model(&fS_temp_sum_prepass, TAir_d, parGPP);
        double doy_prepass = static_cast<double>(d) + 1.0;
        if (crossing_day_this_year < 0 && doy_prepass > 150 && fS_prepass < 0.5) {
          crossing_day_this_year = doy_prepass;
        }
      }

      tree_state.xi_litter = (crossing_day_this_year > 0)
                                ? crossing_day_this_year + parameters.xi_offset_litter
                                : -1.0;

      // sum_degree_fL_last_year now holds THIS year's true full-season
      // skew-normal total (name kept for minimal disruption downstream -
      // actual_growth.cpp just reads it as the normalizer), computed from
      // the same formula actual_growth.cpp uses day-by-day, so dividing by
      // it there makes the daily amounts sum to exactly
      // needle_litter_magnitude_this_year over the year, not an
      // approximation of it.
      double sum_degree_fL_this_year = 0.0;
      if (tree_state.xi_litter > 0) {
        for (int d = 0; d < days_this_year; d++) {
          double doy = static_cast<double>(d) + 1.0;
          double z = (doy - tree_state.xi_litter) / parameters.omega_litter;
          double skew_density = (2.0 / parameters.omega_litter)
                                 * (1.0 / std::sqrt(2.0 * M_PI)) * std::exp(-0.5 * z * z)
                                 * 0.5 * (1.0 + std::erf(parameters.alpha_litter * z / std::sqrt(2.0)));
          sum_degree_fL_this_year += skew_density;
        }
      }
      tree_state.sum_degree_fL_last_year = sum_degree_fL_this_year;
    }

    /*
     * Days per year
     */

    days_per_year = leap_year(year);

  }

  {
      all_out.year[days_gone + day] = year;
      all_out.day[days_gone + day] = day + 1;

      /*
       * Weather checks!
       */

      if (boolsettings.preles) {
        if (day > 0) {
          if (climate.PAR[day + days_gone] < -900) climate.PAR[day + days_gone] = climate.PAR[day + days_gone -1];
          if (climate.TAir[day + days_gone] < -900) climate.TAir[day + days_gone] = climate.TAir[day + days_gone - 1];
          if (climate.VPD[day + days_gone] < 0 || climate.VPD[day + days_gone] > 6) climate.VPD[day + days_gone] = climate.VPD[day + days_gone -1];
          if (climate.Precip[day + days_gone] < 0) climate.Precip[day + days_gone] = climate.Precip[day + days_gone -1] * 0.3;
          /* On avg. P+1=0.315*P
           * (in Sodis & Hyde) */
          if (climate.CO2[day + days_gone] < 0) climate.CO2[day + days_gone] = climate.CO2[day + days_gone -1];
        }
      }

      /*
       * LAI
       *
       * There are yearly, but not daily dependencies other than environmental states here!
       */

      // At the start, have a think about this! Isn't it also in tree state?
      compute_fAPAR_used(day,
                         days_gone,
                         LAI,
                         max_needles,
                         fS_reached_one,
                         fN_reached_one,
                         repola_values,
                         boolsettings,
                         parameters,
                         tree_state,
                         photosynthesis,
                         climate,
                         all_out);

      /*
       * Photosynthesis
       */

      // fS (Mäkelä et al. 2004 seasonality model): computed here,
      // unconditionally, once per day, for every photosynthesis pathway -
      // not just preles. reset_state: soil_water_reset=TRUE (default)
      // fires this every year, identical to the old unconditional day==0
      // behavior preles_cpp() used to apply only to itself; FALSE fires it
      // only on the true first day of the whole run (year==start_year),
      // letting it carry over continuously across years instead - needed
      // for ORCHIMIC's continuous multi-year runs
      // (orchimic/PROJECT_INSTRUCTIONS.md). 20.0 baseline
      // matches PRELES's own Initials_snow.S (preles_test.cpp).
      bool preles_reset_state = (day == 0) && (boolsettings.soil_water_reset || year == start_year);
      if (preles_reset_state) {
        tree_state.fS_temp_sum = 20.0;
      }
      photosynthesis.fS = fS_model(&tree_state.fS_temp_sum, climate.TAir[days_gone + day], parGPP);

      double photosynthesis_per_stem = 0.0;
      if (boolsettings.photosynthesis_as_input) {
        photosynthesis.GPP = climate.Photosynthesis_IN[day + days_gone];
        photosynthesis.ET = 0.0;
        photosynthesis.SoilWater = 0.0;
        photosynthesis_per_stem = climate.Photosynthesis_IN[day + days_gone] / no_trees * 10000/1000;
      } else if (boolsettings.preles) {
        photosynthesis = preles_cpp(preles, day, preles_reset_state, climate.PAR[days_gone + day], climate.TAir[days_gone + day], climate.Precip[days_gone + day],
                                    climate.VPD[days_gone + day], climate.CO2[days_gone + day], all_out.fAPAR[days_gone + day], photosynthesis.fS,
                                    parSite, parGPP, parET, parSnowRain, parWater, 0.0, 1);
        photosynthesis_per_stem = photosynthesis.GPP / no_trees * 10000/1000;
      } else if (boolsettings.phydro) {
        // Wired in 2026-10-29: calc_plant_assimilation_rate() and parPhydro_initalise()
        // already existed (used by the disabled CASSIA_eeo export) but this branch was
        // simply missing from the main dispatch, which is why phydro=TRUE silently gave
        // GPP=0 before. crown_area formula and the zeta proxy are adapted from the
        // commented-out ecoevolutionary.cpp reference (which itself flags "TODO:
        // something wrong here!" on the crown_area line) - first working pass, not
        // verified against real canopy geometry.
        int index_ref = days_gone + day - 1;
        if (index_ref < 0) index_ref = 0;

        double height_prev = all_out.culm_growth.height[index_ref];
        double diameter_prev = all_out.culm_growth.diameter[index_ref];
        double crown_area = M_PI * 6000 / (4 * 75) * height_prev * diameter_prev;

        // Phydro-local LAI, kept separate from the shared `LAI` (=5, used by
        // compute_fAPAR_used()/preles above with its own 0.52-coefficient
        // fAPAR formula - changing that shared constant would alter the
        // preles/photosynthesis_as_input paths too). 4 is the real,
        // site-calibrated value for Hyytiala ("lai0 = 4 # (Hyytiala data)" in
        // the Plant-FATE/TreeLife companion codebase's boreal config),
        // confirmed 2026-10-29. calc_plant_assimilation_rate() used to ignore
        // whatever lai it was given anyway (see the fix to PlantFateLogic.cpp
        // removing its internal `lai = 1.8` Amazon-borrowed override).
        double LAI_phydro = 4.0;
        double zeta = LAI_phydro / all_out.culm_growth.roots[index_ref];

        parPhydro.tau_weather = 7;
        parPhydro.dt = (day == 0) ? 0.0 : 1.0 / days_per_year;

        // Unit conversions confirmed 2026-10-29 against the Plant-FATE/TreeLife
        // companion codebase (~/Documents/Austria/Plant-FATE/src/climate_stream.cpp),
        // which applies the same two conversions to the same raw ERA5-style input
        // before calling phydro: VPD is stored in hPa here (ERA5_CASSIA_phydro.csv
        // ranges 0-20.6, too high for kPa) and must become Pa; SWP is stored as a
        // positive magnitude ("-MPa" with the sign already stripped, range
        // 0.017-0.133) and must be negated to a true soil water potential. Without
        // these the phydro solver failed to converge on 364/365 days in testing and
        // the one "successful" day produced a physically impossible GPP (~-2.5e23).
        double VPD_pa = climate.VPD[days_gone + day] * 100.0;   // hPa -> Pa
        double SWP_mpa = climate.SWP[days_gone + day] * (-1.0); // positive magnitude -> true (negative) MPa

        // The phydro solver (LBFGS line search) occasionally fails to converge,
        // most often in cold weather. Rather than aborting the whole run, fall
        // back to the previous day's photosynthesis values and keep going -
        // photosynthesis.GPP/ET already hold the last successfully-computed
        // day's values at this point, so simply skipping the overwrite below
        // achieves the carry-forward. A warning with the day/year is printed
        // so the frequency of these misfires can be counted afterward.
        try {
          PlantAssimilationResult photosynthesis_phydro = calc_plant_assimilation_rate(
            climate.PAR[days_gone + day], climate.PAR_max[days_gone + day], climate.TAir[days_gone + day],
            VPD_pa, climate.Precip[days_gone + day], climate.CO2[days_gone + day],
            climate.Nitrogen[days_gone + day], climate.PA[days_gone + day], SWP_mpa,
            parPhydro, LAI_phydro, crown_area, height_prev, zeta, day);

          // The solver can also return "successfully" (no exception) with a
          // NaN/Inf result - e.g. a 0/0 or similar inside the optimiser that
          // doesn't itself throw. Found 2026-10-29: this happened silently on
          // day 4 of a 2015 test run, and because photosynthesis.GPP feeds a
          // cumulative smoothing term (state.S_GPP in growth.cpp) that is
          // never reset, a single silent NaN here permanently poisons every
          // later day, surfacing ~77 days later as a diameter/crown_area NaN
          // crash with no clue it started here. Treat non-finite output the
          // same as a thrown exception: warn and keep the previous day's
          // values rather than letting it propagate.
          if (!std::isfinite(photosynthesis_phydro.gpp) || !std::isfinite(photosynthesis_phydro.trans)) {
            Rcpp::Rcout << "Warning: phydro solver returned a non-finite result on day " << (day + 1)
                        << " of year " << year << " (gpp=" << photosynthesis_phydro.gpp
                        << ", trans=" << photosynthesis_phydro.trans
                        << ") - using previous day's photosynthesis values.\n";
          } else {
            photosynthesis.GPP = photosynthesis_phydro.gpp;
            photosynthesis.ET = photosynthesis_phydro.trans;
            photosynthesis.SoilWater = 0.0;
          }
        } catch (const std::exception& e) {
          Rcpp::Rcout << "Warning: phydro solver did not converge on day " << (day + 1)
                      << " of year " << year << " (" << e.what()
                      << ") - using previous day's photosynthesis values.\n";
        }
        photosynthesis_per_stem = photosynthesis.GPP / no_trees * 10000/1000;
      } else {
        std::cout << "There is no photosynthesis model chosen!\n";
      }

      log_photosynthesis(day, days_gone, photosynthesis, all_out);

      /*
       * Potential Growth
       *
       * In terms of the adaptation from the R code, the potential values are not altered by daily processes so still calculate them for a year
       */

      double day_gpp = day;
      if (day_gpp > 364) day_gpp = 364;
      growth(day, days_gone, year,
             tree_state,
             all_out,
             climate.TAir[days_gone + day],
             climate.TSoil_A[days_gone + day],
             climate.TSoil_B[days_gone + day],
             climate.Soil_Moisture[days_gone + day],
             photosynthesis.GPP,
             GPP_ref[day_gpp],
             boolsettings,
             common, parameters, ratios,
             CH,
             B0,
             GPP_mean,
             GPP_previous_sum[year-start_year],
             // Last iteration value
             last_year_HH,
             last_year_ring_width,
             days_per_year,
             // N_repo: m_N_tot (carbon), not needle_mass (dry mass) - this
             // is compared directly against leaf_mass/state.needles
             // (growth.cpp's C_N_year and needle_cohort_mass bootstrap),
             // both carbon pools (2026-11-10 fix - needle_mass made this
             // target ~2x too large).
             repola_values.m_N_tot);

      // Saved for the next iteration
      release[days_gone + day] = tree_state.use;
      int lim = static_cast<int>(std::ceil(parameters.tau_Ee));
      if (day > (lim - 1)) {
        tree_state.release = release[days_gone + day - lim];
      } else {
        tree_state.release = 0.0;
      }

      /*
       * Respiration
       *
       * There are yearly, but not daily dependencies other than weather conditions here!
       */

      respiration(day, tree_state, all_out, parameters, ratios,
                  climate.TAir[days_gone + day], climate.TSoil_A[days_gone + day],
                  boolsettings,
                  B0);

      /*
       * Sugar
       */

      if (!(day == 0 && year == start_year)) {
        // Note: mycorrhiza is always passive at the moment
        // TODO: need to add some more boolsettings!
        sugar_model(day,
                    days_gone,
                    climate.TAir[days_gone + day],
                    climate.PAR[days_gone + day],
                    photosynthesis_per_stem,
                    climate.AvailableN[days_gone + day],
                    parameters,
                    common,
                    nitrogen_change,
                    nitrogen_contrast,
                    TRUE,
                    boolsettings.mycorrhiza,
                    surplus_c,
                    tree_alive,
                    boolsettings.organ_level_sugar,
                    boolsettings.storage_reset,
                    tree_state,
                    nitrogen_balance,
                    winter_state,
                    uptake,
                    sugar,
                    starch,
                    storage_term,
                    nitrogen_capacity,
                    all_out);
      }

      /*
       * Actual growth
       */

      actual_growth(day, days_gone, year,
                    parameters, common,
                    storage_term, photosynthesis,
                    tree_state,
                    all_out,
                    boolsettings,
                    nitrogen_capacity,
                    sugar.mycorrhiza);

      /*
       * Updating some parameters
       */

      // TODO: what does this do?
      HH = tree_state.HH;
      ring_width_total = tree_state.tot_mm;
      potenital_growth_use[days_gone + day] = tree_state.use;

      GPP_sum_yesterday = GPP_sum;

      //if (day == 0 || day == days_per_year-1) {
        //all_out.sugar_vector.print(day + days_gone, "sugar");
        //all_out.starch_vector.print(day + days_gone, "starch");
        //all_out.culm_growth.print(day + days_gone, "culm");
      //}

  }

  run.day = day + 1;
  if (run.day == days_per_year) {
    // Updating parameters!

    last_year_HH = HH;
    last_year_ring_width = ring_width_total;

    GPP_previous_sum[year - start_year + 1] = std::accumulate(all_out.photosynthesis.GPP.begin() + days_gone + 182,
                                                              all_out.photosynthesis.GPP.begin() + days_gone + 245 + 1, 0.0);

    double start_needles = all_out.culm_growth.needles[days_gone];
    double end_needles   = all_out.culm_growth.needles[days_gone + days_per_year - 1];
    max_needles          = end_needles - start_needles;

    days_gone = days_gone + days_per_year;

    run.year = year + 1;
    run.day = 0;
  }
}

static Rcpp::List cassia_outputs(CassiaRun& run) {
  output_vector& all_out = run.all_out;
  const bool nitrogen_change = run.nitrogen_change;
  ///////////////////////
  // Output
  ///////////////////////

  // Dataframes

  // printOutputVectorSizes(all_out);

  if (nitrogen_change) {
    Rcpp::DataFrame df5 = Rcpp::DataFrame::create(
      Rcpp::_["root_uptake"] = Rcpp::wrap(all_out.uptake_vector.root_uptake),
      Rcpp::_["ectomycorrhizal_uptake"] = Rcpp::wrap(all_out.uptake_vector.ectomycorrhizal_uptake),
      Rcpp::_["total_uptake"] = Rcpp::wrap(all_out.uptake_vector.total_uptake),
      Rcpp::_["ectomycorrhizal_transfer"] = Rcpp::wrap(all_out.uptake_vector.ectomycorrhizal_transfer)
    );

    return Rcpp::List::create(
      Rcpp::_["Growth"] = createGrowthDataFrame(all_out),
      Rcpp::_["Sugar"] = createSugarDataFrame(all_out),
      Rcpp::_["Preles"] = createPrelesDataFrame(all_out),
      Rcpp::_["Culm_Growth"] = createCulmGrowthDataFrame(all_out),
      Rcpp::_["Turnover"] = createTurnoverDataFrame(all_out),
      Rcpp::_["Uptake"] = df5
    );

  } else {
    return Rcpp::List::create(
      Rcpp::_["Growth"] = createGrowthDataFrame(all_out),
      Rcpp::_["Sugar"] = createSugarDataFrame(all_out),
      Rcpp::_["Preles"] = createPrelesDataFrame(all_out),
      Rcpp::_["Culm_Growth"] = createCulmGrowthDataFrame(all_out),
      Rcpp::_["Turnover"] = createTurnoverDataFrame(all_out)
    );

  }

}

//' @export
// [[Rcpp::export]]
Rcpp::List CASSIA_yearly(int start_year,
                         int end_year,

                         Rcpp::DataFrame weather,
                         std::vector<double> GPP_ref,

                         std::vector<double> pPREL,
                         Rcpp::DataFrame pCASSIA_parameters,
                         Rcpp::DataFrame pCASSIA_common,
                         Rcpp::DataFrame pCASSIA_ratios,
                         Rcpp::DataFrame pCASSIA_sperling,

                         std::vector<double> pPhydro,

                         double needle_mass_in, // The value of this should be 0 if you want the needle value to be calculated
                         double Throughfall,

                         bool surplus_c,
                         bool nitrogen_change,
                         bool nitrogen_contrast,

                         Rcpp::List settings) {
  CassiaRun run;
  cassia_init(run, start_year, end_year, weather, GPP_ref, pPREL, pCASSIA_parameters, pCASSIA_common,
              pCASSIA_ratios, pCASSIA_sperling, pPhydro, needle_mass_in, Throughfall,
              surplus_c, nitrogen_change, nitrogen_contrast, settings);
  while (!cassia_done(run)) {
    cassia_step(run);
  }
  return cassia_outputs(run);
}

/*
 * R interface of the step-wise run: a run handle (external pointer) and functions to advance it,
 * set one day's drivers, read the cursor and get the outputs. Used by cassia_init(), cassia_step(),
 * cassia_set_forcing(), cassia_day() and cassia_outputs() in R/cassia_step.R.
 */

// [[Rcpp::export]]
SEXP cassia_init_cpp(int start_year,
                     int end_year,
                     Rcpp::DataFrame weather,
                     std::vector<double> GPP_ref,
                     std::vector<double> pPREL,
                     Rcpp::DataFrame pCASSIA_parameters,
                     Rcpp::DataFrame pCASSIA_common,
                     Rcpp::DataFrame pCASSIA_ratios,
                     Rcpp::DataFrame pCASSIA_sperling,
                     std::vector<double> pPhydro,
                     double needle_mass_in,
                     double Throughfall,
                     bool surplus_c,
                     bool nitrogen_change,
                     bool nitrogen_contrast,
                     Rcpp::List settings) {
  Rcpp::XPtr<CassiaRun> run(new CassiaRun(), true);
  cassia_init(*run, start_year, end_year, weather, GPP_ref, pPREL, pCASSIA_parameters, pCASSIA_common,
              pCASSIA_ratios, pCASSIA_sperling, pPhydro, needle_mass_in, Throughfall,
              surplus_c, nitrogen_change, nitrogen_contrast, settings);
  return run;
}

static int cassia_days_done(const CassiaRun& run) {
  return run.days_gone + run.day;
}

// [[Rcpp::export]]
int cassia_step_cpp(SEXP run_ptr, int n) {
  Rcpp::XPtr<CassiaRun> run(run_ptr);
  for (int i = 0; i < n && !cassia_done(*run); i++) {
    cassia_step(*run);
  }
  return cassia_days_done(*run);
}

// [[Rcpp::export]]
Rcpp::List cassia_cursor_cpp(SEXP run_ptr) {
  Rcpp::XPtr<CassiaRun> run(run_ptr);
  return Rcpp::List::create(
    Rcpp::_["year"] = run->year,
    Rcpp::_["day"] = run->day + 1,
    Rcpp::_["days_done"] = cassia_days_done(*run),
    Rcpp::_["days_total"] = run->simulation_time,
    Rcpp::_["done"] = cassia_done(*run));
}

// [[Rcpp::export]]
Rcpp::List cassia_outputs_cpp(SEXP run_ptr) {
  Rcpp::XPtr<CassiaRun> run(run_ptr);
  return cassia_outputs(*run);
}

// Overwrite drivers of the next day to simulate. Names are the weather column names of CASSIA_cpp.
// [[Rcpp::export]]
void cassia_set_forcing_cpp(SEXP run_ptr, Rcpp::List values) {
  Rcpp::XPtr<CassiaRun> run(run_ptr);
  if (cassia_done(*run)) Rcpp::stop("the run is finished");
  weather_all& c = run->climate;
  std::map<std::string, std::vector<double>*> columns = {
    {"T", &c.TAir}, {"TSA", &c.TSoil_A}, {"TSB", &c.TSoil_B}, {"MB", &c.Soil_Moisture},
    {"Rain", &c.Precip}, {"P", &c.Photosynthesis_IN}, {"PAR", &c.PAR}, {"PPFD", &c.PAR},
    {"PPFD_max", &c.PAR_max}, {"VPD", &c.VPD}, {"CO2", &c.CO2}, {"fAPAR", &c.fAPAR},
    {"Nitrogen", &c.Nitrogen}, {"AvailableN", &c.AvailableN}, {"PA", &c.PA}, {"SWP", &c.SWP}};
  const int index = cassia_days_done(*run);
  Rcpp::CharacterVector names = values.names();
  for (int i = 0; i < values.size(); i++) {
    std::string name = Rcpp::as<std::string>(names[i]);
    auto found = columns.find(name);
    if (found == columns.end()) Rcpp::stop("unknown driver '" + name + "'");
    std::vector<double>& column = *found->second;
    if (index >= static_cast<int>(column.size())) Rcpp::stop("driver '" + name + "' is not used by this run");
    column[index] = Rcpp::as<double>(values[i]);
  }
}
