#include "CASSIA.h"

photosynthesis_out preles_cpp(preles_state& state,
                              int day,
                              bool reset_state,
                              double I,
                              double T,
                              double P,
                              double D,
                              double CO2,
                              double fAPAR,
                              double fS,
                              p1 Site_par,
                              p2 GPP_par,
                              p3 ET_par,
                              p4 SnowRain_par,
                              p5 Initials_snow,
                              double LOGFLAG,
                              int CO2model) {
  // Day-to-day state of this run (formerly static variables shared by every run in a session).
  double &PhenoS = state.PhenoS, &fD = state.fD, &fW = state.fW,
         &fEgpp = state.fEgpp, &gpp380 = state.gpp380;
  double &theta = state.theta, &theta_canopy = state.theta_canopy, &theta_snow = state.theta_snow,
         &Snowmelt = state.Snowmelt;
  double &Interception = state.Interception, &Drainage = state.Drainage, &etmodel = state.etmodel,
         &transp = state.transp, &evap = state.evap;
  double &GPP = state.GPP, &fE = state.fE, &fWE = state.fWE, &fPheno = state.fPheno;

  photosynthesis_out out;
  // reset_state replaces a plain day==0 check (2026-11-09) so the caller
  // (CASSIA.cpp) controls whether this fires every year (soil_water_reset
  // = TRUE, reset_state = day==0, identical to the old unconditional
  // behavior) or only on the true first day of the whole run
  // (soil_water_reset = FALSE, reset_state = day==0 && year==start_year) -
  // continuous multi-year soil water/snow/canopy state, needed for
  // ORCHIMIC. theta/theta_canopy/theta_snow are the only fields here with
  // genuine cross-day memory (fPheno_model already resets PhenoS itself
  // via its own day-of-year check, so it doesn't depend on this reset
  // either way); the rest (Interception/Drainage/Snowmelt/transp/evap/
  // GPP/gpp380/fD/fW/fEgpp) are fully recomputed from each day's own
  // inputs before being read, so whether they're zeroed here first makes
  // no behavioral difference.
  //
  // fS (2026-11-10): no longer computed here - it's now a shared signal
  // (CASSIA.cpp's year loop, growth_state.fS_temp_sum) available to every
  // photosynthesis pathway, not just this one, passed in as a parameter
  // instead. CASSIA.cpp resets/seeds that shared state using this exact
  // reset_state condition, so this function's own behavior is unchanged.
  if (reset_state) {
    theta=Initials_snow.SW;
    theta_canopy=Initials_snow.CW;
    theta_snow=Initials_snow.SOG;
    Snowmelt = 0.0;
    Interception = 0.0;
    Drainage = 0.0;
    transp = 0.0;
    evap = 0.0;
    fWE = 0.0;
    PhenoS=0.0;
    fPheno=0.0;
    GPP = 0.0;
    gpp380 = 0.0;
    fD = 0.0;
    fW = 0.0;
    fEgpp = 0.0;
  }

  fPheno = fPheno_model(GPP_par, T, &PhenoS, day, fS);

  fAPAR = fAPAR * fPheno;

  GPPfun(&GPP, &gpp380, I, D, CO2, theta, fAPAR, fS,
         GPP_par, Site_par,  &fD, &fW, &fEgpp,
         LOGFLAG, CO2model);

  Snow(T, &P, &theta_snow, SnowRain_par, &Snowmelt);

  double Throughfall = P;
  interceptionfun(&Throughfall, &Interception, T,
                  SnowRain_par, fAPAR);

  if (SnowRain_par.CWmax <= 0.00000001) {
    Throughfall = Throughfall + Interception;
  } else {
    if (Interception + theta_canopy > SnowRain_par.CWmax * fAPAR) {
      Throughfall = Throughfall + Interception +
        theta_canopy - SnowRain_par.CWmax  * fAPAR;
      theta_canopy = SnowRain_par.CWmax  * fAPAR;
    } else {
      theta_canopy = Interception + theta_canopy;
    }
  }

  double ET = ETfun(D, theta, I, fAPAR, T,
                    ET_par, Site_par,
                    &theta_canopy,
                    &fE, // Soil water constrain on evaporation
                    gpp380,
                    fW, // soil water constrain of GPP at 380 ppm
                    GPP_par, //fCO2_ET_model_mean(CO2[i], GPP_par),
                    CO2,
                    LOGFLAG, etmodel,
                    &transp,
                    &evap, &fWE, CO2model);

  swbalance(&theta, Throughfall, Snowmelt, ET,
            Site_par, &Drainage,
            &theta_snow, &theta_canopy, SnowRain_par);

  out.GPP = GPP;
  out.ET = ET;
  out.SoilWater = theta;
  out.fS = fS;

  return out;
}

// Former signature: one state shared by all calls, as before (used outside CASSIA_yearly).
photosynthesis_out preles_cpp(int day,
                              bool reset_state,
                              double I,
                              double T,
                              double P,
                              double D,
                              double CO2,
                              double fAPAR,
                              double fS,
                              p1 Site_par,
                              p2 GPP_par,
                              p3 ET_par,
                              p4 SnowRain_par,
                              p5 Initials_snow,
                              double LOGFLAG,
                              int CO2model) {
  static preles_state shared_state;
  return preles_cpp(shared_state, day, reset_state, I, T, P, D, CO2, fAPAR, fS, Site_par, GPP_par, ET_par,
                    SnowRain_par, Initials_snow, LOGFLAG, CO2model);
}

// [[Rcpp::export]]
Rcpp::DataFrame preles_test(Rcpp::DataFrame weather) {
  std::vector<double> PAR = weather["PAR"];
  std::vector<double> VPD = weather["VPD"];
  std::vector<double> fAPAR = weather["fAPAR"];
  std::vector<double> TAir = weather["T"];
  std::vector<double> Precip  = weather["Rain"];
  std::vector<double> CO2 = weather["CO2"];

  p1 Site_par;
  Site_par.soildepth = 413.0;
  Site_par.ThetaFC = 0.45;
  Site_par.ThetaPWP = 0.118;
  Site_par.tauDrainage = 3;

  p2 GPP_par;
  GPP_par.beta = 0.745700;
  GPP_par.tau = 10.930000;
  GPP_par.S0 = -3.06300;
  GPP_par.Smax = 17.720000;
  GPP_par.kappa = -0.102700;
  GPP_par.gamma = 0.036730;
  GPP_par.soilthres = 0.777900;
  GPP_par.bCO2 = 2000;
  GPP_par.xCO2 = 0.4;
  GPP_par.t0 = -999;
  GPP_par.tcrit = -999;
  GPP_par.tsumcrit = -999;

  p3 ET_par;
  ET_par.beta = 0.271500;
  ET_par.kappa = 0.835100;
  ET_par.chi = 0.073480;
  ET_par.soilthres = 0.999600;
  ET_par.nu = 0.442800;

  p4 SnowRain_par;
  SnowRain_par.MeltCoef = 1.2;
  SnowRain_par.I0 = 0.33;
  SnowRain_par.CWmax = 4.970496;
  SnowRain_par.SnowThreshold = 0.0;
  SnowRain_par.T_0 = 0.0;

  p5 Initials_snow;
  Initials_snow.SW = 160,0;
  Initials_snow.CW = 0.0;
  Initials_snow.SOG = 0.0;
  Initials_snow.S = 20.0;

  double LOGFLAG = 0;
  int CO2Model = 1;

  int days_per_year = PAR.size();
  photosynthesis_out out;
  photo_out_vector out_vector;

  // fS is computed here directly (not inside preles_cpp() any more -
  // 2026-11-10, see CASSIA.cpp's year loop for the shared version used
  // by the main model), since this standalone diagnostic export doesn't
  // go through that dispatch.
  double S_state = Initials_snow.S;

  for (int day = 0; day < days_per_year; day++) {

    if (day > 0) {
      if (PAR[day] < -900) PAR[day] = PAR[day-1];
      if (TAir[day] < -900) TAir[day] = TAir[day-1];
      if (VPD[day] < 0 || VPD[day] > 6) VPD[day] = VPD[day-1];
      if (Precip[day] <    0) Precip[day] = Precip[day-1] * 0.3;
      /* On avg. P+1=0.315*P
       * (in Sodis & Hyde) */
      if (CO2[day] < 0) CO2[day] = CO2[day-1];
    }

    double I = PAR[day];
    double T = TAir[day];
    double P = Precip[day];
    double D = VPD[day];
    double co2 = CO2[day];
    double fapar = fAPAR[day];

    double fS = fS_model(&S_state, T, GPP_par);

    out = preles_cpp(day, day==0, I, T, P, D, co2, fapar, fS,
                     Site_par, GPP_par, ET_par, SnowRain_par,
                     Initials_snow, LOGFLAG, CO2Model);

    out_vector.GPP.push_back(out.GPP);
    out_vector.ET.push_back(out.ET);
    out_vector.SoilWater.push_back(out.SoilWater);
  }

  Rcpp::DataFrame out_r =  Rcpp::DataFrame::create(
    Rcpp::Named("GPP") = out_vector.GPP,
    Rcpp::Named("ET") = out_vector.ET,
    Rcpp::Named("SoilWater") = out_vector.SoilWater
  );

  return out_r;
}

// GPP_ref (used by LD_estim's diameter-growth GPP-scaling term, growth.cpp)
// used to be a single hardcoded 2009 daily GPP curve, apparently fit for
// Lettosuo but reused unchanged for every site and every simulated year
// (data-raw/building_data.R:30-39) - a frozen, cross-site reference,
// confirmed (2026-11-27) to be responsible for a real ~16% drag on
// simulated diameter growth. Unlike preles_test() above (hardcoded,
// site-generic PRELES parameters, kept as-is for that function's existing
// diagnostic use), this runs PRELES with the REAL site-specific pPREL the
// caller is actually using, over whatever weather they're actually
// running, so the climatology it returns is self-consistent with that
// specific run instead of borrowed from an unrelated site/year.
// [[Rcpp::export]]
Rcpp::NumericVector preles_gpp_series(Rcpp::DataFrame weather, std::vector<double> pPREL) {
  std::vector<double> PAR = weather["PAR"];
  std::vector<double> VPD = weather["VPD"];
  std::vector<double> fAPAR = weather["fAPAR"];
  std::vector<double> TAir = weather["T"];
  std::vector<double> Precip  = weather["Rain"];
  std::vector<double> CO2 = weather["CO2"];

  p1 Site_par = make_p1(pPREL);
  p2 GPP_par  = make_p2(pPREL);
  p3 ET_par   = make_p3(pPREL);
  p4 SnowRain_par = make_p4(pPREL);
  p5 Initials_snow = make_p5(pPREL);

  double LOGFLAG = 0;
  int CO2Model = 1;

  int n_days = PAR.size();
  photosynthesis_out out;
  std::vector<double> GPP_out(n_days);

  double S_state = Initials_snow.S;

  for (int day = 0; day < n_days; day++) {
    if (day > 0) {
      if (PAR[day] < -900) PAR[day] = PAR[day-1];
      if (TAir[day] < -900) TAir[day] = TAir[day-1];
      if (VPD[day] < 0 || VPD[day] > 6) VPD[day] = VPD[day-1];
      if (Precip[day] <    0) Precip[day] = Precip[day-1] * 0.3;
      if (CO2[day] < 0) CO2[day] = CO2[day-1];
    }

    double I = PAR[day];
    double T = TAir[day];
    double P = Precip[day];
    double D = VPD[day];
    double co2 = CO2[day];
    double fapar = fAPAR[day];

    double fS = fS_model(&S_state, T, GPP_par);

    out = preles_cpp(day, day==0, I, T, P, D, co2, fapar, fS,
                     Site_par, GPP_par, ET_par, SnowRain_par,
                     Initials_snow, LOGFLAG, CO2Model);

    GPP_out[day] = out.GPP;
  }

  return Rcpp::wrap(GPP_out);
}
