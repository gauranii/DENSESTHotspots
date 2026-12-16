// -----------------------------------------------------------------------------
// File:    rcpp/src/em.cpp
// Paper:   Gauran, Park, Lim, Park, Zylstra, Peterson, Kann, Spouge (2018).
//          Biometrics 74:458-471. Tables 1 to 3, Web Tables S2 to S16.
// Purpose: em_fit() of R/em.R in C++: the EM algorithm of one null model
//          (ZIGP, ZIP, GP, P) at one cutoff C, with count_up_to(),
//          em_clamp(), em_sums(), em_step() and the probability functions of
//          R/zigp.R it calls. The EM fits take about 90% of the time of a
//          simulation replication. Every operation is done in R's order, so
//          the C++ function returns the same numbers as the R function.
// Inputs:  None.
// Outputs: None.
// Usage:   Compiled and loaded by rcpp/R/load.R (with -ffp-contract=off, so a
//          product and a sum are never fused into one rounding, as in R).
// Source:  R/em.R, R/zigp.R; R 4.x src/main/summary.c (rsum: sums in long
//          double), src/main/arithmetic.c (R_log), src/main/util.c
//          (tabulate), base::lfactorial (lgamma(x + 1)).
// -----------------------------------------------------------------------------
#include <Rcpp.h>

#include <cmath>
#include <string>
#include <vector>

#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#endif

namespace {

typedef std::vector<double> dvec;

// SMALL and EM_TOLERANCE of R/zigp.R and R/em.R: R computes 10^(-10) and
// 10^(-4) with pow().
const double SMALL = std::pow(10.0, -10.0);
const double EM_TOLERANCE = std::pow(10.0, -4.0);

enum Model { ZIGP, ZIP, GP, P };

// sum() of R: a long double accumulator.
double rsum(const dvec& v) {
  long double s = 0.0L;
  for (double x : v) s += x;
  return (double) s;
}

// log() of R: -Inf at 0, NaN below 0.
double rlog(double x) {
  if (x > 0) return std::log(x);
  if (x == 0) return R_NegInf;
  return R_NaN;
}

// max(a, b) of R for two numbers: a missing value wins.
double rmax(double a, double b) {
  if (std::isnan(a)) return a;
  if (std::isnan(b)) return b;
  return a < b ? b : a;
}

// gp_pmf(), gp_pmf_times_x(): the same expression, left to right.
double gp_pmf(double x, double lambda, double theta) {
  return std::exp(rlog(lambda) + (x - 1) * rlog(lambda + theta * x) - R::lgammafn(x + 1) -
                  lambda - theta * x);
}

double gp_pmf_times_x(double x, double lambda, double theta) {
  return std::exp(rlog(x * lambda) + (x - 1) * rlog(lambda + theta * x) -
                  R::lgammafn(x + 1) - lambda - theta * x);
}

struct Sums {
  double zero, gp, above, total_above, total, lambda, theta;
};

// em_sums() of R/em.R. count holds the counts of 0, ..., C.
Sums em_sums(const double* hold, const std::vector<int>& count, int K, bool dispersion) {
  const double eta = hold[0], lambda = hold[1], theta = hold[2];
  const int C = (int) count.size() - 1;
  int n = 0;
  for (int c : count) n += c;
  // missing <- (C + 1):K, descending when C = K.
  dvec missing;
  if (C + 1 <= K) {
    for (int v = C + 1; v <= K; ++v) missing.push_back(v);
  } else {
    for (int v = C + 1; v >= K; --v) missing.push_back(v);
  }
  dvec pmf_obs(C + 1), mixture(C + 1), from_gp(C + 1);
  for (int v = 0; v <= C; ++v) {
    pmf_obs[v] = gp_pmf(v, lambda, theta);
    double density = pmf_obs[v] + SMALL;
    mixture[v] = eta * (1.0 * (v == 0)) + (1 - eta) * density + SMALL;
    from_gp[v] = (1 - eta) * density / mixture[v];
  }
  const double sum_pmf_obs = rsum(pmf_obs);
  const double mass_below = eta + (1 - eta) * sum_pmf_obs;
  auto expected = [&](const dvec& terms) {
    return n * ((1 - eta) * rsum(terms)) / mass_below;
  };

  Sums s;
  s.zero = count[0] * (eta / mixture[0]);
  dvec terms(C + 1);
  for (int v = 0; v <= C; ++v) terms[v] = count[v] * from_gp[v];
  s.gp = rsum(terms);
  s.above = n * ((1 - eta) * (1 - sum_pmf_obs)) / mass_below;
  dvec pmf_x(missing.size()), pmf(missing.size());
  for (size_t i = 0; i < missing.size(); ++i) {
    pmf_x[i] = gp_pmf_times_x(missing[i], lambda, theta);
  }
  s.total_above = expected(pmf_x);
  for (int v = 0; v <= C; ++v) terms[v] = (double) (v * count[v]) * from_gp[v];
  s.total = rsum(terms) + s.total_above;
  s.lambda = s.theta = 0;
  if (!dispersion) return s;

  for (size_t i = 0; i < missing.size(); ++i) pmf[i] = gp_pmf(missing[i], lambda, theta);
  auto to_lambda = [&](double v) { return lambda / (lambda + theta * v); };
  auto to_theta = [&](double v) { return (theta * v) / (lambda + theta * v); };
  dvec lam_obs(C + 1), the_obs(C + 1);
  for (int v = 0; v <= C; ++v) {
    double lagged = (v == 0 ? 0.0 : (double) (v - 1)) * count[v];
    lam_obs[v] = lagged * to_lambda(v);
    the_obs[v] = lagged * to_theta(v);
  }
  dvec a(missing.size()), b(missing.size());
  for (size_t i = 0; i < missing.size(); ++i) {
    a[i] = pmf_x[i] * to_lambda(missing[i]);
    b[i] = pmf[i] * to_lambda(missing[i]);
  }
  s.lambda = s.gp + s.above + rsum(lam_obs) + expected(a) - expected(b);
  for (size_t i = 0; i < missing.size(); ++i) {
    a[i] = pmf_x[i] * to_theta(missing[i]);
    b[i] = pmf[i] * to_theta(missing[i]);
  }
  s.theta = rsum(the_obs) + expected(a) - expected(b);
  return s;
}

// em_clamp() of R/em.R.
void em_clamp(const double* estimate, Model model, double* hold) {
  hold[0] = (model == ZIGP || model == ZIP) ? rmax(0, estimate[0]) : 0;
  hold[1] = rmax(SMALL, estimate[1]);
  hold[2] = model == ZIGP ? rmax(SMALL, estimate[2]) : model == GP ? rmax(0, estimate[2]) : 0;
}

// em_step() of R/em.R.
void em_step(const double* hold, const std::vector<int>& count, int K, Model model,
             double* out) {
  Sums s = em_sums(hold, count, K, model == ZIGP || model == GP);
  double eta = s.zero / (s.zero + s.gp + s.above + SMALL);
  switch (model) {
    case ZIGP:
    case GP:
      out[0] = model == ZIGP ? eta : 0;
      out[1] = (s.lambda + SMALL) / (s.gp + s.above + SMALL);
      out[2] = (s.theta + SMALL) / (s.total + SMALL);
      break;
    case ZIP:
      out[0] = eta;
      out[1] = s.total / (s.gp + s.above + SMALL);
      out[2] = 0;
      break;
    case P: {
      int sum_x = 0, sum_count = 0;
      for (size_t v = 0; v < count.size(); ++v) {
        sum_x += (int) v * count[v];
        sum_count += count[v];
      }
      out[0] = 0;
      out[1] = (sum_x + s.total_above) / (sum_count + s.above + SMALL);
      out[2] = 0;
      break;
    }
  }
}

}  // namespace

//' em_fit() of R/em.R in C++: EM estimates of one null model for one cutoff.
//'
//' @param x Counts.
//' @param C Cutoff: the counts at or below C are used.
//' @param model One of "ZIGP", "ZIP", "GP", "P".
//' @param start Starting values c(eta, lambda, theta).
//' @return c(eta, lambda, theta).
// [[Rcpp::export]]
Rcpp::NumericVector em_fit(Rcpp::NumericVector x, double C, std::string model,
                           Rcpp::NumericVector start) {
  Model m;
  if (model == "ZIGP") m = ZIGP;
  else if (model == "ZIP") m = ZIP;
  else if (model == "GP") m = GP;
  else if (model == "P") m = P;
  else Rcpp::stop("unknown model " + model);
  if (start.size() != 3) Rcpp::stop("start must have length 3");
  // count_up_to(x, C): the zeros, then tabulate(x, nbins = C).
  const int c = (int) C;
  std::vector<int> count(c + 1, 0);
  double K = R_NegInf;
  for (double v : x) {
    if (std::isnan(v)) Rcpp::stop("missing counts");
    if (v == 0) count[0]++;
    long bin = (long) v;  // as.integer() truncates
    if (bin >= 1 && bin <= c) count[bin]++;
    if (v > K) K = v;
  }
  double estimate[3] = {start[0], start[1], start[2]}, hold[3];
  for (;;) {
    em_clamp(estimate, m, hold);
    em_step(hold, count, (int) K, m, estimate);
    bool moved = false, missing = false;
    for (int i = 0; i < 3; ++i) {
      double d = std::fabs(hold[i] - estimate[i]);
      if (std::isnan(d)) missing = true;
      else if (d > EM_TOLERANCE) moved = true;
    }
    if (moved) {
      Rcpp::checkUserInterrupt();
      continue;
    }
    if (missing) Rcpp::stop("missing value where TRUE/FALSE needed");
    return Rcpp::NumericVector::create(estimate[0], estimate[1], estimate[2]);
  }
}
