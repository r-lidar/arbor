/**
 * @file allometry_fit.cpp
 * Project: Arbor
 *
 * Copyright (C) 2026 Jean-Romain Roussel (r-lidar) <info @ r-lidar.com>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <https://www.gnu.org/licenses/>.
 */

#include "allometry_fit.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace arbor
{
namespace allometry
{

namespace
{
  constexpr int    MAX_ITERATIONS = 200;
  constexpr double TOLERANCE      = 1e-10; // relative decrease of the SSE that stops the iterations
  constexpr double LAMBDA_START   = 1e-3;
  constexpr double LAMBDA_MAX     = 1e12;

  // The model is parametrised as exp(p0) * d^p1: a is positive and may span orders of magnitude (volumes)
  double sse(const std::vector<double>& d, const std::vector<double>& y, double p0, double p1)
  {
    double sum = 0;
    for (size_t i = 0; i < d.size(); ++i)
    {
      double r = y[i] - std::exp(p0) * std::pow(d[i], p1);
      sum += r * r;
    }
    return sum;
  }

  // Ordinary least squares of log(y) on log(d): the starting values and the fallback
  bool log_log(const std::vector<double>& d, const std::vector<double>& y, double& p0, double& p1)
  {
    double n = (double)d.size();
    double sx = 0, sy = 0, sxx = 0, sxy = 0;
    for (size_t i = 0; i < d.size(); ++i)
    {
      double lx = std::log(d[i]);
      double ly = std::log(y[i]);
      sx += lx; sy += ly; sxx += lx * lx; sxy += lx * ly;
    }

    double den = n * sxx - sx * sx;
    if (den <= 0) return false;

    p1 = (n * sxy - sx * sy) / den;
    p0 = (sy - p1 * sx) / n;
    return true;
  }

  // Levenberg-Marquardt on (p0, p1). Returns false if it does not converge.
  bool nls(const std::vector<double>& d, const std::vector<double>& y, double& p0, double& p1)
  {
    double lambda = LAMBDA_START;
    double current = sse(d, y, p0, p1);

    for (int iter = 0; iter < MAX_ITERATIONS; ++iter)
    {
      // Normal equations J'J and J'r, with df/dp0 = f and df/dp1 = f * log(d)
      double a00 = 0, a01 = 0, a11 = 0, g0 = 0, g1 = 0;
      for (size_t i = 0; i < d.size(); ++i)
      {
        double f  = std::exp(p0) * std::pow(d[i], p1);
        double j0 = f;
        double j1 = f * std::log(d[i]);
        double r  = y[i] - f;
        a00 += j0 * j0; a01 += j0 * j1; a11 += j1 * j1;
        g0  += j0 * r;  g1  += j1 * r;
      }

      // Damped steps until one decreases the SSE
      bool improved = false;
      while (lambda < LAMBDA_MAX)
      {
        double m00 = a00 * (1 + lambda);
        double m11 = a11 * (1 + lambda);
        double det = m00 * m11 - a01 * a01;
        if (det == 0 || !std::isfinite(det)) { lambda *= 10; continue; }

        double d0 = ( m11 * g0 - a01 * g1) / det;
        double d1 = (-a01 * g0 + m00 * g1) / det;
        double candidate = sse(d, y, p0 + d0, p1 + d1);

        if (std::isfinite(candidate) && candidate <= current)
        {
          p0 += d0;
          p1 += d1;
          bool converged = current - candidate <= TOLERANCE * std::max(current, std::numeric_limits<double>::min());
          current = candidate;
          lambda = std::max(lambda / 10, 1e-12);
          improved = true;
          if (converged) return true;
          break;
        }
        lambda *= 10;
      }

      // No step decreases the SSE: at a minimum
      if (!improved) return std::isfinite(current);
    }

    return false;
  }
}

double PowerFit::predict(double dbh) const
{
  return a * std::pow(dbh * 100, b);
}

std::optional<PowerFit> fit_power(const std::vector<double>& dbh, const std::vector<double>& y)
{
  // 1. Valid pairs, DBH in cm
  std::vector<double> d, h;
  size_t count = std::min(dbh.size(), y.size());
  for (size_t i = 0; i < count; ++i)
  {
    if (std::isfinite(dbh[i]) && std::isfinite(y[i]) && dbh[i] > 0 && y[i] > 0)
    {
      d.push_back(dbh[i] * 100);
      h.push_back(y[i]);
    }
  }

  if (d.size() < 3) return std::nullopt;
  auto [dmin, dmax] = std::minmax_element(d.begin(), d.end());
  if (*dmin == *dmax) return std::nullopt;

  // 2. Log-log regression, then non-linear least squares from it
  double p0 = 0, p1 = 0;
  if (!log_log(d, h, p0, p1)) return std::nullopt;

  PowerFit fit;
  fit.method = PowerFit::Method::log_log;

  double q0 = p0, q1 = p1;
  if (nls(d, h, q0, q1) && std::isfinite(q0) && std::isfinite(q1))
  {
    p0 = q0;
    p1 = q1;
    fit.method = PowerFit::Method::nls;
  }

  // 3. Goodness of fit on the original scale
  double mean = 0;
  for (double v : h) mean += v;
  mean /= (double)h.size();

  double sst = 0;
  for (double v : h) sst += (v - mean) * (v - mean);
  double residual = sse(d, h, p0, p1);

  fit.a = std::exp(p0);
  fit.b = p1;
  fit.n = (int)d.size();
  fit.r2 = sst > 0 ? 1 - residual / sst : std::numeric_limits<double>::quiet_NaN();
  fit.rmse = std::sqrt(residual / (double)d.size());
  fit.dbh_min = *dmin;
  fit.dbh_max = *dmax;
  return fit;
}

}
}
