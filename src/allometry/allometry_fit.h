/**
 * @file allometry_fit.h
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

#ifndef ARBOR_ALLOMETRY_FIT_H
#define ARBOR_ALLOMETRY_FIT_H

#include <optional>
#include <vector>

namespace arbor
{
  namespace allometry
  {
    // A power law y = a * DBH^b fitted on measured trees
    struct PowerFit
    {
      enum class Method { nls, log_log };

      double a = 0;
      double b = 0;
      double r2 = 0;        // 1 - SSE/SST on the original scale (NaN if every y is equal)
      double rmse = 0;      // sqrt(SSE/n), unit of y
      int n = 0;            // trees used
      double dbh_min = 0;   // range of the fitted DBH, cm
      double dbh_max = 0;
      double predict(double dbh) const; // DBH (m)

      Method method = Method::nls;
    };

    // Fits y = a * (100 * dbh)^b by non-linear least squares (Levenberg-Marquardt), starting from the log-log linear
    // regression, which is kept when the iterations do not converge (method tells which). Pairs that are not finite
    // and strictly positive are ignored. dbh in meters.
    // Returns nothing with fewer than 3 valid pairs or fewer than 2 distinct DBH.
    std::optional<PowerFit> fit_power(const std::vector<double>& dbh, const std::vector<double>& y);
  }
}

#endif // ARBOR_ALLOMETRY_FIT_H
