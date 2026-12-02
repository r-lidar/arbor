/**
 * @file allometry.cpp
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

#include "allometry.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <stdexcept>
#include <utility>

namespace arbor
{
namespace allometry
{

namespace
{
  // Chapman-Richards is inverted analytically up to this fraction of the asymptote, then extended
  // linearly with the slope at the transition, so that every height maps to a finite DBH
  constexpr double CR_TRANSITION = 35.5 / 36.03;

  size_t expected_coef(Family f)
  {
    switch (f)
    {
      case Family::power:            return 2;
      case Family::chapman_richards: return 3;
      case Family::table:            return 0;
    }
    return 0;
  }
}

Family family_from_string(const std::string& s)
{
  if (s == "power")            return Family::power;
  if (s == "chapman_richards") return Family::chapman_richards;
  if (s == "table")            return Family::table;
  throw std::invalid_argument("Unknown allometry family '" + s + "'. Expected power, chapman_richards or table");
}

std::string family_to_string(Family f)
{
  switch (f)
  {
    case Family::power:            return "power";
    case Family::chapman_richards: return "chapman_richards";
    case Family::table:            return "table";
  }
  return "";
}

Allometry::Allometry(std::string name, Family family, std::vector<double> coef, std::vector<double> dbh,
                     std::vector<double> height, std::string authors, std::string reference, std::string country)
{
  name_      = std::move(name);
  family_    = family;
  coef_      = std::move(coef);
  dbh_       = std::move(dbh);
  height_    = std::move(height);
  authors_   = std::move(authors);
  reference_ = std::move(reference);
  country_   = std::move(country);

  const std::string where = "Allometry '" + name_ + "': ";

  if (name_.empty())
    throw std::invalid_argument("Allometry with an empty name");

  if (coef_.size() != expected_coef(family_))
    throw std::invalid_argument(where + "family " + family_to_string(family_) + " expects " +
                                std::to_string(expected_coef(family_)) + " coefficients, got " + std::to_string(coef_.size()));

  for (double c : coef_)
  {
    if (!std::isfinite(c) || c <= 0)
      throw std::invalid_argument(where + "coefficients must be strictly positive");
  }

  if (family_ != Family::table)
  {
    if (!dbh_.empty() || !height_.empty())
      throw std::invalid_argument(where + "DBH and H are only used by the table family");
    return;
  }

  if (dbh_.size() != height_.size())
    throw std::invalid_argument(where + "DBH and H must have the same length");
  if (dbh_.size() < 2)
    throw std::invalid_argument(where + "a table needs at least 2 points");

  for (size_t i = 0 ; i < dbh_.size() ; i++)
  {
    if (!std::isfinite(dbh_[i]) || !std::isfinite(height_[i]) || dbh_[i] < 0 || height_[i] < 0)
      throw std::invalid_argument(where + "DBH and H must be finite and positive");
    if (i > 0 && (dbh_[i] <= dbh_[i-1] || height_[i] <= height_[i-1]))
      throw std::invalid_argument(where + "DBH and H must be strictly increasing");
  }

}

// Formulas and tables use DBH in cm, as in the original publications. The API uses meters.
double Allometry::H_vs_DBH(double dbh) const
{
  return H_vs_DBH_cm(dbh * 100.0);
}

double Allometry::DBH_vs_H(double H) const
{
  return DBH_cm_vs_H(H) / 100.0;
}

double Allometry::H_vs_DBH_cm(double dbh) const
{
  if (!(dbh > 0)) return 0;

  switch (family_)
  {
    case Family::power:
      return coef_[0] * std::pow(dbh, coef_[1]);

    case Family::chapman_richards:
      return coef_[0] * std::pow(1.0 - std::exp(-coef_[1] * dbh), coef_[2]);

    case Family::table:
      return table_H(dbh);
  }

  return 0;
}

double Allometry::DBH_cm_vs_H(double H) const
{
  if (!(H > 0)) return 0;

  switch (family_)
  {
    case Family::power:
      return std::pow(H / coef_[0], 1.0 / coef_[1]);

    case Family::chapman_richards:
    {
      const double a = coef_[0], b = coef_[1], c = coef_[2];
      auto inverse = [&](double h) { return -std::log(1.0 - std::pow(h / a, 1.0 / c)) / b; };

      const double H_tr = a * CR_TRANSITION;
      if (H < H_tr) return inverse(H);

      const double dbh_tr = inverse(H_tr);
      const double e = std::exp(-b * dbh_tr);
      const double dH_ddbh = a * c * std::pow(1.0 - e, c - 1.0) * b * e;
      return dbh_tr + (H - H_tr) / dH_ddbh;
    }

    case Family::table:
      return table_DBH(H);
  }

  return 0;
}

// Linear interpolation of y(x) in a strictly increasing table. Outside the table, linear extension with the
// first or last segment, and never negative.
static double interpolate(const std::vector<double>& x, const std::vector<double>& y, double v)
{
  const size_t n = x.size();

  size_t i;
  if (v <= x[0])          i = 0;
  else if (v >= x[n-1])   i = n - 2;
  else                    i = std::upper_bound(x.begin(), x.end(), v) - x.begin() - 1;

  const double t = (v - x[i]) / (x[i+1] - x[i]);
  return std::max(0.0, y[i] + t * (y[i+1] - y[i]));
}

double Allometry::table_H(double dbh) const
{
  return interpolate(dbh_, height_, dbh);
}

double Allometry::table_DBH(double H) const
{
  return interpolate(height_, dbh_, H);
}

// ---------------------------------------------------------------------------------------------------------------------

std::vector<Allometry> Database::models;

Allometry Database::get(const std::string& name)
{
  for (const auto& m : models)
  {
    if (m.name() == name) return m;
  }

  throw std::invalid_argument("Unknown allometry model name: " + name);
}

std::vector<std::string> Database::names()
{
  std::vector<std::string> out;
  for (const auto& m : models) out.push_back(m.name());
  return out;
}

std::vector<Database::Entry> Database::entries()
{
  std::vector<Entry> out;
  for (const auto& m : models) out.push_back({ m.name(), m.authors(), m.reference(), m.country() });
  return out;
}

void Database::add(const Allometry& model)
{
  for (auto& m : models)
  {
    if (m.name() == model.name())
    {
      m = model;
      return;
    }
  }

  models.push_back(model);
}

void Database::load(const std::string& path)
{
  std::ifstream in(path, std::ios::binary);
  if (!in) throw std::runtime_error("Cannot open allometry database '" + path + "'");

  // Parse everything before adding anything: an invalid file leaves the database untouched
  for (const auto& m : read_database(in, path)) add(m);
}

void Database::clear()
{
  models.clear();
}

}
}
