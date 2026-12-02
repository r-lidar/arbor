/**
 * @file allometry.h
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

#ifndef ARBOR_ALLOMETRY_H
#define ARBOR_ALLOMETRY_H

#include <istream>
#include <string>
#include <vector>

namespace arbor
{
  namespace allometry
  {
    // Height-diameter models. Coefficients and tables are expressed with DBH in cm and H in m, so that
    // they are identical to the original publications:
    //
    // power             H = a * DBH^b                       Coef: a b
    // chapman_richards  H = a * (1 - exp(-b * DBH))^c       Coef: a b c
    // table             linear interpolation between consecutive DBH (cm) / H (m) pairs
    //
    // H_vs_DBH() and DBH_vs_H() use meters for both DBH and H, like the rest of arbor.
    enum class Family { power, chapman_richards, table };

    Family      family_from_string(const std::string& s);
    std::string family_to_string(Family f);

    class Allometry
    {
    public:
      // Throws std::invalid_argument if the coefficients or the table are not valid for the family
      Allometry(std::string name,
                Family family,
                std::vector<double> coef,
                std::vector<double> dbh = {},
                std::vector<double> height = {},
                std::string authors = "",
                std::string reference = "",
                std::string country = "");

      double H_vs_DBH(double dbh) const;      // DBH (m) -> H (m)
      double DBH_vs_H(double H) const;        // H (m) -> DBH (m)
      double H_vs_DBH_cm(double dbh) const;   // DBH (cm) -> H (m)
      double DBH_cm_vs_H(double H) const;     // H (m) -> DBH (cm)

      const std::string&         name()      const { return name_; }
      Family                     family()    const { return family_; }
      const std::vector<double>& coef()      const { return coef_; }
      const std::vector<double>& dbh()       const { return dbh_; }      // cm
      const std::vector<double>& height()    const { return height_; }
      const std::string&         authors()   const { return authors_; }
      const std::string&         reference() const { return reference_; }
      const std::string&         country()   const { return country_; }

    private:
      double table_H(double dbh) const;
      double table_DBH(double H) const;

      std::string name_;
      Family family_;
      std::vector<double> coef_;
      std::vector<double> dbh_;
      std::vector<double> height_;
      std::string authors_;
      std::string reference_;
      std::string country_;
    };

    std::vector<Allometry> read_database(std::istream& in, const std::string& source = "<stream>");

    // Models available by name. A model added with an existing name replaces it.
    // The R package loads the shipped database in .onLoad. Other programs must call load().
    class Database
    {
    public:
      struct Entry
      {
        std::string name;
        std::string authors;
        std::string reference;
        std::string country;
      };

      static Allometry get(const std::string& name);
      static std::vector<std::string> names();
      static std::vector<Entry> entries();

      static void add(const Allometry& model);
      static void load(const std::string& path);
      static void clear();

    private:
      static std::vector<Allometry> models;
    };
  }
}

#endif // ARBOR_ALLOMETRY_H
