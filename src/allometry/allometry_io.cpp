/**
 * @file allometry_io.cpp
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

#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

namespace arbor
{
namespace allometry
{

namespace
{
  struct Record
  {
    size_t line = 0;                           // first line of the record, for error messages
    std::map<std::string, std::string> fields;
    std::map<std::string, size_t> field_line;
  };

  std::string trim(const std::string& s)
  {
    const char* ws = " \t\r\n";
    size_t b = s.find_first_not_of(ws);
    if (b == std::string::npos) return "";
    size_t e = s.find_last_not_of(ws);
    return s.substr(b, e - b + 1);
  }

  [[noreturn]] void fail(const std::string& source, size_t line, const std::string& msg)
  {
    throw std::runtime_error(source + ":" + std::to_string(line) + ": " + msg);
  }

  std::vector<double> parse_numbers(const std::string& value, const std::string& source, size_t line, const std::string& key)
  {
    std::vector<double> out;
    std::istringstream iss(value);
    iss.imbue(std::locale::classic());

    std::string token;
    while (iss >> token)
    {
      std::istringstream ts(token);
      ts.imbue(std::locale::classic());
      double x;
      if (!(ts >> x) || !ts.eof())
        fail(source, line, "field '" + key + "' contains a non numeric value '" + token + "'");
      out.push_back(x);
    }

    return out;
  }

  Allometry build(const Record& r, const std::string& source)
  {
    auto get = [&](const std::string& key) -> std::string
    {
      auto it = r.fields.find(key);
      return it == r.fields.end() ? "" : it->second;
    };

    auto line_of = [&](const std::string& key)
    {
      auto it = r.field_line.find(key);
      return it == r.field_line.end() ? r.line : it->second;
    };

    auto numbers = [&](const std::string& key)
    {
      return parse_numbers(get(key), source, line_of(key), key);
    };

    std::string name = get("Name");
    if (name.empty()) fail(source, r.line, "record without 'Name'");

    if (get("Family").empty()) fail(source, r.line, "model '" + name + "' has no 'Family'");

    try
    {
      Family family = family_from_string(get("Family"));
      return Allometry(name, family, numbers("Coef"), numbers("DBH"), numbers("H"), get("Authors"), get("Reference"), get("Country"));
    }
    catch (const std::invalid_argument& e)
    {
      fail(source, r.line, e.what());
    }
  }
}

std::vector<Allometry> read_database(std::istream& in, const std::string& source)
{
  static const std::set<std::string> known = { "Name", "Family", "Coef", "DBH", "H", "Authors", "Reference", "Country" };

  std::vector<Allometry> out;
  std::set<std::string> seen;

  Record rec;
  std::string last_key;
  std::string line;
  size_t nline = 0;

  auto flush = [&]()
  {
    if (rec.fields.empty()) return;
    Allometry m = build(rec, source);
    if (!seen.insert(m.name()).second) fail(source, rec.line, "model '" + m.name() + "' is defined twice");
    out.push_back(std::move(m));
    rec = Record();
    last_key.clear();
  };

  while (std::getline(in, line))
  {
    nline++;

    // UTF-8 byte order mark
    if (nline == 1 && line.size() >= 3 && line.compare(0, 3, "\xEF\xBB\xBF") == 0) line.erase(0, 3);
    if (!line.empty() && line.back() == '\r') line.pop_back();

    if (trim(line).empty())
    {
      flush();
      continue;
    }

    if (line[0] == '#') continue;

    // Continuation of the previous field
    if (line[0] == ' ' || line[0] == '\t')
    {
      if (last_key.empty()) fail(source, nline, "continuation line without a field before it");
      rec.fields[last_key] += " " + trim(line);
      continue;
    }

    size_t p = line.find(':');
    if (p == std::string::npos) fail(source, nline, "expected 'Key: value'");

    std::string key = trim(line.substr(0, p));
    if (known.count(key) == 0) fail(source, nline, "unknown field '" + key + "'");
    if (rec.fields.count(key)) fail(source, nline, "field '" + key + "' is repeated");

    if (rec.fields.empty()) rec.line = nline;
    rec.fields[key] = trim(line.substr(p + 1));
    rec.field_line[key] = nline;
    last_key = key;
  }

  flush();

  if (in.bad()) throw std::runtime_error(source + ": read error");

  return out;
}

}
}
