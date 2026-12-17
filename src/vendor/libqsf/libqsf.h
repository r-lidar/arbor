/**
 * @file libqsf.h
 * Project: Arbor
 *
 * MIT License
 *
 * Copyright (C) 2026 Jean-Romain Roussel (r-lidar) <info @ r-lidar.com>
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in all
 * copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 */

/*
 *  QSF is a small, standalone, text-only manifest format that indexes a
 *  collection of .qsm files - conceptually similar to a GDAL VRT mosaic.
 *
 *  The manifest only stores relative paths (and lightweight metadata such
 *  as id/name/bounding box) to the .qsm files. No tree data is duplicated.
 *
 *  A .qsf file is either:
 *    - a text manifest, with the .qsm files in a sibling 'qsm/' directory, or
 *    - an archive: a regular ZIP file with a .qsf extension that bundles
 *        mimetype        uncompressed first entry: "application/x-qsf+zip"
 *        index.qsf       the manifest
 *        qsm/<name>.qsm  the .qsm files referenced by the manifest
 *      Once extracted with any zip tool, 'index.qsf' is a regular manifest.
 *  The two are told apart by content (ZIP signature), not by extension.
 *
 *  Archives are read and written with miniz (#include "miniz/miniz.h"), so
 *  miniz.c must be compiled and linked along with libqsf.cpp.
 *
 *  libqsf never reads nor writes QSM data: the caller does it with its own
 *  .qsm reader/writer (e.g. libqsm), at the paths libqsf provides.
 *
 *  Write usage
 *
 *   libqsf::QSFwriter w("forest.qsf", true);           // true: zip archive
 *   w.set_software("Arbor");
 *   std::string f = w.qsm_path("tree_1.qsm");           // where to write the .qsm
 *   write_my_qsm(f);
 *   w.add_entry({w.relative_path(f), 1, "tree_1", true, xmin,ymin,zmin,xmax,ymax,zmax});
 *   w.write();                                          // manifest, then zip
 *
 *  Read usage
 *
 *   libqsf::QSFreader r("forest.qsf");                  // manifest or archive
 *   for (int i = 0; i < r.entry_count(); ++i)
 *     read_my_qsm(r.entry_path(i));                     // valid while 'r' exists
 *
 */

#ifndef LIBQSF_H
#define LIBQSF_H

#include <cstdint>
#include <string>
#include <vector>

#define LIBQSF_VERSION_MAJOR 1
#define LIBQSF_VERSION_MINOR 1

#define LIBQSF_STRINGIFY2(x) #x
#define LIBQSF_STRINGIFY(x) LIBQSF_STRINGIFY2(x)

#define LIBQSF_VERSION_STRING              \
LIBQSF_STRINGIFY(LIBQSF_VERSION_MAJOR) "." \
LIBQSF_STRINGIFY(LIBQSF_VERSION_MINOR)

namespace libqsf {

// ---------------------------------------------------------------------------
// One indexed QSM
// ---------------------------------------------------------------------------

struct QSFEntry
{
  std::string path;         // path to the .qsm file, relative to the .qsf file's own directory
  int32_t     id   = 0;
  std::string name;

  // Optional bounding box metadata (global coordinates), so callers can
  // inspect a forest's footprint without opening every referenced .qsm.
  bool   has_bbox = false;
  double xmin = 0.0, ymin = 0.0, zmin = 0.0;
  double xmax = 0.0, ymax = 0.0, zmax = 0.0;
};

// ---------------------------------------------------------------------------
// Header metadata
// ---------------------------------------------------------------------------

struct QSFheader
{
  uint8_t     version_major = LIBQSF_VERSION_MAJOR;
  uint8_t     version_minor = LIBQSF_VERSION_MINOR;
  std::string software;
  std::string created;
  std::string crs;
};

// True if 'filename' is a QSF archive (a ZIP file) rather than a text manifest.
bool is_archive(const std::string& filename);

// ---------------------------------------------------------------------------
// QSFwriter
// ---------------------------------------------------------------------------

class QSFwriter
{
public:
  explicit QSFwriter(const std::string& filename, bool archive = false);
  ~QSFwriter();
  QSFwriter(const QSFwriter&) = delete;
  QSFwriter& operator=(const QSFwriter&) = delete;

  std::string qsm_path(const std::string& qsm_filename) const;
  std::string relative_path(const std::string& path) const;

  void set_version_major(uint8_t v) noexcept             { header.version_major = v; }
  void set_version_minor(uint8_t v) noexcept             { header.version_minor = v; }
  void set_software      (const std::string& s) noexcept { header.software = s;  }
  void set_crs           (const std::string& c) noexcept { header.crs      = c;  }
  void add_entry(const QSFEntry& e) { entries_.push_back(e); }

  void write() const;

private:
  void write_manifest(const std::string& filename) const;
  void write_archive() const;

  std::string filename_;
  bool archive_;
  std::string root_;     // directory that holds the manifest and 'qsm/' (temporary for an archive)
  QSFheader header;
  std::vector<QSFEntry> entries_;
};

// ---------------------------------------------------------------------------
// QSFreader
// ---------------------------------------------------------------------------

class QSFreader
{
public:
  explicit QSFreader(const std::string& filename);
  ~QSFreader();
  QSFreader(const QSFreader&) = delete;
  QSFreader& operator=(const QSFreader&) = delete;

  bool               is_archive()        const noexcept { return !tmpdir_.empty();     }
  uint8_t            get_version_major() const noexcept { return header.version_major; }
  uint8_t            get_version_minor() const noexcept { return header.version_minor; }
  const std::string& get_software()      const noexcept { return header.software;      }
  const std::string& get_created()       const noexcept { return header.created;       }
  const std::string& get_crs()           const noexcept { return header.crs;           }

  int                entry_count()       const noexcept { return static_cast<int>(entries_.size()); }
  const QSFEntry&    entry(int i)        const          { return entries_.at(static_cast<std::size_t>(i)); }
  const std::vector<QSFEntry>& entries() const noexcept { return entries_; }

  std::string        entry_path(int i)   const;

private:
  void parse(const std::string& manifest);
  void extract();

  std::string filename_;
  std::string root_;     // directory the entry paths are relative to
  std::string tmpdir_;   // extraction directory of an archive, empty for a manifest
  QSFheader header;
  std::vector<QSFEntry> entries_;
};

} // namespace libqsf

#endif // LIBQSF_H
