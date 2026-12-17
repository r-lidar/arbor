/**
 * @file QSF.cpp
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

#include "QSF.h"
#include "libqsf.h"
#include "miniz/miniz.h"

#include <string>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <iterator>
#include <iomanip>
#include <stdexcept>
#include <cctype>
#include <vector>
#include <array>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <limits>
#include <algorithm>
#include <random>
#include <chrono>

namespace fs = std::filesystem;

namespace arbor::qsm {

static std::array<double,3> compute_face_normal(const std::array<double,3>& v0, const std::array<double,3>& v1, const std::array<double,3>& v2)
{
  double ux = v1[0] - v0[0];
  double uy = v1[1] - v0[1];
  double uz = v1[2] - v0[2];

  double vx = v2[0] - v0[0];
  double vy = v2[1] - v0[1];
  double vz = v2[2] - v0[2];

  double nx = uy * vz - uz * vy;
  double ny = uz * vx - ux * vz;
  double nz = ux * vy - uy * vx;

  double len = std::sqrt(nx*nx + ny*ny + nz*nz);
  if (len <= 0.0) return {0.0, 0.0, 0.0};
  return { nx / len, ny / len, nz / len };
}

void QSF::add_qsm(const QSM& q)
{
  if (q.nodes().size() <= 1) return;
  qsm_[q.id] = q;
}

void QSF::write(const std::string& path, const std::string& format, bool binary, bool archive) const
{
  if (path.empty())
    throw std::invalid_argument("QSF::write: output path is empty");

  if (format.empty())
    throw std::invalid_argument("QSF::write: format is empty");

  fs::path out_path(path);

  // Strip the leading '.' from the path's extension, if any.
  std::string ext = out_path.extension().string();
  if (!ext.empty() && ext.front() == '.')
    ext.erase(0, 1);

  // CASE 1: Single combined output file (.obj, .ply, .stl)
  bool is_single_file_target = !ext.empty() && ext == format && !fs::is_directory(out_path) && ext != "qsf";

  if (is_single_file_target)
  {
    if (format != "obj" && format != "ply" && format != "stl")
      throw std::invalid_argument("QSF::write: combined single-file output is only supported for 'obj', 'ply' and 'stl' formats, not '" + format + "'");

    fs::path parent = out_path.parent_path();
    if (!parent.empty() && !fs::exists(parent))
      fs::create_directories(parent);

    if (format == "obj")
      write_obj(out_path);
    else if (format == "ply")
      write_ply(out_path, binary);
    else
      write_stl(out_path, binary);

    return;
  }

  // CASE 2: Output path specifies a .qsf manifest file target
  bool is_qsf_file_target = (ext == "qsf" || format == "qsf") && !fs::is_directory(out_path);

  if (is_qsf_file_target)
  {
    fs::path manifest_path = out_path;
    if (manifest_path.extension() != ".qsf")
      manifest_path.replace_extension(".qsf");

    fs::path parent_dir = manifest_path.parent_path();
    if (!parent_dir.empty() && !fs::exists(parent_dir))
      fs::create_directories(parent_dir);

    if (archive)
      write_archive(manifest_path, binary);
    else
      write_manifest(manifest_path, binary);

    return;
  }

  // CASE 3: Legacy directory-based output (one file per QSM inside 'path/format/')
  fs::path base_dir(path);

  if (!fs::exists(base_dir))
  {
    fs::create_directories(base_dir);
  }
  else if (!fs::is_directory(base_dir))
  {
    throw std::runtime_error("QSF::write: path exists but is not a directory");
  }

  fs::path out_dir = base_dir / format;

  if (!fs::exists(out_dir))
    fs::create_directories(out_dir);

  std::unordered_map<int, fs::path> written_files;

  for (const auto& [key, qsm] : qsm_)
  {
    fs::path filename;
    if (qsm.name.empty())
      filename = out_dir / (std::to_string(qsm.id) + "." + format);
    else
      filename = out_dir / (qsm.name + "." + format);

    qsm.write(filename.string(), binary);
    written_files[key] = filename;
  }

  // A .qsm export additionally gets a sibling .qsf manifest
  if (format == "qsm")
  {
    fs::path manifest_dir = out_dir.parent_path();
    std::string manifest_name = manifest_dir.filename().string();
    if (manifest_name.empty())
      manifest_name = "forest";
    fs::path manifest_file = manifest_dir / (manifest_name + ".qsf");
    write_qsf(manifest_file, written_files);
  }
}

void QSF::write_manifest(const fs::path& manifest_path, bool binary) const
{
  // QSM files are placed in a 'qsm' subfolder relative to the manifest location
  fs::path parent_dir = manifest_path.parent_path();
  fs::path qsm_dir = (parent_dir.empty() ? fs::path(".") : parent_dir) / "qsm";
  if (!fs::exists(qsm_dir))
    fs::create_directories(qsm_dir);

  std::unordered_map<int, fs::path> written_files;
  for (const auto& [key, qsm] : qsm_)
  {
    fs::path filename;
    if (qsm.name.empty())
      filename = qsm_dir / (std::to_string(qsm.id) + ".qsm");
    else
      filename = qsm_dir / (qsm.name + ".qsm");

    qsm.write(filename.string(), binary);
    written_files[key] = filename;
  }

  // Write the manifest at the specified .qsf path
  write_qsf(manifest_path, written_files);
}

void QSF::write_obj(const fs::path& file) const
{
  std::ofstream out(file);
  if (!out.is_open()) throw std::runtime_error("Cannot open OBJ file.");

  out << std::fixed << std::setprecision(3);

  int vertex_offset = 0;

  for (const auto& [key, qsm] : qsm_)
  {
    std::vector<std::array<double,3>> vertices;
    std::vector<std::array<int,3>> faces;
    std::vector<int> node_ids;

    qsm.tmesh(vertices, faces, node_ids);

    // Each QSM is its own named object
    std::string label = qsm.name.empty() ? std::to_string(qsm.id) : qsm.name;
    for (auto& c : label)
      if (std::isspace(static_cast<unsigned char>(c))) c = '_';
    out << "o " << label << "\n";

    // Write vertices
    for (auto &v : vertices)
      out << "v " << v[0] << " " << v[1] << " " << v[2] << "\n";

    // Write faces (OBJ uses 1-based indices)
    for (auto &f : faces)
      out << "f " << (f[0] + 1 + vertex_offset) << " " << (f[1] + 1 + vertex_offset) << " " << (f[2] + 1 + vertex_offset) << "\n";

    vertex_offset += static_cast<int>(vertices.size());
  }
}

void QSF::write_ply(const fs::path& file, bool binary) const
{
  struct Group
  {
    int id;
    std::string label;
    std::vector<std::array<double,3>> vertices;
    std::vector<std::array<int,3>> faces;
  };

  std::vector<Group> groups;
  groups.reserve(qsm_.size());

  size_t total_vertices = 0;
  size_t total_faces = 0;

  for (const auto& [key, qsm] : qsm_)
  {
    Group g;
    g.id = qsm.id;
    g.label = qsm.name.empty() ? std::to_string(qsm.id) : qsm.name;

    std::vector<int> node_ids;
    qsm.tmesh(g.vertices, g.faces, node_ids);

    total_vertices += g.vertices.size();
    total_faces += g.faces.size();
    groups.push_back(std::move(g));
  }

  if (binary)
  {
    std::ofstream out(file, std::ios::binary);
    if (!out.is_open()) throw std::runtime_error("Cannot open PLY file.");

    // header
    out << "ply\n";
    out << "format binary_little_endian 1.0\n";
    // one short comment per QSM keeps every group identifiable by id/name
    for (const auto& g : groups)
      out << "comment qsm " << g.id << " " << g.label << "\n";
    out << "element vertex " << total_vertices << "\n";
    out << "property double x\n";
    out << "property double y\n";
    out << "property double z\n";
    out << "element face " << total_faces << "\n";
    out << "property list uchar int vertex_indices\n";
    out << "property int qsm_id\n";
    out << "end_header\n";

    // write vertices
    for (const auto& g : groups)
    {
      for (auto &v : g.vertices)
      {
        out.write(reinterpret_cast<const char*>(&v[0]), sizeof(double));
        out.write(reinterpret_cast<const char*>(&v[1]), sizeof(double));
        out.write(reinterpret_cast<const char*>(&v[2]), sizeof(double));
      }
    }

    // write faces
    int vertex_offset = 0;
    for (const auto& g : groups)
    {
      for (auto &f : g.faces)
      {
        unsigned char nverts = 3; // triangle
        int a = f[0] + vertex_offset;
        int b = f[1] + vertex_offset;
        int c = f[2] + vertex_offset;
        out.write(reinterpret_cast<const char*>(&nverts), sizeof(unsigned char));
        out.write(reinterpret_cast<const char*>(&a), sizeof(int));
        out.write(reinterpret_cast<const char*>(&b), sizeof(int));
        out.write(reinterpret_cast<const char*>(&c), sizeof(int));
        out.write(reinterpret_cast<const char*>(&g.id), sizeof(int));
      }
      vertex_offset += static_cast<int>(g.vertices.size());
    }
  }
  else
  {
    std::ofstream out(file);
    if (!out.is_open()) throw std::runtime_error("Cannot open PLY file.");

    // header
    out << "ply\n";
    out << "format ascii 1.0\n";
    for (const auto& g : groups)
      out << "comment qsm " << g.id << " " << g.label << "\n";
    out << "element vertex " << total_vertices << "\n";
    out << "property double x\n";
    out << "property double y\n";
    out << "property double z\n";
    out << "element face " << total_faces << "\n";
    out << "property list uchar int vertex_indices\n";
    out << "property int qsm_id\n";
    out << "end_header\n";

    // write vertices
    for (const auto& g : groups)
      for (auto &v : g.vertices)
        out << std::fixed << std::setprecision(3) << v[0] << " " << v[1] << " " << v[2] << "\n";

    // write faces
    int vertex_offset = 0;
    for (const auto& g : groups)
    {
      for (auto &f : g.faces)
        out << "3 " << (f[0] + vertex_offset) << " " << (f[1] + vertex_offset) << " " << (f[2] + vertex_offset) << " " << g.id << "\n";
      vertex_offset += static_cast<int>(g.vertices.size());
    }
  }
}

void QSF::write_stl(const fs::path& file, bool binary) const
{
  struct Group
  {
    int id;
    std::string label;
    std::vector<std::array<double,3>> vertices;
    std::vector<std::array<int,3>> faces;
  };

  std::vector<Group> groups;
  groups.reserve(qsm_.size());

  for (const auto& [key, qsm] : qsm_)
  {
    Group g;
    g.id = qsm.id;
    g.label = qsm.name.empty() ? std::to_string(qsm.id) : qsm.name;

    std::vector<int> node_ids;
    qsm.tmesh(g.vertices, g.faces, node_ids);

    groups.push_back(std::move(g));
  }

  // STL is float-only and has no notion of geographic coordinates, so the
  // scene needs to be brought close to the origin. Unlike the single-QSM
  // writer, each tree can't be offset by its own root here: doing so would
  // collapse every tree onto (0,0,0) and make them all overlap once merged
  // into one file. Instead a single offset is computed once for the whole
  // scene - the centroid of every QSM's root node - and applied uniformly,
  // so trees keep their true positions relative to one another.
  double xoffset = 0.0, yoffset = 0.0, zoffset = 0.0;
  {
    double sx = 0.0, sy = 0.0, sz = 0.0;
    int n = 0;

    for (const auto& [key, qsm] : qsm_)
    {
      for (const auto& [nid, node] : qsm.nodes())
      {
        if (qsm.incoming_edges(nid).empty()) // root node
        {
          sx += node.x;
          sy += node.y;
          sz += node.z;
          ++n;
          break;
        }
      }
    }

    if (n > 0)
    {
      xoffset = sx / n;
      yoffset = sy / n;
      zoffset = sz / n;
    }
  }

  if (binary)
  {
    // Binary STL has no concept of multiple named solids or groups: it is
    // a flat header + triangle count + triangle list, with nothing to tag
    // a triangle as belonging to a particular QSM. All QSMs are therefore
    // merged here into a single, unnamed mesh. If keeping trees separate
    // and identifiable matters, use ASCII STL (binary = FALSE), or the
    // combined OBJ ('o' objects) / PLY ('qsm_id' property) writers instead.
    size_t total_faces = 0;
    for (const auto& g : groups)
      total_faces += g.faces.size();

    std::ofstream out(file, std::ios::binary);
    if (!out.is_open()) throw std::runtime_error("Cannot open STL file for writing: " + file.string());

    char header[80] = {};
    std::memcpy(header, "QSF binary STL (merged, unnamed)", 33);
    out.write(header, 80);

    uint32_t tri_count = static_cast<uint32_t>(total_faces);
    out.write(reinterpret_cast<const char*>(&tri_count), 4);

    for (const auto& g : groups)
    {
      for (const auto& f : g.faces)
      {
        const auto& v0 = g.vertices[f[0]];
        const auto& v1 = g.vertices[f[1]];
        const auto& v2 = g.vertices[f[2]];

        auto n = compute_face_normal(v0, v1, v2);
        float nf[3] = { float(n[0]), float(n[1]), float(n[2]) };
        out.write(reinterpret_cast<const char*>(nf), sizeof(nf));

        float fcoords[9] = {
          float(v0[0]-xoffset), float(v0[1]-yoffset), float(v0[2]-zoffset),
          float(v1[0]-xoffset), float(v1[1]-yoffset), float(v1[2]-zoffset),
          float(v2[0]-xoffset), float(v2[1]-yoffset), float(v2[2]-zoffset)
        };
        out.write(reinterpret_cast<const char*>(fcoords), sizeof(fcoords));

        uint16_t attr = 0;
        out.write(reinterpret_cast<const char*>(&attr), 2);
      }
    }
  }
  else
  {
    // ASCII STL: the format itself doesn't standardize multiple objects,
    // but the widely used convention is to concatenate several
    // "solid <name> ... endsolid <name>" blocks, one per object - mirroring
    // the 'o <name>' grouping used for OBJ. This keeps every QSM
    // distinguishable by name, but support for multiple solids in one file
    // is inconsistent across software: some readers import each block as a
    // separate named object, others only read the first block, and others
    // silently merge everything into one mesh. Check your target software
    // if this distinction matters.
    std::ofstream out(file);
    if (!out.is_open()) throw std::runtime_error("Cannot open STL file for writing: " + file.string());

    for (const auto& g : groups)
    {
      std::string label = g.label;
      for (auto& c : label)
        if (std::isspace(static_cast<unsigned char>(c))) c = '_';

      out << "solid " << label << "\n";
      for (const auto& f : g.faces)
      {
        const auto& v0 = g.vertices[f[0]];
        const auto& v1 = g.vertices[f[1]];
        const auto& v2 = g.vertices[f[2]];

        auto n = compute_face_normal(v0, v1, v2);
        out << "  facet normal " << n[0] << " " << n[1] << " " << n[2] << "\n";
        out << "    outer loop\n";
        out << "      vertex " << v0[0]-xoffset << " " << v0[1]-yoffset << " " << v0[2]-zoffset << "\n";
        out << "      vertex " << v1[0]-xoffset << " " << v1[1]-yoffset << " " << v1[2]-zoffset << "\n";
        out << "      vertex " << v2[0]-xoffset << " " << v2[1]-yoffset << " " << v2[2]-zoffset << "\n";
        out << "    endloop\n";
        out << "  endfacet\n";
      }
      out << "endsolid " << label << "\n";
    }
  }
}

void QSF::write_qsf(const fs::path& manifest_file, const std::unordered_map<int, fs::path>& written_files) const
{
  fs::path manifest_dir = manifest_file.parent_path();
  fs::path rel_base = manifest_dir.empty() ? fs::path(".") : manifest_dir;

  libqsf::QSFwriter writer(manifest_file.string());
  writer.set_software("Arbor");
  writer.set_kind(libqsf::QSFKind::VIRTUAL);

  for (const auto& [key, qsm] : qsm_)
  {
    auto it = written_files.find(key);
    if (it == written_files.end()) continue; // should not happen

    libqsf::QSFEntry entry;
    entry.path = fs::relative(it->second, rel_base).string();
    entry.id   = qsm.id;
    entry.name = qsm.name;

    if (!qsm.nodes().empty())
    {
      const auto& bb = qsm.bbox();
      entry.has_bbox = true;
      entry.xmin = bb[0]; entry.ymin = bb[1]; entry.zmin = bb[2];
      entry.xmax = bb[3]; entry.ymax = bb[4]; entry.zmax = bb[5];
    }

    writer.add_entry(entry);
  }

  writer.write();
}

// ---------------------------------------------------------------------------
// QSF archive
//
// An archived .qsf is a plain ZIP file with a custom extension. It holds the
// exact same layout a manifest-based write produces, so it can be unzipped
// and used as is:
//
//   mimetype     uncompressed first entry: "application/x-qsf+zip"
//   index.qsf    the manifest (always this name, at the root)
//   qsm/*.qsm    the QSM files referenced by the manifest
//
// Writing produces that layout in a temporary directory with the regular
// manifest writer and zips it. Reading unzips into a temporary directory and
// reads 'index.qsf' with the regular manifest reader.
// ---------------------------------------------------------------------------

static const char* QSF_ARCHIVE_MIMETYPE = "application/x-qsf+zip";
static const char* QSF_ARCHIVE_MANIFEST = "index.qsf";

namespace {

// Temporary directory removed on scope exit, including when an exception is thrown.
struct TempDir
{
  fs::path path;

  TempDir()
  {
    std::random_device rd;
    std::mt19937_64 gen(rd() ^ static_cast<uint64_t>(std::chrono::steady_clock::now().time_since_epoch().count()));
    fs::path base = fs::temp_directory_path();

    for (int attempt = 0; attempt < 100; ++attempt)
    {
      std::ostringstream name;
      name << "arbor-qsf-" << std::hex << gen();
      fs::path candidate = base / name.str();
      if (fs::create_directory(candidate)) { path = candidate; return; }
    }

    throw std::runtime_error("QSF: cannot create a temporary directory in " + base.string());
  }

  ~TempDir()
  {
    std::error_code ec;
    fs::remove_all(path, ec);
  }

  TempDir(const TempDir&) = delete;
  TempDir& operator=(const TempDir&) = delete;
};

// miniz I/O goes through std::fstream rather than miniz's own fopen() so
// that non-ASCII paths work on Windows (fs::path handles the conversion).
size_t zip_write_callback(void* opaque, mz_uint64 ofs, const void* buf, size_t n)
{
  auto* out = static_cast<std::fstream*>(opaque);
  out->seekp(static_cast<std::streamoff>(ofs));
  out->write(static_cast<const char*>(buf), static_cast<std::streamsize>(n));
  return out->good() ? n : 0;
}

size_t zip_read_callback(void* opaque, mz_uint64 ofs, void* buf, size_t n)
{
  auto* in = static_cast<std::ifstream*>(opaque);
  in->clear();
  in->seekg(static_cast<std::streamoff>(ofs));
  in->read(static_cast<char*>(buf), static_cast<std::streamsize>(n));
  return static_cast<size_t>(in->gcount());
}

size_t file_write_callback(void* opaque, mz_uint64 /*ofs*/, const void* buf, size_t n)
{
  // miniz extracts an entry sequentially, so offsets can be ignored.
  auto* out = static_cast<std::ofstream*>(opaque);
  out->write(static_cast<const char*>(buf), static_cast<std::streamsize>(n));
  return out->good() ? n : 0;
}

std::string zip_error(mz_zip_archive& zip)
{
  return mz_zip_get_error_string(mz_zip_get_last_error(&zip));
}

std::vector<char> read_file(const fs::path& file)
{
  std::ifstream in(file, std::ios::binary);
  if (!in.is_open()) throw std::runtime_error("QSF: cannot open " + file.string());
  return std::vector<char>(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
}

// Entry names come from the archive, so refuse anything that could escape
// the extraction directory (absolute paths, '..', drive letters).
bool is_safe_entry_name(const std::string& name)
{
  if (name.empty() || name.front() == '/' || name.front() == '\\') return false;
  if (name.find(':') != std::string::npos) return false;

  fs::path p(name);
  for (const auto& part : p)
    if (part == "..") return false;

  return true;
}

} // anonymous namespace

bool QSF::is_archive(const std::string& path)
{
  std::ifstream in(fs::path(path), std::ios::binary);
  if (!in.is_open()) return false;

  char magic[4] = {0, 0, 0, 0};
  in.read(magic, 4);
  return in.gcount() == 4 && magic[0] == 'P' && magic[1] == 'K' && magic[2] == '\x03' && magic[3] == '\x04';
}

void QSF::write_archive(const fs::path& archive_path, bool binary) const
{
  // 1. Build the regular manifest + qsm/ layout in a temporary directory
  TempDir tmp;
  fs::path manifest = tmp.path / QSF_ARCHIVE_MANIFEST;
  write_manifest(manifest, binary);

  // Sorted list of the qsm files, for a reproducible archive
  std::vector<fs::path> qsm_files;
  fs::path qsm_dir = tmp.path / "qsm";
  if (fs::exists(qsm_dir))
    for (const auto& entry : fs::directory_iterator(qsm_dir))
      if (entry.is_regular_file()) qsm_files.push_back(entry.path());
  std::sort(qsm_files.begin(), qsm_files.end());

  // 2. Zip it
  std::fstream out(archive_path, std::ios::in | std::ios::out | std::ios::binary | std::ios::trunc);
  if (!out.is_open()) throw std::runtime_error("QSF::write: cannot open " + archive_path.string() + " for writing");

  mz_zip_archive zip;
  mz_zip_zero_struct(&zip);
  zip.m_pWrite = zip_write_callback;
  zip.m_pIO_opaque = &out;

  // zip64 is always on so that very large forests (> 65535 trees or > 4 GB) never fail
  if (!mz_zip_writer_init_v2(&zip, 0, MZ_ZIP_FLAG_WRITE_ZIP64))
    throw std::runtime_error("QSF::write: cannot initialize archive: " + zip_error(zip));

  try
  {
    auto add = [&](const std::string& name, const void* data, size_t size, mz_uint level)
    {
      if (!mz_zip_writer_add_mem(&zip, name.c_str(), data, size, level))
        throw std::runtime_error("QSF::write: cannot add '" + name + "' to archive: " + zip_error(zip));
    };

    add("mimetype", QSF_ARCHIVE_MIMETYPE, std::strlen(QSF_ARCHIVE_MIMETYPE), MZ_NO_COMPRESSION);

    std::vector<char> buf = read_file(manifest);
    add(QSF_ARCHIVE_MANIFEST, buf.data(), buf.size(), MZ_DEFAULT_LEVEL);

    for (const auto& file : qsm_files)
    {
      buf = read_file(file);
      std::string name = fs::relative(file, tmp.path).generic_string();
      add(name, buf.data(), buf.size(), MZ_DEFAULT_LEVEL);
    }

    if (!mz_zip_writer_finalize_archive(&zip))
      throw std::runtime_error("QSF::write: cannot finalize archive: " + zip_error(zip));
  }
  catch (...)
  {
    mz_zip_writer_end(&zip);
    out.close();
    std::error_code ec;
    fs::remove(archive_path, ec);
    throw;
  }

  mz_zip_writer_end(&zip);
}

QSF QSF::read_archive(const std::string& path)
{
  fs::path archive_path(path);

  std::ifstream in(archive_path, std::ios::binary | std::ios::ate);
  if (!in.is_open()) throw std::runtime_error("QSF::read: cannot open " + path);
  mz_uint64 size = static_cast<mz_uint64>(in.tellg());

  mz_zip_archive zip;
  mz_zip_zero_struct(&zip);
  zip.m_pRead = zip_read_callback;
  zip.m_pIO_opaque = &in;

  if (!mz_zip_reader_init(&zip, size, 0))
    throw std::runtime_error("QSF::read: " + path + " is not a valid QSF archive: " + zip_error(zip));

  TempDir tmp;
  bool has_manifest = false;

  try
  {
    mz_uint n = mz_zip_reader_get_num_files(&zip);
    for (mz_uint i = 0; i < n; ++i)
    {
      mz_zip_archive_file_stat st;
      if (!mz_zip_reader_file_stat(&zip, i, &st))
        throw std::runtime_error("QSF::read: corrupted archive " + path + ": " + zip_error(zip));

      std::string name = st.m_filename;
      if (st.m_is_directory || name == "mimetype") continue;

      if (!is_safe_entry_name(name))
        throw std::runtime_error("QSF::read: invalid entry name '" + name + "' in archive " + path);

      if (name == QSF_ARCHIVE_MANIFEST) has_manifest = true;

      fs::path target = tmp.path / fs::path(name);
      fs::create_directories(target.parent_path());

      std::ofstream out(target, std::ios::binary);
      if (!out.is_open())
        throw std::runtime_error("QSF::read: cannot extract '" + name + "' from archive " + path);

      if (!mz_zip_reader_extract_to_callback(&zip, i, file_write_callback, &out, 0))
        throw std::runtime_error("QSF::read: cannot extract '" + name + "' from archive " + path + ": " + zip_error(zip));
    }
  }
  catch (...)
  {
    mz_zip_reader_end(&zip);
    throw;
  }

  mz_zip_reader_end(&zip);

  if (!has_manifest)
    throw std::runtime_error(std::string("QSF::read: archive ") + path + " has no '" + QSF_ARCHIVE_MANIFEST + "' manifest");

  return read((tmp.path / QSF_ARCHIVE_MANIFEST).string());
}

QSF QSF::read(const std::string& path)
{
  fs::path manifest_file(path);

  if (!fs::exists(manifest_file))
    throw std::runtime_error("QSF::read: file not found: " + path);

  // A .qsf is either a text manifest or a ZIP archive bundling a manifest
  // and its .qsm files. Tell them apart by content, not by extension.
  if (is_archive(path))
    return read_archive(path);

  libqsf::QSFreader reader(manifest_file.string());

  // KIND dispatch. libqsf::QSFreader already refuses to parse an EMBEDDED
  // manifest's entries, but the check is repeated here (defensively, and to
  // keep the branch structure explicit and easy to extend once an EMBEDDED
  // reader is implemented).
  QSF result;

  if (reader.get_kind() == libqsf::QSFKind::VIRTUAL)
  {
    fs::path manifest_dir = manifest_file.parent_path();

    for (const auto& entry : reader.entries())
    {
      fs::path qsm_file = manifest_dir / entry.path;

      if (!fs::exists(qsm_file))
        throw std::runtime_error("QSF::read: referenced .qsm file not found: " + qsm_file.string() + " (from manifest " + path + ")");

      QSM qsm;
      qsm.read(qsm_file.string());

      // The manifest's id/name take precedence over whatever the .qsm file
      // itself stores, since the manifest is the authoritative index.
      qsm.id = entry.id;
      if (!entry.name.empty())
        qsm.name = entry.name;

      result.add_qsm(qsm);
    }
  }
  else if (reader.get_kind() == libqsf::QSFKind::EMBEDDED)
  {
    // Reserved for a future fully self-contained QSF variant. libqsf already
    // throws while parsing an EMBEDDED manifest's body, so this branch is
    // effectively unreachable today; it is kept to make the intended
    // extension point explicit.
    throw std::runtime_error("QSF::read: KIND EMBEDDED is not yet supported.");
  }
  else
  {
    throw std::runtime_error("QSF::read: unsupported manifest KIND.");
  }

  return result;
}

}