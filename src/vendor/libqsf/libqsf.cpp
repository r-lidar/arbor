/**
 * @file libqsf.cpp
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

#include "libqsf.h"
#include "miniz/miniz.h"

#include <fstream>
#include <sstream>
#include <iomanip>
#include <stdexcept>
#include <ctime>
#include <cstring>
#include <chrono>
#include <random>
#include <algorithm>
#include <iterator>
#include <filesystem>

namespace fs = std::filesystem;

namespace libqsf {

namespace {

std::string utc_timestamp();
std::vector<std::string> split_line(const std::string& line, std::size_t ntokens);

// ---------------------------------------------------------------------------
// Archive helpers
// (helpers are defined at the end of the file)
// ---------------------------------------------------------------------------

const char* ARCHIVE_MIMETYPE = "application/x-qsf+zip";
const char* ARCHIVE_MANIFEST = "index.qsf";
const char* QSM_DIR          = "qsm";

std::string make_temp_dir();
void remove_dir(const std::string& dir);
size_t zip_write_callback(void* opaque, mz_uint64 ofs, const void* buf, size_t n);
size_t zip_read_callback(void* opaque, mz_uint64 ofs, void* buf, size_t n);
size_t file_write_callback(void* opaque, mz_uint64 /*ofs*/, const void* buf, size_t n);
std::string zip_error(mz_zip_archive& zip);
std::vector<char> read_file(const fs::path& file);
bool is_safe_entry_name(const std::string& name);

}

// ===========================================================================
// QSFwriter
// ===========================================================================

QSFwriter::QSFwriter(const std::string& filename, bool archive) : filename_(filename), archive_(archive)
{
  if (archive_)
  {
    root_ = make_temp_dir();
  }
  else
  {
    fs::path parent = fs::path(filename_).parent_path();
    root_ = (parent.empty() ? fs::path(".") : parent).string();
  }
}

QSFwriter::~QSFwriter()
{
  if (archive_) remove_dir(root_);
}

std::string QSFwriter::qsm_path(const std::string& qsm_filename) const
{
  fs::path dir = fs::path(root_) / QSM_DIR;
  fs::create_directories(dir);
  return (dir / qsm_filename).string();
}

std::string QSFwriter::relative_path(const std::string& path) const
{
  return fs::relative(fs::path(path), fs::path(root_)).generic_string();
}

void QSFwriter::write() const
{
  if (archive_)
    write_archive();
  else
    write_manifest(filename_);
}

void QSFwriter::write_archive() const
{
  // The manifest goes next to the staged qsm/ directory, then everything is zipped
  fs::path manifest = fs::path(root_) / ARCHIVE_MANIFEST;
  write_manifest(manifest.string());

  // Sorted list of the staged files, for a reproducible archive
  std::vector<fs::path> qsm_files;
  fs::path qsm_dir = fs::path(root_) / QSM_DIR;
  if (fs::exists(qsm_dir))
  {
    for (const auto& entry : fs::directory_iterator(qsm_dir))
    {
      if (entry.is_regular_file()) 
      {
        qsm_files.push_back(entry.path());
      }
    }
  }
  std::sort(qsm_files.begin(), qsm_files.end());

  std::fstream out(fs::path(filename_), std::ios::in | std::ios::out | std::ios::binary | std::ios::trunc);
  if (!out.is_open())
    throw std::runtime_error("libqsf: cannot open file for writing: " + filename_);

  mz_zip_archive zip;
  mz_zip_zero_struct(&zip);
  zip.m_pWrite = zip_write_callback;
  zip.m_pIO_opaque = &out;

  // zip64 is always on so that very large forests (> 65535 trees or > 4 GB) never fail
  if (!mz_zip_writer_init_v2(&zip, 0, MZ_ZIP_FLAG_WRITE_ZIP64))
    throw std::runtime_error("libqsf: cannot initialize archive " + filename_ + ": " + zip_error(zip));

  try
  {
    auto add = [&](const std::string& name, const void* data, size_t size, mz_uint level)
    {
      if (!mz_zip_writer_add_mem(&zip, name.c_str(), data, size, level))
        throw std::runtime_error("libqsf: cannot add '" + name + "' to archive " + filename_ + ": " + zip_error(zip));
    };

    add("mimetype", ARCHIVE_MIMETYPE, std::strlen(ARCHIVE_MIMETYPE), MZ_NO_COMPRESSION);

    std::vector<char> buf = read_file(manifest);
    add(ARCHIVE_MANIFEST, buf.data(), buf.size(), MZ_DEFAULT_LEVEL);

    for (const auto& file : qsm_files)
    {
      buf = read_file(file);
      add(relative_path(file.string()), buf.data(), buf.size(), MZ_DEFAULT_LEVEL);
    }

    if (!mz_zip_writer_finalize_archive(&zip))
      throw std::runtime_error("libqsf: cannot finalize archive " + filename_ + ": " + zip_error(zip));
  }
  catch (...)
  {
    mz_zip_writer_end(&zip);
    out.close();
    std::error_code ec;
    fs::remove(fs::path(filename_), ec);
    throw;
  }

  mz_zip_writer_end(&zip);
}

void QSFwriter::write_manifest(const std::string& filename) const
{
  std::ofstream out{fs::path(filename)};
  if (!out.is_open())
    throw std::runtime_error("libqsf: cannot open file for writing: " + filename);

  const std::string created = header.created.empty() ? utc_timestamp() : header.created;

  out << "# QSF Manifest Format\n";
  out << "SIGNATURE QSFM\n";
  out << "VERSION "  << std::to_string(header.version_major) << "." << std::to_string(header.version_minor) << "\n";
  if (!header.software.empty())
    out << "SOFTWARE " << header.software << "\n";
  out << "CREATED "  << created << "\n";
  if (!header.crs.empty())
    out << "CRS "      << header.crs << "\n";
  out << "COUNT "    << entries_.size() << "\n";

  out << std::fixed << std::setprecision(4);
  for (const QSFEntry& e : entries_)
  {
    out << "ENTRY " << e.path << " " << e.id << " " << (e.has_bbox ? 1 : 0) << " "
        << e.xmin << " " << e.ymin << " " << e.zmin << " "
        << e.xmax << " " << e.ymax << " " << e.zmax << " "
        << (e.name.empty() ? "-" : e.name) << "\n";
  }
  out << "END\n";

  if (!out)
    throw std::runtime_error("libqsf: I/O error while writing: " + filename);
}

// ===========================================================================
// QSFreader
// ===========================================================================

QSFreader::QSFreader(const std::string& filename) : filename_(filename)
{
  if (!libqsf::is_archive(filename_))
  {
    fs::path parent = fs::path(filename_).parent_path();
    root_ = (parent.empty() ? fs::path(".") : parent).string();
    parse(filename_);
    return;
  }

  // The destructor does not run if the constructor throws: clean up here
  tmpdir_ = make_temp_dir();
  root_ = tmpdir_;
  try
  {
    extract();
    parse((fs::path(root_) / ARCHIVE_MANIFEST).string());
  }
  catch (...)
  {
    remove_dir(tmpdir_);
    throw;
  }
}

QSFreader::~QSFreader()
{
  remove_dir(tmpdir_);
}

std::string QSFreader::entry_path(int i) const
{
  return (fs::path(root_) / entry(i).path).string();
}

void QSFreader::extract()
{
  std::ifstream in(fs::path(filename_), std::ios::binary | std::ios::ate);
  if (!in.is_open())
    throw std::runtime_error("libqsf: cannot open file for reading: " + filename_);
  mz_uint64 size = static_cast<mz_uint64>(in.tellg());

  mz_zip_archive zip;
  mz_zip_zero_struct(&zip);
  zip.m_pRead = zip_read_callback;
  zip.m_pIO_opaque = &in;

  if (!mz_zip_reader_init(&zip, size, 0))
    throw std::runtime_error("libqsf: " + filename_ + " is not a valid QSF archive: " + zip_error(zip));

  bool has_manifest = false;

  try
  {
    mz_uint n = mz_zip_reader_get_num_files(&zip);
    for (mz_uint i = 0; i < n; ++i)
    {
      mz_zip_archive_file_stat st;
      if (!mz_zip_reader_file_stat(&zip, i, &st))
        throw std::runtime_error("libqsf: corrupted archive " + filename_ + ": " + zip_error(zip));

      std::string name = st.m_filename;
      if (st.m_is_directory || name == "mimetype") continue;

      if (!is_safe_entry_name(name))
        throw std::runtime_error("libqsf: invalid entry name '" + name + "' in archive " + filename_);

      if (name == ARCHIVE_MANIFEST) has_manifest = true;

      fs::path target = fs::path(root_) / fs::path(name);
      fs::create_directories(target.parent_path());

      std::ofstream out(target, std::ios::binary);
      if (!out.is_open())
        throw std::runtime_error("libqsf: cannot extract '" + name + "' from archive " + filename_);

      if (!mz_zip_reader_extract_to_callback(&zip, i, file_write_callback, &out, 0))
        throw std::runtime_error("libqsf: cannot extract '" + name + "' from archive " + filename_ + ": " + zip_error(zip));
    }
  }
  catch (...)
  {
    mz_zip_reader_end(&zip);
    throw;
  }

  mz_zip_reader_end(&zip);

  if (!has_manifest)
    throw std::runtime_error("libqsf: archive " + filename_ + " has no '" + ARCHIVE_MANIFEST + "' manifest");
}

void QSFreader::parse(const std::string& manifest)
{
  std::ifstream in(fs::path(manifest), std::ios::binary);
  if (!in.is_open())
    throw std::runtime_error("libqsf: cannot open file for reading: " + manifest);

  bool signature_seen = false;
  bool end_seen        = false;
  std::string line;

  while (std::getline(in, line))
  {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    if (line.empty() || line[0] == '#') continue;

    const auto        sp  = line.find(' ');
    const std::string key = (sp == std::string::npos) ? line          : line.substr(0, sp);
    const std::string val = (sp == std::string::npos) ? std::string{} : line.substr(sp + 1);

    if (key == "END")
    {
      end_seen = true;
      break;
    }
    else if (key == "SIGNATURE")
    {
      if (val != "QSFM")
        throw std::runtime_error("libqsf: invalid SIGNATURE '" + val + "', expected 'QSFM'.");
      signature_seen = true;
    }
    else if (key == "VERSION")
    {
      const std::size_t dot = val.find('.');
      if (dot == std::string::npos)
        throw std::runtime_error("libqsf: invalid VERSION format: " + val);

      try
      {
        header.version_major = static_cast<uint8_t>(std::stoi(val.substr(0, dot)));
        header.version_minor = static_cast<uint8_t>(std::stoi(val.substr(dot + 1)));
      }
      catch (const std::exception&)
      {
        throw std::runtime_error("libqsf: invalid VERSION number: " + val);
      }

      if (header.version_major != 1)
        throw std::runtime_error("libqsf: unsupported major VERSION " + std::to_string(header.version_major) + ". This reader supports major version 1 only.");
    }
    else if (key == "KIND")     { /* written by libqsf 1.0, always VIRTUAL: ignored */ }
    else if (key == "SOFTWARE") { header.software = val; }
    else if (key == "CREATED")  { header.created  = val; }
    else if (key == "CRS")      { header.crs      = val; }
    else if (key == "COUNT")    { /* informational only; entries are counted as parsed */ }
    else if (key == "ENTRY")
    {
      // ENTRY <path> <id> <has_bbox> <xmin> <ymin> <zmin> <xmax> <ymax> <zmax> <name...>
      // 9 fixed fields, then the remainder of the line is the (possibly
      // space-containing) name, hence a 10-token split.
      std::vector<std::string> tok = split_line(val, 10);
      if (tok.size() < 10)
        throw std::runtime_error("libqsf: malformed ENTRY line: " + line);

      QSFEntry e;
      e.path     = tok[0];
      e.id       = std::stoi(tok[1]);
      e.has_bbox = std::stoi(tok[2]) != 0;
      e.xmin     = std::stod(tok[3]);
      e.ymin     = std::stod(tok[4]);
      e.zmin     = std::stod(tok[5]);
      e.xmax     = std::stod(tok[6]);
      e.ymax     = std::stod(tok[7]);
      e.zmax     = std::stod(tok[8]);
      e.name     = (tok[9] == "-") ? std::string{} : tok[9];

      entries_.push_back(std::move(e));
    }
    else
    {
      // Unknown keys are ignored for forward compatibility.
    }
  }

  if (!signature_seen)
    throw std::runtime_error("libqsf: mandatory SIGNATURE key not found in header.");

  if (!end_seen)
    throw std::runtime_error("libqsf: 'END' sentinel not found.");
}

// ---------------------------------------------------------------------------
// Archive helpers
// ---------------------------------------------------------------------------

namespace {

std::string utc_timestamp()
{
  char buf[32] = "unknown";
  const std::time_t t   = std::time(nullptr);
  std::tm* const    gmt = std::gmtime(&t);
  if (gmt) std::strftime(buf, sizeof(buf), "%Y-%m-%dT%H:%M:%SZ", gmt);
  return buf;
}

// Splits a whitespace-separated line into 'ntokens' tokens, with the last
// token containing the remainder of the line (so names may contain spaces).
std::vector<std::string> split_line(const std::string& line, std::size_t ntokens)
{
  std::vector<std::string> tokens;
  std::size_t pos = 0;

  while (tokens.size() + 1 < ntokens)
  {
    while (pos < line.size() && line[pos] == ' ') ++pos;
    std::size_t next = line.find(' ', pos);
    if (next == std::string::npos)
    {
      tokens.push_back(line.substr(pos));
      pos = line.size();
      break;
    }
    tokens.push_back(line.substr(pos, next - pos));
    pos = next;
  }

  while (pos < line.size() && line[pos] == ' ') ++pos;
  tokens.push_back(line.substr(pos));

  return tokens;
}

std::string make_temp_dir()
{
  std::random_device rd;
  std::mt19937_64 gen(rd() ^ static_cast<uint64_t>(std::chrono::steady_clock::now().time_since_epoch().count()));
  fs::path base = fs::temp_directory_path();

  for (int attempt = 0; attempt < 100; ++attempt)
  {
    std::ostringstream name;
    name << "libqsf-" << std::hex << gen();
    fs::path candidate = base / name.str();
    if (fs::create_directory(candidate)) return candidate.string();
  }

  throw std::runtime_error("libqsf: cannot create a temporary directory in " + base.string());
}

void remove_dir(const std::string& dir)
{
  if (dir.empty()) return;
  std::error_code ec;
  fs::remove_all(dir, ec);
}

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
  if (!in.is_open()) throw std::runtime_error("libqsf: cannot open " + file.string());
  return std::vector<char>(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
}

// Entry names come from the archive, so refuse anything that could escape
// the extraction directory (absolute paths, '..', drive letters).
bool is_safe_entry_name(const std::string& name)
{
  if (name.empty() || name.front() == '/' || name.front() == '\\') return false;
  if (name.find(':') != std::string::npos) return false;

  for (const auto& part : fs::path(name))
    if (part == "..") return false;

  return true;
}

} // anonymous namespace

bool is_archive(const std::string& filename)
{
  std::ifstream in(fs::path(filename), std::ios::binary);
  if (!in.is_open()) return false;

  char magic[4] = {0, 0, 0, 0};
  in.read(magic, 4);
  return in.gcount() == 4 && magic[0] == 'P' && magic[1] == 'K' && magic[2] == '\x03' && magic[3] == '\x04';
}

} // namespace libqsf
