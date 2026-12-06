#ifndef POINTCLOUDBASE_H
#define POINTCLOUDBASE_H

#include <cmath>
#include <cstdint>
#include <memory>
#include <vector>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <random>
#include <algorithm>
#include <array>
#include <iterator>
#include <limits>

#include "nanoflann.h"
#include "Polygon.h"
#include "PointCloudAttr.h"
#include "progress.h"

inline void hcl_to_rgb(float h, float c, float l, uint8_t* R, uint8_t* G, uint8_t* B)
{
  // 1. Convert HCL to CIELAB
  float h_rad = h * M_PI / 180.0f;
  float L = l;
  float a = std::cos(h_rad) * c;
  float b = std::sin(h_rad) * c;

  // 2. Convert CIELAB to XYZ
  auto f_inv = [](float t)
  {
    return (t > 6.0f/29.0f) ? (t * t * t) : (3.0f * (6.0f/29.0f) * (6.0f/29.0f) * (t - 4.0f/29.0f));
  };

  float y = (L + 16.0f) / 116.0f;
  float x = y + a / 500.0f;
  float z = y - b / 200.0f;

  // Scale by D65 white point
  x = 0.95047f * f_inv(x);
  y = 1.00000f * f_inv(y);
  z = 1.08883f * f_inv(z);

  // 3. Convert XYZ to Linear RGB
  float r_lin =  3.2406f * x - 1.5372f * y - 0.4986f * z;
  float g_lin = -0.9689f * x + 1.8758f * y + 0.0415f * z;
  float b_lin =  0.0557f * x - 0.2040f * y + 1.0570f * z;

  // 4. Gamma correction (sRGB) and Clamping
  auto gamma = [](float val)
  {
    val = std::max(0.0f, std::min(1.0f, val));
    return (val <= 0.0031308f) ? (12.92f * val) : (1.055f * std::pow(val, 1.0f/2.4f) - 0.055f);
  };

  *R = gamma(r_lin)*255;
  *G = gamma(g_lin)*255;
  *B = gamma(b_lin)*255;
}

// The color of a tree: a function of its id only (the generator is seeded with the id), so that a given id always gets
// the same color within a build (std::uniform_real_distribution may differ between standard libraries).
inline std::array<uint8_t, 3> tree_color(int id)
{
  std::mt19937 gen(static_cast<uint32_t>(id));
  std::uniform_real_distribution<float> dist_h(0.0f, 360.0f);
  std::uniform_real_distribution<float> dist_c(42.0f, 98.0f);
  std::uniform_real_distribution<float> dist_l(40.0f, 90.0f);

  // Drawn in this order (h, c, l): function arguments have no guaranteed evaluation order
  const float h = dist_h(gen);
  const float c = dist_c(gen);
  const float l = dist_l(gen);

  std::array<uint8_t, 3> rgb;
  hcl_to_rgb(h, c, l, &rgb[0], &rgb[1], &rgb[2]);
  return rgb;
}

// Helpers of spatial_sort()
namespace spatial_sort_detail
{
  // Sorts [first, last) in place, the two sides of each partition by two OpenMP tasks
  template <typename It>
  void parallel_sort(It first, It last, int depth)
  {
    using T = typename std::iterator_traits<It>::value_type;
    const auto n = last - first;
    if (n < 100000 || depth == 0)
    {
      std::sort(first, last);
      return;
    }

    // Median of three: [first, mid1) < pivot, [mid1, mid2) == pivot, [mid2, last) > pivot
    const T a = first[0], b = first[n / 2], c = last[-1];
    const T pivot = std::max(std::min(a, b), std::min(std::max(a, b), c));
    It mid1 = std::partition(first, last, [&pivot](const T& v) { return v < pivot; });
    It mid2 = std::partition(mid1, last, [&pivot](const T& v) { return !(pivot < v); });

    #pragma omp task firstprivate(first, mid1, depth)
    parallel_sort(first, mid1, depth - 1);
    parallel_sort(mid2, last, depth - 1);
    #pragma omp taskwait
  }

  template <typename T>
  void gather(T* values, const std::vector<uint32_t>& source)
  {
    const size_t n = source.size();
    std::unique_ptr<T[]> moved(new T[n]);

    #pragma omp parallel for
    for (size_t j = 0; j < n; ++j)
      moved[j] = values[source[j]];

    std::copy(moved.get(), moved.get() + n, values);
  }
}

// ============================================================================
// DECLARATIONS (Interface)
// ============================================================================

// CRTP design pattern. BasePointCloud provides a common interface and implements
// functions that can operate on the derived class through compile-time polymorphism.
// The base class does not know the memory layout of the derived class, which is
// defined by the inherited classes.
//
// PointCloudDataFrame maps directly onto the memory of an R data.frame to integrate
// with an R package. PointCloudDefault manages its own memory layout and is used
// by ArborStudio.
template <typename Derived> class ScopedPartition;

template <typename Derived>
class BasePointCloud
{
  friend class ScopedPartition<Derived>;

  using KDTree = nanoflann::KDTreeSingleIndexAdaptor<nanoflann::L2_Simple_Adaptor<double, Derived>, Derived, 3>;

protected:
  size_t n_points = 0;
  mutable std::unique_ptr<KDTree> kdtree;

  // 0. Default constructor
  BasePointCloud() = default;
  virtual ~BasePointCloud() = default;

  // 1. Custom Copy Constructor
  BasePointCloud(const BasePointCloud& other) : n_points(other.n_points), kdtree(nullptr) {}

  // 2. Custom Copy Assignment Operator
  BasePointCloud& operator=(const BasePointCloud& other) {
    if (this != &other) {
      n_points = other.n_points;
      kdtree = nullptr;
    }
    return *this;
  }

  // 3. Default Move Semantics (Transfers the unique_ptr safely)
  BasePointCloud(BasePointCloud&&) noexcept = default;
  BasePointCloud& operator=(BasePointCloud&&) noexcept = default;

  // Needed for ScopedPartition
  virtual void swap_points(size_t i, size_t j) = 0;

  // Needed for spatial_sort()
  virtual void reorder_points(const std::vector<uint32_t>& source) = 0;

public:
  enum class UserData : uint8_t
  {
    TREE       = 0,
    LOW        = 1,
    UNDERSTORY = 2,
    BUFFER     = 3
  };

  // For nanoflann
  template <class BBOX>
  bool kdtree_get_bbox(BBOX&) const;
  inline size_t kdtree_get_point_count() const;

  // Generic
  // Number of points. Inside a ScopedPartition: the points kept by the partition only
  inline size_t size() const;

  void build_index() const;
  size_t kdtree_memory() const { return kdtree ? kdtree->usedMemory(*kdtree) : 0; }

  void knn(const double* query, int k, std::vector<unsigned int>& indices, std::vector<double>& sqdist) const;
  void radius_search(const double* query, double radius, std::vector<unsigned int>& indices, std::vector<double>& sqdist) const;
  void remap_treeid(int from, int to);

  // Whether the point is a candidate for the segmentation: never classified (0), unclassified (1) or
  // vegetation (3, 4, 5). Noise, buildings, water, wires... are never processed. Without classification,
  // every point is a candidate.
  inline bool is_processable(size_t i) const
  {
    const Derived& self = static_cast<const Derived&>(*this);
    if (!self.has_class()) return true;
    const int c = self.get_classification(i);
    return c == 0 || c == 1 || (c >= 3 && c <= 5);
  }

  // Reorders the points in place along a Morton (Z-order) curve so that points close in space are also close in
  // memory (cache locality, faster kd-tree build and knn). Every attribute follows its point. Deterministic: ties
  // keep the original order, whatever the number of threads. Temporary memory: 20 bytes per point at the peak (the
  // keys), then 4 bytes per point and a copy of one attribute. Not inside a ScopedPartition.
  void spatial_sort();

  // Copies the attributes of keep that are present
  Derived subset(const std::vector<bool>& mask, Attr keep = Attr::All) const;
  Derived subset_by_treeid(int tid) const;

  std::vector<unsigned int> find_points_by_tree_id(int tid) const;
  std::vector<unsigned int> find_context_points_by_tree_id(int tid, float r = 0.1, bool exclude_tree = false) const;


  void colorize_trees(bool darken_foliage = false);


  void flag_small_trees(double max_height);
  void flag_buffer(double buffer, const Derived* seeds = nullptr);
  void flag_buffer(const arbor::utils::Polygon& polygon, const Derived* seeds = nullptr);

  void transfer_attributes(Derived& target, Attr attributes, double max_distance, int k = 1) const;

private:
  struct Root { int treeid; double x, y; };
  std::vector<Root> compute_roots(const Derived* seeds) const;
};

// Same algorithm as R's mean() for doubles (long double accumulation + correction pass) so results
// are bit-identical to the former R implementation
template <typename Get>
inline double r_mean(size_t n, Get get)
{
  long double s = 0.0;
  for (size_t i = 0; i < n; ++i) s += get(i);
  s /= n;
  if (std::isfinite(static_cast<double>(s)))
  {
    long double t = 0.0;
    for (size_t i = 0; i < n; ++i) t += (get(i) - s);
    s += t / n;
  }
  return static_cast<double>(s);
}

template <typename Derived>
template <class BBOX>
bool BasePointCloud<Derived>::kdtree_get_bbox(BBOX&) const
{
  return false;
}

template <typename Derived>
inline size_t BasePointCloud<Derived>::kdtree_get_point_count() const
{
  return size();
}

template <typename Derived>
inline size_t BasePointCloud<Derived>::size() const
{
  return n_points;
}

template <typename Derived>
void BasePointCloud<Derived>::build_index() const
{
  if (kdtree) return;
  const Derived& self = static_cast<const Derived&>(*this);
  // Assigned once built: buildIndex() throws arbor::Cancelled on cancellation
  auto tree = std::make_unique<KDTree>(3, self, nanoflann::KDTreeSingleIndexAdaptorParams(10, nanoflann::KDTreeSingleIndexAdaptorFlags::SkipInitialBuildIndex));
  tree->buildIndex();
  kdtree = std::move(tree);
}

template <typename Derived>
void BasePointCloud<Derived>::knn(const double* query, int k, std::vector<unsigned int>& indices, std::vector<double>& sqdist) const
{
  if (!kdtree) build_index();

  indices.clear();
  sqdist.clear();

  if (k <= 0) return;

  indices.resize(k);
  sqdist.resize(k);

  nanoflann::KNNResultSet<double, unsigned int> resultSet(k);
  resultSet.init(indices.data(), sqdist.data());

  nanoflann::SearchParameters params;
  params.eps = 0.0f;
  params.sorted = false;

  kdtree->findNeighbors(resultSet, query, params);
}

template <typename Derived>
void BasePointCloud<Derived>::radius_search(const double* query, double radius, std::vector<unsigned int>& indices, std::vector<double>& sqdist) const
{
  if (!kdtree) build_index();

  indices.clear();
  sqdist.clear();

  if (radius <= 0.0) return;

  double radius_sq = radius * radius;

  std::vector<nanoflann::ResultItem<unsigned int, double>> ret_matches;

  nanoflann::SearchParameters params;
  params.eps = 0.0f;
  params.sorted = false;

  // Note: nanoflann natively expects the squared search radius
  const size_t nMatches = kdtree->radiusSearch(query, radius_sq, ret_matches, params);

  indices.reserve(nMatches);
  sqdist.reserve(nMatches);

  for (size_t i = 0; i < nMatches; ++i)
  {
    indices.push_back(ret_matches[i].first);
    sqdist.push_back(ret_matches[i].second);
  }
}

template <typename Derived>
Derived BasePointCloud<Derived>::subset(const std::vector<bool>& mask, Attr keep) const
{
  const Derived& self = static_cast<const Derived&>(*this);
  if (mask.size() != self.size())
    throw std::runtime_error("subset mask size mismatch: expected " + std::to_string(self.size()) + " but got " + std::to_string(mask.size()));

  std::vector<unsigned int> indices;
  indices.reserve(mask.size() / 10); // 10 % heuristic is arbitrary
  for (size_t i = 0; i < mask.size(); ++i)
  {
    if (mask[i]) indices.push_back(static_cast<unsigned int>(i));
  }

  if (indices.size() == self.size() && !any(self.attributes() & ~keep)) return self;
  return self.subset(indices, keep);
}

template <typename Derived>
Derived BasePointCloud<Derived>::subset_by_treeid(int tid) const
{
  const Derived& self = static_cast<const Derived&>(*this);

  return self.subset(find_points_by_tree_id(tid));
}

template <typename Derived>
std::vector<unsigned int> BasePointCloud<Derived>::find_points_by_tree_id(int tid) const
{
  const Derived& self = static_cast<const Derived&>(*this);

  std::vector<unsigned int> keep;
  for (size_t i = 0 ; i < self.size() ; i++)
  {
    if (self.get_treeid(i) == tid)
      keep.push_back(i);
  }

  return keep;
}

template <typename Derived>
void BasePointCloud<Derived>::spatial_sort()
{
  Derived& self = static_cast<Derived&>(*this);
  const size_t n = self.size();
  if (n < 2) return;

  arbor::Task task("Spatial sort", {1, 3, 4});
  task.step("Preparing the sort");

  // --- Bounding box ---
  double xmin = self.get_x(0), ymin = self.get_y(0), zmin = self.get_z(0);
  double xmax = xmin, ymax = ymin, zmax = zmin;
  #pragma omp parallel for reduction(min:xmin, ymin, zmin) reduction(max:xmax, ymax, zmax)
  for (size_t i = 1; i < n; ++i)
  {
    xmin = std::min(xmin, self.get_x(i)); xmax = std::max(xmax, self.get_x(i));
    ymin = std::min(ymin, self.get_y(i)); ymax = std::max(ymax, self.get_y(i));
    zmin = std::min(zmin, self.get_z(i)); zmax = std::max(zmax, self.get_z(i));
  }

  // --- Morton key: 21 bits per axis, same scale on the three axes (cubic cells) ---
  const double extent = std::max({xmax - xmin, ymax - ymin, zmax - zmin});
  const double cells = static_cast<double>((1u << 21) - 1);
  const double scale = extent > 0 ? cells / extent : 0;

  // Spreads the 21 low bits of v so that two zero bits separate each of them.
  auto spread = [](uint64_t v)
  {
    v &= 0x1fffff;
    v = (v | v << 32) & 0x1f00000000ffffULL;
    v = (v | v << 16) & 0x1f0000ff0000ffULL;
    v = (v | v << 8)  & 0x100f00f00f00f00fULL;
    v = (v | v << 4)  & 0x10c30c30c30c30c3ULL;
    v = (v | v << 2)  & 0x1249249249249249ULL;
    return v;
  };

  // order[j] = (key, index of the point that goes to position j)
  std::vector<std::pair<uint64_t, uint32_t>> order(n);
  #pragma omp parallel for
  for (size_t i = 0; i < n; ++i)
  {
    const uint64_t ix = static_cast<uint64_t>((self.get_x(i) - xmin) * scale);
    const uint64_t iy = static_cast<uint64_t>((self.get_y(i) - ymin) * scale);
    const uint64_t iz = static_cast<uint64_t>((self.get_z(i) - zmin) * scale);
    order[i] = { spread(ix) | (spread(iy) << 1) | (spread(iz) << 2), static_cast<uint32_t>(i) };
  }

  // --- Sort ---
  // Pairs compare by key then index: a total order, the same result on every platform and with any number of threads
  task.step("Sorting the points");
  #pragma omp parallel
  #pragma omp single nowait
  spatial_sort_detail::parallel_sort(order.begin(), order.end(), 32);

  // Only the indices are kept: the keys are freed before the attributes are rearranged
  std::vector<uint32_t> source(n);
  #pragma omp parallel for
  for (size_t j = 0; j < n; ++j)
    source[j] = order[j].second;
  std::vector<std::pair<uint64_t, uint32_t>>().swap(order);

  // --- Apply the permutation, one attribute at a time ---
  task.step("Reordering the points");
  reorder_points(source);

  kdtree.reset();
}

template <typename Derived>
void BasePointCloud<Derived>::remap_treeid(int from, int to)
{
  Derived& self = static_cast<Derived&>(*this);

  if (from == to) return;

  if (!self.has_treeid())
    throw std::runtime_error("No treeID in this point cloud");

  for (size_t i = 0; i < self.size(); ++i)
  {
    if (self.get_treeid(i) == from)
    {
      self.set_treeid(i, to);
    }
  }
}

template <typename Derived>
void BasePointCloud<Derived>::colorize_trees(bool darken_foliage)
{
  Derived& self = static_cast<Derived&>(*this);

  if (!self.has_red() || !self.has_green() || !self.has_blue())
    throw std::runtime_error("RGB memory not allocated");

  if (!self.has_treeid())
    throw std::runtime_error("No treeID in this point cloud");

  if (!self.has_foliage())
    darken_foliage = false;

  if (self.size() == 0) return;

  std::unordered_map<int, std::array<uint8_t, 3>> color_cache; // tree_color() once per tree
  const float darken_factor = 0.7f;

  for (size_t i = 0; i < self.size(); ++i)
  {
    int id = self.get_treeid(i);
    if (id <= 0) continue;

    auto [it, inserted] = color_cache.try_emplace(id);
    if (inserted)
    {
      it->second = tree_color(id);
    }

    std::array<uint8_t, 3> color = it->second;

    // Abstracted wood/foliage check
    if (darken_foliage && !self.is_wood(i))
    {
      for (uint8_t &channel : color) channel *= darken_factor;
    }

    // Unified assignment
    self.set_color(i, color[0], color[1], color[2]);
  }
}

template <typename Derived>
std::vector<unsigned int> BasePointCloud<Derived>::find_context_points_by_tree_id(int tid, float r, bool exclude_tree) const
{
  const Derived& self = static_cast<const Derived&>(*this);

  // Find all points belonging to the target tree
  std::vector<unsigned int> target_indices = self.find_points_by_tree_id(tid);

  if (target_indices.empty())
  {
    throw std::runtime_error("Requested tree ID is not part of the point cloud");
  }

  self.build_index();

  std::unordered_set<int> contact_tree_ids;

  std::vector<unsigned int> ret_index;
  std::vector<double> out_dist_sqr;
  for (size_t target_idx : target_indices)
  {
    double q[3];
    self.get_point(target_idx, q);

    self.radius_search(q, r, ret_index, out_dist_sqr);

    for (size_t j = 0; j < ret_index.size(); ++j)
    {
      size_t neighbor_idx = ret_index[j];
      int neighbor_tree_id = self.get_treeid(neighbor_idx);

      if (neighbor_tree_id > 0 && neighbor_tree_id < std::numeric_limits<int>::max() && neighbor_tree_id != tid)
      {
        contact_tree_ids.insert(neighbor_tree_id);
      }
    }
  }

  if (!exclude_tree)
  {
    contact_tree_ids.insert(tid);
  }

  std::vector<unsigned int> result;

  for (size_t i = 0 ; i < self.size() ; i++)
  {
    int tid = self.get_treeid(i);
    if (contact_tree_ids.count(tid) > 0)
      result.push_back(static_cast<unsigned int>(i));
  }

  std::sort(result.begin(), result.end());

  return result;
}

template <typename Derived>
void BasePointCloud<Derived>::flag_small_trees(double max_height)
{
  Derived& self = static_cast<Derived&>(*this);

  if (!self.has_treeid()) throw std::runtime_error("No treeID in this point cloud");
  if (!self.has_hag()) throw std::runtime_error("No hag in this point cloud");
  if (!self.has_userdata()) throw std::runtime_error("No UserData in this point cloud");

  // Height range of each tree. NaN hag are ignored
  struct Range { double min, max; };
  std::unordered_map<int, Range> ranges;
  constexpr double inf = std::numeric_limits<double>::infinity();

  for (size_t i = 0; i < self.size(); ++i)
  {
    int id = self.get_treeid(i);
    if (id <= 0) continue;

    double h = self.get_hag(i);
    if (std::isnan(h)) continue;
    auto [it, inserted] = ranges.try_emplace(id, Range{inf, -inf});
    Range& r = it->second;
    r.min = std::min(r.min, h);
    r.max = std::max(r.max, h);
  }

  std::unordered_set<int> keep;
  for (const auto& [id, r] : ranges)
  {
    if (r.max > max_height && r.min < max_height) keep.insert(id);
  }

  constexpr int NA = std::numeric_limits<int>::min();
  const int TREE = static_cast<int>(UserData::TREE);
  const int LOW = static_cast<int>(UserData::LOW);
  const int UNDERSTORY = static_cast<int>(UserData::UNDERSTORY);
  const int BUFFER = static_cast<int>(UserData::BUFFER);

  // BUFFER takes precedence over UNDERSTORY and is never overwritten
  for (size_t i = 0; i < self.size(); ++i)
  {
    int ud = self.get_userdata(i);
    if (ud == NA || ud == BUFFER) continue;
    if (ud == UNDERSTORY) ud = TREE;
    if (ud != LOW && keep.count(self.get_treeid(i)) == 0) ud = UNDERSTORY;
    self.set_userdata(i, ud);
  }
}

template <typename Derived>
std::vector<typename BasePointCloud<Derived>::Root> BasePointCloud<Derived>::compute_roots(const Derived* seeds) const
{
  const Derived& self = static_cast<const Derived&>(*this);
  std::vector<Root> roots;

  if (seeds)
  {
    if (!seeds->has_treeid()) throw std::runtime_error("No treeID in the seeds");

    // Mean position of the seeds of each tree
    std::unordered_map<int, std::vector<unsigned int>> groups;
    for (size_t i = 0; i < seeds->size(); ++i)
    {
      int id = seeds->get_treeid(i);
      if (id > 0) groups[id].push_back(static_cast<unsigned int>(i));
    }

    for (const auto& group : groups)
    {
      // Named reference: clang < 16 cannot capture a structured binding in a lambda
      const std::vector<unsigned int>& idx = group.second;
      double x = r_mean(idx.size(), [&](size_t k) { return seeds->get_x(idx[k]); });
      double y = r_mean(idx.size(), [&](size_t k) { return seeds->get_y(idx[k]); });
      roots.push_back({group.first, x, y});
    }
  }
  else
  {
    // Mean position of the 100 lowest points of each tree. Points are ordered by Z then by index
    // (stable sort) and NaN are last (same as R's order())
    constexpr size_t nmax = 100;
    constexpr size_t nmin = 10;

    // Z is stored with the index to avoid a cache miss when comparing to the top of the heap
    struct Item { double z; unsigned int i; };
    auto before = [](const Item& a, const Item& b)
    {
      bool na = std::isnan(a.z);
      bool nb = std::isnan(b.z);
      if (na != nb) return nb;
      if (!na && a.z != b.z) return a.z < b.z;
      return a.i < b.i;
    };

    // Max-heap of the nmax lowest points of each tree
    struct Group { size_t n = 0; std::vector<Item> heap; };
    std::unordered_map<int, Group> groups;
    for (size_t i = 0; i < self.size(); ++i)
    {
      int id = self.get_treeid(i);
      if (id <= 0) continue;

      Group& g = groups[id];
      g.n++;
      Item item{self.get_z(i), static_cast<unsigned int>(i)};
      if (g.heap.size() < nmax)
      {
        g.heap.push_back(item);
        std::push_heap(g.heap.begin(), g.heap.end(), before);
      }
      else if (before(item, g.heap.front()))
      {
        std::pop_heap(g.heap.begin(), g.heap.end(), before);
        g.heap.back() = item;
        std::push_heap(g.heap.begin(), g.heap.end(), before);
      }
    }

    for (auto& [id, g] : groups)
    {
      if (g.n < nmin) continue;
      std::sort_heap(g.heap.begin(), g.heap.end(), before);
      const std::vector<Item>& h = g.heap;
      double x = r_mean(h.size(), [&](size_t k) { return self.get_x(h[k].i); });
      double y = r_mean(h.size(), [&](size_t k) { return self.get_y(h[k].i); });
      roots.push_back({id, x, y});
    }
  }

  roots.erase(std::remove_if(roots.begin(), roots.end(), [](const Root& r) { return !std::isfinite(r.x) || !std::isfinite(r.y); }), roots.end());
  return roots;
}

template <typename Derived>
void BasePointCloud<Derived>::flag_buffer(const arbor::utils::Polygon& polygon, const Derived* seeds)
{
  Derived& self = static_cast<Derived&>(*this);

  if (!self.has_treeid()) throw std::runtime_error("No treeID in this point cloud");
  if (!self.has_userdata()) throw std::runtime_error("No UserData in this point cloud");

  std::unordered_set<int> rooted;
  std::unordered_set<int> keep;
  for (const Root& r : compute_roots(seeds))
  {
    rooted.insert(r.treeid);
    if (polygon.point_in_polygon(r.x, r.y)) keep.insert(r.treeid);
  }

  constexpr int NA = std::numeric_limits<int>::min();
  const int TREE = static_cast<int>(UserData::TREE);
  const int LOW = static_cast<int>(UserData::LOW);
  const int BUFFER = static_cast<int>(UserData::BUFFER);

  // LOW points are never flagged. Trees are flagged according to their root. Unsegmented points and
  // points of trees without a root (no seed, or too few points) are flagged according to their own
  // position. BUFFER overrides UNDERSTORY
  for (size_t i = 0; i < self.size(); ++i)
  {
    int ud = self.get_userdata(i);
    if (ud == NA || ud == LOW) continue;
    if (ud == BUFFER) ud = TREE;
    int id = self.get_treeid(i);
    bool inside = rooted.count(id) ? keep.count(id) > 0 : polygon.point_in_polygon(self.get_x(i), self.get_y(i));
    if (!inside) ud = BUFFER;
    self.set_userdata(i, ud);
  }
}

template <typename Derived>
void BasePointCloud<Derived>::flag_buffer(double buffer, const Derived* seeds)
{
  const Derived& self = static_cast<const Derived&>(*this);

  if (buffer > 0) throw std::invalid_argument("'buffer' must be negative");

  arbor::utils::Polygon hull = arbor::utils::Polygon::convex_hull(self.size(), [&](size_t i) { return self.get_x(i); }, [&](size_t i) { return self.get_y(i); });
  flag_buffer(hull.shrink(-buffer), seeds);
}

template <typename Derived>
void BasePointCloud<Derived>::transfer_attributes(Derived& target, Attr attributes, double max_distance, int k) const
{
  const Derived& self = static_cast<const Derived&>(*this);

  constexpr Attr transferable = Attr::TreeID | Attr::Foliage | Attr::UserData | Attr::Classification | Attr::HAG;
  if (any(attributes & ~transferable)) throw std::invalid_argument("Only treeID, foliage, UserData, Classification and hag can be transferred");
  if (!self.has(attributes)) throw std::invalid_argument("The source point cloud lacks attributes to transfer: " + describe(attributes & ~self.attributes()));
  if (!target.has(attributes)) throw std::invalid_argument("The target point cloud lacks attributes to transfer: " + describe(attributes & ~target.attributes()));
  if (k < 1) throw std::invalid_argument("k must be >= 1");
  if (self.size() == 0) throw std::invalid_argument("The source point cloud is empty");

  const bool treeid         = any(attributes & Attr::TreeID);
  const bool foliage        = any(attributes & Attr::Foliage);
  const bool userdata       = any(attributes & Attr::UserData);
  const bool classification = any(attributes & Attr::Classification);
  const bool hag            = any(attributes & Attr::HAG);

  // Labels of a point with no neighbor within max_distance: no tree, leaves, unclassified
  constexpr int no_tree      = 0;
  constexpr int leaves       = 1;
  constexpr int unclassified = 1;
  const int     low          = static_cast<int>(UserData::LOW);

  const size_t       n          = target.size();
  const unsigned int kk         = static_cast<unsigned int>(std::min<size_t>(k, self.size()));
  const double       max_sqdist = max_distance * max_distance;

  self.build_index(); // before the parallel region: knn() builds it on demand

  arbor::Counter counter("Transfer attributes", n);

  #pragma omp parallel
  {
    std::vector<unsigned int> idx;
    std::vector<double> dist;
    std::vector<unsigned int> order; // positions in idx, nearest first (knn() does not sort its results)
    std::vector<unsigned int> near;  // the neighbors within max_distance, nearest first
    double q[3];

    // The most frequent value of get() among the near neighbors; ties go to the nearest (first seen)
    auto vote = [&near](auto get) -> int
    {
      int best = get(near[0]);
      size_t best_count = 0;
      for (size_t a = 0; a < near.size(); ++a)
      {
        const int value = get(near[a]);
        size_t count = 0;
        for (size_t b = 0; b < near.size(); ++b) count += (get(near[b]) == value) ? 1 : 0;
        if (count > best_count) { best = value; best_count = count; }
      }
      return best;
    };

    #pragma omp for schedule(static)
    for (size_t i = 0; i < n; ++i)
    {
      if (counter.cancelled()) continue;
      counter.tick_at(i);

      target.get_point(i, q);
      self.knn(q, kk, idx, dist);

      order.resize(kk);
      for (unsigned int j = 0; j < kk; ++j) order[j] = j;
      std::sort(order.begin(), order.end(), [&dist](unsigned int a, unsigned int b) { return dist[a] < dist[b]; });

      near.clear();
      for (unsigned int j : order) if (dist[j] <= max_sqdist) near.push_back(idx[j]);

      if (near.empty())
      {
        if (treeid)         target.set_treeid(i, no_tree);
        if (foliage)        target.set_foliage(i, leaves);
        if (userdata)       target.set_userdata(i, low);
        if (classification) target.set_classification(i, unclassified);
      }
      else
      {
        if (treeid || userdata)
        {
          // UserData of the nearest neighbor of the winning tree, so that the flag matches the tree
          const int tree = vote([&self](unsigned int j) { return self.has_treeid() ? self.get_treeid(j) : 0; });
          unsigned int j = near[0];
          if (self.has_treeid()) for (unsigned int m : near) if (self.get_treeid(m) == tree) { j = m; break; }
          if (treeid)   target.set_treeid(i, tree);
          if (userdata) target.set_userdata(i, self.get_userdata(j));
        }
        if (foliage)        target.set_foliage(i, vote([&self](unsigned int j) { return self.get_foliage(j); }));
        if (classification) target.set_classification(i, vote([&self](unsigned int j) { return self.get_classification(j); }));
      }

      if (hag)
      {
        const unsigned int nearest = idx[order[0]];
        const double ground = self.get_z(nearest) - self.get_hag(nearest);
        target.set_hag(i, q[2] - ground);
      }
    }
  }

  counter.throw_if_cancelled();
}

// ============================================================================
// ScopedPartition
// ============================================================================

// Hides the points that a processing step must never see, without deleting them. The constructor moves
// the points for which pred(i) is false, as well as the points that are not processable whatever pred
// (see is_processable(): noise, buildings...), to the end of the memory layout and shrinks size() to the
// number of points kept: the algorithms, and the KD-tree built on size() points, only see the kept points.
// The hidden points can still be written to with their index in [kept(), total()).
//
// The destructor puts every point back at its original index and restores size(), also when an exception
// (e.g. arbor::Cancelled) leaves the scope: outside the scope, the point cloud is exactly as it was, except
// for the attributes written.
//
// The point cloud keeps a single KD-tree, built on demand by knn() and radius_search() on size() points.
// The partition invalidates it when it starts (the points move, size() shrinks) and when it ends: within
// the scope it is built on the kept points only, after the scope again on every point, if needed.
//
// The original order is restored by replaying the swaps of the partition in reverse order (each swap is its
// own inverse). Memory: 8 bytes per swap, at most one swap per hidden point. No point is copied.
//
// Usage
//
//   {
//     ScopedPartition<PointCloud> partition(scene, [&](size_t i) { return scene.get_hag(i) > cut; });
//     // scene.size() == partition.kept()
//     ...
//   } // scene.size() == partition.total(), original order
//
// Rules
// - Nested partitions on the same point cloud must end in reverse order (plain scopes do it).
// - Within the scope, do not add or remove points.
template <typename Derived>
class ScopedPartition
{
public:
  template <typename Predicate>
  ScopedPartition(Derived& pc, Predicate user_pred) : base(pc), n_total(pc.size())
  {
    if (n_total > std::numeric_limits<uint32_t>::max())
      throw std::runtime_error("ScopedPartition: too many points (more than 2^32)");

    base.kdtree.reset();

    auto pred = [&](size_t i) { return pc.is_processable(i) && user_pred(i); };

    // Two pointers, as std::partition: the kept points at the front, the hidden points at the back
    int64_t left = 0;
    int64_t right = static_cast<int64_t>(n_total) - 1;
    while (left <= right)
    {
      while (left <= right && pred(static_cast<size_t>(left))) left++;    // already in front
      while (left <= right && !pred(static_cast<size_t>(right))) right--; // already at the back
      if (left <= right)
      {
        base.swap_points(left, right);
        swaps.push_back({static_cast<uint32_t>(left), static_cast<uint32_t>(right)});
        left++;
        right--;
      }
    }

    n_kept = static_cast<size_t>(left);
    base.n_points = n_kept;
  }

  ~ScopedPartition()
  {
    for (auto it = swaps.rbegin(); it != swaps.rend(); ++it)
      base.swap_points(it->first, it->second);

    base.n_points = n_total;
    base.kdtree.reset();
  }

  ScopedPartition(const ScopedPartition&) = delete;
  ScopedPartition& operator=(const ScopedPartition&) = delete;

  size_t kept()  const { return n_kept; }
  size_t total() const { return n_total; }

private:
  BasePointCloud<Derived>& base;
  size_t n_total = 0;
  size_t n_kept = 0;
  std::vector<std::pair<uint32_t, uint32_t>> swaps;
};

#endif
