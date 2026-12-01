/**
 * @file arbor.h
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

#ifndef API_H
#define API_H

#include "PointCloud.h"
#include "QSM.h"
#include "QSF.h"
#include "Raster.h"
#include "services.h"
#include "parameters.h"

#include <vector>

#define ARBOR_VERSION_MAJOR 0
#define ARBOR_VERSION_MINOR 13
#define ARBOR_VERSION_PATCH 0

namespace arbor
{
  namespace segment
  {
    void segment_ground  (PointCloud& core,                          const settings::ArborParameters& params);
    void wood_likelihood (PointCloud& core,                          const settings::ArborParameters& params);
    void segment_instance(PointCloud& core, const PointCloud& seeds, const settings::ArborParameters& params);
    void segment_semantic(PointCloud& core, const Raster& dtm,       const settings::ArborParameters& params);

    std::vector<float> dist2root(const PointCloud& core, const PointCloud& dtm, const settings::GraphParameters& params);

    void flag_small_trees(PointCloud& core, double max_height);
    void flag_buffer(PointCloud& core, double buffer,          const PointCloud* seeds = nullptr);
    void flag_buffer(PointCloud& core, const utils::Polygon& polygon, const PointCloud* seeds = nullptr);
  }

  namespace seeds
  {
    PointCloud find_seeds(const PointCloud&,  const settings::ArborParameters& params);
  }

  namespace qsm
  {
    QSM qsm(const PointCloud&,  const settings::ArborParameters& params);
    QSF qsf(const PointCloud&, double min_height, const settings::ArborParameters& params);
  }

  namespace dtm
  {
    Raster dtm(const PointCloud&);
  }

  namespace utils
  {
    std::vector<bool> homogeneization(const PointCloud& pc, double res, bool hybrid = true);
    std::vector<bool> sor(const PointCloud& pc, unsigned int k, double m);
    std::vector<float> anisotropy(const PointCloud& pc, int k);
    PointCloud smooth3d(const PointCloud& pc, double radius, int ncores);
  }
}

#endif
