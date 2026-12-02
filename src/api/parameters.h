/**
 * @file parameters.h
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

#ifndef ARBOR_PARAMETERS_H
#define ARBOR_PARAMETERS_H

#include "allometry.h"

#include <cmath>
#include <string>
#include <vector>

namespace arbor
{
  namespace settings
  {
    // normal: shown to every user. advanced: shown in the advanced mode. hidden: never shown (unused or internal).
    enum class Level { normal, advanced, hidden };
    using L = Level;

    // Describes one parameter for a user interface. The value itself is reached with the visit() of its struct,
    // under the same name. min, max and step are ignored for bool and string parameters.
    struct ParameterInfo
    {
      const char* name;
      const char* label;
      const char* unit;
      double      min;
      double      max;
      double      step;
      Level       level;
      const char* help;
      std::vector<std::string> (*choices)() = nullptr;   // allowed values of a string parameter, null for free text
    };

    struct SectionInfo
    {
      const char*                key;      // key of ArborParameters::visit() and of the R lists
      const char*                title;
      const char*                help;
      std::vector<ParameterInfo> parameters;
    };

    struct GlobalParameters
    {
      double cut_above_ground = 0.25;

      template<typename V> void visit(V& v)
      {
        v("cut_above_ground", cut_above_ground);
      }

      static const std::vector<ParameterInfo>& info()
      {
        static const std::vector<ParameterInfo> rows =
        {
          // name                label         unit  min   max   step   level
          { "cut_above_ground", "Cut height", "m",  0.0,  1.0,  0.01,  L::normal,
            "Points lower than this height above the ground are not processed: they are flagged 'low'." },
        };
        return rows;
      }
    };

    // Pre-classification of the low noise (points below the ground) before the ground segmentation. The reference
    // height is the noise_quantile of Z in cells of noise_res, smoothed by a median over a window of noise_window x
    // noise_window cells. The points lower than noise_threshold below this reference are classified noise (7).
    struct GroundParameters
    {
      bool   noise_enabled   = true;
      double noise_res       = 0.5;
      double noise_quantile  = 0.01;
      int    noise_window    = 5;
      double noise_threshold = 0.5;

      template<typename V> void visit(V& v)
      {
        v("noise_enabled",   noise_enabled);
        v("noise_res",       noise_res);
        v("noise_quantile",  noise_quantile);
        v("noise_window",    noise_window);
        v("noise_threshold", noise_threshold);
      }

      static const std::vector<ParameterInfo>& info()
      {
        static const std::vector<ParameterInfo> rows =
        {
          // name               label                 unit     min    max   step    level
          { "noise_enabled",   "Detect low noise",    "",      0,     1,    1,      L::normal,   "Classifies the points below the ground as noise (7) before the ground segmentation." },
          { "noise_threshold", "Noise depth",        "m",      0.05,  5.0,  0.05,   L::normal,   "Points lower than this distance below the ground are classified noise." },
          { "noise_res",       "Noise cell size",    "m",      0.1,   5.0,  0.1,    L::advanced, "Size of the cells in which the reference height of the ground is computed." },
          { "noise_quantile",  "Reference quantile", "",       0.0,   0.2,  0.005,  L::advanced, "Quantile of Z in each cell used as the reference height of the ground." },
          { "noise_window",    "Smoothing window",   "cells",  3,     15,   2,      L::advanced, "Size of the median window, in cells, that smooths the reference height of the ground." },
        };
        return rows;
      }
    };

    struct WoodlikelihoodParameters
    {
      int k = 80;

      template<typename V> void visit(V& v)
      {
        v("k", k);
      }

      static const std::vector<ParameterInfo>& info()
      {
        static const std::vector<ParameterInfo> rows =
        {
          // name  label         unit      min  max  step  level
          { "k",  "Neighbours", "points",  10,  500, 10,   L::advanced,   "Number of neighbours used to measure the local anisotropy." },
        };
        return rows;
      }
    };

    struct GraphParameters
    {
      bool   downward   = false;
      int    k          = 10;
      int    k_seed     = 100;
      double decimation = 0.05;
      double space_res  = 0.2;
      double max_gap    = 1.0;
      double power      = 3.0;
      double wood2wood  = 0.1;
      double leaf2leaf  = 20.0;
      double wood2leaf  = 1000.0;
      std::vector<float> angle_penalty;

      GraphParameters() : angle_penalty(181)
      {
        for (int x = 0; x <= 180; ++x)
        {
          float y = std::exp(0.046051f * x);
          angle_penalty[x] = (x > 100) ? 100.0f : y;
        }
      }

      template<typename V> void visit_pathfinder(V& v)
      {
        v("k_neighborhood_connectivity", k);
        v("k_seed_connectivity",         k_seed);
        v("decimation",                  decimation);
        v("space_res",                   space_res);
        v("max_gap",                     max_gap);
        v("distance_power",              power);
        v("downward",                    downward);
      }

      template<typename V> void visit_instance(V& v)
      {
        v("wood2leaf_factor", wood2leaf);
        v("leaf2leaf_factor", leaf2leaf);
        v("wood2wood_factor", wood2wood);
      }

      // Parameters of visit_pathfinder()
      static const std::vector<ParameterInfo>& info_pathfinder()
      {
        static const std::vector<ParameterInfo> rows =
        {
          // name                           label                  unit      min   max   step   level
          { "max_gap",                     "Maximum gap",         "m",      0.1,  5.0,  0.1,   L::normal,   "Longest jump allowed between two connected points. Larger values bridge occlusions but can connect neighbouring trees." },
          { "k_neighborhood_connectivity", "Neighbours",          "points", 3,    50,   1,     L::normal,   "Number of neighbours each point is connected to in the graph. More neighbours bridge more gaps but use more memory and time." },
          { "k_seed_connectivity",         "Ground neighbours",   "points", 10,   500,  10,    L::advanced, "Number of neighbours that connect each ground point to the graph: the paths end on the ground." },
          { "decimation",                  "Graph resolution",    "m",      0.01, 0.5,  0.01,  L::advanced, "The point cloud is thinned to one point per cell of this size before building the graph. Smaller cells are more accurate but slower and use more memory." },
          { "space_res",                   "Target resolution",   "m",      0.05, 1.0,  0.05,  L::advanced, "Size of the cells used to pick the target points: one path is computed from each target to the ground." },
          { "distance_power",              "Distance power",      "",       1.0,  5.0,  0.5,   L::advanced, "The cost of a connection is its length raised to this power: higher values favour many short steps over a few long jumps." },
          { "downward",                    "Downward paths",      "",       0,    1,    1,     L::advanced, "Reverses the direction of the angle penalty of the connections." },
        };
        return rows;
      }

      // Parameters of visit_instance()
      static const std::vector<ParameterInfo>& info_instance()
      {
        static const std::vector<ParameterInfo> rows =
        {
          // name                label                  unit  min    max      step   level
          { "wood2wood_factor", "Wood to wood cost",   "",   0.01,  1.0,      0.01,  L::advanced, "Multiplies the cost of a connection between two wood points. Below 1, the paths follow the wood." },
          { "leaf2leaf_factor", "Leaf to leaf cost",   "",   1.0,   1000.0,   1.0,   L::advanced, "Multiplies the cost of a connection between two leaf points." },
          { "wood2leaf_factor", "Wood to leaf cost",   "",   1.0,   10000.0,  10,    L::advanced, "Multiplies the cost of a connection from a wood point to a leaf point. A high value keeps the paths in the wood." },
        };
        return rows;
      }
    };

    struct SemanticParameters
    {
      int    min_passage                  = 3;
      double high_pwood_threshold         = 0.9;
      double medium_pwood_threshold       = 0.75;
      double connected_components_res     = 0.05;
      int    connected_components_min     = 2000;
      int    wood_assignation_k           = 50;
      double wood_assignation_dist        = 0.05;
      int    wood_extra_reasignation_k    = 10;
      double wood_extra_reasignation_dist = 0.03;
      int    medium_pwood_sor_k           = 50;
      double medium_pwood_sor_m           = 0.05;
      double ground_res                   = 0.2;

      template<typename V> void visit(V& v)
      {
        v("min_passage",                  min_passage);
        v("high_pwood_threshold",         high_pwood_threshold);
        v("medium_pwood_threshold",       medium_pwood_threshold);
        v("connected_components_res",     connected_components_res);
        v("connected_components_min",     connected_components_min);
        v("wood_assignation_k",           wood_assignation_k);
        v("wood_assignation_dist",        wood_assignation_dist);
        v("wood_extra_reasignation_k",    wood_extra_reasignation_k);
        v("wood_extra_reasignation_dist", wood_extra_reasignation_dist);
        v("medium_pwood_sor_k",           medium_pwood_sor_k);
        v("medium_pwood_sor_m",           medium_pwood_sor_m);
        v("ground_res",                   ground_res);
      }

      static const std::vector<ParameterInfo>& info()
      {
        static const std::vector<ParameterInfo> rows =
        {
          // name                            label                       unit      min    max     step   level
          { "min_passage",                  "Minimum passages",         "paths",  1,     100,    1,     L::advanced, "Points crossed by more paths than this are wood: they form the stems and the main branches." },
          { "high_pwood_threshold",         "High wood likelihood",     "",       0.5,   1.0,    0.01,  L::advanced, "Points with a wood likelihood above this value are wood when they form large enough clusters." },
          { "medium_pwood_threshold",       "Medium wood likelihood",   "",       0.5,   1.0,    0.01,  L::advanced, "Points with a wood likelihood between this value and the high one are wood after noise removal and clustering." },
          { "connected_components_res",     "Cluster cell size",        "m",      0.01,  0.5,    0.01,  L::advanced, "Size of the cells used to group the wood points into clusters." },
          { "connected_components_min",     "Minimum cluster size",     "points", 100,   100000, 100,   L::advanced, "Clusters of wood points smaller than this are dropped." },
          { "wood_assignation_k",           "Wood growth neighbours",   "points", 5,     200,    5,     L::advanced, "Number of neighbours of each high passage point that can become wood." },
          { "wood_assignation_dist",        "Wood growth distance",     "m",      0.01,  0.5,    0.01,  L::advanced, "Maximum distance from a high passage point for a neighbour to become wood." },
          { "wood_extra_reasignation_k",    "Final growth neighbours",  "points", 1,     100,    1,     L::advanced, "Number of neighbours of each wood point that can become wood in the final step, which recovers thin branches." },
          { "wood_extra_reasignation_dist", "Final growth distance",    "m",      0.01,  0.2,    0.01,  L::advanced, "Maximum distance from a wood point for a neighbour to become wood in the final step." },
          { "medium_pwood_sor_k",           "Noise filter neighbours",  "points", 5,     200,    5,     L::advanced, "Number of neighbours used by the noise filter applied to the medium likelihood points." },
          { "medium_pwood_sor_m",           "Noise filter tolerance",   "",       0.0,   3.0,    0.05,  L::advanced, "A point is noise when its mean distance to its neighbours exceeds the average by this many standard deviations. Lower values remove more points." },
          { "ground_res",                   "Ground resolution",        "m",      0.05,  1.0,    0.05,  L::advanced, "Resolution of the terrain when solving the shortest path to the ground" },
        };
        return rows;
      }
    };

    struct SeedParameters
    {
      std::vector<double> slice_at       = {0.7, 0.9};
      double              slice_thickness = 0.05;
      int                 min_passage    = 15;
      double              safe_zone      = 0.2;

      template<typename V> void visit(V& v)
      {
        v("slice_thickness", slice_thickness);
        v("min_passage",     min_passage);
        v("safe_zone",       safe_zone);
        // slice_at handled separately (vector needs Rcpp::wrap)
      }

      static const std::vector<ParameterInfo>& info()
      {
        static const std::vector<ParameterInfo> rows =
        {
          // name               label               unit     min    max   step   level
          { "slice_thickness", "Slice thickness",  "m",     0.01,  0.2,  0.01,  L::advanced, "Thickness of the horizontal slices of wood in which the stems are searched." },
          { "min_passage",     "Minimum passages", "paths", 1,     100,  1,     L::advanced, "Points crossed by more paths than this are used to locate the stems." },
          { "safe_zone",       "Safe zone",        "m",     0.05,  1.0,  0.05,  L::advanced, "The safe zone is an exclusion distance that enhance tree separation" },
        };
        return rows;
      }
    };

    struct InstanceParameters
    {
      bool oversegmentation_solver_enabled = true;

      template<typename V> void visit(V& v)
      {
        v("oversegmentation_solver_enabled", oversegmentation_solver_enabled);
      }

      static const std::vector<ParameterInfo>& info()
      {
        static const std::vector<ParameterInfo> rows =
        {
          // name                               label                     unit  min  max  step  level
          { "oversegmentation_solver_enabled", "Oversegmentation solver", "",   0,   1,   1,    L::advanced,  "After the segmentation, merges the trees that were split into several parts." },
        };
        return rows;
      }
    };

    struct QsmParameters
    {
      float       skeleton_node_distance   = 0.1;
      float       dbscan_eps_distance      = 0.1;
      float       max_d                    = 0.1;
      float       apex_radius              = 0.0025;
      int         smooth_steps             = 15;
      float       min_measurable_dbh       = 0.05;
      float       min_measurable_radius    = 0.025;
      bool        broken_detection_enabled = true;
      float       allometry_scale          = 1.0f;
      std::string allometry_name           = "Griese2025";

      template<typename V> void visit(V& v)
      {
        v("skeleton_node_distance",   skeleton_node_distance);
        v("dbscan_eps_distance",      dbscan_eps_distance);
        v("max_d",                    max_d);
        v("apex_radius",              apex_radius);
        v("smooth_steps",             smooth_steps);
        v("min_measurable_dbh",       min_measurable_dbh);
        v("min_measurable_radius",    min_measurable_radius);
        v("broken_detection_enabled", broken_detection_enabled);
        v("allometry_name",           allometry_name);
        v("allometry_scale",          allometry_scale);
      }

      static const std::vector<ParameterInfo>& info()
      {
        static const std::vector<ParameterInfo> rows =
        {
          // name                       label                      unit     min     max    step    level
          { "skeleton_node_distance",   "Cylinder length",         "m",     0.05,   0.5,   0.05,   L::normal,   "Length of the cylinders of the model: shorter cylinders follow the branches more closely but are more difficult to measure robustly." },
          { "smooth_steps",             "Smoothing",               "steps", 0,      30,    1,      L::advanced, "Number of smoothing passes on the skeleton. Smaller branches get fewer passes." },
          { "min_measurable_dbh",       "Minimum measured DBH",    "m",     0.01,   0.1,   0.01,   L::normal,   "Trees with a smaller expected DBH are not measured: their model comes from the allometry only." },
          { "allometry_name",           "Allometry",               "",      0,      0,     0,      L::normal,   "Model that predicts the expected size of a tree from its height. It is used where the points cannot be measured.", &arbor::allometry::Database::names },
          { "allometry_scale",          "Allometry scale",         "",      0.1,    10.0,  0.05,   L::normal,   "Multiplies the DBH predicted by the allometry, to adapt it to the local forest." },
          { "min_measurable_radius",    "Minimum measured radius", "m",     0.005,  0.1,   0.005,  L::advanced, "Branches with an expected smaller radius are not measured: their radius comes from the allometry." },
          { "broken_detection_enabled", "Detect broken trees",     "",      0,      1,     1,      L::normal,   "Detects the broken trees and rebuilds them with a method suited to dead trees." },
          { "dbscan_eps_distance",      "Clustering distance",     "m",     0.01,   0.5,   0.01,   L::advanced, "Points closer than this distance in the same slice belong to the same branch section." },
          { "max_d",                    "Skeleton link distance",  "m",     0.01,   0.5,   0.01,   L::advanced, "Maximum distance between two section centres to link them in the skeleton." },
          { "apex_radius",              "Tip radius",              "m",     0.0005, 0.01,  0.0005, L::advanced, "Radius of the cylinders at the tip of the branches." },
        };
        return rows;
      }
    };

    struct ArborParameters
    {
      GlobalParameters         global;
      GroundParameters         ground;
      WoodlikelihoodParameters woodlikelihood;
      GraphParameters          pathfinder;
      SemanticParameters       semantic;
      SeedParameters           seeds;
      InstanceParameters       instance;
      QsmParameters            qsm;

      // Visits every parameter described by sections(); v.section(key) is called before the parameters of each section.
      template<typename V> void visit(V& v)
      {
        v.section("global");         global.visit(v);
        v.section("ground");         ground.visit(v);
        v.section("woodlikelihood"); woodlikelihood.visit(v);
        v.section("path_finder");    pathfinder.visit_pathfinder(v);
        v.section("semantic");       semantic.visit(v);
        v.section("seed");           seeds.visit(v);
        v.section("instance");       pathfinder.visit_instance(v);
                                     instance.visit(v);
        v.section("qsm");            qsm.visit(v);
      }

      // Sections in display order, with the description of their parameters.
      static const std::vector<SectionInfo>& sections()
      {
        static const std::vector<SectionInfo> list =
        {
          { "global",         "General",           "Parameters shared by every stage.",                        GlobalParameters::info() },
          { "ground",         "Ground",            "Ground segmentation.",                                     GroundParameters::info() },
          { "woodlikelihood", "Wood likelihood",   "Probability that each point belongs to wood.",             WoodlikelihoodParameters::info() },
          { "path_finder",    "Path finder",       "General graph construction parameters.",                   GraphParameters::info_pathfinder() },
          { "semantic",       "Wood and leaves",   "Classification of the points as wood or leaves.",          SemanticParameters::info() },
          { "seed",           "Tree detection",    "Detection of the tree seeds near the ground.",             SeedParameters::info() },
          { "instance",       "Tree segmentation", "Assignment of every point to one tree.",                   concat(GraphParameters::info_instance(), InstanceParameters::info()) },
          { "qsm",            "Tree QSM",          "Reconstruction of the cylinder models of the trees (QSM).",QsmParameters::info() },
        };
        return list;
      }

    private:
      static std::vector<ParameterInfo> concat(std::vector<ParameterInfo> a, const std::vector<ParameterInfo>& b)
      {
        a.insert(a.end(), b.begin(), b.end());
        return a;
      }
    };
  }
}

#endif
