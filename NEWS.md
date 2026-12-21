# v1.3.0

### NEW FEATURES

- `qsf_write(qsf, "forest.qsf")` now writes a single self-contained `.qsf` file that holds the manifest and every `.qsm` file. It is a regular ZIP archive that can be extracted with any tool. Use the new argument `archive = FALSE` to write the manifest and the `qsm/` directory as before. `qsf_read()` reads both kinds of `.qsf` files.

### ENHANCEMENTS

- The spatial index (KD-tree) used by all stages is built in parallel on all cores.

### COMMAND LINE TOOLS

- `arbor qsf` writes a single `.qsf` archive instead of a `.qsf` manifest and a `qsm/` directory.

### C++ LIBRARY

- `QSF::write()` gains an argument `archive`, `true` by default, to write a `.qsf` archive. `QSF::read()` reads both manifests and archives.
- The library now bundles miniz in `src/vendor/miniz/`: `miniz.c` must be added to the build.

# v1.2.0

### NEW FEATURES

- New `read_tls()` replaces `lidR::readTLS()`. It reads LAZ files in parallel with `rlas >= 1.10.0` and sorts the points along a Morton curve. The sort is multithreaded.
- New `allometry_register()` and `allometry_remove()` add user defined height-diameter models, used with the parameter `qsm$allometry_name`. Saved models are kept across package updates.

### ENHANCEMENTS

- `segment_ground()` classifies noise below the ground and is therefore more robust to low noise points
- `segment_semantic()` builds its internal DTM much faster on very dense ground: it now keeps only the lowest ground point per 5 cm cell

### COMMAND LINE TOOLS

- `arbor segment` reads the point cloud with `read_tls()`.
- `arbor segment`: `-bound` is renamed `-aoi`, the default `-buffer` is 10 m, `-cut` is now actually used, the AOI is reprojected to the CRS of the point cloud and follows `-center`, invalid values of `-buffer`, `-fraction` and `-set_epsg` are reported.
- `arbor qsf`: QSM files and the `.qsf` manifest were written twice. The default output directory is now the input directory, as documented.

# v1.1.6

### BUG FIXES

- `qsm_dbh()` returned the radius instead of the diameter when the measurement height was below the first or above the last cylinder of the trunk. Extremely rare cases.

# v1.1.5

### NEW FEATURES

- New functions `st_transform()` for qsm and qsf objects

### DOCUMENTATION
 
 - Enhance documentation of `qsm_read()` with examples
 - Enhance documentation of `st_crs()` with examples
 
### ENHANCEMENTS
 
 - Enhance progress display
 - Enhance computation of KD-tree for a 15% speed-up of the pipeline
 - Enhance internal graph memory layout for a 18% reduction of RAM consumption
 - `available_allometries()` now reads the list of models from the C++ allometry database and also reports the authors and country of each model. The `url` column is renamed `reference`.
 - `segment_semantic()` and `segment_instance()` no longer reorder the points of the LAS object: the points below `cut_above_ground` stay at their original place.
 - `wood_likelihood()` no longer computes the points below `cut_above_ground`, which the semantic segmentation classifies as foliage anyway. They get `pwood = 0` and the stage is faster in proportion to the share of low points. If the point cloud has no attribute `hag`, every point is computed as before.
 - Fix and R copy semantic of the point cloud and drastically reduce memory usage (-50%)
 
### BUG FIXES

 - `segment_instance()` could return `treeID = NA` for a few isolated points. These points now get `treeID = 0` (no tree), so `treeID` is always either `0` or a valid tree ID.
 - `segment_instance()` and `resolve_oversegmentation()` could, in rare cases, remove an entire tree by setting all its points to `NA`.
 - `plot_semantic_instance()` failed with an error on point clouds segmented with `segment_instance()`.

# 1.1.3 

- Enhancement: new slider in the html report of the command line tools.
- Fix: histogram interactivity in the html report of the command line tools.
- Fix: UserData corruption if UserData loaded and non 0.

# v1.1.2

- Enhancement: `qsf()` now checks QSM logs before returning and issues warnings when potential issues are detected, prompting users to inspect the results with `qsf_log()`.
- Enhancement: `qsm()` now attempts to automatically repair some very rare topology issues, preventing `qsf()` from failing on certain edge cases.

# v1.1.1

F- ix: CRS assignment with `st_crs()<-` was not returning objects with qsm and qsf classes

# v1.1.0

### NEW FEATURES

1. `segment_instance()` now detects and fixes over-segmentation, i.e. single
  trees split across two or more tree IDs. This occurs occasionally for large
  trees and especially often for buttress trees. The module is enabled by
  default and can be turned off with:
    ```r
    arbor_parameters_default$instance$oversegmentation_solver_enabled = FALSE
    ```
    If disabled at segmentation time, it can still be run afterwards, e.g. in
  post-processing, on an already segmented point cloud, with:
    ```r
    las <- resolve_oversegmentation(las)
    ```

2. `qsf_write()` can now merge an entire forest into a single combined
  mesh file. Documentation for `qsf_write()` now explains, format by format, how 
  well individual trees stay distinguishable when several QSMs are combined
  into one mesh file.
    ```r
    qsf_write(qsf, "forest.obj")
    ```

3. New QSF file format. When writing QSMs to `.qsm` files, `qsf_write()` now also 
  creates a `.qsf` file that indexes all the `.qsm` files. A QSF can be reloaded with 
  `qsf_read()` by reading the `.qsf` index file.
    ```r
    qsf_write(qsf, "forest.qsf")
    qsf <- qsf_read("forest.qsf")
    ```

4. `qsf_log()` has been redesigned. It is easier to read, and easier to manipulate.

5. New function `qsf_filter()` with user-friendly wrappers that allow to filter QSMs in the QSF 
  object by log types, by DBH, by height. E.g. :
    ```r
    qsf_filter_ok(qsf)       # trees with no log entry at all
    qsf_filter_sapling(qsf)  # saplings according to arbor's definition
    qsf_filter_flagged(qsf)  # trees with at least one log entry, any kind
    qsf_filter_warnings(qsf) # trees carrying at least one warning
    qsf_filter_broken()      # automatically detected as broken trees.
    # [...] and more
    ```
    
  6. `qsf_tree()` produces a more comprehensive output.

### ENHANCES

1. `find_seeds()` no longer throw the error "No circle detected in wood slices", 
  No shape detection is no longer an issue.
  
### BUG FIXES

1. Fix #15: Prevent QSM generation failure on non-constructible skeletons by 
  defaulting to a zero-volume placeholder edge.
  
2. Fix: QSM messages were not written in `.qsm` files. They are now recorded 
  properly.

3. Fix: `qsf()` was not propagating the CRS from the point cloud to the QSMs + fix various attribution and access to QSM and QSF CRS with `st_crs()`.

### DOCUMENTATION

 1. Added details about tree excluded by `qsf()` in the manual page and the [arbor's book](https://r-lidar.github.io/arbor_book/)
 
 2. New book section about the new [over-fitting solver](https://r-lidar.github.io/arbor_book/instance.html#sec-oversegmentation)
 
 3. New book section about the [qsf log analysis](https://r-lidar.github.io/arbor_book/qsf.html#sec-log)

 4. New book section about the [qsm flowchart](https://r-lidar.github.io/arbor_book/qsf.html#sec-flowchart)
 
# v1.0.0

Public release
