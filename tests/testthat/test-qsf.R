sink(tempfile())

f <- system.file("extdata", "tree_qsm.laz", package = "arbor")
tree <- lidR::readLAS(f)
qsf_obj <- qsf(tree)

sink()

test_that("qsf records the CRS", {
  expect_equal(st_crs(qsf_obj)$Name, "NAD83 / MTM zone 7")
  expect_equal(st_crs(qsf_obj[[1]])$Name, "NAD83 / MTM zone 7")
})

test_that("qsf produces stats with required columns", {
  stats <- qsm_stats(qsf_obj)

  expect_true("treeID" %in% names(stats))
  expect_true("V" %in% names(stats))
  expect_true("H" %in% names(stats))
})

test_that("qsf_write(format = 'qsm') and qsf_read() round-trip a forest via a .qsf manifest", {
  dir <- tempfile("qsf_roundtrip_")
  qsf_write(qsf_obj, dir, format = "qsm")

  manifest <- file.path(dir, paste0(basename(dir), ".qsf"))
  expect_true(file.exists(manifest))

  reloaded <- qsf_read(manifest)

  expect_s3_class(reloaded, "qsf")
  expect_equal(length(reloaded), length(qsf_obj))
  expect_equal(sort(names(reloaded)), sort(names(qsf_obj)))
})

test_that("qsf_write(archive = TRUE) writes a single .qsf archive that round-trips", {
  dir <- tempfile("qsf_archive_")
  dir.create(dir)
  path <- file.path(dir, "forest.qsf")
  qsf_write(qsf_obj, path) # archive = TRUE is the default

  expect_true(file.exists(path))
  expect_false(dir.exists(file.path(dir, "qsm")))
  expect_equal(readBin(path, "raw", 4), as.raw(c(0x50, 0x4b, 0x03, 0x04)))

  # It is a regular zip with the manifest and the qsm directory
  content <- utils::unzip(path, list = TRUE)$Name
  expect_true(all(c("mimetype", "index.qsf") %in% content))
  expect_equal(sum(grepl("^qsm/.+\\.qsm$", content)), length(qsf_obj))

  reloaded <- qsf_read(path)
  expect_s3_class(reloaded, "qsf")
  expect_equal(length(reloaded), length(qsf_obj))
  expect_equal(sort(names(reloaded)), sort(names(qsf_obj)))
  expect_equal(qsm_volume(reloaded), qsm_volume(qsf_obj), tolerance = 1e-6)

  # The extracted manifest is a regular manifest
  ex <- file.path(dir, "extracted")
  utils::unzip(path, exdir = ex)
  expect_equal(length(qsf_read(file.path(ex, "index.qsf"))), length(qsf_obj))
})

test_that("qsf_write via a .qsf manifest", {
  dir <- tempfile("qsf_manifest_")
  dir.create(dir)
  path <- file.path(dir, "forest.qsf")
  qsf_write(qsf_obj, path, archive = FALSE)

  expect_true(file.exists(path))
  expect_false(identical(readBin(path, "raw", 4), as.raw(c(0x50, 0x4b, 0x03, 0x04))))
  expect_equal(length(list.files(file.path(dir, "qsm"), pattern = "\\.qsm$")), length(qsf_obj))

  reloaded <- qsf_read(path)

  expect_s3_class(reloaded, "qsf")
  expect_equal(length(reloaded), length(qsf_obj))
  expect_equal(sort(names(reloaded)), sort(names(qsf_obj)))
})
