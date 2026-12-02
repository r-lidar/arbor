test_that("the shipped database is valid and contains the default model", {
  db <- allometry_database_cpp()
  expect_gt(nrow(db), 0)
  expect_false(anyDuplicated(db$model) > 0)
  expect_true(arbor_parameters_default$qsm$allometry_name %in% db$model)

  # Every model predicts a positive DBH (m) that increases with the height
  for (name in db$model)
  {
    x <- allometry(name)
    d <- x$DBH[x$H > 0]
    expect_true(all(is.finite(d) & d > 0), info = name)
    expect_true(all(diff(d) > 0), info = name)
  }
})

test_that("formulas use DBH in cm and the API returns DBH in m", {
  on.exit(load_allometries())

  allometry_register("TestPower", "power", coef = c(5, 0.45), save = FALSE)
  x <- allometry("TestPower")
  h <- x$H[x$H > 0]
  expect_equal(x$DBH[x$H > 0], (h / 5)^(1 / 0.45) / 100, tolerance = 1e-10)

  # Below the transition height (35.5/36.03 of the asymptote) the inverse is analytic
  allometry_register("TestCR", "chapman_richards", coef = c(36, 0.05, 1.1), save = FALSE)
  x <- allometry("TestCR")
  keep <- x$H > 0 & x$H < 36 * 35.5 / 36.03
  h <- x$H[keep]
  expect_equal(x$DBH[keep], -1 / 0.05 * log(1 - (h / 36)^(1 / 1.1)) / 100, tolerance = 1e-10)

  # Linear interpolation between the points of a table
  allometry_register("TestTable", "table", dbh = c(10, 30), height = c(10, 20), save = FALSE)
  x <- allometry("TestTable")
  expect_equal(x$DBH[x$H == 15], 0.20)
})

test_that("a user model replaces a shipped model with the same name", {
  on.exit(load_allometries())

  db <- allometry_database_cpp()
  name <- db$model[1]
  allometry_register(name, "power", coef = c(5, 0.5), save = FALSE)

  expect_equal(allometry_database_cpp()$model, db$model)
  x <- allometry(name)
  expect_equal(x$DBH[x$H == 10], 0.04)
})

test_that("user models can be registered and are validated", {
  on.exit(load_allometries())

  f <- function(dbh) 1.3 + 30 * (1 - exp(-0.04 * dbh))
  allometry_register("TestCurve", fun = f, save = FALSE)
  allometry_register("TestPower", "power", coef = c(4, 0.5), save = FALSE)

  db <- allometry_database_cpp()
  expect_true(all(c("TestCurve", "TestPower") %in% db$model))

  x <- allometry("TestPower")
  expect_equal(x$DBH[x$H > 0], (x$H[x$H > 0] / 4)^2 / 100)

  x <- allometry("TestCurve")
  keep <- x$H > 2 & x$H < 30
  expect_equal(f(x$DBH[keep] * 100), x$H[keep], tolerance = 1e-3)

  expect_error(allometry_register("Bad", "power", coef = 1, save = FALSE), "expects 2 coefficients")
  expect_error(allometry_register("Bad", "table", dbh = c(10, 20), height = c(5, 4), save = FALSE), "strictly increasing")
  expect_error(allometry_register("Bad name", "power", coef = c(1, 1), save = FALSE), "letters")
  expect_false("Bad" %in% allometry_database_cpp()$model)

  load_allometries()
  expect_false("TestPower" %in% allometry_database_cpp()$model)
})

test_that("the C++ reader reports the file and the line of an error", {
  f <- tempfile(fileext = ".dcf")
  writeLines(c("# comment", "Name: X", "Family: power", "Coef: 1 b"), f)
  expect_error(allometry_load_cpp(f), "dcf:4: field 'Coef' contains a non numeric value 'b'")

  writeLines(c("Name: X", "Famly: power"), f)
  expect_error(allometry_load_cpp(f), "dcf:2: unknown field 'Famly'")
})
