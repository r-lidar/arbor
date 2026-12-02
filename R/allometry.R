#' Allometric models
#'
#' Arbor predicts the expected DBH of a tree from its height with an allometric model, chosen with the
#' parameter `qsm$allometry_name`. `available_allometries()` lists and plots the models.
#' `allometry_register()` adds a model to the ones shipped with the package. By default it is saved in the
#' user data directory (`tools::R_user_dir("arbor", "data")`) and is available in every session, even after
#' the package is updated. A model with the name of an existing one replaces it. `allometry_remove()`
#' deletes a saved model.
#'
#' Models are written as in the literature: DBH in centimeters and H in meters. The model is either
#' a known equation, given by its family and coefficients, or any function of the DBH, which is then
#' tabulated and interpolated.
#' \describe{
#'   \item{power}{H = a * DBH^b, `coef = c(a, b)`}
#'   \item{chapman_richards}{H = a * (1 - exp(-b * DBH))^c, `coef = c(a, b, c)`}
#'   \item{table}{linear interpolation of the `dbh` (cm) and `height` (m) values, which must be strictly increasing}
#' }
#'
#' @param name character. Name of the model. Letters, digits, `.`, `_` and `-` only.
#' @param family character. "power", "chapman_richards" or "table". Ignored if `fun` is given.
#' @param coef numeric. Coefficients of the family.
#' @param dbh,height numeric. Points of a table model, DBH in cm and height in m. With `fun`, `dbh` is the
#' grid on which `fun` is evaluated (default 1 to 200 cm).
#' @param fun function. A function that returns the height (m) from the DBH (cm). It is evaluated on `dbh`
#' and stored as a table model.
#' @param authors,reference,country character. Description of the model.
#' @param save logical. If `FALSE` the model is only available in the current session.
#'
#' @return
#' `available_allometries()` returns a data.frame containing available models and their references:
#' \describe{
#'   \item{model}{Model name}
#'   \item{authors}{Authors of the model}
#'   \item{country}{Country where the model was calibrated}
#'   \item{reference}{DOI or reference link}
#' }
#' `allometry_register()` and `allometry_remove()` return invisibly the path of the file of the model.
#'
#' @examples
#' available_allometries()
#'
#' allometry_register("MyModel", "power", coef = c(4, 0.5), country = "Nowhere", save = FALSE)
#'
#' f <- function(dbh) 1.3 + 30 * (1 - exp(-0.04 * dbh))
#' allometry_register("MyCurve", fun = f, save = FALSE)
#'
#' available_allometries()
#' @name allometry
NULL

#' @export
#' @rdname allometry
available_allometries <- function()
{
  models <- allometry_database_cpp()

  palette <- c("#1b9e77", "#d95f02", "#7570b3", "#8e129e", "#e7298a", "#66a61e", "#e6ab02", "#a6761d")
  colors  <- rep_len(palette, nrow(models))

  curves <- lapply(models$model, function(name) {
    x <- allometry(name)
    x$DBH <- x$DBH * 100
    x
  })

  plot(
    curves[[1]],
    col  = colors[1],
    lwd  = 2,
    xlab = "DBH (cm)",
    ylab = "Height",
    type = "l",
    xlim = c(0, 50)
  )

  for (i in seq_along(curves)[-1]) {
    graphics::lines(
      curves[[i]],
      col = colors[i],
      lwd = 2
    )
  }

  graphics::legend(
    "bottomright",
    legend = sprintf("%s (%s)", models$model, models$country),
    col = colors,
    lwd = 2,
    bty = "n"
  )

  return(models)
}

#' @export
#' @rdname allometry
allometry_register <- function(name,
                               family = c("power", "chapman_richards", "table"),
                               coef = NULL,
                               dbh = NULL,
                               height = NULL,
                               fun = NULL,
                               authors = "",
                               reference = "",
                               country = "",
                               save = TRUE)
{
  stopifnot(is.character(name), length(name) == 1L)

  if (!grepl("^[A-Za-z0-9._-]+$", name))
    stop("'name' must contain only letters, digits, '.', '_' and '-'", call. = FALSE)

  if (!is.null(fun))
  {
    if (is.null(dbh)) dbh <- seq(1, 200, by = 1)
    height <- fun(dbh)
    family <- "table"
    coef <- NULL
  }
  else
  {
    family <- match.arg(family)
  }

  one_line <- function(x) gsub("[\r\n]+", " ", as.character(x)[1])
  num <- function(x) paste(formatC(as.numeric(x), digits = 15, format = "g"), collapse = " ")

  lines <- c(paste0("Name: ", name), paste0("Family: ", family))

  if (length(coef))   lines <- c(lines, paste0("Coef: ", num(coef)))
  if (length(dbh))    lines <- c(lines, paste0("DBH: ",  num(dbh)))
  if (length(height)) lines <- c(lines, paste0("H: ",    num(height)))

  lines <- c(lines,
             paste0("Authors: ",   one_line(authors)),
             paste0("Reference: ", one_line(reference)),
             paste0("Country: ",   one_line(country)))

  # Loaded first from a temporary file: the C++ parser validates the model before it is saved
  file <- tempfile(fileext = ".dcf")
  con  <- file(file, open = "w", encoding = "UTF-8")
  writeLines(enc2utf8(lines), con, useBytes = TRUE)
  close(con)

  allometry_load_cpp(normalizePath(file))

  if (!save)
    return(invisible(file))

  dir <- user_allometry_dir()
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  dest <- file.path(dir, paste0(name, ".dcf"))

  if (!file.copy(file, dest, overwrite = TRUE))
    stop("Cannot write ", dest, call. = FALSE)

  unlink(file)

  invisible(dest)
}

#' @export
#' @rdname allometry
allometry_remove <- function(name)
{
  stopifnot(is.character(name), length(name) == 1L)
  file <- file.path(user_allometry_dir(), paste0(name, ".dcf"))
  if (!file.exists(file))
    stop("'", name, "' is not a model registered by the user", call. = FALSE)

  unlink(file)
  load_allometries()
  invisible(file)
}

user_allometry_dir <- function()
{

}

# Shipped database first, then the models of the user that may override shipped ones.
# Models registered with save = FALSE are lost.
load_allometries <- function()
{
  allometry_clear_cpp()

  # Load arbor's database
  db <- system.file("allometry", "allometries.dcf", package = "arbor")
  if (db == "") stop("The allometry database of arbor is missing", call. = FALSE)
  allometry_load_cpp(normalizePath(db))

  # Load user's database
  userdir <- file.path(tools::R_user_dir("arbor", "data"), "allometry")
  files  <- list.files(userdir, pattern = "\\.dcf$", full.names = TRUE)
  for (f in files)
  {
    tryCatch(
    {
      allometry_load_cpp(normalizePath(f))
    },
    error = function(e)
    {
      warning("Allometry file ignored. ", conditionMessage(e), call. = FALSE)
    })
  }

  invisible(NULL)
}
