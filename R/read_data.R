#' @noMd
#' @title Import CSV and Excel Data
#' @description Read CSV or Excel files and prepare numerical
#' predictors and a response for ridgeShift.
#' @param file Path to a CSV, XLSX or XLS file.
#' @param response Name of the response column.
#' @param predictors Optional predictor column names.
#' By default, all columns except the response are used.
#' @param sheet Excel worksheet name or positive index.
#' Ignored for CSV files.
#' @details Predictors and response must contain finite numerical
#' values without missing observations.
#' Column names must be unique and nonempty.
#' Categorical predictors must be encoded separately.
#'
#' CSV input uses base R.
#' Excel input requires the suggested readxl package.
#' The function does not estimate models.
#' @returns A list of class \code{ridge_shift_data} with
#' components \code{x}, \code{y}, \code{predictors},
#' \code{response}, \code{n}, \code{p}, \code{file},
#' \code{format} and \code{sheet}.
#' @usage rs_read_data(file, response, predictors = NULL, sheet = 1)
#' @examples d <- data.frame(
#'   x1 = c(1, 2, 3, 4),
#'   x2 = c(4, 3, 2, 1),
#'   y = c(2, 3, 5, 6)
#' )
#' f <- tempfile(fileext = '.csv')
#' utils::write.csv(d, f, row.names = FALSE)
#' z <- rs_read_data(f, response = 'y')
#' stopifnot(ncol(z$x) == 2L)

rs_read_data <-
function (file, response, predictors = NULL, sheet = 1) 
{
    if (!is.character(file) || length(file) != 1L || is.na(file) || !nzchar(trimws(file))) {
        stop("'file' must be one nonempty file path.", call. = FALSE)
    }
    file <- path.expand(file)
    if (!file.exists(file)) {
        stop("Input file does not exist: ", file, call. = FALSE)
    }
    if (dir.exists(file)) {
        stop("'file' must identify a data file, ", "not a directory.", call. = FALSE)
    }
    extension <- tolower(tools::file_ext(file))
    if (!extension %in% c("csv", "xlsx", "xls")) {
        stop("Unsupported file format. ", "Use .csv, .xlsx, or .xls.", call. = FALSE)
    }
    if (!is.character(response) || length(response) != 1L || is.na(response) || !nzchar(response)) {
        stop("'response' must identify one column name.", call. = FALSE)
    }
    valid_sheet <- (is.character(sheet) && length(sheet) == 1L && !is.na(sheet) && nzchar(sheet)) || (is.numeric(sheet) && length(sheet) == 1L && is.finite(sheet) && sheet >= 1 && sheet == floor(sheet))
    if (!valid_sheet) {
        stop("'sheet' must be a worksheet name ", "or a positive integer.", call. = FALSE)
    }
    if (extension == "csv") {
        data <- tryCatch(utils::read.csv(file, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM"), error = function(e) {
            stop("Could not read CSV file: ", conditionMessage(e), call. = FALSE)
        })
    }
    else {
        if (!requireNamespace("readxl", quietly = TRUE)) {
            stop("Excel reading requires the 'readxl' ", "package. Install it using ", "install.packages('readxl').", call. = FALSE)
        }
        data <- tryCatch(as.data.frame(readxl::read_excel(path = file, sheet = sheet, .name_repair = "minimal"), check.names = FALSE), error = function(e) {
            stop("Could not read Excel worksheet: ", conditionMessage(e), call. = FALSE)
        })
    }
    if (!is.data.frame(data)) {
        stop("The input could not be represented ", "as a data frame.", call. = FALSE)
    }
    if (nrow(data) < 2L) {
        stop("The input must contain at least ", "two observations.", call. = FALSE)
    }
    if (ncol(data) < 2L) {
        stop("The input must contain a response ", "and at least one predictor.", call. = FALSE)
    }
    column_names <- names(data)
    if (anyNA(column_names) || any(!nzchar(trimws(column_names)))) {
        stop("All columns must have nonempty names.", call. = FALSE)
    }
    duplicates <- unique(column_names[duplicated(column_names)])
    if (length(duplicates)) {
        stop("Duplicate column names: ", paste(duplicates, collapse = ", "), call. = FALSE)
    }
    if (!response %in% column_names) {
        stop("Response column '", response, "' was not found. Available columns: ", paste(column_names, collapse = ", "), call. = FALSE)
    }
    available_predictors <- setdiff(column_names, response)
    if (is.null(predictors)) {
        predictors <- available_predictors
    }
    else {
        if (!is.character(predictors) || !length(predictors) || anyNA(predictors) || any(!nzchar(predictors))) {
            stop("'predictors' must be a nonempty ", "character vector of column names.", call. = FALSE)
        }
        if (anyDuplicated(predictors)) {
            stop("Predictor names must not be repeated.", call. = FALSE)
        }
        if (response %in% predictors) {
            stop("The response column cannot also ", "be a predictor.", call. = FALSE)
        }
        missing_predictors <- setdiff(predictors, column_names)
        if (length(missing_predictors)) {
            stop("Unknown predictor columns: ", paste(missing_predictors, collapse = ", "), call. = FALSE)
        }
    }
    if (!length(predictors)) {
        stop("At least one predictor must be selected.", call. = FALSE)
    }
    x <- data[, predictors, drop = FALSE]
    y <- data[[response]]
    numeric_predictors <- vapply(x, is.numeric, logical(1))
    if (!all(numeric_predictors)) {
        invalid <- names(x)[!numeric_predictors]
        stop("Non-numeric predictor columns: ", paste(invalid, collapse = ", "), ". Select numeric columns or encode ", "categorical variables before importing.", call. = FALSE)
    }
    if (!is.numeric(y)) {
        stop("Response column '", response, "' must be numeric.", call. = FALSE)
    }
    if (anyNA(x) || anyNA(y)) {
        stop("Missing values detected in selected ", "predictors or response. Resolve them ", "before fitting the ridge model.", call. = FALSE)
    }
    finite_predictors <- vapply(x, function(z) all(is.finite(z)), logical(1))
    if (!all(finite_predictors) || !all(is.finite(y))) {
        stop("Predictors and response must contain ", "only finite numeric values.", call. = FALSE)
    }
    result <- list(x = x, y = as.numeric(y), predictors = predictors, response = response, n = nrow(x), p = ncol(x), file = normalizePath(file, mustWork = TRUE), format = extension, sheet = if (extension == "csv") {
        NULL
    } else {
        sheet
    })
    class(result) <- "ridge_shift_data"
    result
}
