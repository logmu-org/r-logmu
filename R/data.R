# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

###### Typing ######

exp_data_class <- c("exp_data", "logmu_data", "tbl", "data.frame")
val_data_class <- c("val_data", "logmu_data", "tbl", "data.frame")

#' Is `x` an `exp_data` or a `val_data`?
#'
#' @description
#'
#' `is_exp_data()` checks whether an object is a `exp_data`.
#'
#' `is_val_data()` checks whether an object is a `val_data`.
#'
#' @param x The object to test.
#' @returns A scalar `logical`.
#' @name is_exp_and_val_data_type
NULL

#' @rdname is_exp_and_val_data_type
#' @export
is_exp_data <- function(x) {
  typeof(x) == "list" && isa(x, exp_data_class)
}

#' @rdname is_exp_and_val_data_type
#' @export
is_val_data <- function(x) {
  typeof(x) == "list" && isa(x, val_data_class)
}

ensure_is_exp_data <- function(x) {
  if (!is_exp_data(x)) {
    arg_name <- deparse(substitute(x))
    stop("The argument `", arg_name, "` must be `exp_data`.", call. = FALSE)
  }
}
ensure_is_val_data <- function(x) {
  if (!is_val_data(x)) {
    arg_name <- deparse(substitute(x))
    stop("The argument `", arg_name, "` must be `val_data`.", call. = FALSE)
  }
}

###### Attributes ######

#' Get experience period of `exp_data`
#'
#' @description
#'
#' `exp_start` gets the start of the overall experience period (inclusive).
#'
#' `exp_end` gets the end of the overall experience period (exclusive).
#'
#' @param exp_data The mortality experience data.
#' @returns A scalar `datey`.
#' @name exp_data_info
NULL

#' @rdname exp_data_info
#' @export
exp_start <- function(exp_data) {
  ensure_is_exp_data(exp_data)
  attr(exp_data, "exp_start", exact = TRUE)
}

#' @rdname exp_data_info
#' @export
exp_end <- function(exp_data) {
  ensure_is_exp_data(exp_data)
  attr(exp_data, "exp_end", exact = TRUE)
}

#' Get the as-at date of a `val_data` or a `base_table`
#'
#' @description
#'
#' Gets the as-at date of a valuation data or of a [base_table()].
#'
#' @param x A `val_data` or a [base_table()].
#' @returns A scalar `datey`.
#' @export
as_at <- function(x) {
  if (!is_val_data(x) && !inherits(x, "base_table")) {
    arg_name <- deparse(substitute(x))
    stop("The argument `", arg_name, "` must be `val_data` or a `base_table`.", call. = FALSE)
  }
  attr(x, "as_at", exact = TRUE)
}

###### Ctors ######

#' Create an `exp_data` or a `val_data`
#'
#' @description
#' Create a experience or valuation data from a list of columns, a `data.frame` or
#' `tibble` (or similar).
#'
#' The columns must be atomic, the same length and uniquely named. A column
#' name follows the rule for every name in **logmu** (see [name()]): it may hold
#' any characters, such as a full stop, a space or non-English letters, but it
#' has no leading, trailing or consecutive spaces and no control or invisible
#' character. It may not begin with a full stop: those names are reserved.
#' A column whose name is not a plain R name is read with
#' backticks, as in `` .i$`pension amount` ``.
#'
#' There *must* be a `birth` date column.
#'
#' A `count` column is optional. A row with a count stands for that many
#' identical rows, and every calculation treats it so. A count need not be a
#' whole number. It must be numeric, non-negative and finite, and anything else
#' is an error at once. Rows with a nil count are dropped.
#'
#' An `identity` column is optional. It says who each record is about, so that
#' **logmu** can check that nobody is counted twice. See the section below.
#'
#' Experience data must also contain (and valuation data must *not* contain)
#' - `E2R_start` and `E2R_end` date columns, and
#' - an `E2R_died` logical column.
#'
#' These special columns cannot contain NA and, if they are dates, they must be
#' `datey`.
#'
#' The experience data period and individual E2Rs must be *proper*:
#' - at the dataset level,  `exp_start` cannot be after `exp_end`, and
#' - at the record level, `E2R_start` cannot be after `E2R_end` and if they are
#' the same then `E2R_died` must be false.
#'
#' It is also an error if `birth` is after `E2R_start`.
#'
#' Where a value is at fault the error gives the rows it is in, counted in
#' `columns` as supplied.
#'
#' The experience data is trimmed to the experience period, i.e.
#' it is guaranteed that
#' `E2R_start` is not before `exp_start` and `E2R_end` is not after `exp_end`.
#' Records with empty E2Rs after trimming are dropped.
#'
#' @section Identity:
#' Counting the same person twice does not stand out, because it has little
#' effect on A/E. But it makes confidence intervals too narrow and model
#' selection too ready to accept a covariate.
#'
#' `identity` identifies the person and not the record. It can be numbers, text,
#' a factor or an encoded category, and it must be unique to the person across
#' the data. No value can be missing, which includes empty text and an invalid
#' category. If there is a `count` column then it must be 1 throughout, because a
#' record of several people is not about any one of them.
#'
#' In experience data a person may have more than one record, for instance if they
#' left and came back. It is an error if two records with the same `identity`
#' - have E2Rs that overlap within the experience period,
#' - have an E2R after the person died, or
#' - have different values of `birth`.
#'
#' In valuation data a person can have only one record.
#'
#' **logmu** does not combine records for you, because what to do if they
#' disagree is a matter of judgement. Somebody with two pensions usually needs
#' one record with the total.
#'
#' @param columns The list of columns (which includes things like `data.frame`
#' and `tibble`) to convert to an `exp_data` or `val_data`.
#' @param exp_start The start of the overall experience period (inclusive).
#' Must be before `exp_end`.
#' @param exp_end The end of the overall experience period (exclusive).
#' Must be after `exp_start`.
#' @param as_at The 'as at' date of the valuation data.
#' @param on_unreadable What to do about columns whose type **logmu** cannot
#' read (anything other than `double`, `integer`, `logical`, `character`,
#' `factor`, `datey`, `durationy`, `category_codes` or `naxp_encoded`):
#' `"error"` (the default) rejects them,
#' `"warn"` keeps them with a warning, and `"ignore"` keeps them silently. The
#' special columns (`birth`, the `E2R_*` columns, `count`, `identity`) are always
#' checked.
#' An `integer` column is read as ordinary numbers. A column that stands for a
#' category has to be encoded before it can be used (see [encode()]).
#' @returns An `exp_data` or `val_data`.
#' @name exp_and_val_data
NULL

#' @rdname exp_and_val_data
#' @export
exp_data <- function(columns, exp_start, exp_end,
                     on_unreadable = c("error", "warn", "ignore")) {
  on_unreadable <- match.arg(on_unreadable)
  new_exp_data(columns, exp_start, exp_end, on_unreadable = on_unreadable)
}

#' @rdname exp_and_val_data
#' @export
val_data <- function(columns, as_at, on_unreadable = c("error", "warn", "ignore")) {
  on_unreadable <- match.arg(on_unreadable)
  new_val_data(columns, as_at, on_unreadable = on_unreadable)
}

#' Create a `val_data` from an `exp_data`
#'
#' @description
#'
#' Creates a `val_data` from those individuals  in an `exp_data` who
#' were alive at the specified date.
#'
#' @param exp_data The `exp_data`.
#' @param as_at The as at date (a `datey`). If omitted, the *end* of the
#' experience period is used.
#' @returns A `val_data`.
#' @export
val_from_exp_data <- function(exp_data, as_at = NULL) {

  # These ensure that exp_data really is an exp_data
  start <- exp_start(exp_data)
  end <- exp_end(exp_data)

  if (is.null(as_at)) as_at <- end

  ensure_is_single_valid_datey(as_at)

  columns <- unclass(exp_data)

  # Get E2R columns
  start <- columns[["E2R_start"]]
  end <- columns[["E2R_end"]]
  died <- columns[["E2R_died"]]

  # and drop them
  columns[["E2R_start"]] <- NULL
  columns[["E2R_end"]] <- NULL
  columns[["E2R_died"]] <- NULL

  # mask = t in [a,b) or t == b and alive
  observed <- start <= as_at & as_at < end
  ended <- as_at == end & !died
  identity <- columns[["identity"]]
  if (!is.null(identity)) {
    # Somebody whose next record starts as this one ends is in the next one.
    person <- person_codes(identity)
    ended <- ended & !(person %in% person[observed])
  }
  keep <- observed | ended
  columns <- lapply(columns, function(x) {
    result <- x[keep]
    attributes(result) <- attributes(x)
    result
  })

  # NB Setting new_col_name to "" stops it re-checking count
  new_val_data(columns, as_at, new_col_name = "")
}

###### Column assignment ######

#' Add or assign a data column
#'
#' @description
#'
#' Add or assign a data column to `exp_data` or `val_data`.
#'
#' Every form of assignment is checked as the data was when it was made, so a
#' `count` that is negative or not finite is an error however it is assigned.
#' Assigning to chosen rows, as in `x[rows, "count"] <- value`, checks the whole
#' data again.
#'
#' @param x The `exp_data` or `val_data`.
#' @param name The `name` of the column to assign.
#' @param i,j The column, or the rows and columns, as for a data frame.
#' @param value The column values.
#' @returns The updated `exp_data` or `val_data`.
#' @name assign_column
NULL

#' @rdname assign_column
#' @export
`$<-.exp_data` <- function(x, name, value) {
  columns <- unclass(x)
  columns[[name]] <- value
  new_exp_data(columns, exp_start = exp_start(x), exp_end = exp_end(x), new_col_name = name)
}

#' @rdname assign_column
#' @export
`$<-.val_data` <- function(x, name, value) {
  columns <- unclass(x)
  columns[[name]] <- value
  new_val_data(columns, as_at = as_at(x), new_col_name = name)
}

# `[[<-` AND `[<-` GO THROUGH THE SAME CHECKS AS `$<-`. Without these methods
# the data frame's own would be used alone, and a bad value in a special column
# -- a NaN `count`, say -- would reach the engine unchecked.
#
# The assignment is done as a data frame does it and the result is then checked.
# A whole column by name is checked as `$<-` checks it. Anything else, such as
# chosen rows, is checked from scratch, which leaves nothing to reason about.
assigned_column_name <- function(i) {
  if (is.character(i) && length(i) == 1L && !is.na(i)) i
}

#' @rdname assign_column
#' @export
`[[<-.exp_data` <- function(x, i, value) {
  assigned <- NextMethod()
  new_exp_data(exp_data_columns(assigned), exp_start = exp_start(x), exp_end = exp_end(x),
               new_col_name = assigned_column_name(i))
}

#' @rdname assign_column
#' @export
`[[<-.val_data` <- function(x, i, value) {
  assigned <- NextMethod()
  new_val_data(exp_data_columns(assigned), as_at = as_at(x), new_col_name = assigned_column_name(i))
}

#' @rdname assign_column
#' @export
`[<-.exp_data` <- function(x, i, j, value) {
  assigned <- NextMethod()
  new_exp_data(exp_data_columns(assigned), exp_start = exp_start(x), exp_end = exp_end(x))
}

#' @rdname assign_column
#' @export
`[<-.val_data` <- function(x, i, j, value) {
  assigned <- NextMethod()
  new_val_data(exp_data_columns(assigned), as_at = as_at(x))
}

###### Internal ctors ######

new_exp_data <- function(columns, exp_start, exp_end, new_col_name = NULL,
                         on_unreadable = "error") {

  original_count <- if (typeof(columns) == "list") unclass(columns)[["count"]]

  columns <- process_data_columns(
    columns,
    is_exp = TRUE,
    new_col_name = new_col_name,
    on_unreadable = on_unreadable
    )

  if (!is_single_valid_datey(exp_start))
    stop("`exp_start` must be a single valid `datey`.", call. = FALSE)

  if (!is_single_valid_datey(exp_end))
    stop("`exp_end` must be a single valid `datey`.", call. = FALSE)

  if (exp_start >= exp_end)
    stop("There must be a non-zero time period between `exp_start` and `exp_end`.", call. = FALSE)

  # Rows with a nil count have been dropped by now, so an error has to translate
  # back to the rows the user supplied.
  row_numbers <- seq_along(columns[["birth"]])
  if (length(original_count) > length(row_numbers)) row_numbers <- which(original_count > 0)

  E2R_as_supplied <- columns[c("E2R_end", "E2R_died")]

  if (is.null(new_col_name) || new_col_name %in% c("birth", "E2R_start")) {
    unborn <- columns[["birth"]] > columns[["E2R_start"]]
    if (any(unborn))
      stop("Invalid E2Rs -- it is an error if `birth` is after `E2R_start`: see ",
           describe_rows(unborn, row_numbers), ".", call. = FALSE)
  }

  if (is.null(new_col_name) || new_col_name %in% c("E2R_start","E2R_end","E2R_died")) {

    E2R_start <- columns[["E2R_start"]]
    E2R_end <- columns[["E2R_end"]]
    E2R_died <- columns[["E2R_died"]]

    reversed <- E2R_start > E2R_end
    if (any(reversed))
      stop("Invalid E2Rs -- it is an error if `E2R_start` is after `E2R_end`: see ",
           describe_rows(reversed, row_numbers), ".", call. = FALSE)
    died_at_start <- E2R_start == E2R_end & E2R_died
    if (any(died_at_start))
      stop("Invalid E2Rs -- it is an error if `E2R_start` is the same as `E2R_end` and `E2R_died` is true: see ",
           describe_rows(died_at_start, row_numbers), ".", call. = FALSE)

    new_E2R_start <- ifelse(E2R_start >= exp_start, E2R_start, exp_start)
    keep_end <- E2R_end <= exp_end # <= not < because we want to retain deaths at end of E2R
    new_E2R_end <- ifelse(keep_end, E2R_end, exp_end)
    new_E2R_died <- ifelse(keep_end, E2R_died, FALSE)

    attributes(new_E2R_start) <- attributes(E2R_start)
    attributes(new_E2R_end) <- attributes(E2R_end)
    attributes(new_E2R_died) <- attributes(E2R_died)

    columns[["E2R_start"]] <- new_E2R_start
    columns[["E2R_end"]] <- new_E2R_end
    columns[["E2R_died"]] <- new_E2R_died

  }

  # Here because the records dropped below may include the death of somebody who
  # is in another record.
  if (is.null(new_col_name) || new_col_name %in% identity_depends_on)
    check_exp_identity(columns, E2R_as_supplied, exp_start, row_numbers)

  if (is.null(new_col_name) || new_col_name %in% c("E2R_start","E2R_end","E2R_died")) {

    # Remove E2Rs that have been made empty (or improper) by the above trimming
    has_E2R <- columns[["E2R_start"]] < columns[["E2R_end"]]
    if (!all(has_E2R)) {
      columns <- lapply(columns, function(x) {
        result <- x[has_E2R]
        attributes(result) <- attributes(x)
        result
      })
    }

  }

  structure(columns, class = exp_data_class, exp_start = exp_start, exp_end = exp_end, row.names = c(NA_integer_, -length(columns$birth)))
}

new_val_data <- function(columns, as_at, new_col_name = NULL,
                         on_unreadable = "error") {

  original_count <- if (typeof(columns) == "list") unclass(columns)[["count"]]

  columns <- process_data_columns(
    columns,
    is_exp = FALSE,
    new_col_name = new_col_name,
    on_unreadable = on_unreadable
    )

  if (!is_single_valid_datey(as_at))
    stop("`as_at` must be a single valid `datey`.", call. = FALSE)

  row_numbers <- seq_along(columns[["birth"]])
  if (length(original_count) > length(row_numbers)) row_numbers <- which(original_count > 0)
  if (is.null(new_col_name) || new_col_name %in% identity_depends_on)
    check_val_identity(columns, row_numbers)

  structure(columns, class = val_data_class, as_at = as_at, row.names = c(NA_integer_, -length(columns$birth)))
}


###### Helper methods ######

process_data_columns <- function(columns, is_exp, new_col_name, on_unreadable = "error") {

  if (typeof(columns) != "list")
    stop("`columns` is not a list.", call. = FALSE)

  col_names <- names(columns)
  if (is.null(col_names))
    stop("The columns must be named.", call. = FALSE)

  # Clear all columns attributes (including class) other than names
  attributes(columns) <- NULL
  names(columns) <- col_names

  index_first_duplicate <- anyDuplicated(col_names)
  if(index_first_duplicate > 0L)
    stop("Duplicate column name `", col_names[index_first_duplicate], "`", call. = FALSE)

  seen_birth <- FALSE
  seen_E2R_start <- FALSE
  seen_E2R_end <- FALSE
  seen_E2R_died <- FALSE
  seen_count <- FALSE

  common_len <- NULL

  special_names_LC <- c("birth", "e2r_start", "e2r_end", "e2r_died", "count", "identity")
  illegal_names_LC <- "e2r"

  for (i in seq_along(columns)) {

    col_name <- col_names[i]
    if (is.null(col_name) || is.na(col_name) || col_name == "")
      stop("Missing name for column ", i, ".", call. = FALSE)
    if (!is_valid_name(col_name))
      stop("Column ", i, " (", encodeString(col_name, quote = "\""), ") cannot be used as a column name: a column name must be ",
           valid_name_rule, ".", call. = FALSE)
    # A reserved-name rule, not part of the label rule: the pronouns `.i`,
    # `.t`, `.b` and `.x` and the settings of `batch()` are dotted names.
    if (startsWith(col_name, "."))
      stop("`", col_name, "` cannot be used as a column name: names beginning with a full stop are reserved.", call. = FALSE)

    if (col_name == "birth") seen_birth <- TRUE
    else if (col_name == "E2R_start") seen_E2R_start <- TRUE
    else if (col_name == "E2R_end") seen_E2R_end <- TRUE
    else if (col_name == "E2R_died") seen_E2R_died <- TRUE
    else if (col_name == "count") seen_count <- TRUE
    else if (col_name != "identity"){
      lower_col_name <- tolower(col_name)
      if (lower_col_name %in% special_names_LC)
        stop("`", col_name, "` is a special name but the case is wrong.", call. = FALSE)
      if (lower_col_name %in% illegal_names_LC)
        stop("`", col_name, "` cannot be used as a column name.", call. = FALSE)
    }

    column <- columns[[i]]

    if (!is.atomic(column))
      stop("Column name `", col_name, "` is not an atomic vector.", call. = FALSE)

    len <- length(column)
    if (is.null(common_len)) {
      common_len <- len
    } else if (len != common_len) {
      stop("Inconsistent column lengths -- column `", col_name,
        "` has ", len, " rows, but an earlier column has ",
        common_len, " rows,", call. = FALSE)
    }
  }

  if (!seen_birth) stop("Missing birth column.", call. = FALSE)

  if (is.null(new_col_name) || new_col_name == "birth")
    check_column_is_valid(columns, "birth")

  if ("identity" %in% col_names && (is.null(new_col_name) || new_col_name == "identity"))
    check_identity_is_valid(columns[["identity"]])

  if (is_exp) {

    if (!seen_E2R_start || !seen_E2R_end || !seen_E2R_died)
      stop("Exp data must contain columns named `E2R_start`, `E2R_end` and `E2R_died`.", call. = FALSE)

    if (is.null(new_col_name) || new_col_name == "E2R_start")
      check_column_is_valid(columns, "E2R_start")

    if (is.null(new_col_name) || new_col_name == "E2R_end")
      check_column_is_valid(columns, "E2R_end")

    if (is.null(new_col_name) || new_col_name == "E2R_died")
      check_column_is_valid(columns, "E2R_died")

  } else {

    if (seen_E2R_start || seen_E2R_end || seen_E2R_died)
      stop("Val data cannot contain columns named `E2R_start`, `E2R_end` or `E2R_died`.", call. = FALSE)

  }

  # Check that ordinary columns are of a type logmu can read. The special
  # columns are validated separately above, so they are exempt here.
  check_columns_are_readable(columns, new_col_name, on_unreadable)

  # Drop records with count == 0
  if (seen_count && (is.null(new_col_name) || new_col_name == "count")) {
    check_column_is_valid(columns, "count")
    non_zero_count <- columns$count > 0
    if (!all(non_zero_count)) {
      columns <- lapply(columns, function(x) {
        result <- x[non_zero_count]
        attributes(result) <- attributes(x)
        result
      })
    }
  }

  columns
}

# Says which rows are at fault, e.g. 'row 3' or 'rows 3, 8, 9, 12, 20 and 41
# more'. `sprintf()` because `paste()` writes 100000L as '1e+05'.
describe_rows <- function(is_bad, row_numbers = seq_along(is_bad)) {
  bad <- row_numbers[which(is_bad)]
  shown <- paste(sprintf("%d", bad[seq_len(min(5L, length(bad)))]), collapse = ", ")
  more <- length(bad) - 5L
  paste0(
    if (length(bad) == 1L) "row " else "rows ",
    shown,
    if (more > 0L) sprintf(" and %d more", more)
  )
}

###### Identity ######

# Assigning any of these can make records disagree about a person.
identity_depends_on <- c("identity", "birth", "count", "E2R_start", "E2R_end", "E2R_died")

check_identity_is_valid <- function(identity) {
  missing <- if (is_pure_numeric(identity)) {
    !is.finite(identity)
  } else if (is_pure_text(identity) || is.factor(identity)) {
    text <- as.character(identity)
    is.na(text) | !nzchar(trimws(text))
  } else if (is_category_codes(identity)) {
    category_domain_codes(identity) == 0L
  } else if (is_naxp_encoded(identity)) {
    naxp_codes(identity) == 0
  } else {
    stop("Column `identity` must be numbers, text, a factor or an encoded category.", call. = FALSE)
  }
  if (any(missing))
    stop("Column `identity` cannot have missing or invalid values: see ", describe_rows(missing), ".", call. = FALSE)
}

# The people as 1, 2, 3 and so on in order of appearance. Values that differ are
# different people: nothing is tidied up or matched.
person_codes <- function(identity) {
  if (is_category_codes(identity)) {
    identity <- category_domain_codes(identity)
  } else if (is_naxp_encoded(identity)) {
    identity <- naxp_codes(identity)
  } else if (is.factor(identity)) {
    identity <- as.character(identity)
  }
  match(identity, unique(identity))
}

check_identity_count <- function(columns, row_numbers) {
  grouped <- columns[["count"]] != 1
  if (any(grouped))
    stop("`count` must be 1 if there is an `identity` column: see ",
         describe_rows(grouped, row_numbers), ".", call. = FALSE)
}

# Says which rows conflict, e.g. 'rows 2 and 8, rows 3 and 41, and 17 more
# pairs'. In pairs, because a plain list would not say which goes with which.
describe_row_pairs <- function(first, second, row_numbers) {
  rows <- cbind(row_numbers[first], row_numbers[second])
  rows <- cbind(pmin(rows[, 1L], rows[, 2L]), pmax(rows[, 1L], rows[, 2L]))
  rows <- rows[order(rows[, 1L], rows[, 2L]), , drop = FALSE]
  shown <- seq_len(min(3L, nrow(rows)))
  more <- nrow(rows) - length(shown)
  paste0(
    paste(sprintf("rows %d and %d", rows[shown, 1L], rows[shown, 2L]), collapse = ", "),
    if (more > 0L) sprintf(", and %d more %s", more, if (more == 1L) "pair" else "pairs")
  )
}

# `columns` has the E2Rs trimmed to the period, but with the empty ones still in
# it, and `as_supplied` has the ends and deaths before trimming.
check_exp_identity <- function(columns, as_supplied, exp_start, row_numbers) {
  if (is.null(columns[["identity"]])) return(invisible())
  check_identity_count(columns, row_numbers)

  person <- person_codes(columns[["identity"]])
  clicks <- function(x) as.double(unclass(x))
  # From the start of the period, so that the sums below are small and exact.
  start <- clicks(columns[["E2R_start"]]) - clicks(exp_start)
  end <- clicks(columns[["E2R_end"]]) - clicks(exp_start)
  used <- which(start < end)

  first_used <- used[match(person[used], person[used])]
  birth <- clicks(columns[["birth"]])
  differs <- birth[used] != birth[first_used]
  if (any(differs))
    stop("Records with the same `identity` must have the same `birth`: see ",
         describe_row_pairs(first_used[differs], used[differs], row_numbers), ".", call. = FALSE)

  # Put everybody end to end on one line, in order of their starts. A record
  # overlaps if it starts before the furthest that any earlier one reaches, and
  # nobody reaches past their own stretch of the line.
  ordered <- used[order(person[used], start[used], method = "radix")]
  if (length(ordered) > 1L) {
    stretch <- person[ordered] * max(end[ordered])
    reach <- cummax(stretch + end[ordered])
    furthest <- cummax(ifelse(stretch + end[ordered] == reach, seq_along(ordered), 0L))
    last <- length(ordered)
    overlaps <- which(stretch[-1L] + start[ordered[-1L]] < reach[-last])
    if (length(overlaps) > 0L)
      stop("Records with the same `identity` cannot have E2Rs that overlap: see ",
           describe_row_pairs(ordered[furthest[overlaps]], ordered[overlaps + 1L], row_numbers), ".", call. = FALSE)
  }

  deaths <- which(as_supplied[["E2R_died"]])
  if (length(deaths) > 0L) {
    death <- clicks(as_supplied[["E2R_end"]])[deaths] - clicks(exp_start)
    deaths <- deaths[order(death, method = "radix")]
    earliest <- deaths[match(person[used], person[deaths])]
    late <- which(end[used] > (clicks(as_supplied[["E2R_end"]]) - clicks(exp_start))[earliest])
    if (length(late) > 0L)
      stop("Records with the same `identity` cannot have an E2R after the person died: see ",
           describe_row_pairs(earliest[late], used[late], row_numbers), ".", call. = FALSE)
  }
}

check_val_identity <- function(columns, row_numbers) {
  if (is.null(columns[["identity"]])) return(invisible())
  check_identity_count(columns, row_numbers)
  person <- person_codes(columns[["identity"]])
  first <- match(person, person)
  repeated <- which(first != seq_along(person))
  if (length(repeated) > 0L)
    stop("Valuation data cannot have more than one record with the same `identity`: see ",
         describe_row_pairs(first[repeated], repeated, row_numbers), ".", call. = FALSE)
}

check_column_is_valid <- function(columns, col_name) {
  column <- columns[[col_name]]
  # All reserved columns are `datey` except `E2R_died` and `count`
  if (col_name == "E2R_died") {
    if (!is_pure_logical(column))
      stop("Column `E2R_died` must be a `logical`.", call. = FALSE)

  } else if (col_name == "count") {
    if (!is_pure_numeric(column))
      stop("Column `count` must be a numeric.", call. = FALSE)
    bad_count <- !(is.finite(column) & column >= 0)
    if (any(bad_count))
      stop("A `count` column must be non-negative and finite: see ",
           describe_rows(bad_count), ".", call. = FALSE)
  } else {
    if (!datey::is_datey(column))
      stop("Column `", col_name, "` must be a `datey`.", call. = FALSE)
  }

  if (anyNA(column))
    stop("Column `", col_name, "` cannot contain NAs: see ",
         describe_rows(is.na(column)), ".", call. = FALSE)
}

# The column types logmu can read.
logmu_readable_types <- c("double", "integer", "logical", "character",
                          "factor", "datey", "durationy", "category_codes",
                          "naxp_encoded")

is_logmu_readable <- function(column) {
  is_pure_numeric(column) ||   # raw double or integer
    is_pure_logical(column) ||
    is_pure_text(column) ||
    is.factor(column) ||
    datey::is_datey(column) ||
    datey::is_durationy(column) ||
    is_category_codes(column) ||
    is_naxp_encoded(column)
}

# Apply the `on_unreadable` policy to any ordinary column logmu cannot read.
# The special columns (birth, E2R_*, count, identity) are validated elsewhere and exempt.
check_columns_are_readable <- function(columns, new_col_name, on_unreadable) {

  special <- c("birth", "E2R_start", "E2R_end", "E2R_died", "count", "identity")

  to_check <- if (is.null(new_col_name)) {
    setdiff(names(columns), special)
  } else if (new_col_name == "" || new_col_name %in% special) {
    character(0L)
  } else {
    new_col_name
  }

  if (length(to_check) == 0L) return(invisible())

  unreadable <- to_check[!vapply(columns[to_check], is_logmu_readable, logical(1L))]
  if (length(unreadable) == 0L) return(invisible())

  types <- vapply(unreadable, function(n) class(columns[[n]])[[1L]], character(1L))
  detail <- paste0("`", unreadable, "` (", types, ")", collapse = ", ")
  msg <- paste0(
    "logmu cannot read these column types: ", detail,
    ". Readable types are ", paste(logmu_readable_types, collapse = ", "), "."
  )

  switch(on_unreadable,
    error  = stop(msg, call. = FALSE),
    warn   = warning(msg, call. = FALSE),
    ignore = invisible()
  )
}
