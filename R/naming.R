# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# The three kinds of name. Every name in the package is one of them, and the
# rules are the same on every platform (see the logmu naming design note):
#
#  - an identifier is a name that logmu or a provider chooses and that the user
#    writes in code: a library parameter name, a struct field of a category map;
#  - a library name is a library namespace or item name;
#  - a label is everything else: an object's name, the labels of includes,
#    covariates and analyses, a data column, and a text parameter value.
#
# Reserved names, uniqueness and whether two names may differ by case alone are
# rules of the thing being named and are checked where it is made.

# ---- identifiers -------------------------------------------------------------

valid_identifier_rule <- paste0(
  "start with a letter, contain only ASCII letters, digits and underscores, ",
  "and have no consecutive or trailing underscores"
)

# `\A` and `\z`, not `^` and `$`: in a Perl-style pattern `$` also matches
# before a final newline, which would let "LTR\n" through.
is_valid_identifier <- function(x) {
  is_single_valid_text(x) &&
    grepl("\\A[A-Za-z][A-Za-z0-9_]*\\z", x, perl = TRUE) &&
    !grepl("__", x, fixed = TRUE) &&
    !endsWith(x, "_")
}

# ---- library names -----------------------------------------------------------

library_name_excluded_characters <- "!\"#$%&'*;<>?@\\^`|~"

# What is wrong with `x` as a library namespace or item name, or NULL if
# nothing is.
library_name_problem <- function(x) {
  if (!is_single_valid_text(x) || !nzchar(x)) {
    return("must be a single string that is not blank")
  }
  codes <- suppressWarnings(tryCatch(utf8ToInt(enc2utf8(x)), error = function(e) NA_integer_))
  if (anyNA(codes) || any(codes < 32L | codes > 126L)) {
    return("must contain only printable ASCII characters")
  }
  if (any(codes %in% utf8ToInt(library_name_excluded_characters))) {
    return(paste0(
      "must not contain any of ",
      paste(strsplit(library_name_excluded_characters, "")[[1L]], collapse = " ")
    ))
  }
  if (startsWith(x, " ") || endsWith(x, " ") || grepl("  ", x, fixed = TRUE)) {
    return("must have no leading, trailing or consecutive spaces")
  }
  if (startsWith(x, ":") || endsWith(x, ":") || grepl("::", x, fixed = TRUE)) {
    return("must have no leading, trailing or consecutive colons")
  }
  NULL
}

# ---- labels ------------------------------------------------------------------

valid_name_rule <- paste0(
  "not blank, with no leading, trailing or consecutive spaces, and no control ",
  "or invisible character such as a tab or a no-break space"
)

# The characters a label may not hold, by Unicode general category so that the
# answer does not depend on the locale: controls (Cc), invisible format
# characters (Cf), line and paragraph separators (Zl, Zp), and every space
# separator (Zs) other than the ordinary space U+0020.
label_excluded_pattern <- "[\\p{Cc}\\p{Cf}\\p{Zl}\\p{Zp}]|(?! )\\p{Zs}"

# A label is a single string that is not blank, has no leading, trailing or
# consecutive spaces and holds none of the excluded characters. A tab or a
# newline in a name is never intended and would break the printing that lines
# names up in columns; a no-break space or a zero-width space makes two names
# look the same when they are not. Text that is not valid in its declared
# encoding is refused, since its characters cannot be known.
is_valid_name <- function(x) {
  if (!is_single_valid_text(x) || !nzchar(x)) return(FALSE)
  x <- enc2utf8(x)
  if (!validUTF8(x)) return(FALSE)
  if (startsWith(x, " ") || endsWith(x, " ") || grepl("  ", x, fixed = TRUE)) return(FALSE)
  !grepl(label_excluded_pattern, x, perl = TRUE)
}

ensure_is_valid_name <- function(x) {
  if (!is_valid_name(x)) {
    arg_name <- deparse(substitute(x))
    stop("`", arg_name, "` must be a valid name, i.e. a single string that is ",
         valid_name_rule, ".", call. = FALSE)
  }
}

# The same rule over a vector of labels -- list names, `names<-` values and the
# labels the package generates for itself all come through here, so a generator
# that breaks the rule fails in the suite rather than in a chart title.
ensure_are_valid_names <- function(x, what) {
  if (!is.character(x)) {
    stop("`", what, "` must be character.", call. = FALSE)
  }
  bad <- !vapply(unname(x), function(one) is_valid_name(one), logical(1L))
  if (any(bad)) {
    stop("`", what, "` must be valid names, i.e. ", valid_name_rule, "; got ",
         paste0("\"", x[bad], "\"", collapse = ", "), ".", call. = FALSE)
  }
  invisible(x)
}
