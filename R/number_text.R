# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# Numbers as text, identically on every platform and in every locale.
#
# This is the form a number takes inside a label that logmu writes itself, such
# as the name of a library item looked up with parameters. It is not `format()`:
# there is no rounding and no choice of width. Each number is written with the
# fewest digits that identify the double exactly, so the text reads back to the
# same value on any platform, and two platforms given the same double write the
# same characters.
#
# The layout:
#  - zero is "0" and negative zero is "0" with a minus sign;
#  - plain notation from 0.000001 up to but not including 10^15;
#  - otherwise the form "1.5e-7" or "2e15", with a lower-case "e", no plus sign
#    and no leading zeros in the exponent;
#  - a whole number has no decimal point, and the decimal mark is a full stop
#    whatever `getOption("OutDec")` or the locale says;
#  - a minus sign, on the number or its exponent, is the true minus U+2212 by
#    default, as in `datey`'s `format()` for a duration, and the ASCII
#    hyphen-minus with `use_true_minus = FALSE`.
#
# The work is done in C++ (`src/number_text/NumberText.hpp`) so that other
# platforms can share or match it. Internal: not exported.
number_text <- function(x, use_true_minus = TRUE) {
  if (!is_pure_numeric(x) || !all(is.finite(x))) {
    stop("`x` must be finite numbers.", call. = FALSE)
  }
  if (!is_single_valid_logical(use_true_minus)) {
    stop("`use_true_minus` must be TRUE or FALSE.", call. = FALSE)
  }
  cpp_number_text(as.double(x), use_true_minus)
}
