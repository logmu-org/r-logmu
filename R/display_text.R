# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# Text on its way to somewhere that cannot show every character.
#
# logmu writes true characters: a minus sign, not a hyphen, and the Greek mu in
# the name of a mu-scaled table. A name or a label always HOLDS the true
# character. `display_text()` is the one place where a character is replaced by
# an ASCII stand-in, and it is applied only as text is printed, to a
# destination that cannot show the character.
#
# THE TABLE holds what logmu itself writes and what users are likely to put in
# a label. It cannot help with a script such as Chinese, which has no stand-in.
#
# WHICH ENTRIES APPLY is decided by code point and not by asking `iconv()`.
# On Windows `iconv()` does not return NA for a character the target encoding
# lacks: it picks a 'best fit', so it reports the true minus as representable
# in Latin-1 and then writes a hyphen, and it turns a less-than-or-equal sign
# into an equals sign. Latin-1 is exactly the code points up to U+00FF, so:
#
#   "unicode"  nothing is replaced;
#   "latin1"   every entry above U+00FF is replaced;
#   "ascii"    every entry is replaced.
#
# The characters are built with `intToUtf8()` so that this file stays ASCII.

display_substitutions <- local({
  entries <- list(
    list(0x2212L, "-", FALSE),     # minus sign
    list(0x00B1L, "+/-", FALSE),   # plus-minus sign
    list(0x03BCL, "mu", FALSE),    # Greek small letter mu
    list(0x00A0L, " ", FALSE),     # no-break space
    list(0x2264L, "<=", FALSE),    # less-than or equal to
    list(0x2265L, ">=", FALSE),    # greater-than or equal to
    list(0x2260L, "!=", FALSE),    # not equal to
    list(0x2013L, "-", FALSE),     # en dash
    list(0x2014L, "-", FALSE),     # em dash
    list(0x2026L, "...", FALSE),   # horizontal ellipsis
    list(0x2229L, "and", TRUE),    # intersection
    list(0x222AL, "or", TRUE),     # union
    list(0x2208L, "in", TRUE),     # element of
    list(0x2018L, "'", FALSE),     # left single quotation mark
    list(0x2019L, "'", FALSE),     # right single quotation mark
    list(0x201CL, "\"", FALSE),    # left double quotation mark
    list(0x201DL, "\"", FALSE)     # right double quotation mark
  )
  code_point <- vapply(entries, function(entry) entry[[1L]], integer(1L))
  list(
    code_point = code_point,
    character = intToUtf8(code_point, multiple = TRUE),
    replacement = vapply(entries, function(entry) entry[[2L]], character(1L)),
    # A word needs a space each side, and takes up any that are already there,
    # so `A` and `B` joined by an intersection sign read `A and B` whether or
    # not the sign was spaced.
    is_word = vapply(entries, function(entry) entry[[3L]], logical(1L))
  )
})

# What the console can show, from the locale of the session.
display_charset <- function() {
  locale <- l10n_info()
  if (isTRUE(locale[["UTF-8"]])) {
    "unicode"
  } else if (isTRUE(locale[["Latin-1"]])) {
    "latin1"
  } else {
    "ascii"
  }
}

# `x` with each character that `charset` cannot show replaced by its stand-in.
# Text that needs no change is returned as it was, attributes and all.
display_text <- function(x, charset = display_charset()) {
  if (!is.character(x) || identical(charset, "unicode")) return(x)
  if (!charset %in% c("latin1", "ascii")) {
    stop("`charset` must be \"unicode\", \"latin1\" or \"ascii\".", call. = FALSE)
  }

  # Only text that holds a non-ASCII character is marked as UTF-8, which makes
  # plain ASCII text, by far the usual case, cost one test.
  utf8 <- enc2utf8(x)
  affected <- which(Encoding(utf8) == "UTF-8")
  if (length(affected) == 0L) return(x)

  substitutions <- display_substitutions
  applies <- if (identical(charset, "latin1")) substitutions$code_point > 0xFFL else rep(TRUE, length(substitutions$code_point))

  text <- utf8[affected]
  for (index in which(applies)) {
    symbol <- substitutions$character[[index]]
    replacement <- substitutions$replacement[[index]]
    if (substitutions$is_word[[index]]) {
      text <- sub(paste0("^ *", symbol, " *"), paste0(replacement, " "), text, perl = TRUE)
      text <- sub(paste0(" *", symbol, " *$"), paste0(" ", replacement), text, perl = TRUE)
      text <- gsub(paste0(" *", symbol, " *"), paste0(" ", replacement, " "), text, perl = TRUE)
    } else {
      text <- gsub(symbol, replacement, text, fixed = TRUE)
    }
  }
  x[affected] <- text
  x
}
