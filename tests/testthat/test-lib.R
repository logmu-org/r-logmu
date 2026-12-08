# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# The library: `register_lib()`, `unregister_lib()`, `list_lib()`, `lib()` and
# its typed versions. The rules are in the logmu-docs note 'Library --
# registered library items (2026-11-19)'.
#
# The exported `register_lib()` finds its owner from where it is called, and
# every call in this file comes from logmu's own namespace. The ownership tests
# therefore use the internal `lib_register(owner, ...)`, which is the same
# function with the owner given.

# Every test starts from an empty registry.
clear_lib <- function() {
  for (ns in ls(lib_registry$owners, all.names = TRUE)) {
    lib_unregister(lib_registry$owners[[ns]], ns)
  }
}

# The tests name their items by qualified name, which registration itself does
# not take.
register_item <- function(qualified_name, type, constructor, description = "d") {
  parts <- lib_split_qualified_name(qualified_name, "qualified_name")
  register_lib(type, parts$ns, constructor, description, name = parts$name)
}
register_as <- function(owner, qualified_name, type, constructor, description = "d") {
  parts <- lib_split_qualified_name(qualified_name, "qualified_name")
  lib_register(owner, type, parts$ns, constructor, description, parts$name)
}

flat <- function() mortality_const(log_mu = -4)
flat_with <- function(log_mu) mortality_const(log_mu = log_mu)
true_minus <- intToUtf8(0x2212L)

# ---- names -------------------------------------------------------------------

test_that("a name may hold spaces, brackets and a slash", {
  clear_lib()
  for (item_name in c("S4PMA", "AM92 (Ult)", "A1967/70", "a:b", "x-y_z.1", "[60, 70)", "a+b=c")) {
    expect_null(lib_name_problem(item_name))
    qualified_name <- paste0("Test::", item_name)
    register_item(qualified_name, "mortality", flat, "d")
    expect_identical(name(lib(qualified_name)), qualified_name)
  }
  clear_lib()
})

test_that("each excluded character is refused", {
  excluded <- strsplit("!\"#$%&'*;<>?@\\^`|~", "")[[1L]]
  expect_length(excluded, 18L)
  for (character in excluded) {
    expect_match(lib_name_problem(paste0("a", character, "b")), "must not contain any of", fixed = TRUE)
  }
})

test_that("only printable ASCII is allowed", {
  expect_match(lib_name_problem("a\tb"), "printable ASCII")
  expect_match(lib_name_problem("a\nb"), "printable ASCII")
  expect_match(lib_name_problem(intToUtf8(c(97L, 233L))), "printable ASCII")
  expect_match(lib_name_problem(intToUtf8(c(97L, 127L))), "printable ASCII")
  expect_match(lib_name_problem(paste0("a", true_minus)), "printable ASCII")
})

test_that("spaces and colons may not lead, trail or repeat", {
  for (bad in c(" a", "a ", "a  b")) expect_match(lib_name_problem(bad), "spaces")
  for (bad in c(":a", "a:", "a::b")) expect_match(lib_name_problem(bad), "colons")
  for (bad in list("", NA_character_, c("a", "b"), 1, NULL)) expect_match(lib_name_problem(bad), "single string")
})

test_that("a qualified name holds '::' exactly once", {
  expect_identical(lib_split_qualified_name("CMI::S4PMA", "x"), list(ns = "CMI", name = "S4PMA"))
  expect_identical(lib_split_qualified_name("a:b::c:d", "x"), list(ns = "a:b", name = "c:d"))
  for (bad in c("S4PMA", "CMI:S4PMA", "CMI::", "CMI::a::b", "CMI::a::")) {
    expect_error(lib_split_qualified_name(bad, "x"), "must be a qualified name")
  }
  expect_error(lib_split_qualified_name("::S4PMA", "x"), "The namespace")
  expect_error(lib_split_qualified_name("CMI:::S4PMA", "x"), "The item name")
  expect_error(lib_split_qualified_name("CMI ::S4PMA", "x"), "The namespace .* spaces")
  expect_error(lib_split_qualified_name(1, "x"), "must be a qualified name")
})

test_that("case folding touches only A to Z", {
  expect_identical(lib_fold_case("AbC xyZ 123 [I]"), "abc xyz 123 [i]")
})

# ---- registration ------------------------------------------------------------

test_that("register_lib() returns the qualified name invisibly and constructs nothing", {
  clear_lib()
  constructed <- 0L
  result <- withVisible(register_item("Test::Flat", "mortality", function() {
    constructed <<- constructed + 1L
    flat()
  }, "A constant"))
  expect_false(result$visible)
  expect_identical(result$value, "Test::Flat")
  expect_identical(constructed, 0L)
  lib("Test::Flat")
  lib("Test::Flat")
  expect_identical(constructed, 2L)
  clear_lib()
})

test_that("a repeat registration is an error, even by the owner", {
  clear_lib()
  register_item("Test::Flat", "mortality", flat, "d")
  expect_error(register_item("Test::Flat", "mortality", flat, "d"), "`Test::Flat` is already registered")
  clear_lib()
})

test_that("no two names may differ by case alone", {
  clear_lib()
  register_item("Test::Flat", "mortality", flat, "d")
  expect_error(register_item("Test::FLAT", "mortality", flat, "d"), "differs only by case from the registered item `Test::Flat`")
  expect_error(register_item("TEST::Other", "mortality", flat, "d"), "differs only by case from the registered namespace `Test`")
  clear_lib()
})

test_that("a namespace belongs to the first package to register into it", {
  clear_lib()
  register_as("pkgA", "Test::One", "mortality", flat, "d")
  register_as("pkgA", "Test::Two", "mortality", flat, "d")
  expect_error(
    register_as("pkgB", "Test::Three", "mortality", flat, "d"),
    "The namespace `Test` is owned by package `pkgA`, so package `pkgB` cannot register into it"
  )
  expect_error(
    register_as(NA_character_, "Test::Three", "mortality", flat, "d"),
    "so this session \\(not a package\\) cannot register into it"
  )
  # One package may own several namespaces.
  register_as("pkgA", "Other::One", "mortality", flat, "d")
  expect_identical(list_lib()$package, c("pkgA", "pkgA", "pkgA"))
  clear_lib()
})

test_that("a script registers as the session", {
  clear_lib()
  register_as(NA_character_, "Mine::One", "mortality", flat, "d")
  register_as(NA_character_, "Mine::Two", "mortality", flat, "d")
  expect_identical(list_lib()$package, c(NA_character_, NA_character_))
  expect_error(register_as("pkgA", "Mine::Three", "mortality", flat, "d"), "owned by this session")
  expect_identical(lib_calling_package(globalenv()), NA_character_)
  expect_identical(lib_calling_package(asNamespace("logmu")), "logmu")
  expect_identical(lib_calling_package(new.env(parent = asNamespace("stats"))), "stats")
  clear_lib()
})

test_that("`std` is reserved for logmu, in any casing", {
  clear_lib()
  expect_error(register_as("pkgA", "std::X", "mortality", flat, "d"), "`std` is reserved for logmu")
  expect_error(register_as(NA_character_, "std::X", "mortality", flat, "d"), "`std` is reserved for logmu")
  expect_error(register_as("logmu", "STD::X", "mortality", flat, "d"), "`std` is reserved for logmu")
  expect_error(register_as("pkgA", "Std::X", "mortality", flat, "d"), "`std` is reserved for logmu")
  register_as("logmu", "std::X", "mortality", flat, "d")
  expect_identical(name(lib("std::X")), "std::X")
  clear_lib()
})

test_that("registration refuses a bad type, description or constructor", {
  clear_lib()
  expect_error(register_item("Test::X", "table", flat, "d"), "`type` must be one of")
  expect_error(register_item("Test::X", c("mortality", "variable"), flat, "d"), "`type` must be one of")
  for (bad in list("", "  ", NA_character_, c("a", "b"), 1, "two\nlines")) {
    expect_error(register_item("Test::X", "mortality", flat, bad), "`description` must be a single line")
  }
  expect_error(register_item("Test::X", "mortality", "flat", "d"), "`constructor` must be a function")
  expect_error(register_item("Test::X", "mortality", sum, "d"), "`constructor` must be a function")
  expect_error(register_item("Test::X", "mortality", function(...) flat(), "d"), "must not have a `...` argument")
  expect_error(register_item("Bad name!::X", "mortality", flat, "d"), "The namespace .* must not contain")
  expect_identical(nrow(list_lib()), 0L)
})

test_that("the item name is the constructor's own name unless `name` is given", {
  clear_lib()
  S4PMA <- function() flat()
  result <- withVisible(register_lib("mortality", "Test", S4PMA, "d"))
  expect_false(result$visible)
  expect_identical(result$value, "Test::S4PMA")
  expect_identical(name(lib("Test::S4PMA")), "Test::S4PMA")
  register_lib("mortality", "Test", S4PMA, "d", name = "AM92 (Ult)")
  expect_identical(list_lib("Test")$name, c("AM92 (Ult)", "S4PMA"))

  expect_error(register_lib("mortality", "Test", function() flat(), "d"), "Give `name`")
  expect_error(register_lib("mortality", "Test", stats::sd, "d"), "Give `name`")
  expect_error(register_lib("mortality", "Te;st", S4PMA, "d"), "`ns` must not contain")
  expect_error(register_lib("mortality", "Test::X", S4PMA, "d"), "`ns` must have no leading, trailing or consecutive colons")
  expect_error(register_lib("mortality", "Test", S4PMA, "d", name = "a::b"), "`name` must have no leading, trailing or consecutive colons")
  expect_error(register_lib("mortality", "Test", S4PMA, "d", name = 1), "`name` must be a single string")
  expect_identical(nrow(list_lib()), 2L)
  clear_lib()
})

test_that("the signature is read from the constructor's arguments", {
  signature <- lib_read_signature(function(
    LTR,
    sex = ~character(1),
    smoothing = 7,
    overlay = TRUE,
    basis = "core",
    weights = c(0.2, 0.4, 0.6, 0.2),
    years = ~double(4),
    rates = ~double(),
    flags = ~logical(2),
    w = c(0.2, 0.4) ~ double(),
    tags = c("a", "b") ~ character(),
    count = 3L,
    pair = c(1, 2) ~ double(2)
  ) NULL)
  expect_identical(signature$names, c(
    "LTR", "sex", "smoothing", "overlay", "basis", "weights", "years", "rates", "flags", "w", "tags", "count", "pair"
  ))
  expect_identical(signature$types, c(
    "double", "character", "double", "logical", "character", "double", "double", "double", "logical",
    "double", "character", "double", "double"
  ))
  expect_identical(signature$lengths, c(1L, 1L, 1L, 1L, 1L, 4L, 4L, NA, 2L, NA, NA, 1L, 2L))
  expect_identical(signature$defaults, list(
    smoothing = 7, overlay = TRUE, basis = "core", weights = c(0.2, 0.4, 0.6, 0.2),
    w = c(0.2, 0.4), tags = c("a", "b"), count = 3, pair = c(1, 2)
  ))

  plain <- lib_read_signature(function() NULL)
  expect_identical(plain, list(names = character(0L), types = character(0L), lengths = integer(0L), defaults = list()))
})

test_that("a default is evaluated once, at registration, where the constructor was made", {
  clear_lib()
  base_rate <- 0.5
  seen <- NULL
  register_item("Test::P", "mortality", function(rate = base_rate * 2, named = c(a = 1, b = 2)) {
    seen <<- list(rate = rate, named = named)
    flat()
  })
  base_rate <- 9
  expect_identical(name(lib("Test::P")), "Test::P")
  # Names on a vector are dropped, in a default and in a value.
  expect_identical(seen, list(rate = 1, named = c(1, 2)))
  expect_identical(name(lib("Test::P", named = c(x = 1L, y = 2L))), "Test::P")
  expect_identical(seen, list(rate = 1, named = c(1, 2)))
  clear_lib()
})

test_that("a type is written as double(), character() or logical()", {
  clear_lib()
  malformed <- "The type of `a` must be written as"
  expect_error(lib_read_signature(function(a = ~integer(1)) NULL), malformed)
  expect_error(lib_read_signature(function(a = ~numeric(1)) NULL), malformed)
  expect_error(lib_read_signature(function(a = ~double) NULL), malformed)
  expect_error(lib_read_signature(function(a = ~"double") NULL), malformed)
  expect_error(lib_read_signature(function(a = ~double(0)) NULL), malformed)
  expect_error(lib_read_signature(function(a = ~double(-1)) NULL), malformed)
  expect_error(lib_read_signature(function(a = ~double(1.5)) NULL), malformed)
  expect_error(lib_read_signature(function(a = ~double(n)) NULL), malformed)
  expect_error(lib_read_signature(function(a = ~double(1, 2)) NULL), malformed)
  expect_error(lib_read_signature(function(a = ~double(length = 1)) NULL), malformed)
  expect_error(lib_read_signature(function(a = ~base::double(1)) NULL), malformed)
  expect_error(lib_read_signature(function(a = 1 ~ integer(1)) NULL), malformed)
  # The length may be written as a whole number of either kind.
  expect_identical(lib_read_signature(function(a = ~logical(3L)) NULL)$lengths, 3L)
  expect_identical(lib_read_signature(function(a = ~logical(3)) NULL)$lengths, 3L)
})

test_that("a default must be a valid value of its type and length", {
  default_error <- function(constructor, message) {
    expect_error(lib_read_signature(constructor), paste0("The default for `a` ", message))
  }
  default_error(function(a = NULL) NULL, "must be a number, a string or TRUE or FALSE")
  default_error(function(a = list(1)) NULL, "must be a number, a string or TRUE or FALSE")
  default_error(function(a = sum) NULL, "must be a number, a string or TRUE or FALSE")
  default_error(function(a = character(0)) NULL, "must hold at least one value")
  default_error(function(a = NaN) NULL, "must be a single finite number")
  default_error(function(a = Inf) NULL, "must be a single finite number")
  default_error(function(a = NA_real_) NULL, "must be a single finite number")
  default_error(function(a = factor("x")) NULL, "must be a number, a string or TRUE or FALSE")
  default_error(function(a = datey::datey(2020)) NULL, "must be a single finite number")
  default_error(function(a = c(1, NA)) NULL, "must be 2 finite numbers")
  default_error(function(a = matrix(1:4, 2L)) NULL, "must be 4 finite numbers")
  default_error(function(a = "") NULL, "must be a single string")
  default_error(function(a = "a\tb") NULL, "must be a single string")
  default_error(function(a = c("a", " b")) NULL, "must be 2 strings")
  default_error(function(a = NA) NULL, "must be TRUE or FALSE")
  default_error(function(a = c(TRUE, NA)) NULL, "must be 2 values, each TRUE or FALSE")
  default_error(function(a = undefined_thing) NULL, "could not be evaluated")
  default_error(function(a = b, b = 1) NULL, "could not be evaluated")
  # In the two-sided form the default agrees with the type and the length.
  default_error(function(a = 1 ~ character(1)) NULL, "must be a single string")
  default_error(function(a = "x" ~ double()) NULL, "must be one or more finite numbers")
  default_error(function(a = TRUE ~ double()) NULL, "must be one or more finite numbers")
  default_error(function(a = c(1, 2) ~ double(3)) NULL, "must be 3 finite numbers")
  default_error(function(a = c(1, 2) ~ logical()) NULL, "must be one or more values, each TRUE or FALSE")
  default_error(function(a = character(0) ~ character()) NULL, "must be one or more strings")
})

test_that("parameter names are checked", {
  clear_lib()
  signature_of <- function(parameter_name) {
    constructor <- function() flat()
    formals(constructor) <- stats::setNames(alist(x = ), parameter_name)
    lib_read_signature(constructor)
  }
  for (bad in c("1a", "_a", "a__b", "a_", "a.b", "a b", paste0("a", intToUtf8(233L)))) {
    expect_error(signature_of(bad), "must start with a letter")
  }
  for (reserved in c("qualified_name", "ns", "name")) {
    expect_error(signature_of(reserved), "which are arguments of `lib\\(\\)`")
  }
  expect_error(lib_read_signature(function(a, A) NULL), "differ by case alone")
  expect_error(lib_read_signature(function(...) NULL), "must not have a `...` argument")
  expect_error(lib_read_signature(function(a, ...) NULL), "must not have a `...` argument")
  for (good in c("a", "LTR", "a_b", "a1_2b", "Q", "use_true_minus", "q")) {
    expect_identical(signature_of(good)$names, good)
  }
  # A refused signature registers nothing.
  expect_error(register_item("Test::X", "mortality", function(a = ~integer(1)) flat()), "must be written as")
  expect_identical(nrow(list_lib()), 0L)
})

# ---- unregistering -----------------------------------------------------------

test_that("unregister_lib() removes a namespace and everything in it", {
  clear_lib()
  register_item("Test::One", "mortality", flat, "d")
  register_item("Test::Two", "mortality", flat, "d")
  register_item("Keep::One", "mortality", flat, "d")
  result <- withVisible(unregister_lib("Test"))
  expect_false(result$visible)
  expect_true(result$value)
  expect_identical(list_lib()$ns, "Keep")
  expect_error(lib("Test::One"), "No library namespace `Test` is registered")
  expect_false(unregister_lib("Test"))

  # The names are free again, in any casing.
  register_item("TEST::one", "mortality", flat, "d")
  expect_identical(name(lib("TEST::one")), "TEST::one")
  clear_lib()
})

test_that("only the owner may unregister, and the casing must be right", {
  clear_lib()
  register_as("pkgA", "Test::One", "mortality", flat, "d")
  expect_error(lib_unregister("pkgB", "Test"), "owned by package `pkgA`, so package `pkgB` cannot remove it")
  expect_error(lib_unregister(NA_character_, "Test"), "cannot remove it")
  expect_error(lib_unregister("pkgA", "test"), "Did you mean `Test`")
  expect_error(lib_unregister("pkgA", "Te st!"), "`ns` must not contain")
  expect_identical(nrow(list_lib()), 1L)
  expect_true(lib_unregister("pkgA", "Test"))
  expect_identical(nrow(list_lib()), 0L)
})

# ---- listing -----------------------------------------------------------------

test_that("list_lib() is a data frame, sorted by namespace and then name", {
  clear_lib()
  empty <- list_lib()
  expect_identical(class(empty), c("lib_listing", "data.frame"))
  expect_true(is.data.frame(empty))
  expect_identical(names(empty), c("ns", "name", "type", "parameters", "description", "package"))
  expect_identical(nrow(empty), 0L)
  expect_identical(vapply(empty, typeof, ""), c(
    ns = "character", name = "character", type = "character",
    parameters = "list", description = "character", package = "character"
  ))

  register_as("pkgB", "Zed::b", "mortality", flat, "last")
  register_as("pkgA", "Alpha::b", "mortality", flat, "second")
  register_as("pkgB", "Zed::B2", "mortality", flat, "third")
  register_as("pkgA", "Alpha::A", "base_table", function() NULL, "first")
  listing <- list_lib()
  expect_identical(class(listing), c("lib_listing", "data.frame"))
  expect_identical(listing$ns, c("Alpha", "Alpha", "Zed", "Zed"))
  expect_identical(listing$name, c("A", "b", "B2", "b"))
  expect_identical(listing$type, c("base_table", "mortality", "mortality", "mortality"))
  expect_identical(listing$description, c("first", "second", "third", "last"))
  expect_identical(listing$package, c("pkgA", "pkgA", "pkgB", "pkgB"))

  expect_identical(list_lib("Zed")$name, c("B2", "b"))
  expect_identical(nrow(list_lib("Nothing")), 0L)
  expect_error(list_lib("zed"), "Did you mean `Zed`")
  expect_error(list_lib("a;b"), "`ns` must not contain")
  clear_lib()
})

test_that("parameters are listed as structured data", {
  clear_lib()
  register_item("Test::Plain", "mortality", flat, "d")
  register_item(
    "Test::With", "mortality",
    function(LTR, smoothing = 7, sex = "M", tags = ~character(), w = c(0.2, 0.4) ~ double(), on = ~logical(2)) flat()
  )
  listing <- list_lib("Test")
  plain <- listing$parameters[[1L]]
  expect_identical(class(plain), "data.frame")
  expect_identical(names(plain), c("name", "type", "length", "default"))
  expect_identical(nrow(plain), 0L)

  with <- listing$parameters[[2L]]
  expect_identical(with$name, c("LTR", "smoothing", "sex", "tags", "w", "on"))
  expect_identical(with$type, c("double", "double", "character", "character", "double", "logical"))
  expect_identical(with$length, c(1L, 1L, 1L, NA, NA, 2L))
  expect_identical(with$default, list(NULL, 7, "M", NULL, c(0.2, 0.4), NULL))
  clear_lib()
})

# ---- lookup ------------------------------------------------------------------

test_that("the two ways of naming an item are equivalent", {
  clear_lib()
  register_item("Test::AM92 (Ult)", "mortality", flat, "d")
  by_string <- lib("Test::AM92 (Ult)")
  by_parts <- lib(ns = "Test", name = "AM92 (Ult)")
  expect_identical(by_string, by_parts)
  expect_identical(name(by_string), "Test::AM92 (Ult)")

  expect_error(lib("Test::AM92 (Ult)", ns = "Test"), "not a mixture")
  expect_error(lib("Test::AM92 (Ult)", name = "AM92 (Ult)"), "not a mixture")
  expect_error(lib(ns = "Test"), "or both `ns` and `name`")
  expect_error(lib(name = "AM92 (Ult)"), "or both `ns` and `name`")
  expect_error(lib(), "or both `ns` and `name`")
  expect_error(lib(ns = "Te;st", name = "x"), "`ns` must not contain")
  expect_error(lib(ns = "Test", name = "a::b"), "`name` must have no leading, trailing or consecutive colons")
  expect_error(lib("AM92"), "must be a qualified name")
  expect_error(lib(42), "must be a qualified name")
  clear_lib()
})

test_that("a lookup is case sensitive and never falls back", {
  clear_lib()
  register_item("Test::Flat", "mortality", flat, "d")
  expect_error(lib("Test::flat"), "No library item `Test::flat` is registered. Names are case sensitive: did you mean `Test::Flat`", fixed = TRUE)
  expect_error(lib("test::Flat"), "did you mean `Test::Flat`", fixed = TRUE)
  expect_error(lib("test::Other"), "No library namespace `test` is registered. Names are case sensitive: did you mean `Test`", fixed = TRUE)
  expect_error(lib("Test::Other"), "No library item `Test::Other` is registered. `list_lib(\"Test\")` shows what is.", fixed = TRUE)
  expect_error(lib("Absent::Flat"), "No library namespace `Absent` is registered. Is the package that provides it loaded?", fixed = TRUE)
  # An R package of the same name is not consulted.
  expect_error(lib("stats::sd"), "No library namespace `stats` is registered")
  expect_error(lib("base::pi"), "No library namespace `base` is registered")
  clear_lib()
})

test_that("parameters are never read from the string", {
  clear_lib()
  register_item("Test::Flat", "mortality", flat_with, "d")
  expect_error(lib("Test::Flat(log_mu = 0.5)"), "No library item `Test::Flat(log_mu = 0.5)` is registered", fixed = TRUE)
  clear_lib()
})

test_that("every parameter must be named, known and present", {
  clear_lib()
  seen <- NULL
  register_item(
    "Test::P", "mortality",
    function(LTR, smoothing = 7, sex = ~character(1)) {
      seen <<- list(LTR = LTR, smoothing = smoothing, sex = sex)
      flat()
    }
  )
  expect_error(lib("Test::P", 0.015, sex = "M"), "Every parameter must be named")
  expect_error(lib("Test::P", sex = "M"), "`Test::P` needs a value for `LTR`")
  expect_error(lib("Test::P"), "`Test::P` needs a value for `LTR`, `sex`")
  expect_error(lib("Test::P", LTR = 0.015, sex = "M", extra = 1), "`Test::P` has no parameter `extra`. Its parameters are `LTR`, `smoothing`, `sex`.", fixed = TRUE)
  # No partial matching and no case folding of parameter names.
  expect_error(lib("Test::P", LT = 0.015, sex = "M"), "has no parameter `LT`")
  expect_error(lib("Test::P", ltr = 0.015, sex = "M"), "has no parameter `ltr`")
  expect_error(lib("Test::P", LTR = 0.015, LTR = 0.02, sex = "M"), "`LTR` is given more than once")
  expect_null(seen)

  # Defaults are filled in, the order written does not matter, and an integer
  # arrives as a double.
  lib("Test::P", sex = "F", LTR = 2L)
  expect_identical(seen, list(LTR = 2, smoothing = 7, sex = "F"))
  lib("Test::P", smoothing = 7.5, LTR = 0.015, sex = "M")
  expect_identical(seen, list(LTR = 0.015, smoothing = 7.5, sex = "M"))

  register_item("Test::Plain", "mortality", flat, "d")
  expect_error(lib("Test::Plain", LTR = 1), "has no parameter `LTR`. It takes no parameters.", fixed = TRUE)
  clear_lib()
})

test_that("a parameter cannot be mistaken for an argument of lib()", {
  clear_lib()
  seen <- NULL
  register_item(
    "Test::Q", "mortality",
    function(q = ~character(1), n = ~character(1), u) {
      seen <<- list(q = q, n = n, u = u)
      flat()
    }
  )
  lib("Test::Q", q = "Test::Other", n = "x", u = 1)
  expect_identical(seen, list(q = "Test::Other", n = "x", u = 1))
  clear_lib()
})

test_that("parameter values are a single finite number or a single string", {
  clear_lib()
  register_item("Test::P", "mortality", function(rate, sex = ~character(1)) flat())
  for (bad in list("0.015", c(1, 2), NA_real_, NaN, Inf, -Inf, TRUE, NULL, list(1), factor("a"), datey::datey(2020))) {
    expect_error(lib("Test::P", rate = bad, sex = "M"), "The parameter `rate` of `Test::P` must be a single finite number")
  }
  for (bad in list(1, c("a", "b"), NA_character_, "", " M", "M ", "a  b", "a\tb", intToUtf8(c(0x61L, 0xA0L, 0x62L)), NULL)) {
    expect_error(lib("Test::P", rate = 1, sex = bad), "The parameter `sex` of `Test::P` must be a single string")
  }
  clear_lib()
})

# ---- the name of a looked-up object ------------------------------------------

test_that("the name is the qualified name and the parameters supplied", {
  clear_lib()
  register_item(
    "Test::P", "mortality",
    function(LTR, smoothing = 7, sex = "M") mortality_const(log_mu = -4, name = "set by the provider")
  )
  register_item("Test::Plain", "mortality", function() mortality_const(log_mu = -4, name = "set by the provider"), "d")

  expect_identical(name(lib("Test::Plain")), "Test::Plain")
  expect_identical(name(lib("Test::P", LTR = 0.015)), "Test::P(LTR = 0.015)")
  # Signature order, whatever order the caller wrote.
  expect_identical(name(lib("Test::P", sex = "F", LTR = 0.015)), "Test::P(LTR = 0.015, sex = \"F\")")
  # A value equal to the default is not shown, even when the caller wrote it.
  expect_identical(name(lib("Test::P", LTR = 2L, smoothing = 7)), "Test::P(LTR = 2)")
  expect_identical(name(lib("Test::P", LTR = 2, smoothing = 7L, sex = "M")), "Test::P(LTR = 2)")
  expect_identical(name(lib("Test::P", LTR = 2, smoothing = 7.5)), "Test::P(LTR = 2, smoothing = 7.5)")
  expect_identical(name(lib("Test::P", LTR = 2, sex = "m")), "Test::P(LTR = 2, sex = \"m\")")
  # A string is written between double quotation marks as it stands, even
  # when it holds one itself.
  expect_identical(
    name(lib("Test::P", LTR = 2, sex = "say \"hi\"")),
    "Test::P(LTR = 2, sex = \"say \"hi\"\")"
  )
  # Negative zero is not zero: it is shown, with its sign.
  register_item("Test::Zero", "mortality", function(shift = 0) mortality_const(log_mu = -4))
  expect_identical(name(lib("Test::Zero", shift = 0)), "Test::Zero")
  expect_identical(name(lib("Test::Zero", shift = -0)), paste0("Test::Zero(shift = ", true_minus, "0)"))
  register_item("Test::NegativeZero", "mortality", function(shift = -0) mortality_const(log_mu = -4))
  expect_identical(name(lib("Test::NegativeZero", shift = -0)), "Test::NegativeZero")
  expect_identical(name(lib("Test::NegativeZero", shift = 0)), "Test::NegativeZero(shift = 0)")
  expect_identical(name(lib("Test::Zero", shift = -1)), paste0("Test::Zero(shift = ", true_minus, "1)"))
  expect_identical(name(lib("Test::P", LTR = 1e-7)), paste0("Test::P(LTR = 1e", true_minus, "7)"))
  expect_identical(name(lib("Test::P", LTR = 2e15)), "Test::P(LTR = 2e15)")
  expect_identical(name(lib("Test::P", LTR = 1500000)), "Test::P(LTR = 1500000)")
  expect_identical(name(lib("Test::P", LTR = 0.1 + 0.2)), "Test::P(LTR = 0.30000000000000004)")

  # The name is only a label.
  item <- lib("Test::P", LTR = 0.015)
  name(item) <- "mine"
  expect_identical(name(item), "mine")
  clear_lib()
})

test_that("a minus sign is always the true minus", {
  clear_lib()
  register_item("Test::P", "mortality", flat_with, "d")
  expect_identical(name(lib("Test::P", log_mu = -4.5)), paste0("Test::P(log_mu = ", true_minus, "4.5)"))
  expect_identical(name(lib("Test::P", log_mu = 1e-7)), paste0("Test::P(log_mu = 1e", true_minus, "7)"))
  expect_identical(name(lib_mortality("Test::P", log_mu = -4.5)), paste0("Test::P(log_mu = ", true_minus, "4.5)"))
  # `use_true_minus` was an argument of the first build. It is now a name like
  # any other.
  expect_error(lib("Test::P", log_mu = -4.5, use_true_minus = FALSE), "has no parameter `use_true_minus`")
  clear_lib()
})

test_that("a parameter may be a vector or a Boolean", {
  clear_lib()
  seen <- NULL
  register_item(
    "Test::V", "mortality",
    function(w = c(0.2, 0.4), years = ~double(), flag = FALSE, tags = ~character(2), on = c(TRUE, FALSE) ~ logical()) {
      seen <<- list(w = w, years = years, flag = flag, tags = tags, on = on)
      flat()
    }
  )
  expect_identical(
    name(lib("Test::V", years = 2020, tags = c("a", "b"))),
    "Test::V(years = 2020, tags = c(\"a\", \"b\"))"
  )
  expect_identical(seen, list(w = c(0.2, 0.4), years = 2020, flag = FALSE, tags = c("a", "b"), on = c(TRUE, FALSE)))
  expect_identical(
    name(lib("Test::V", tags = c("a", "b"), flag = TRUE, years = 2020:2021, w = c(0.2, 0.5), on = TRUE)),
    "Test::V(w = c(0.2, 0.5), years = c(2020, 2021), flag = TRUE, tags = c(\"a\", \"b\"), on = TRUE)"
  )
  expect_identical(seen$years, c(2020, 2021))
  # A vector equal to its default is not shown; one that differs in any
  # element, or in length where the length is free, is.
  expect_identical(
    name(lib("Test::V", years = 1, tags = c("a", "b"), w = c(0.2, 0.4), flag = FALSE, on = c(TRUE, FALSE))),
    "Test::V(years = 1, tags = c(\"a\", \"b\"))"
  )
  expect_identical(
    name(lib("Test::V", years = 1, tags = c("a", "b"), w = c(-0.2, 0.4), on = c(TRUE, FALSE, TRUE))),
    paste0("Test::V(w = c(", true_minus, "0.2, 0.4), years = 1, tags = c(\"a\", \"b\"), on = c(TRUE, FALSE, TRUE))")
  )

  refused <- function(message, ...) {
    expect_error(lib("Test::V", ...), paste0("of `Test::V` ", message))
  }
  good_tags <- c("a", "b")
  refused("must be 2 finite numbers", years = 1, tags = good_tags, w = 0.2)
  refused("must be 2 finite numbers", years = 1, tags = good_tags, w = c(0.2, 0.4, 0.6))
  refused("must be 2 finite numbers", years = 1, tags = good_tags, w = c(0.2, NA))
  refused("must be 2 finite numbers", years = 1, tags = good_tags, w = matrix(c(0.2, 0.4), 1L))
  refused("must be one or more finite numbers", years = numeric(0), tags = good_tags)
  refused("must be one or more finite numbers", years = c(1, Inf), tags = good_tags)
  refused("must be one or more finite numbers", years = "2020", tags = good_tags)
  refused("must be TRUE or FALSE", years = 1, tags = good_tags, flag = NA)
  refused("must be TRUE or FALSE", years = 1, tags = good_tags, flag = c(TRUE, FALSE))
  refused("must be TRUE or FALSE", years = 1, tags = good_tags, flag = 1)
  refused("must be TRUE or FALSE", years = 1, tags = good_tags, flag = "TRUE")
  refused("must be 2 strings", years = 1, tags = "a")
  refused("must be 2 strings", years = 1, tags = c("a", ""))
  refused("must be 2 strings", years = 1, tags = c("a", NA))
  refused("must be one or more values, each TRUE or FALSE", years = 1, tags = good_tags, on = logical(0))
  refused("must be one or more values, each TRUE or FALSE", years = 1, tags = good_tags, on = c(TRUE, NA))
  clear_lib()
})

test_that("the qualified name may be given by name", {
  clear_lib()
  register_item("Test::P", "mortality", flat_with, "d")
  expected <- lib("Test::P", log_mu = -5)
  expect_identical(lib(qualified_name = "Test::P", log_mu = -5), expected)
  expect_identical(lib(ns = "Test", name = "P", log_mu = -5), expected)
  # The unnamed argument need not come first.
  expect_identical(lib(log_mu = -5, "Test::P"), expected)
  expect_identical(lib_mortality(log_mu = -5, qualified_name = "Test::P"), expected)

  expect_error(lib("Test::P", qualified_name = "Test::P", log_mu = -5), "Every parameter must be named")
  expect_error(lib(qualified_name = "Test::P", ns = "Test", log_mu = -5), "not a mixture")
  expect_error(lib(qualified_name = 42), "`qualified_name` must be a qualified name")
  # The three names must be written in full: a prefix is taken as a parameter.
  expect_error(lib("Test::P", log_mu = -5, qualified = "x"), "has no parameter `qualified`")
  expect_error(lib("Test::P", log_mu = -5, n = "x"), "has no parameter `n`")
  clear_lib()
})

test_that("the name does not depend on OutDec or scipen", {
  clear_lib()
  register_item("Test::P", "mortality", flat_with, "d")
  old <- options(OutDec = ",", scipen = -9)
  on.exit(options(old))
  expect_identical(name(lib("Test::P", log_mu = 0.015)), "Test::P(log_mu = 0.015)")
  options(old)
  clear_lib()
})

# ---- types -------------------------------------------------------------------

test_that("an item of every registrable type can be looked up", {
  clear_lib()
  log_factor <- matrix(0, 2L, 3L)
  register_item("Test::Base", "base_table", function() base_table(x_start = 60, as_at = 2020, log_mu = c(-5, -4.9)), "d")
  register_item("Test::QProjection", "projection_table", function() q_projection_table(x_start = 60, t_start = 2020, log_factor), "d")
  register_item("Test::MuProjection", "projection_table", function() log_mu_projection_table(x_start = 60, t_start = 2020, log_factor), "d")
  register_item("Test::Table", "mortality_table", function() mortality_table(x_start = 60, t_start = 2020, log_mu = matrix(-4, 2L, 2L)), "d")
  register_item("Test::Mortality", "mortality", flat, "d")
  register_item("Test::Variable", "variable", function() variable(.i$pension * (.t - .b)), "d")
  register_item("Test::Indicator", "indicator", function() indicator(.i$sex == "male"), "d")
  register_item("Test::Include", "include", function() age(65, 95), "d")

  expect_s3_class(lib_base_table("Test::Base"), "base_table")
  expect_s3_class(lib_projection_table("Test::QProjection"), "q_projection_table")
  expect_s3_class(lib_projection_table("Test::MuProjection"), "log_mu_projection_table")
  expect_s3_class(lib_mortality_table("Test::Table"), "mortality_table")
  expect_s3_class(lib_mortality("Test::Mortality"), "mortality")
  expect_s3_class(lib_variable("Test::Variable"), "variable")
  expect_s3_class(lib_indicator("Test::Indicator"), "indicator")
  expect_s3_class(lib_include("Test::Include"), "include")

  for (item_name in list_lib("Test")$name) {
    qualified_name <- paste0("Test::", item_name)
    expect_identical(name(lib(qualified_name)), qualified_name)
  }

  # The looked-up object is an ordinary one: apart from its name it is what
  # the constructor made.
  expected <- base_table(x_start = 60, as_at = 2020, log_mu = c(-5, -4.9), name = "Test::Base")
  expect_identical(lib("Test::Base"), expected)

  # A base table and a projection from the library combine as usual.
  combined <- lib_base_table("Test::Base") + lib_projection_table("Test::QProjection")
  expect_true(is_mortality(combined))
  clear_lib()
})

test_that("a typed lookup refuses an item of another type before constructing it", {
  clear_lib()
  constructed <- 0L
  register_item("Test::Base", "base_table", function() {
    constructed <<- constructed + 1L
    base_table(x_start = 60, as_at = 2020, log_mu = c(-5, -4.9))
  }, "d")
  register_item("Test::Table", "mortality_table", function() mortality_table(x_start = 60, t_start = 2020, log_mu = matrix(-4, 2L, 2L)), "d")
  register_item("Test::Indicator", "indicator", function() indicator(.i$sex == "male"), "d")

  expect_error(lib_projection_table("Test::Base"), "`Test::Base` is a `base_table`, not a `projection_table`")
  expect_error(lib_mortality("Test::Base"), "`Test::Base` is a `base_table`, not a `mortality`")
  expect_error(lib_mortality_table("Test::Base"), "not a `mortality_table`")
  expect_error(lib_category_map("Test::Base"), "not a `category_map`")
  expect_error(lib_variable("Test::Base"), "not a `variable`")
  expect_error(lib_categorical_variable("Test::Base"), "not a `categorical_variable`")
  expect_error(lib_indicator("Test::Base"), "not a `indicator`")
  expect_error(lib_include("Test::Base"), "not a `include`")
  expect_identical(constructed, 0L)

  # A typed lookup follows the classes: a mortality table is a mortality, and
  # an indicator is a variable.
  expect_s3_class(lib_mortality("Test::Table"), "mortality_table")
  expect_s3_class(lib_variable("Test::Indicator"), "indicator")
  expect_error(lib_mortality_table("Test::Indicator"), "is a `indicator`, not a `mortality_table`")
  clear_lib()
})

test_that("a constructor that returns the wrong type is caught", {
  clear_lib()
  register_item("Test::Wrong", "base_table", flat, "d")
  register_item("Test::Null", "mortality", function() NULL, "d")
  expect_error(lib("Test::Wrong"), "The constructor registered for `Test::Wrong` did not return a `base_table`")
  expect_error(lib("Test::Null"), "did not return a `mortality`")
  register_item("Test::Fails", "mortality", function() stop("no data"), "d")
  expect_error(lib("Test::Fails"), "no data")
  clear_lib()
})

# ---- printing a listing ------------------------------------------------------

register_listing_items <- function() {
  register_as("logmupro", "CMI::S4PMA", "base_table", function() NULL, "S4 pensioners, males, amounts")
  register_as("logmupro", "CMI::S4PFA", "base_table", function() NULL, "S4 pensioners, females, amounts")
  register_as("logmupro", "CMI::CMI_2025_M", "projection_table", function(LTR, smoothing = 7) NULL, "CMI_2025 mortality projection, males")
  register_as(
    "logmupro", "CMI::Blend", "projection_table",
    function(target = ~character(1), sex = "M", weight = 0.2, shift = -1, on = TRUE, w = c(0.2, 0.4) ~ double(), years = ~double(4)) NULL,
    "Blended projection"
  )
  register_as(NA_character_, "Mine::Flat", "mortality", flat, "A constant")
  # An include, so that the types of one namespace are not in alphabetical order.
  register_as(NA_character_, "Mine::Ages", "include", function() NULL, "An age range")
}

test_that("a listing prints grouped by namespace and type, with no padding", {
  clear_lib()
  register_listing_items()
  listing <- list_lib()
  expect_identical(attr(listing, "show"), c(parameters = TRUE, description = FALSE, package = FALSE))
  expect_identical(lib_listing_lines(listing, attr(listing, "show"), 200L), c(
    "namespace \"CMI\":",
    "  base_table:",
    "    S4PFA",
    "    S4PMA",
    "  projection_table:",
    paste0(
      "    Blend(target ~ character(1), sex = \"M\", weight = 0.2, shift = ", true_minus,
      "1, on = TRUE, w ~ double() = c(0.2, 0.4), years ~ double(4))"
    ),
    "    CMI_2025_M(LTR, smoothing = 7)",
    "namespace \"Mine\":",
    "  mortality:",
    "    Flat",
    "  include:",
    "    Ages"
  ))
  # No line pads after its text, and nothing but indentation repeats a space.
  lines <- lib_listing_lines(listing, attr(listing, "show"), 200L)
  expect_false(any(grepl(" $", lines)))
  expect_false(any(grepl("[^ ]  ", lines)))

  old <- options(width = 200L)
  printed <- capture.output(result <- withVisible(print(listing)))
  options(old)
  expect_identical(enc2utf8(printed), enc2utf8(display_text(lines)))
  expect_false(result$visible)
  expect_identical(result$value, listing)
  clear_lib()
})

test_that("the options choose what a listing prints and leave the data alone", {
  clear_lib()
  register_listing_items()
  full <- list_lib("CMI", parameters = FALSE, description = TRUE, package = TRUE)
  expect_identical(lib_listing_lines(full, attr(full, "show"), 200L), c(
    "namespace \"CMI\" (package \"logmupro\"):",
    "  base_table:",
    "    S4PFA",
    "      S4 pensioners, females, amounts",
    "    S4PMA",
    "      S4 pensioners, males, amounts",
    "  projection_table:",
    "    Blend",
    "      Blended projection",
    "    CMI_2025_M",
    "      CMI_2025 mortality projection, males"
  ))
  session <- list_lib("Mine", package = TRUE)
  expect_identical(lib_listing_lines(session, attr(session, "show"), 200L)[[1L]], "namespace \"Mine\" (this session):")

  plain <- list_lib("CMI")
  expect_identical(unclass(full)[lib_listing_columns], unclass(plain)[lib_listing_columns])
  for (bad in list(NA, "yes", 1, c(TRUE, FALSE), NULL)) {
    expect_error(list_lib(parameters = bad), "`parameters` must be TRUE or FALSE")
    expect_error(list_lib(description = bad), "`description` must be TRUE or FALSE")
    expect_error(list_lib(package = bad), "`package` must be TRUE or FALSE")
  }
  clear_lib()
})

test_that("a signature too wide for the line is written one parameter to a line", {
  clear_lib()
  register_listing_items()
  listing <- list_lib("CMI", description = TRUE)
  show <- attr(listing, "show")
  one_line <- lib_listing_lines(listing, show, 200L)[[8L]]
  expect_match(one_line, "^    Blend\\(")
  wrapped <- c(
    "    Blend(",
    "      target ~ character(1),",
    "      sex = \"M\",",
    "      weight = 0.2,",
    paste0("      shift = ", true_minus, "1,"),
    "      on = TRUE,",
    "      w ~ double() = c(0.2, 0.4),",
    "      years ~ double(4))",
    "      Blended projection",
    "    CMI_2025_M(LTR, smoothing = 7)",
    "      CMI_2025 mortality projection, males"
  )
  # The width is the whole line's, indentation included: one too few wraps.
  expect_identical(lib_listing_lines(listing, show, nchar(one_line))[[8L]], one_line)
  expect_identical(lib_listing_lines(listing, show, nchar(one_line) - 1L)[8:18], wrapped)
  expect_identical(lib_listing_lines(listing, show, 40L)[8:18], wrapped)
  clear_lib()
})

test_that("an empty listing says so, and a listing that has lost a column prints as a data frame", {
  clear_lib()
  expect_identical(capture.output(print(list_lib())), "No library items are registered.")
  register_listing_items()
  expect_identical(capture.output(print(list_lib("Nothing"))), "No library items are registered.")
  cut_down <- list_lib("Mine")[, c("ns", "name")]
  expect_identical(capture.output(print(cut_down)), capture.output(print(data.frame(ns = c("Mine", "Mine"), name = c("Ages", "Flat")))))
  clear_lib()
})

test_that("the registry is left empty", {
  clear_lib()
  expect_identical(nrow(list_lib()), 0L)
  expect_length(ls(lib_registry$items, all.names = TRUE), 0L)
  expect_length(ls(lib_registry$folded_items, all.names = TRUE), 0L)
  expect_length(ls(lib_registry$owners, all.names = TRUE), 0L)
  expect_length(ls(lib_registry$folded_namespaces, all.names = TRUE), 0L)
})
