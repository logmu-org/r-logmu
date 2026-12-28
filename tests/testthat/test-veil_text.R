# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# Tests category values end to end: an encoded column reaches veil as codes in its domain, the
# binding reads each domain into the crossing's table, and `passEncodeText` resolves each text literal
# against the domain of whatever it is compared with.
#
# The two halves are tested separately on purpose. `cpp_veil_prepare` shows what the encoding pass did
# to the tree; `aev()` shows that the answer is right. A tree assertion alone would pass if the codes
# were consistent but meant the wrong categories.

sexes <- category_domain(labels = c("female", "male"), name = "sex")
schemes <- category_domain(labels = c("A", "B"))
bands <- category_domain(labels = c("low", "unknown", "mid", "high"), sorted_codes = c(1, 3, 4, 2))

cols <- list(
  birth  = datey::datey(1960),
  sex    = encode("male", sexes),
  salary = 30000,
  smoker = TRUE
)

lit_types <- function(res) res$types[res$kinds == "lit"]
lit_values <- function(res) res$values[res$kinds == "lit"]
root_type <- function(res) res$types[[res$root + 1L]]

# ---- the encoding pass -----------------------------------------------------

test_that("a text literal compared with an encoded column becomes a category code", {
  res <- cpp_veil_prepare(it_ast(~ .i$sex == "male"), cols)

  # No node is text any more: the literal is a code, which is what the engine compares.
  expect_false("text" %in% res$types)
  expect_equal(lit_types(res), "category")
})

# A code rendered back to its label for the tree dump. Without it the dump would account for
# `.i$sex == "male"` against a bare `2` whose meaning lives in a table the reader cannot see.
test_that("an encoded literal is reported as its label, not as its code", {
  expect_equal(lit_values(cpp_veil_prepare(it_ast(~ .i$sex == "male"), cols)), "male")
})

test_that("text that names no category is an error, naming the domain", {
  expect_error(cpp_veil_prepare(it_ast(~ .i$sex == "mlae"), cols),
               "\"mlae\" is not a category of the domain it is compared with \\(categories female, male\\)")
  expect_error(cpp_veil_prepare(it_ast(~ .i$sex != "mail"), cols), "is not a category")
  expect_error(cpp_veil_prepare(it_ast(~ .i$sex %in% c("male", "femail")), cols), "\"femail\"")
})

test_that("`%in%` encodes every element of its set", {
  res <- cpp_veil_prepare(it_ast(~ .i$sex %in% c("male", "female")), cols)

  expect_false("text" %in% res$types)
  expect_equal(lit_types(res), c("category", "category"))
})

test_that("an unlabelled domain reads a code written as plain digits", {
  types <- category_domain(60)
  numbered <- list(birth = cols$birth, type = category_codes(12, types))

  expect_equal(lit_values(cpp_veil_prepare(it_ast(~ .i$type == "12"), numbered)), "12")
  expect_error(cpp_veil_prepare(it_ast(~ .i$type == "012"), numbered), "not a category")
  expect_error(cpp_veil_prepare(it_ast(~ .i$type == "61"), numbered), "not a category")
})

test_that("an encoded literal written into the expression is a code of its domain", {
  male <- encode("male", sexes)
  res <- cpp_veil_prepare(it_ast(~ .i$sex == male), cols)

  expect_equal(lit_types(res), "category")
  expect_equal(lit_values(res), "male")
})

# `is.na()` is TRUE for code 0, so the capture refuses an invalid literal as it does any missing
# constant, before the engine is reached.
test_that("an invalid literal is refused when it is captured", {
  missing <- encode(NA, sexes)
  expect_error(it_ast(~ .i$sex == missing), "is missing")
})

# ---- text that was never encoded ------------------------------------------

# Validation is lazy: a dataset may carry text it never uses, so an unencoded column is left unread
# rather than refused, and only an expression that reads it is refused.
test_that("an unencoded text column is refused only where an expression reads it", {
  with_text <- c(cols, list(name = "a", code = factor("x")))

  expect_equal(root_type(cpp_veil_prepare(it_ast(~ .i$smoker), with_text)), "bool")
  expect_error(cpp_veil_prepare(it_ast(~ .i$name == "a"), with_text),
               "column `name` holds text that has not been encoded; encode it with `encode\\(\\)`")
  expect_error(cpp_veil_prepare(it_ast(~ .i$code == "x"), with_text), "column `code`")
})

# ---- domains ---------------------------------------------------------------

test_that("categories from different domains do not compare", {
  two <- c(cols, list(scheme = encode("A", schemes)))
  expect_error(cpp_veil_prepare(it_ast(~ .i$sex == .i$scheme), two), "different domains")
})

# Domains are equal by content, so two columns encoded with separately built but identical domains
# are in the same domain and compare.
test_that("domains equal in content are one domain", {
  again <- category_domain(labels = c("female", "male"), name = "spouse_sex")
  two <- c(cols, list(spouse = encode("female", again)))
  expect_equal(root_type(cpp_veil_prepare(it_ast(~ .i$sex == .i$spouse), two)), "bool")
})

# ---- ordering --------------------------------------------------------------

test_that("an unordered domain cannot be ordered", {
  expect_error(cpp_veil_prepare(it_ast(~ .i$sex < "male"), cols), "cannot order")
  expect_error(cpp_veil_prepare(it_ast(~ "male" > .i$sex), cols), "cannot order")
  two <- c(cols, list(scheme = encode("A", schemes)))
  expect_error(cpp_veil_prepare(it_ast(~ .i$sex < .i$scheme), two), "cannot order")
})

test_that("an ordered domain compares by rank, with code 0 lowest", {
  banded <- list(birth = datey::datey(rep(1960, 5)),
                 band = encode(c("high", "unknown", NA, "low", "mid"), bands))

  # The order is low < mid < high < unknown, whatever the codes are.
  expect_identical(cpp_veil_eval(it_ast(~ .i$band < "mid"), banded)$values,
                   c(FALSE, FALSE, TRUE, TRUE, FALSE))
  expect_identical(cpp_veil_eval(it_ast(~ .i$band >= "high"), banded)$values,
                   c(TRUE, TRUE, FALSE, FALSE, FALSE))
  expect_identical(cpp_veil_eval(it_ast(~ "mid" <= .i$band), banded)$values,
                   c(TRUE, TRUE, FALSE, FALSE, TRUE))
})

# The codes of this column, 1 and 2, all lie below mid's code of 3, so folding on code intervals would
# settle `< "mid"` as true for everyone. By rank "unknown" is above mid, so it must not fold.
test_that("an ordering is never folded on code intervals", {
  banded <- list(birth = datey::datey(rep(1960, 2)), band = encode(c("low", "unknown"), bands))
  expect_identical(cpp_veil_eval(it_ast(~ .i$band < "mid"), banded)$values, c(TRUE, FALSE))
})

# ---- select ----------------------------------------------------------------

test_that("a select between two columns of one domain is a category", {
  two <- list(birth = cols$birth, smoker = TRUE, sex = encode("male", sexes),
              spouse = encode("female", sexes))
  res <- cpp_veil_prepare(it_ast(~ ifelse(.i$smoker, .i$sex, .i$spouse)), two)

  expect_equal(root_type(res), "category")
})

test_that("a select between columns of different domains is refused", {
  two <- list(birth = cols$birth, smoker = TRUE, sex = encode("male", sexes),
              scheme = encode("A", schemes))
  expect_error(cpp_veil_prepare(it_ast(~ ifelse(.i$smoker, .i$sex, .i$scheme)), two),
               "different domains")
})

test_that("a select between written strings is refused, pointing at the rewrite", {
  expect_error(cpp_veil_prepare(it_ast(~ ifelse(.i$smoker, "a", "b")), cols),
               "cannot choose between text values")
  expect_error(cpp_veil_prepare(it_ast(~ ifelse(.i$smoker, .i$sex, "male")), cols),
               "cannot choose between text values")
})

# ---- code 0 ----------------------------------------------------------------

test_that("is.na() finds code 0, and comparisons treat it as an ordinary code", {
  coded <- list(birth = datey::datey(rep(1960, 3)), sex = encode(c("male", NA, "female"), sexes))

  expect_identical(cpp_veil_eval(it_ast(~ is.na(.i$sex)), coded)$values, c(FALSE, TRUE, FALSE))
  expect_identical(cpp_veil_eval(it_ast(~ .i$sex == "male"), coded)$values, c(TRUE, FALSE, FALSE))
  expect_identical(cpp_veil_eval(it_ast(~ .i$sex != "male"), coded)$values, c(FALSE, TRUE, TRUE))
  expect_identical(cpp_veil_eval(it_ast(~ .i$sex == .i$sex), coded)$values, c(TRUE, TRUE, TRUE))
})

# The scan counts code 0 as missing, so `is.na()` is not folded to false on a column that holds it
# and is folded on one that does not.
test_that("is.na() on a column with no code 0 folds to false", {
  res <- cpp_veil_fold(it_ast(~ is.na(.i$sex)), cols)
  expect_equal(res$kinds[[res$root + 1L]], "lit")
  expect_equal(res$values[[res$root + 1L]], "FALSE")
})

test_that("a column holding a value outside its domain is refused", {
  broken <- structure(5L, domain = sexes, class = "category_codes")
  expect_error(cpp_veil_eval(it_ast(~ .i$sex == "male"), list(birth = cols$birth, sex = broken)),
               "not a code of its domain")
})

# ---- end to end over experience data ---------------------------------------

basis <- settings()
flat <- mortality_const(log_mu = -4)

exposure_of <- function(data, ...) {
  unclass(aev(data, mortality = flat, overdispersion = 1, settings = basis, ...))$E
}

exp_one_column <- function(sex) {
  exp_data(
    list(
      birth     = datey::datey(c(1945, 1950, 1955)),
      sex       = sex,
      E2R_start = datey::datey(rep(2015, 3)),
      E2R_end   = datey::datey(c(2020, 2020, 2018)),
      E2R_died  = c(FALSE, FALSE, TRUE)
    ),
    exp_start = datey::datey(2015),
    exp_end   = datey::datey(2020)
  )
}

test_that("an include on an encoded column splits the exposure exactly", {
  data <- exp_one_column(encode(c("male", "female", "male"), sexes))

  male <- exposure_of(data, weight = 1, include = include(.i$sex == "male"))
  female <- exposure_of(data, weight = 1, include = include(.i$sex == "female"))

  expect_gt(male, 0)
  expect_gt(female, 0)
  expect_equal(male + female, exposure_of(data, weight = 1))
})

test_that("`!=` is the complement of `==` over an encoded column", {
  data <- exp_one_column(encode(c("male", "female", "male"), sexes))

  expect_equal(exposure_of(data, weight = 1, include = include(.i$sex != "male")),
               exposure_of(data, weight = 1, include = include(.i$sex == "female")))
})

test_that("a category that no record holds gives an empty result rather than an error", {
  data <- exp_one_column(encode(c("male", "male", "male"), sexes))
  result <- aev(data, mortality = flat, weight = 1, overdispersion = 1, include = include(.i$sex == "female"), settings = basis)

  expect_equal(unclass(result)$A, 0)
  expect_equal(unclass(result)$E, 0)
})

test_that("`%in%` over every category takes the whole population", {
  data <- exp_one_column(encode(c("male", "female", "male"), sexes))

  expect_equal(exposure_of(data, weight = 1, include = include(.i$sex %in% c("male", "female"))),
               exposure_of(data, weight = 1))
})

# The select run rather than merely typed. Both rows are male and both spouses female, so the select
# decides the answer on its own: `.i$smoker` picks the member's sex for row 1 and the spouse's for
# row 2. `.i$smoker` is therefore an exact oracle.
test_that("a category-valued select runs and picks the right column per record", {
  data <- exp_data(
    list(
      birth     = datey::datey(c(1950, 1950)),
      smoker    = c(TRUE, FALSE),
      sex       = encode(c("male", "male"), sexes),
      spouse    = encode(c("female", "female"), sexes),
      E2R_start = datey::datey(rep(2015, 2)),
      E2R_end   = datey::datey(rep(2020, 2)),
      E2R_died  = c(FALSE, FALSE)
    ),
    exp_start = datey::datey(2015),
    exp_end   = datey::datey(2020)
  )

  chosen <- exposure_of(data, weight = ifelse(.i$smoker, .i$sex, .i$spouse) == "male")

  expect_equal(chosen, exposure_of(data, weight = .i$smoker))
  expect_lt(chosen, exposure_of(data, weight = .i$sex == "male"))
})

test_that("a category comparison works as a weight as well as a gate", {
  data <- exp_one_column(encode(c("male", "female", "male"), sexes))

  expect_equal(exposure_of(data, weight = .i$sex == "male"),
               exposure_of(data, weight = 1, include = include(.i$sex == "male")))
})

# An invalid value is neither male nor female, so it falls in neither group, and `is.na()` picks it
# out. A user who wants unknowns as a group declares a category for them and maps to it.
test_that("an invalid value is in no category's group, and is.na() finds it", {
  data <- exp_one_column(encode(c("male", NA, "male"), sexes))

  male <- exposure_of(data, weight = 1, include = include(.i$sex == "male"))
  female <- exposure_of(data, weight = 1, include = include(.i$sex == "female"))
  invalid <- exposure_of(data, weight = 1, include = include(is.na(.i$sex)))

  expect_equal(female, 0)
  expect_gt(invalid, 0)
  expect_equal(male + invalid, exposure_of(data, weight = 1))
})

test_that("an unencoded text column does not stop a calculation that does not read it", {
  data <- exp_one_column(c("male", "female", "male"))

  expect_gt(exposure_of(data, weight = 1), 0)
  expect_error(exposure_of(data, weight = 1, include = include(.i$sex == "male")), "has not been encoded")
})

# ---- naxp ------------------------------------------------------------------

test_that("a naxp literal is encoded by the naxp package, and text it rejects is an error", {
  skip_if_not_installed("naxp")
  postcode <- test_naxp("\\9\\9\\9\\9 \\A\\A")
  coded <- list(birth = datey::datey(rep(1960, 3)),
                postcode = encode(c("1234AB", NA, "9999ZZ"), postcode))

  expect_identical(cpp_veil_eval(it_ast(~ .i$postcode == "1234AB"), coded)$values,
                   c(TRUE, FALSE, FALSE))
  expect_identical(cpp_veil_eval(it_ast(~ is.na(.i$postcode)), coded)$values, c(FALSE, TRUE, FALSE))
  expect_error(cpp_veil_eval(it_ast(~ .i$postcode == "garbage"), coded),
               "\"garbage\" is not a category of the domain it is compared with \\(the naxp")
})

test_that("a naxp whose codes do not fit 32 bits is refused", {
  skip_if_not_installed("naxp")
  wide <- test_naxp("\\A\\A\\A\\A\\A\\A\\A\\A")
  skip_if(naxp::naxp_max_encoded_value(wide) <= .Machine$integer.max)
  coded <- list(birth = cols$birth, code = test_naxp_encoded(1, wide))
  expect_error(cpp_veil_eval(it_ast(~ is.na(.i$code)), coded), "fits in 2\\^31 - 1")
})
