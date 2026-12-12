# LogMu mortality experience analysis and model fitting
#
# This file is licensed to you under the Apache Licence 2.0.
#
# Copyright (c) Tim Gordon

# ============================================================================
# The library -- standard objects registered by name
# ============================================================================
#
# The design is in logmu-docs, 'Library -- registered library items
# (2026-11-19)'. What matters when reading the code:
#
# A NAME MEANS ONE THING. An item is identified by a qualified name held in a
# string, "namespace::name". It is looked up here and nowhere else, it is case
# sensitive, and no two names may differ by case alone. A namespace belongs to
# the package that first registers into it, and a repeat registration is an
# error even by the owner, so what a name refers to cannot change with the
# packages that happen to be loaded or in the middle of a session.
#
# NAMESPACES ARE NOTIONAL. They are logmu's own and are not R packages.
#
# PARAMETERS ARE VALUES. They are named arguments and are never part of the
# name string. Each is a double, a string or a Boolean, single or a vector.
#
# THE SIGNATURE IS THE CONSTRUCTOR'S OWN. An item's parameters, their types and
# their defaults are read from the arguments of its constructor, once, at
# registration, and kept as data.
#
# CONSTRUCTION HAPPENS AT LOOKUP. Registration stores a constructor and reads no
# data, so a package can register hundreds of tables as it loads.
#
# THE REGISTRY is four environments used as hash maps, so registration stays
# cheap however many items there are. The two 'folded' maps are keyed by the
# name with A to Z lowered and exist to find names that differ by case alone.

lib_registry <- new.env(parent = emptyenv())
lib_registry$items <- new.env(parent = emptyenv())
lib_registry$folded_items <- new.env(parent = emptyenv())
lib_registry$owners <- new.env(parent = emptyenv())
lib_registry$folded_namespaces <- new.env(parent = emptyenv())

lib_reserved_namespace <- "std"
lib_reserved_arguments <- c("qualified_name", "ns", "name")
lib_parameter_types <- c("double", "character", "logical")

# The registrable types and the classes an item of each type has. A typed
# lookup accepts an item whose declared type has the wanted class, so
# `lib_mortality()` accepts a `mortality_table`. A function, not a constant,
# because the class vectors are defined in files collated after this one.
lib_type_classes <- function() {
  list(
    base_table = base_table_class,
    projection_table = "projection_table",
    mortality_table = mortality_table_class,
    category_map = category_map_class,
    mortality = mortality_class,
    variation = variation_class,
    variable = variable_class,
    categorical_variable = categorical_variable_class,
    indicator = indicator_class,
    include = include_class
  )
}

# ---- names -------------------------------------------------------------------

# Names are ASCII, so folding case touches only A to Z. `tolower()` follows the
# locale, and locales disagree (the Turkish dotless i is the usual example).
lib_fold_case <- function(x) {
  chartr("ABCDEFGHIJKLMNOPQRSTUVWXYZ", "abcdefghijklmnopqrstuvwxyz", x)
}

# The rule for a namespace or an item name is `library_name_problem()` and the
# rule for a parameter name is `is_valid_identifier()`, both in `naming.R`.
lib_name_problem <- function(x) library_name_problem(x)

lib_qualify <- function(ns, item_name) paste0(ns, "::", item_name)

# A qualified name as its two parts. Neither part can start or end with a colon
# or hold two together, so a valid qualified name contains "::" exactly once.
lib_split_qualified_name <- function(qualified_name, what) {
  malformed <- function(detail) {
    stop("`", what, "` must be a qualified name such as \"CMI::S4PMA\"", detail, ".", call. = FALSE)
  }
  if (!is_single_valid_text(qualified_name)) malformed("")
  parts <- strsplit(qualified_name, "::", fixed = TRUE)[[1L]]
  if (length(parts) != 2L || endsWith(qualified_name, "::")) {
    malformed(paste0("; got \"", qualified_name, "\""))
  }
  ns_problem <- lib_name_problem(parts[[1L]])
  if (!is.null(ns_problem)) {
    stop("The namespace in \"", qualified_name, "\" ", ns_problem, ".", call. = FALSE)
  }
  name_problem <- lib_name_problem(parts[[2L]])
  if (!is.null(name_problem)) {
    stop("The item name in \"", qualified_name, "\" ", name_problem, ".", call. = FALSE)
  }
  list(ns = parts[[1L]], name = parts[[2L]])
}

lib_parameter_name_problem <- function(x) {
  if (!is_valid_identifier(x)) {
    return(paste0("must ", valid_identifier_rule))
  }
  if (x %in% lib_reserved_arguments) {
    return(paste0("must not be ", paste0("`", lib_reserved_arguments, "`", collapse = ", "),
                  ", which are arguments of `lib()`"))
  }
  NULL
}

# ---- parameter values --------------------------------------------------------

# What a value of a type and length must be, in words. `length` is the number
# of values, or NA for one or more.
lib_value_rule <- function(type, length) {
  if (identical(length, 1L)) {
    return(switch(
      type,
      double = "must be a single finite number",
      character = paste0("must be a single string that is ", valid_name_rule),
      logical = "must be TRUE or FALSE"
    ))
  }
  count <- if (is.na(length)) "one or more" else as.character(length)
  switch(
    type,
    double = paste0("must be ", count, " finite numbers"),
    character = paste0("must be ", count, " strings, each ", valid_name_rule),
    logical = paste0("must be ", count, " values, each TRUE or FALSE")
  )
}

# NULL if `value` is a valid value of `type` and `length`, and otherwise what it
# must be. A string appears in the label between double quotation marks, so it
# obeys the rule for a name, which keeps the label a valid name. It may itself
# hold a double quotation mark and is written as it stands: the label is only
# a label and is never read back.
lib_value_problem <- function(value, type, length) {
  right_type <- !is.object(value) && is.null(dim(value)) && switch(
    type,
    double = is.numeric(value) && all(is.finite(value)),
    character = is.character(value) && all(vapply(value, is_valid_name, logical(1L))),
    logical = is.logical(value) && !anyNA(value)
  )
  right_length <- length(value) >= 1L && (is.na(length) || length(value) == length)
  if (right_type && right_length) NULL else lib_value_rule(type, length)
}

# The value as the bare vector of its type: an integer becomes a double, and
# names are dropped.
lib_normalise_value <- function(value, type) {
  switch(type, double = as.double(value), character = as.character(value), logical = as.logical(value))
}

# The value as it is written in a label and in a listing.
lib_value_text <- function(value, type) {
  element_text <- switch(
    type,
    double = number_text(value),
    character = paste0("\"", value, "\""),
    logical = ifelse(value, "TRUE", "FALSE")
  )
  if (length(value) == 1L) element_text else paste0("c(", paste(element_text, collapse = ", "), ")")
}

# ---- the signature -----------------------------------------------------------

# A type written as `double()`, `character(1)` or `logical(4)`, read as it
# stands and never evaluated. No length means any length.
lib_read_type <- function(type_call, parameter_name) {
  malformed <- function() {
    stop("The type of `", parameter_name, "` must be written as `~double()`, `~character()` or `~logical()`, ",
         "with the number of values inside the brackets where it is fixed, as in `~character(1)`.", call. = FALSE)
  }
  if (!is.call(type_call) || !is.symbol(type_call[[1L]]) || length(type_call) > 2L || !is.null(names(type_call))) malformed()
  type <- as.character(type_call[[1L]])
  if (!type %in% lib_parameter_types) malformed()
  if (length(type_call) == 1L) return(list(type = type, length = NA_integer_))
  count <- type_call[[2L]]
  if (!is.numeric(count) || length(count) != 1L || !is.finite(count) || count < 1 || count != trunc(count)) malformed()
  list(type = type, length = as.integer(count))
}

# The parameters of an item, read from the arguments of its constructor:
#
#   p                          one double, required
#   p = 1                      one double, default 1
#   p = ~character(1)          one string, required
#   p = ~double(4)             exactly four doubles, required
#   p = ~double()              doubles of any length, required
#   p = c(1, 2, 3, 4)          exactly four doubles, with that default
#   p = c(1, 2, 3, 4) ~ double()   doubles of any length, with that default
#
# `=` gives a default and `~` gives a type. R allows one `=` per argument, so a
# type is a formula after it, and a formula is never a parameter value. A
# default alone fixes the length. Defaults are evaluated here, once, in the
# constructor's own environment, and kept as data.
lib_read_signature <- function(constructor) {
  constructor_formals <- formals(constructor)
  parameter_names <- names(constructor_formals)
  if (is.null(parameter_names)) parameter_names <- character(0L)
  if ("..." %in% parameter_names) {
    stop("`constructor` must not have a `...` argument.", call. = FALSE)
  }
  for (parameter_name in parameter_names) {
    problem <- lib_parameter_name_problem(parameter_name)
    if (!is.null(problem)) {
      stop("The parameter name `", parameter_name, "` ", problem, ".", call. = FALSE)
    }
  }
  if (anyDuplicated(lib_fold_case(parameter_names)) > 0L) {
    stop("No two parameters may have the same name or differ by case alone.", call. = FALSE)
  }

  parameter_types <- character(0L)
  parameter_lengths <- integer(0L)
  defaults <- list()
  for (index in seq_along(parameter_names)) {
    parameter_name <- parameter_names[[index]]
    type <- "double"
    length <- 1L
    declared <- FALSE
    default_expression <- NULL
    # The empty symbol of an argument with nothing after it is never bound to a
    # variable: reading such a variable is an error.
    if (!identical(constructor_formals[[index]], quote(expr = ))) {
      written <- constructor_formals[[index]]
      if (is.call(written) && identical(written[[1L]], as.name("~"))) {
        declared <- TRUE
        declared_type <- lib_read_type(written[[length(written)]], parameter_name)
        type <- declared_type$type
        length <- declared_type$length
        if (length(written) == 3L) default_expression <- written[[2L]]
      } else {
        default_expression <- written
      }
    }
    if (!is.null(default_expression) || (!declared && !identical(constructor_formals[[index]], quote(expr = )))) {
      value <- tryCatch(
        eval(default_expression, environment(constructor)),
        error = function(e) {
          stop("The default for `", parameter_name, "` could not be evaluated: ", conditionMessage(e), call. = FALSE)
        }
      )
      if (!declared) {
        type <- if (is.numeric(value)) {
          "double"
        } else if (is.character(value)) {
          "character"
        } else if (is.logical(value)) {
          "logical"
        } else {
          stop("The default for `", parameter_name, "` must be a number, a string or TRUE or FALSE, or a vector of one of those.", call. = FALSE)
        }
        length <- length(value)
        if (length < 1L) {
          stop("The default for `", parameter_name, "` must hold at least one value.", call. = FALSE)
        }
      }
      problem <- lib_value_problem(value, type, length)
      if (!is.null(problem)) {
        stop("The default for `", parameter_name, "` ", problem, ".", call. = FALSE)
      }
      defaults[[parameter_name]] <- lib_normalise_value(value, type)
    }
    parameter_types[[index]] <- type
    parameter_lengths[[index]] <- length
  }
  list(names = parameter_names, types = parameter_types, lengths = parameter_lengths, defaults = defaults)
}

# One parameter as it is written in a listing. `=` introduces a default and `~`
# a type, with the name first in either case.
lib_parameter_text <- function(parameter_name, type, length, default) {
  type_text <- paste0(type, "(", if (is.na(length)) "" else length, ")")
  if (is.null(default)) {
    if (identical(type, "double") && identical(length, 1L)) parameter_name else paste0(parameter_name, " ~ ", type_text)
  } else if (is.na(length)) {
    paste0(parameter_name, " ~ ", type_text, " = ", lib_value_text(default, type))
  } else {
    paste0(parameter_name, " = ", lib_value_text(default, type))
  }
}

# ---- ownership ---------------------------------------------------------------

# The package a call came from, or NA for a call from a user's script, which is
# owned by the session.
lib_calling_package <- function(env) {
  top <- topenv(env)
  if (isNamespace(top)) unname(getNamespaceName(top)) else NA_character_
}

lib_describe_owner <- function(owner) {
  if (is.na(owner)) "this session (not a package)" else paste0("package `", owner, "`")
}

# ---- registration ------------------------------------------------------------

#' Register items in the library
#'
#' @description
#' The library holds standard objects, such as a published base table or a
#' mortality projection, under names that mean the same thing on every machine.
#' A package that supplies such objects registers each one with
#' `register_lib()`, usually from its `.onLoad()`. Users then fetch them with
#' [lib()].
#'
#' `unregister_lib()` removes a namespace and everything in it. A package calls
#' it from its `.onUnload()`.
#'
#' `list_lib()` lists what is registered.
#'
#' You can also call `register_lib()` from a script, to register tables of your
#' own without writing a package. Those items are owned by the session.
#'
#' # Qualified names
#'
#' An item is identified by a qualified name: a namespace and an item name
#' joined by `::`, as in `"CMI::S4PMA"`. Namespaces belong to the library. They
#' are not R packages, one package may register several, and a namespace need
#' not share its package's name. The namespace `std` is reserved for **logmu**.
#'
#' A namespace or an item name
#'
#' - is made of printable ASCII characters,
#' - contains none of ``! " # $ % & ' * ; < > ? @ \ ^ ` | ~``,
#' - has no leading, trailing or consecutive spaces, and
#' - has no leading, trailing or consecutive colons.
#'
#' Names are case sensitive and no two may differ by case alone. By convention
#' the casing is the one used in prose: `CMI`, not `cmi`. A name may contain
#' spaces and brackets, as in `AM92 (Ult)`.
#'
#' The item name is the constructor's own name unless you give `name`. Give it
#' when the constructor is not written as a plain function name, or when the
#' item name is not an R name.
#'
#' # Ownership
#'
#' A namespace is owned by the package that first registers into it, and
#' another package registering into that namespace is an error. Registering a
#' name that is already registered is also an error, even for the owner. A
#' qualified name therefore never changes its meaning during a session or with
#' the packages that happen to be loaded.
#'
#' # Parameters
#'
#' An item's parameters are the arguments of its constructor. A parameter is a
#' number, a string or `TRUE`/`FALSE`, and is a single value or a vector. Each
#' argument is read as follows.
#'
#' | Written | Meaning |
#' |:---|:---|
#' | `p` | one number, required |
#' | `p = 1` | one number, default 1 |
#' | `p = ~character(1)` | one string, required |
#' | `p = ~double(4)` | exactly four numbers, required |
#' | `p = ~double()` | one or more numbers, required |
#' | `p = c(1, 2, 3, 4)` | exactly four numbers, with that default |
#' | `p = c(1, 2, 3, 4) ~ double()` | one or more numbers, with that default |
#'
#' `=` gives a default and `~` gives a type, which is `double`, `character` or
#' `logical`. A default alone fixes both the type and the number of values. The
#' type is read as it is written and is not evaluated, so the number of values
#' must be written out. A default is evaluated once, at registration, and
#' **logmu** always calls the constructor with every argument.
#'
#' A number must be finite. A string must not be blank, and has no leading,
#' trailing or consecutive spaces and no control or invisible character.
#'
#' A parameter name starts with a letter and contains only ASCII letters,
#' digits and underscores, with no consecutive or trailing underscores. It
#' cannot be `qualified_name`, `ns` or `name`, and no two parameters of an item
#' may differ by case alone. The constructor cannot have a `...` argument.
#'
#' Nothing is constructed at registration. The constructor runs each time the
#' item is looked up.
#'
#' # Printing a listing
#'
#' `list_lib()` returns a data frame that prints as a list grouped by namespace
#' and then by type. `parameters`, `description` and `package` choose what is
#' printed. They do not change the data.
#'
#' @param type The type of the item, one of `"base_table"`,
#'   `"projection_table"`, `"mortality_table"`, `"category_map"`,
#'   `"mortality"`, `"variation"`, `"variable"`, `"categorical_variable"`,
#'   `"indicator"` and `"include"`. The object the constructor returns must be
#'   of this type.
#' @param ns A namespace. For `list_lib()`, `NULL` lists every namespace.
#' @param constructor A function that returns the object. Its arguments are the
#'   item's parameters.
#' @param description For `register_lib()`, one line of text describing the
#'   item. For `list_lib()`, `TRUE` to print each item's description.
#' @param name The item name, or `NULL` to use the name of the constructor.
#' @param parameters `TRUE` to print each item's parameters, or `FALSE` to
#'   print its name alone.
#' @param package `TRUE` to print the package that owns each namespace.
#' @returns
#' `register_lib()` returns the qualified name, invisibly.
#'
#' `unregister_lib()` returns `TRUE` if the namespace was removed and `FALSE`
#' if it was not registered, invisibly.
#'
#' `list_lib()` returns a data frame of class `lib_listing` with one row per
#' item, sorted by namespace and then name, and the columns `ns`, `name`,
#' `type`, `parameters`, `description` and `package`. `package` is `NA` for an
#' item registered from a script. `parameters` is a list column: each element
#' is a data frame with one row per parameter and the columns `name`, `type`,
#' `length` and `default`. `length` is the number of values, or `NA` for one or
#' more. `default` is a list holding the default value, or `NULL` where the
#' parameter has none.
#' @seealso [lib()] to fetch an item.
#' @examples
#' Flat <- function(log_mu = -4) mortality_const(log_mu = log_mu)
#' register_lib("mortality", "Example", Flat, "A constant mortality")
#'
#' register_lib(
#'   "mortality", "Example",
#'   function(log_mu, label = ~character(1)) mortality_const(log_mu = log_mu),
#'   "A constant mortality with a label",
#'   name = "Flat (labelled)"
#' )
#'
#' list_lib("Example")
#' list_lib("Example", description = TRUE)
#' list_lib("Example")$parameters[[1]]
#'
#' lib("Example::Flat")
#' lib("Example::Flat", log_mu = -5)
#'
#' unregister_lib("Example")
#' @export
register_lib <- function(type, ns, constructor, description, name = NULL) {
  owner <- lib_calling_package(parent.frame())
  if (is.null(name)) {
    constructor_expression <- substitute(constructor)
    if (!is.symbol(constructor_expression)) {
      stop("Give `name`: the item name can be taken from `constructor` only when that is written as the name of a function.", call. = FALSE)
    }
    name <- as.character(constructor_expression)
  }
  lib_register(owner, type, ns, constructor, description, name)
}

#' @rdname register_lib
#' @export
unregister_lib <- function(ns) {
  owner <- lib_calling_package(parent.frame())
  lib_unregister(owner, ns)
}

lib_register <- function(owner, type, ns, constructor, description, item_name) {
  type_classes <- lib_type_classes()
  if (!is_single_valid_text(type) || !type %in% names(type_classes)) {
    stop("`type` must be one of ", paste0("\"", names(type_classes), "\"", collapse = ", "), ".", call. = FALSE)
  }
  ns_problem <- lib_name_problem(ns)
  if (!is.null(ns_problem)) stop("`ns` ", ns_problem, ".", call. = FALSE)
  name_problem <- lib_name_problem(item_name)
  if (!is.null(name_problem)) stop("`name` ", name_problem, ".", call. = FALSE)
  if (!is_single_valid_text(description) || !nzchar(trimws(description)) || grepl("[[:cntrl:]]", description)) {
    stop("`description` must be a single line of text that is not blank.", call. = FALSE)
  }
  if (!is.function(constructor) || is.primitive(constructor)) {
    stop("`constructor` must be a function.", call. = FALSE)
  }
  signature <- lib_read_signature(constructor)

  # The namespace: reserved, owned by someone else, or a case clash.
  folded_ns <- lib_fold_case(ns)
  if (identical(folded_ns, lib_reserved_namespace) && !(identical(ns, lib_reserved_namespace) && identical(owner, "logmu"))) {
    stop("The namespace `", lib_reserved_namespace, "` is reserved for logmu.", call. = FALSE)
  }
  known_ns <- lib_registry$folded_namespaces[[folded_ns]]
  if (!is.null(known_ns) && !identical(known_ns, ns)) {
    stop("The namespace `", ns, "` differs only by case from the registered namespace `", known_ns, "`.", call. = FALSE)
  }
  if (!is.null(known_ns)) {
    ns_owner <- lib_registry$owners[[ns]]
    if (!identical(ns_owner, owner)) {
      stop("The namespace `", ns, "` is owned by ", lib_describe_owner(ns_owner),
           ", so ", lib_describe_owner(owner), " cannot register into it.", call. = FALSE)
    }
  }

  # The item: already registered, or a case clash.
  key <- lib_qualify(ns, item_name)
  folded_key <- lib_fold_case(key)
  known_key <- lib_registry$folded_items[[folded_key]]
  if (identical(known_key, key)) {
    stop("`", key, "` is already registered.", call. = FALSE)
  }
  if (!is.null(known_key)) {
    stop("`", key, "` differs only by case from the registered item `", known_key, "`.", call. = FALSE)
  }

  lib_registry$owners[[ns]] <- owner
  lib_registry$folded_namespaces[[folded_ns]] <- ns
  lib_registry$folded_items[[folded_key]] <- key
  lib_registry$items[[key]] <- list(
    ns = ns,
    name = item_name,
    type = type,
    constructor = constructor,
    description = description,
    parameter_names = signature$names,
    parameter_types = signature$types,
    parameter_lengths = signature$lengths,
    defaults = signature$defaults,
    package = owner
  )
  invisible(key)
}

lib_unregister <- function(owner, ns) {
  problem <- lib_name_problem(ns)
  if (!is.null(problem)) {
    stop("`ns` ", problem, ".", call. = FALSE)
  }
  folded_ns <- lib_fold_case(ns)
  known_ns <- lib_registry$folded_namespaces[[folded_ns]]
  if (is.null(known_ns)) return(invisible(FALSE))
  if (!identical(known_ns, ns)) {
    stop("No namespace `", ns, "` is registered. Did you mean `", known_ns, "`?", call. = FALSE)
  }
  ns_owner <- lib_registry$owners[[ns]]
  if (!identical(ns_owner, owner)) {
    stop("The namespace `", ns, "` is owned by ", lib_describe_owner(ns_owner),
         ", so ", lib_describe_owner(owner), " cannot remove it.", call. = FALSE)
  }
  for (key in lib_keys(ns)) {
    rm(list = lib_fold_case(key), envir = lib_registry$folded_items)
    rm(list = key, envir = lib_registry$items)
  }
  rm(list = folded_ns, envir = lib_registry$folded_namespaces)
  rm(list = ns, envir = lib_registry$owners)
  invisible(TRUE)
}

# The qualified names registered, in one namespace or in all, sorted by
# namespace and then name in an order that does not depend on the locale.
lib_keys <- function(ns = NULL) {
  keys <- ls(lib_registry$items, all.names = TRUE, sorted = FALSE)
  key_ns <- vapply(keys, function(key) lib_registry$items[[key]]$ns, character(1L), USE.NAMES = FALSE)
  key_name <- vapply(keys, function(key) lib_registry$items[[key]]$name, character(1L), USE.NAMES = FALSE)
  if (!is.null(ns)) {
    keep <- key_ns == ns
    keys <- keys[keep]
    key_ns <- key_ns[keep]
    key_name <- key_name[keep]
  }
  keys[order(key_ns, key_name, method = "radix")]
}

# ---- listing -----------------------------------------------------------------

lib_parameter_frame <- function(item) {
  structure(
    list(
      name = item$parameter_names,
      type = item$parameter_types,
      length = item$parameter_lengths,
      default = lapply(item$parameter_names, function(parameter_name) item$defaults[[parameter_name]])
    ),
    class = "data.frame",
    row.names = .set_row_names(length(item$parameter_names))
  )
}

#' @rdname register_lib
#' @export
list_lib <- function(ns = NULL, parameters = TRUE, description = FALSE, package = FALSE) {
  if (!is.null(ns)) {
    problem <- lib_name_problem(ns)
    if (!is.null(problem)) {
      stop("`ns` ", problem, ".", call. = FALSE)
    }
    known_ns <- lib_registry$folded_namespaces[[lib_fold_case(ns)]]
    if (!is.null(known_ns) && !identical(known_ns, ns)) {
      stop("No namespace `", ns, "` is registered. Did you mean `", known_ns, "`?", call. = FALSE)
    }
  }
  show <- list(parameters = parameters, description = description, package = package)
  for (option in names(show)) {
    if (!is_single_valid_logical(show[[option]])) {
      stop("`", option, "` must be TRUE or FALSE.", call. = FALSE)
    }
  }
  items <- lapply(lib_keys(ns), function(key) lib_registry$items[[key]])
  field <- function(field_name) {
    vapply(items, function(item) item[[field_name]], character(1L))
  }
  structure(
    list(
      ns = field("ns"),
      name = field("name"),
      type = field("type"),
      parameters = lapply(items, lib_parameter_frame),
      description = field("description"),
      package = field("package")
    ),
    class = c("lib_listing", "data.frame"),
    row.names = .set_row_names(length(items)),
    show = unlist(show)
  )
}

lib_listing_columns <- c("ns", "name", "type", "parameters", "description", "package")

# A listing as the lines it prints.
#
# NO PADDING AFTER TEXT. Nothing here lines columns up with spaces, so the
# listing reads the same in a proportional font. Indentation is the only
# spacing, two spaces a level: namespace, type, item, then the description or,
# for a signature too wide for the line, one parameter each.
lib_listing_lines <- function(x, show, width) {
  if (nrow(x) == 0L) return("No library items are registered.")
  indent <- function(level) strrep("  ", level)
  lines <- character(0L)
  type_order <- names(lib_type_classes())
  for (ns in unique(x$ns)) {
    in_ns <- x$ns == ns
    owner <- x$package[in_ns][[1L]]
    owner_text <- if (!show[["package"]]) {
      ""
    } else if (is.na(owner)) {
      " (this session)"
    } else {
      paste0(" (package \"", owner, "\")")
    }
    lines <- c(lines, paste0("namespace \"", ns, "\"", owner_text, ":"))
    for (type in type_order[type_order %in% x$type[in_ns]]) {
      lines <- c(lines, paste0(indent(1L), type, ":"))
      for (row in which(in_ns & x$type == type)) {
        parameter_frame <- x$parameters[[row]]
        parameter_texts <- if (show[["parameters"]]) {
          vapply(seq_len(nrow(parameter_frame)), function(index) {
            lib_parameter_text(
              parameter_frame$name[[index]],
              parameter_frame$type[[index]],
              parameter_frame$length[[index]],
              parameter_frame$default[[index]]
            )
          }, character(1L))
        } else {
          character(0L)
        }
        if (length(parameter_texts) == 0L) {
          lines <- c(lines, paste0(indent(2L), x$name[[row]]))
        } else {
          one_line <- paste0(indent(2L), x$name[[row]], "(", paste(parameter_texts, collapse = ", "), ")")
          if (nchar(one_line, type = "width") <= width) {
            lines <- c(lines, one_line)
          } else {
            endings <- c(rep(",", length(parameter_texts) - 1L), ")")
            lines <- c(lines, paste0(indent(2L), x$name[[row]], "("), paste0(indent(3L), parameter_texts, endings))
          }
        }
        if (show[["description"]]) lines <- c(lines, paste0(indent(3L), x$description[[row]]))
      }
    }
  }
  lines
}

#' @export
#' @noRd
print.lib_listing <- function(x, ...) {
  show <- attr(x, "show", exact = TRUE)
  # A listing that has lost a column or its options, by subsetting say, prints
  # as the data frame it still is.
  if (is.null(show) || !all(lib_listing_columns %in% names(x))) return(NextMethod())
  cat(display_text(lib_listing_lines(x, show, getOption("width"))), sep = "\n")
  invisible(x)
}

# ---- lookup ------------------------------------------------------------------

# The registered item for a qualified name, or an error that says which part is
# wrong and gives the right casing where that is the only fault.
lib_find <- function(ns, item_name) {
  key <- lib_qualify(ns, item_name)
  item <- lib_registry$items[[key]]
  if (!is.null(item)) return(item)

  known_key <- lib_registry$folded_items[[lib_fold_case(key)]]
  if (!is.null(known_key)) {
    stop("No library item `", key, "` is registered. Names are case sensitive: did you mean `", known_key, "`?", call. = FALSE)
  }
  known_ns <- lib_registry$folded_namespaces[[lib_fold_case(ns)]]
  if (is.null(known_ns)) {
    stop("No library namespace `", ns, "` is registered. Is the package that provides it loaded?", call. = FALSE)
  }
  if (!identical(known_ns, ns)) {
    stop("No library namespace `", ns, "` is registered. Names are case sensitive: did you mean `", known_ns, "`?", call. = FALSE)
  }
  stop("No library item `", key, "` is registered. `list_lib(\"", ns, "\")` shows what is.", call. = FALSE)
}

# `dots` is everything the caller wrote before the named arguments of `lib()`:
# the item's parameters, each named, and at most one unnamed argument, which is
# the qualified name.
lib_lookup <- function(wanted_type, dots, qualified_name, ns, item_name) {
  dot_names <- names(dots)
  if (is.null(dot_names)) dot_names <- rep("", length(dots))
  unnamed <- which(!nzchar(dot_names))
  if (length(unnamed) > 1L || (length(unnamed) == 1L && !is.null(qualified_name))) {
    stop("Every parameter must be named, as in `lib(\"CMI::CMI_2025_M\", LTR = 0.015)`.", call. = FALSE)
  }
  supplied <- dots
  if (length(unnamed) == 1L) {
    qualified_name <- dots[[unnamed]]
    supplied <- dots[-unnamed]
  }
  supplied_names <- names(supplied)

  # The item, from a qualified name or from a namespace and a name.
  has_parts <- !is.null(ns) || !is.null(item_name)
  if (!is.null(qualified_name) && has_parts) {
    stop("Give either a qualified name or both `ns` and `name`, not a mixture.", call. = FALSE)
  }
  if (is.null(qualified_name)) {
    if (is.null(ns) || is.null(item_name)) {
      stop("Give a qualified name such as \"CMI::S4PMA\", or both `ns` and `name`.", call. = FALSE)
    }
    ns_problem <- lib_name_problem(ns)
    if (!is.null(ns_problem)) stop("`ns` ", ns_problem, ".", call. = FALSE)
    name_problem <- lib_name_problem(item_name)
    if (!is.null(name_problem)) stop("`name` ", name_problem, ".", call. = FALSE)
  } else {
    parts <- lib_split_qualified_name(qualified_name, "qualified_name")
    ns <- parts$ns
    item_name <- parts$name
  }
  item <- lib_find(ns, item_name)
  key <- lib_qualify(ns, item_name)

  if (!is.null(wanted_type) && !wanted_type %in% lib_type_classes()[[item$type]]) {
    stop("`", key, "` is a `", item$type, "`, not a `", wanted_type, "`.", call. = FALSE)
  }

  # The parameters: all known, none repeated, none missing, each of its type.
  if (anyDuplicated(supplied_names) > 0L) {
    stop("The parameter `", supplied_names[[anyDuplicated(supplied_names)]], "` is given more than once.", call. = FALSE)
  }
  unknown <- setdiff(supplied_names, item$parameter_names)
  if (length(unknown) > 0L) {
    signature <- if (length(item$parameter_names) == 0L) {
      "It takes no parameters."
    } else {
      paste0("Its parameters are ", paste0("`", item$parameter_names, "`", collapse = ", "), ".")
    }
    stop("`", key, "` has no parameter ", paste0("`", unknown, "`", collapse = ", "), ". ", signature, call. = FALSE)
  }
  missing_names <- setdiff(item$parameter_names, c(supplied_names, names(item$defaults)))
  if (length(missing_names) > 0L) {
    stop("`", key, "` needs a value for ", paste0("`", missing_names, "`", collapse = ", "), ".", call. = FALSE)
  }

  arguments <- list()
  shown <- character(0L)
  for (index in seq_along(item$parameter_names)) {
    parameter_name <- item$parameter_names[[index]]
    parameter_type <- item$parameter_types[[index]]
    if (parameter_name %in% supplied_names) {
      value <- supplied[[parameter_name]]
      problem <- lib_value_problem(value, parameter_type, item$parameter_lengths[[index]])
      if (!is.null(problem)) {
        stop("The parameter `", parameter_name, "` of `", key, "` ", problem, ".", call. = FALSE)
      }
      value <- lib_normalise_value(value, parameter_type)
      # A value equal to the default is not shown, so the label is the same
      # whether or not the caller wrote the default out. Doubles are compared
      # bit for bit, element by element, so 0 and -0 differ, as their texts do.
      # The values are finite, so for one that is `a == b && 1 / a == 1 / b`.
      is_default <- parameter_name %in% names(item$defaults) &&
        identical(value, item$defaults[[parameter_name]], num.eq = FALSE)
      if (!is_default) {
        shown <- c(shown, paste0(parameter_name, " = ", lib_value_text(value, parameter_type)))
      }
    } else {
      value <- item$defaults[[parameter_name]]
    }
    arguments[[parameter_name]] <- value
  }

  x <- do.call(item$constructor, arguments)
  if (!inherits(x, item$type)) {
    stop("The constructor registered for `", key, "` did not return a `", item$type, "`.", call. = FALSE)
  }

  # The label: the qualified name and the parameters whose values differ from
  # their defaults or that have none, in the order of the signature.
  name(x) <- if (length(shown) == 0L) key else paste0(key, "(", paste(shown, collapse = ", "), ")")
  x
}

#' Fetch an item from the library
#'
#' @description
#' `lib()` returns a standard object, such as a published base table or a
#' mortality projection, that a package has registered under a qualified name
#' (see [register_lib()]). Parameters are given as named arguments.
#'
#' `lib()` returns an item of any type. Each typed version, such as
#' `lib_base_table()`, does the same and stops with an error unless the item is
#' of that type, for code that should fail at the lookup if a name refers to
#' the wrong kind of object. `lib_XXX()` always returns an `XXX`.
#' `lib_projection_table()` accepts a projection of either kind, and
#' `lib_mortality()` accepts a mortality table, which is a mortality.
#'
#' # Naming the item
#'
#' An item is named in one of three equivalent ways:
#'
#' ```r
#' lib("CMI::S4PMA")
#' lib(qualified_name = "CMI::S4PMA")
#' lib(ns = "CMI", name = "S4PMA")
#' ```
#'
#' Namespaces belong to the library and are not R packages.
#'
#' Names are case sensitive, and a name is looked up in the library and nowhere
#' else. If the package that provides a namespace is not loaded, the lookup
#' fails. Use [list_lib()] to see what is registered.
#'
#' The string holds a name and nothing else. Parameters are never written into
#' it.
#'
#' # The name of the result
#'
#' The object's [name()] is set to its qualified name followed by the
#' item's parameters, for example `CMI::CMI_2025_M(LTR = 0.015)`. A
#' parameter whose value equals its default is not shown, whether or not you
#' supplied it. A number is written with the fewest digits that identify it
#' exactly, in the same way on every platform, and a negative number with the
#' true minus sign. The name is only a label, and you can change it with
#' `name<-`.
#'
#' @param ... The qualified name, unnamed, and then the item's parameters, each
#'   named. A parameter is a finite number, a string or `TRUE`/`FALSE`, or a
#'   vector of one of those where the item takes one.
#' @param qualified_name A qualified name, such as `"CMI::S4PMA"`, if it is not
#'   given unnamed. It must be written in full.
#' @param ns,name The namespace and the item name, given in place of the
#'   qualified name. They must be written in full.
#' @returns The item: an object of the type it was registered with. A typed
#'   version returns an object of the type in its name.
#' @seealso [register_lib()] and [list_lib()].
#' @examples
#' Flat <- function(log_mu) mortality_const(log_mu = log_mu)
#' register_lib("mortality", "Example", Flat, "A constant mortality")
#'
#' flat <- lib("Example::Flat", log_mu = -4.5)
#' name(flat)
#'
#' lib_mortality(ns = "Example", name = "Flat", log_mu = -4.5)
#'
#' unregister_lib("Example")
#' @export
lib <- function(..., qualified_name = NULL, ns = NULL, name = NULL) {
  lib_lookup(NULL, list(...), qualified_name, ns, name)
}

#' @rdname lib
#' @export
lib_base_table <- function(..., qualified_name = NULL, ns = NULL, name = NULL) {
  lib_lookup("base_table", list(...), qualified_name, ns, name)
}

#' @rdname lib
#' @export
lib_projection_table <- function(..., qualified_name = NULL, ns = NULL, name = NULL) {
  lib_lookup("projection_table", list(...), qualified_name, ns, name)
}

#' @rdname lib
#' @export
lib_mortality_table <- function(..., qualified_name = NULL, ns = NULL, name = NULL) {
  lib_lookup("mortality_table", list(...), qualified_name, ns, name)
}

#' @rdname lib
#' @export
lib_category_map <- function(..., qualified_name = NULL, ns = NULL, name = NULL) {
  lib_lookup("category_map", list(...), qualified_name, ns, name)
}

#' @rdname lib
#' @export
lib_mortality <- function(..., qualified_name = NULL, ns = NULL, name = NULL) {
  lib_lookup("mortality", list(...), qualified_name, ns, name)
}

#' @rdname lib
#' @export
lib_variation <- function(..., qualified_name = NULL, ns = NULL, name = NULL) {
  lib_lookup("variation", list(...), qualified_name, ns, name)
}

#' @rdname lib
#' @export
lib_variable <- function(..., qualified_name = NULL, ns = NULL, name = NULL) {
  lib_lookup("variable", list(...), qualified_name, ns, name)
}

#' @rdname lib
#' @export
lib_categorical_variable <- function(..., qualified_name = NULL, ns = NULL, name = NULL) {
  lib_lookup("categorical_variable", list(...), qualified_name, ns, name)
}

#' @rdname lib
#' @export
lib_indicator <- function(..., qualified_name = NULL, ns = NULL, name = NULL) {
  lib_lookup("indicator", list(...), qualified_name, ns, name)
}

#' @rdname lib
#' @export
lib_include <- function(..., qualified_name = NULL, ns = NULL, name = NULL) {
  lib_lookup("include", list(...), qualified_name, ns, name)
}
