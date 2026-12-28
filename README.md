
<!--
**Make sure you're editing README.Rmd, *not* README.md!!**
(README.md and index.html are generated from README.Rmd.)
&#10;After changing this file, run: devtools::build_readme()
-->

# logmu <img src="man/figures/logo.png" align="right" alt="logmu logo" />

<!-- badges: start -->

[![R-CMD-check](https://github.com/logmu-org/r-logmu/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/logmu-org/r-logmu/actions/workflows/R-CMD-check.yaml)
[![CRAN
status](https://www.r-pkg.org/badges/version/logmu)](https://CRAN.R-project.org/package=logmu)
[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
<!-- badges: end -->

Documentation: <https://r-logmu.logmu.org/>

If you are setting or reviewing base mortality for defined benefit
pension, annuity or life assurance liabilities then **logmu** is
designed for you[^1], with state of the art tooling, including support
for postcode-based models, and performance at scale.

The **logmu** feature set:

- **Flexible mortality framework** incorporating time-based variables
  and arbitrary proportional hazards models.

- **A/E analytics** including confidence intervals and residuals, with
  visualisation.

- **Fit proportional hazards models** by maximum likelihood, select
  between them by AIC, and cluster categorical variables — all in a
  single pipeline.

- **Customisation** — weighting (e.g. amounts vs lives), statistical
  relevance (e.g. treat older data as less reliable) and time-based
  inclusion criteria (e.g. sub-setting experience by age) are built into
  every function.

- **Blazingly fast** – **logmu** takes full advantage of SIMD
  vectorisation and multi-threading. A/E for **XX** thousand records
  takes under Y seconds.

The principles underlying **logmu** have been applied by the author to
longevity transactions totalling c.£100Bn across the UK, US and
Netherlands.

A typical A/E analysis — data to charts — takes under 20 lines of R:

``` r
# exp_data: experience dataset with fields sex (categorical) and pension (double)
S4PMA <- mortality_table(...)
S4PFA <- mortality_table(...)

mortality <- mortality(if (.i$sex == "male") S4PMA else S4PFA)
breakdown <- includes(by_age(60, 100, width = 5), by_period(2010, 2025, width = 5))

by_lives   <- aev(exp_data, mortality, weight = 1, overdispersion = 2, breakdown = breakdown)
by_amounts <- aev(exp_data, mortality, weight = .i$pension, overdispersion = 2, breakdown = breakdown)

plot(by_lives)
plot(by_amounts)
```

<a href="https://r-logmu.logmu.org/articles/A000-get-started.html" class="btn btn-primary btn-lg">Get
started</a>

## Trade marks

The Apache Licence 2.0 covering this repository does not grant
permission to use the **logmu** name, logos or icons. The **logmu** logo
and icon files in `man/figures/logo.png`, `man/figures/logo.svg` and
`pkgdown/favicon/` are Copyright 2026 Tim Gordon, all rights reserved.

These are always fine and need no permission:

- Saying that your software implements, supports or is compatible with
  **logmu**.
- Descriptive package names such as `rust-logmu`.
- Re-using the **logmu** logo in connection with the above.

Please do not:

- Name a package or product plainly `logmu`.
- Imply that your work is the official one.
- Alter the **logmu** logo files.

If you want to do something not covered by these guidelines then please
open an issue in this GitHub repo.

[^1]: For avoidance of doubt, in case you’ve been led here by searching
    on common mortality keywords, **logmu** is not (currently) for
    mortality *trend* analysis – the techniques and data make it a
    distinct discipline, or *medical mortality statistics* – try
    [survival](https://CRAN.R-project.org/package=survival).
