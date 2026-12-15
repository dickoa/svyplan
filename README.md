

<!-- README.md is generated from README.qmd. Please edit that file -->

# svyplan <img src="man/figures/svyplan_hex.png" alt="svyplan logo" align="right" width="140" />

<!-- badges: start -->

[![CRAN
status](https://www.r-pkg.org/badges/version/svyplan)](https://CRAN.R-project.org/package=svyplan)
[![R-CMD-check](https://gitlab.com/dickoa/svyplan/badges/main/pipeline.svg)](https://gitlab.com/dickoa/svyplan/-/pipelines)
[![Codecov test
coverage](https://codecov.io/gl/dickoa/svyplan/branch/main/graph/badge.svg)](https://app.codecov.io/gl/dickoa/svyplan?branch=main)
<!-- badges: end -->

`svyplan` computes survey sample sizes, allocates samples across strata
and clusters, and assesses expected precision or power. Start with
anticipated outcome variability and design assumptions, then compare
plans under different precision targets, budgets, and response rates.

svyplan reports sample sizes, sampling fractions and base weights by
stratum. It never draws a sample and never attaches selection
probabilities or weights to units. To draw a sample, use the sample
sizes with [sondage](https://cran.r-project.org/package=sondage).
Analyze the sample with
[survey](https://cran.r-project.org/package=survey) or
[srvyr](https://cran.r-project.org/package=srvyr).

## Installation

Version 0.31.0 is an unreleased snapshot. Install the development
version from GitLab.

``` r
## install.packages("pak")
pak::pkg_install("gitlab::dickoa/svyplan")
```

## A quick example

Suppose a survey must estimate 70% vaccination coverage with a 5
percentage point margin of error. Previous surveys suggest a design
effect of 1.5 and an 85% response rate.

``` r
library(svyplan)

coverage <- n_prop(
  p = 0.70,
  moe = 0.05,
  deff = 1.5,
  resp_rate = 0.85
)
coverage
#> Sample size for proportion (Wald)
#>   n                     570
#>   expected respondents  484.5
#>   expected cases        339.1
#>   moe                   0.05 at 95%
#>   assumptions           p = 0.7, deff = 1.5, resp_rate = 0.85
```

The reported sample is the number of eligible people to approach. The
response-rate adjustment increases that number so the expected
responding sample meets the precision target. It does not correct
nonresponse bias.

The printed recommendation is 570 whole units, and the paired precision
function checks this integer solution. With `solution = "continuous"`,
it checks the unrounded plan of about 569.44 units.

``` r
prec_prop(coverage)
#> Sampling precision for proportion (Wald)
#>   n                     570 (integer solution)
#>   expected respondents  484.5
#>   se                    0.0255
#>   moe                   0.04998 at 95%
#>   cv                    0.03643
#>   rmoe                  0.07139 at 95%
#>   expected cases        339.1
#>   assumptions           p = 0.7, deff = 1.5, resp_rate = 0.85
confint(coverage)
#>      2.5 %    97.5 %
#>  0.6500246 0.7499754
```

The interval is an expected interval under the planning values. Survey
data and realized design features determine the interval after
collection.

Compare the required sizes at several response rates.

``` r
predict(
  coverage,
  data.frame(resp_rate = c(0.70, 0.80, 0.90, 1.00))
)
#>   resp_rate .solution  .n        .se       .moe        .cv      .rmoe
#> 1       0.7   integer 692 0.02550077 0.04998058 0.03642966 0.07140083
#> 2       0.8   integer 606 0.02549024 0.04995996 0.03641463 0.07137137
#> 3       0.9   integer 538 0.02550603 0.04999090 0.03643719 0.07141557
#> 4       1.0   integer 485 0.02548499 0.04994966 0.03640712 0.07135665
```

## Find the right function

| Planning task | Functions | Guide |
|:---|:---|:---|
| Start with sample size and precision | `n_prop()`, `n_mean()`, `prec_prop()`, `prec_mean()` | `vignette("svyplan")` |
| Choose a precision target or ratio estimand | `n_prop()`, `n_mean()`, `n_ratio()` | [Precision targets and sample size](https://www.ahmadoudicko.com/sampling-design-r-book/chapters/08-sample-size.html) |
| Combine indicators or domain requirements | `n_multi()`, `prec_multi()` | [Several indicators and a floor](https://www.ahmadoudicko.com/sampling-design-r-book/chapters/08-sample-size.html#several-indicators-and-a-floor) |
| Construct strata and allocate a sample | `strata_bound()`, `n_alloc()`, `prec_alloc()` | [Allocation across domains and strata](https://www.ahmadoudicko.com/sampling-design-r-book/chapters/10-stratum-allocation.html) |
| Meet joint indicator or domain targets, or plan from a PSU register | `n_alloc_joint()`, `prec_alloc_joint()`, `tradeoff_alloc()`, `merge_psus()` | `vignette("joint-allocation")` |
| Plan a clustered survey | `varcomp()`, `n_cluster()`, `prec_cluster()`, `design_effect()`, `effective_n()`, `design_df()` | [Clusters, take size and cost](https://www.ahmadoudicko.com/sampling-design-r-book/chapters/09-clusters-take.html) |
| Plan screening or nonresponse follow-up | `n_twophase()`, `prec_twophase()` | [Two-phase designs and subsamples](https://www.ahmadoudicko.com/sampling-design-r-book/chapters/22-two-phase.html) |
| Plan changes, averages, panels, and rotations | `n_change()`, `n_pooled()`, `n_panel()`, `design_rotation()`, `design_schedule()` | [Rotating panels and master samples](https://www.ahmadoudicko.com/sampling-design-r-book/chapters/20-panels-master-samples.html) |
| Plan a detectable comparison | `power_prop()`, `power_mean()`, `power_did()` | [Power for evaluation surveys](https://www.ahmadoudicko.com/sampling-design-r-book/chapters/24-evaluation-power.html) |

`vignette("svyplan")` walks through a first plan and
`vignette("joint-allocation")` works through the three input tables, a
budget, and a zoned PSU register. The book [Survey Sampling Design with
R](https://www.ahmadoudicko.com/sampling-design-r-book/) covers each
task in a chapter, from planning to sample selection.

Function reference pages document every argument and returned component.
The [package website](https://dickoa.gitlab.io/svyplan) collects the
reference pages and the getting-started guide. Report problems through
the [issue tracker](https://gitlab.com/dickoa/svyplan/-/work_items).
