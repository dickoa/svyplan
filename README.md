
<!-- README.md is generated from README.Rmd. Please edit README.Rmd. -->

# svyplan <img src="man/figures/svyplan_hex.png" alt="svyplan logo" align="right" width="140" />

<!-- badges: start -->

[![CRAN
status](https://www.r-pkg.org/badges/version/svyplan)](https://CRAN.R-project.org/package=svyplan)
[![R-CMD-check](https://gitlab.com/dickoa/svyplan/badges/main/pipeline.svg)](https://gitlab.com/dickoa/svyplan/-/pipelines)
[![Codecov test
coverage](https://codecov.io/gl/dickoa/svyplan/branch/main/graph/badge.svg)](https://app.codecov.io/gl/dickoa/svyplan?branch=main)
<!-- badges: end -->

`svyplan` helps you determine survey sample sizes, allocate samples
across strata and clusters, and assess expected precision or power.
Start with anticipated outcome variability and design assumptions, then
compare plans under different precision targets, budgets, and response
rates.

The results describe a planned design. svyplan reports stratum-level
design quantities such as sizes, sampling fractions and base weights. It
never draws a sample and never attaches selection probabilities or
weights to units. Use a selection package such as
[sondage](https://cran.r-project.org/package=sondage) to draw the
sample. Analysis of the realized sample belongs to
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

The printed recommendation is 570 whole units. The paired precision
function checks the unrounded plan of about 569.44 units. Call
`summary(coverage)` for precision at the whole field size.

``` r
prec_prop(coverage)
#> Sampling precision for proportion (Wald)
#>   n                     569.4398 (continuous optimum)
#>   expected respondents  484.0
#>   se                    0.02551
#>   moe                   0.05 at 95%
#>   cv                    0.03644
#>   rmoe                  0.07143 at 95%
#>   expected cases        338.8
#>   assumptions           p = 0.7, deff = 1.5, resp_rate = 0.85
confint(coverage)
#>  2.5 % 97.5 %
#>   0.65   0.75
```

The interval is an expected interval under the planning values. Survey
data and realized design features determine the interval after
collection.

Uncertain assumptions should be varied rather than treated as exact:

``` r
predict(
  coverage,
  data.frame(resp_rate = c(0.70, 0.80, 0.90, 1.00))
)
#>   resp_rate        n         se  moe         cv       rmoe
#> 1       0.7 691.4626 0.02551067 0.05 0.03644382 0.07142857
#> 2       0.8 605.0298 0.02551067 0.05 0.03644382 0.07142857
#> 3       0.9 537.8042 0.02551067 0.05 0.03644382 0.07142857
#> 4       1.0 484.0238 0.02551067 0.05 0.03644382 0.07142857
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
R](https://www.ahmadoudicko.com/sampling-design-r-book/) works through
each task in a chapter and illustrates the transition from planning to
sample selection with `samplyr`.

Function reference pages document every argument and returned component.
The [package website](https://dickoa.gitlab.io/svyplan) collects the
reference pages and the getting-started guide. Report problems through
the [issue tracker](https://gitlab.com/dickoa/svyplan/-/work_items).
