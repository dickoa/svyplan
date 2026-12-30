# svyplan 0.47.0

First CRAN release.

- Calculate sample sizes and precision for proportions, means and ratios.
  Plan for several indicators or domains with common response and
  eligibility assumptions or specify them separately.
- Construct strata by a search or from given boundaries, and allocate
  samples across strata and stages for a fixed size, a budget or a
  precision target, common to the domains or set for each. Set one
  minimum size for every stratum, limited to the units available in
  each. Compare the continuous allocation with the recommended whole
  sample sizes.
- Allocate a sample jointly for several estimates, including overlapping
  domains and PSU registers with certainty units. Use `tradeoff_alloc()`
  to compare precision targets at a fixed budget.
- Size the PSUs of a design with fixed takes from an ICC or from a design
  effect measured at those takes, with no stage costs needed.
- Plan two-phase sampling and nonresponse follow-up. Update the second
  phase using the counts observed in the first.
- Estimate precision for changes and averages over time, plan panel
  recruitment and specify rotations and fieldwork schedules.
- Calculate power and minimum detectable effects for two-group
  comparisons and difference-in-differences.
- Estimate variance components, design effects, effective sample sizes
  and degrees of freedom. Reuse design assumptions with `svyplan()` and
  compare scenarios with `predict()`.
