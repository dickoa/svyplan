# svyplan 0.31.0

Initial release of the package.

- Size or assess proportions, means, and ratios using precision targets,
  finite populations, design effects, eligibility, and response assumptions.
  Size several indicators or domains together and check respondent floors.
- Plan stratified and multistage cluster designs. Allocate a fixed total,
  seek a precision target, or work within a budget, with stratum floors,
  and stratum ceilings on element frames, given in frame order or by
  stratum name, and with frame bounds on the stratum weight. At a fixed
  total, Neyman and equal-cost optimal allocations give the whole design
  of least variance, and power allocation the whole design that is best
  for its own criterion. Cluster designs support
  stage-specific costs, response rates, and finite population corrections.
- Use `n_alloc_joint()` and `prec_alloc_joint()` for joint indicator and
  domain requirements, budget objectives that minimize a weighted sum of
  relative variances or the largest of them, regional sample floors, and PSU
  registers with certainty units and optional zones. Read the recommended
  whole design and search status alongside the continuous calculation, and
  trade one estimate's precision for another's with `tradeoff_alloc()`.
- Plan two-phase sampling and nonresponse follow-up from the expected
  share of each stratum, with the population size given apart and floors
  and ceilings on the phase-2 issue. Replan phase 2 from the counts phase 1
  classified, size phase 1 so its floors hold with a stated probability,
  read the whole design with its search status, and run scenarios with
  `predict()`. Compare repeated estimates and size
  panel recruitment. Describe rotations, overlap, and
  fieldwork schedules.
- Calculate power, construct strata, estimate variance components, and
  obtain design effects, effective sample sizes, and degrees of freedom.
- Reuse assumptions in `svyplan()` profiles, assess fits with paired
  precision functions, and compare scenarios using `predict()`.
  `prec_alloc()` and `prec_twophase()` take the counts of a given design,
  by stratum name when named, and report in `.within_bounds` whether each
  lies within its bounds.
