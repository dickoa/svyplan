## Samples drawn to check an estimator, where some draws do not identify a
## between component by design.
quiet_unidentified <- function(expr) {
  withCallingHandlers(
    expr,
    svyplan_warning_component_unidentified = function(w) {
      invokeRestart("muffleWarning")
    }
  )
}
