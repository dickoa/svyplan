## prec_cluster() for oracle enumerations, where a design of one PSU is a
## candidate like any other and its warning says nothing about the test.
prec_cluster_candidate <- function(...) {
  withCallingHandlers(
    prec_cluster(...),
    warning = function(w) {
      if (grepl("single PSU", conditionMessage(w), fixed = TRUE)) {
        invokeRestart("muffleWarning")
      }
    }
  )
}
