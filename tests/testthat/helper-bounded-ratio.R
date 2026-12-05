## Oracle-free check of the bounded ratio solution: a common multiplier
## lambda with n_h = a_h * lambda inside the bounds, n_h = m_h where
## a_h * lambda falls below, and n_h = M_h where it rises above.
is_bounded_ratio <- function(p, n_h) {
  tol <- 1e-8 * max(1, p$n_total)
  ok <- abs(sum(n_h) - p$n_total) <= 1e-10 * max(1, p$n_total) &&
    all(n_h >= p$m_h - tol & n_h <= p$M_h + tol)
  pos <- p$a_h > 0
  inside <- pos & n_h > p$m_h + tol & n_h < p$M_h - tol
  if (ok && any(inside)) {
    ratio <- n_h[inside] / p$a_h[inside]
    lambda <- median(ratio)
    slack <- 1e-8 * lambda
    at_lower <- pos & n_h <= p$m_h + tol & p$m_h < p$M_h
    at_upper <- pos & n_h >= p$M_h - tol & p$m_h < p$M_h
    ok <- all(abs(ratio - lambda) <= slack) &&
      all(p$m_h[at_lower] / p$a_h[at_lower] >= lambda - slack) &&
      all(p$M_h[at_upper] / p$a_h[at_upper] <= lambda + slack)
  }
  ok
}
