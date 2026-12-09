/* Exact whole allocation minimizing sum_h A_h / n_h under sum_h n_h = total
 * and lo_h <= n_h <= hi_h (Wright, 2014, Algorithm III). A bisection on the
 * marginal gain A_h / (n (n + 1)) places every unit above a threshold, and a
 * max-heap places the rest in exact priority order, ties to the lower index. */
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <math.h>
#include <stdint.h>
#include "aligned_alloc.h"

static inline long double marg_gain(long double A, int64_t n) {
  return A / ((long double) n * (long double) (n + 1));
}

static inline int heap_better(int i, long double gi, int j, long double gj) {
  return (gi > gj) || (gi == gj && i < j);
}

static void heap_sift_down(int *idx, long double *gain, int size, int pos) {
  int v_i = idx[pos];
  long double v_g = gain[pos];
  for (;;) {
    int left = 2 * pos + 1;
    if (left >= size) break;
    int best = left;
    int right = left + 1;
    if (right < size && heap_better(idx[right], gain[right], idx[left], gain[left])) {
      best = right;
    }
    if (!heap_better(idx[best], gain[best], v_i, v_g)) break;
    idx[pos] = idx[best];
    gain[pos] = gain[best];
    pos = best;
  }
  idx[pos] = v_i;
  gain[pos] = v_g;
}

/* Largest n in [lo, hi] whose increments above lo all have marg_gain > t. */
static int64_t n_at_threshold(long double A, int64_t lo, int64_t hi,
                              long double t) {
  if (lo >= hi || A <= 0.0L) return lo;
  if (marg_gain(A, hi - 1) > t) return hi;
  if (marg_gain(A, lo) <= t) return lo;
  long double ratio = A / t;
  long double m_d = floorl(0.5L * (sqrtl(1.0L + 4.0L * ratio) - 1.0L));
  int64_t n = (int64_t) m_d + 1;
  if (n < lo) n = lo;
  if (n > hi) n = hi;
  while (n < hi && marg_gain(A, n) > t) n++;
  while (n > lo && marg_gain(A, n - 1) <= t) n--;
  return n;
}

static long double next_mid(long double t_lo, long double t_hi) {
  if (t_lo > 0.0L && t_hi / t_lo > 2.0L) {
    return expl(0.5L * (logl(t_lo) + logl(t_hi)));
  }
  return 0.5L * (t_lo + t_hi);
}

static int64_t parse_count(double v, const char *name) {
  if (!R_FINITE(v) || v < 0.0 || v > 9007199254740992.0 || floor(v) != v) {
    Rf_error("'%s' must hold exact non-negative integer values", name);
  }
  return (int64_t) v;
}

static int64_t add_through(int64_t sum, int64_t value, int64_t limit) {
  return value >= limit - sum ? limit : sum + value;
}

/* Minimize sum_h A_h / n_h subject to sum_h n_h = total, lo_h <= n_h <= hi_h. */
SEXP C_whole_inverse(SEXP A_s, SEXP lo_s, SEXP hi_s, SEXP total_s) {
  if (!Rf_isReal(A_s)) Rf_error("'A' must be double");
  if (!Rf_isReal(lo_s)) Rf_error("'lo' must be double");
  if (!Rf_isReal(hi_s)) Rf_error("'hi' must be double");
  if (!Rf_isReal(total_s) || LENGTH(total_s) != 1) {
    Rf_error("'total' must be a single double");
  }
  int H = LENGTH(A_s);
  if (LENGTH(lo_s) != H || LENGTH(hi_s) != H) {
    Rf_error("'A', 'lo', and 'hi' must have the same length");
  }
  const double *pA = REAL(A_s);
  const double *plo = REAL(lo_s);
  const double *phi = REAL(hi_s);
  int64_t total = parse_count(REAL(total_s)[0], "total");

  SEXP out = PROTECT(Rf_allocVector(REALSXP, H));
  double *pout = REAL(out);
  if (H == 0) {
    UNPROTECT(1);
    return out;
  }

  int64_t *lo = (int64_t *) R_alloc((size_t) H, sizeof(int64_t));
  int64_t *hi = (int64_t *) R_alloc((size_t) H, sizeof(int64_t));
  int64_t *n = (int64_t *) R_alloc((size_t) H, sizeof(int64_t));

  int64_t sum_lo = 0, sum_hi = 0;
  int64_t sum_pos_hi = 0, sum_zero_lo = 0;
  int64_t limit = total + 1;
  long double t_hi = 0.0L, t_lo = R_PosInf;
  int n_free = 0;

  for (int h = 0; h < H; h++) {
    if ((h & 4095) == 0) R_CheckUserInterrupt();
    if (!R_FINITE(pA[h]) || pA[h] < 0.0) {
      Rf_error("'A' must hold non-negative finite values");
    }
    lo[h] = parse_count(plo[h], "lo");
    hi[h] = parse_count(phi[h], "hi");
    if (lo[h] > hi[h]) {
      Rf_error("'lo' cannot exceed 'hi'");
    }
    if (pA[h] > 0.0 && lo[h] < 1) {
      Rf_error("'lo' must be at least 1 where 'A' is positive");
    }
    n[h] = lo[h];
    sum_lo = add_through(sum_lo, lo[h], limit);
    sum_hi = add_through(sum_hi, hi[h], limit);
    if (pA[h] > 0.0) {
      sum_pos_hi = add_through(sum_pos_hi, hi[h], limit);
      if (lo[h] < hi[h]) {
        long double g_max = marg_gain((long double) pA[h], lo[h]);
        long double g_min = marg_gain((long double) pA[h], hi[h] - 1);
        if (g_max > t_hi) t_hi = g_max;
        if (g_min < t_lo) t_lo = g_min;
        n_free++;
      }
    } else {
      sum_zero_lo = add_through(sum_zero_lo, lo[h], limit);
    }
  }

  if (total < sum_lo || total > sum_hi) {
    Rf_error("'total' is outside the feasible integer range [sum(lo), sum(hi)]");
  }

  if (total == sum_lo) {
    for (int h = 0; h < H; h++) pout[h] = (double) lo[h];
    UNPROTECT(1);
    return out;
  }
  if (total == sum_hi) {
    for (int h = 0; h < H; h++) pout[h] = (double) hi[h];
    UNPROTECT(1);
    return out;
  }

  /* Past the positive strata's capacity, zero weights fill in stratum order. */
  if (total >= sum_pos_hi + sum_zero_lo) {
    int64_t rem = total - (sum_pos_hi + sum_zero_lo);
    for (int h = 0; h < H; h++) {
      if (pA[h] > 0.0) {
        n[h] = hi[h];
      } else if (rem > 0) {
        int64_t add = hi[h] - lo[h];
        if (add > rem) add = rem;
        n[h] = lo[h] + add;
        rem -= add;
      }
    }
    for (int h = 0; h < H; h++) pout[h] = (double) n[h];
    UNPROTECT(1);
    return out;
  }

  int64_t target_pos = total - sum_zero_lo;
  if (n_free > 0) {
    t_lo *= 0.5L;
    /* Bisect threshold t so sum_pos(n(t_hi)) <= target_pos <= sum_pos(n(t_lo)). */
    for (int iter = 0; iter < 128; iter++) {
      R_CheckUserInterrupt();
      long double mid = next_mid(t_lo, t_hi);
      if (mid <= t_lo || mid >= t_hi) break;
      int64_t s = 0;
      for (int h = 0; h < H; h++) {
        if (pA[h] > 0.0) {
          s = add_through(s, n_at_threshold((long double) pA[h], lo[h], hi[h], mid), limit);
        }
      }
      if (s == target_pos) {
        t_hi = mid;
        break;
      } else if (s > target_pos) {
        t_lo = mid;
      } else {
        t_hi = mid;
      }
    }

    int64_t placed = 0;
    for (int h = 0; h < H; h++) {
      if (pA[h] > 0.0) {
        n[h] = n_at_threshold((long double) pA[h], lo[h], hi[h], t_hi);
        placed += n[h];
      }
    }

    int64_t rem = target_pos - placed;
    if (rem > 0) {
      int *heap_idx = (int *) R_alloc((size_t) H, sizeof(int));
      long double *heap_gain = aligned_alloc_r((size_t) H, sizeof(long double), _Alignof(long double));
      int hsize = 0;
      for (int h = 0; h < H; h++) {
        if (pA[h] > 0.0 && n[h] < hi[h]) {
          heap_idx[hsize] = h;
          heap_gain[hsize] = marg_gain((long double) pA[h], n[h]);
          hsize++;
        }
      }
      for (int pos = hsize / 2 - 1; pos >= 0; pos--) {
        heap_sift_down(heap_idx, heap_gain, hsize, pos);
      }
      while (rem > 0 && hsize > 0) {
        if ((rem & 4095) == 0) R_CheckUserInterrupt();
        int h = heap_idx[0];
        n[h]++;
        rem--;
        if (n[h] < hi[h]) {
          heap_gain[0] = marg_gain((long double) pA[h], n[h]);
          heap_sift_down(heap_idx, heap_gain, hsize, 0);
        } else {
          hsize--;
          if (hsize > 0) {
            heap_idx[0] = heap_idx[hsize];
            heap_gain[0] = heap_gain[hsize];
            heap_sift_down(heap_idx, heap_gain, hsize, 0);
          }
        }
      }
    }
  }

  for (int h = 0; h < H; h++) pout[h] = (double) n[h];
  UNPROTECT(1);
  return out;
}
