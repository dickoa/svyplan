#ifndef SVYPLAN_ALIGNED_ALLOC_H
#define SVYPLAN_ALIGNED_ALLOC_H

#include <R.h>
#include <stdint.h>

/* R_alloc() memory is aligned for double only, and long double needs 16
 * bytes on x86_64, so its arrays are over-allocated and aligned here. */
static inline void *aligned_alloc_r(size_t count, size_t size, size_t align) {
  char *raw = R_alloc(count * size + align, 1);
  uintptr_t at = (uintptr_t) raw;
  at = (at + align - 1) & ~(uintptr_t) (align - 1);
  return (void *) at;
}

#endif
