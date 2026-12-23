/* Statistics that round once. Sums keep every bit, and products and quotients carry
 * the part that a double cannot hold. */
#ifndef ZIRAN_STATISTICS_EXACT_H
#define ZIRAN_STATISTICS_EXACT_H
#include "../math/sum.h"
#include <stddef.h>

typedef struct {
  double high, low;
} ZiranPair;

static inline ZiranPair ziran_pair_sum(double a, double b) {
  double sum = a + b, part = sum - a;
  return (ZiranPair){sum, (a - (sum - part)) + (b - part)};
}

static inline ZiranPair ziran_pair_product(double a, double b) {
  double product = a * b;
  if (!isfinite(product) || fabs(a) > 1e290 || fabs(b) > 1e290) {
    return (ZiranPair){product, 0};
  }
  double x = 134217729.0 * a, y = 134217729.0 * b;
  double ah = x - (x - a), al = a - ah, bh = y - (y - b), bl = b - bh;
  return (ZiranPair){product, ((ah * bh - product) + ah * bl + al * bh) + al * bl};
}

static inline ZiranPair ziran_pair_divide(ZiranPair a, double by) {
  double quotient = a.high / by;
  if (!isfinite(quotient)) {
    return (ZiranPair){quotient, 0};
  }
  ZiranPair back = ziran_pair_product(quotient, by);
  return ziran_pair_sum(quotient, ((a.high - back.high) - back.low + a.low) / by);
}

/* The sum as its nearest double and the rest. */
static inline ZiranPair ziran_sum_pair(ZiranSum *sum) {
  double high = ziran_sum_result(sum, 0);
  ziran_sum_add(sum, -high);
  return (ZiranPair){high, ziran_sum_result(sum, 0)};
}

static inline ZiranPair ziran_exact_sum(const double *x, size_t n) {
  ZiranSum sum;
  ziran_sum_init(&sum);
  double plain = 0;
  int finite = 1;
  for (size_t i = 0; i < n; i++) {
    plain += x[i];
    finite = ziran_sum_add(&sum, x[i]) && finite;
  }
  return finite ? ziran_sum_pair(&sum) : (ZiranPair){plain, 0};
}

static inline ZiranPair ziran_exact_mean(const double *x, size_t n) {
  return ziran_pair_divide(ziran_exact_sum(x, n), (double)n);
}

/* The sum of (x - mx) * (y - my), rounded once. */
static inline ZiranPair ziran_exact_product(const double *x, const double *y, size_t n,
                                            ZiranPair mx, ZiranPair my) {
  ZiranSum sum;
  ziran_sum_init(&sum);
  double plain = 0;
  int finite = 1;
  for (size_t i = 0; i < n; i++) {
    ZiranPair a = ziran_pair_sum(x[i], -mx.high), b = ziran_pair_sum(y[i], -my.high);
    ZiranPair product = ziran_pair_product(a.high, b.high);
    double rest = a.high * (b.low - my.low) + b.high * (a.low - mx.low);
    plain += product.high;
    finite = ziran_sum_add(&sum, product.high) && ziran_sum_add(&sum, product.low) &&
             ziran_sum_add(&sum, rest) && finite;
  }
  return finite ? ziran_sum_pair(&sum) : (ZiranPair){plain, 0};
}

static inline double ziran_pair_sqrt(ZiranPair a) {
  double root = sqrt(a.high);
  if (!(root > 0) || !isfinite(root)) {
    return root;
  }
  ZiranPair back = ziran_pair_product(root, root);
  return root + ((a.high - back.high) - back.low + a.low) / (2 * root);
}
#endif
