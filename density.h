#ifndef ZIRAN_STATISTICS_DENSITY_H
#define ZIRAN_STATISTICS_DENSITY_H
#include <math.h>
#define ZIRAN_DENSITY_PI 3.14159265358979323846

enum ZiranKernel {
  ZIRAN_KERNEL_GAUSSIAN,
  ZIRAN_KERNEL_LOGISTIC,
  ZIRAN_KERNEL_SIGMOID,
  ZIRAN_KERNEL_RECTANGULAR,
  ZIRAN_KERNEL_TRIANGULAR,
  ZIRAN_KERNEL_PARABOLIC,
  ZIRAN_KERNEL_QUARTIC,
  ZIRAN_KERNEL_TRIWEIGHT,
  ZIRAN_KERNEL_COSINE
};

// Each density and its antiderivative share the same support. Values outside
// a bounded kernel contribute exactly zero or one to the cumulative estimate.
static inline double ziran_kernel_value(int kind, double x, int cdf) {
  double t = x * x;
  if (kind == ZIRAN_KERNEL_GAUSSIAN) {
    return cdf ? .5 * erfc(-x / sqrt(2)) : exp(-.5 * t) / sqrt(2 * ZIRAN_DENSITY_PI);
  }
  if (kind == ZIRAN_KERNEL_LOGISTIC) {
    double e = exp(-fabs(x));
    return cdf ? (x < 0 ? e : 1) / (1 + e) : e / ((1 + e) * (1 + e));
  }
  if (kind == ZIRAN_KERNEL_SIGMOID) {
    return cdf ? 2 * atan(exp(x)) / ZIRAN_DENSITY_PI : 1 / (ZIRAN_DENSITY_PI * cosh(x));
  }
  if (fabs(x) > 1) {
    return cdf && x > 0;
  }
  switch (kind) {
  case ZIRAN_KERNEL_RECTANGULAR:
    return cdf ? .5 * (1 + x) : .5;
  case ZIRAN_KERNEL_TRIANGULAR:
    return cdf ? .5 + x * (1 - .5 * fabs(x)) : 1 - fabs(x);
  case ZIRAN_KERNEL_PARABOLIC:
    return cdf ? .5 + x * (.75 - .25 * t) : .75 * (1 - t);
  case ZIRAN_KERNEL_QUARTIC:
    return cdf ? .5 + x * (15. / 16 + t * (-5. / 8 + t * 3. / 16))
               : 15. / 16 * (1 - t) * (1 - t);
  case ZIRAN_KERNEL_TRIWEIGHT:
    return cdf ? .5 + 35. / 32 * x * (1 + t * (-1 + t * (.6 - t / 7)))
               : 35. / 32 * (1 - t) * (1 - t) * (1 - t);
  default:
    return cdf ? .5 * (1 + sin((ZIRAN_DENSITY_PI / 2) * x))
               : (ZIRAN_DENSITY_PI / 4) * cos((ZIRAN_DENSITY_PI / 2) * x);
  }
}

/* Inverse CDF for 0 < p < 1. */
static inline double ziran_kernel_quantile(int kind, double p) {
  if (kind == ZIRAN_KERNEL_LOGISTIC) {
    return log(p / (1 - p));
  }
  if (kind == ZIRAN_KERNEL_SIGMOID) {
    return log(tan((ZIRAN_DENSITY_PI / 2) * p));
  }
  if (p == .5) {
    return 0;
  }
  // Invert the lower tail to avoid cancellation as p approaches one. Forty
  // standard deviations covers even the smallest positive binary64 probability.
  double target = p > .5 ? 1 - p : p, lo = kind == ZIRAN_KERNEL_GAUSSIAN ? -40 : -1,
         hi = 0;
  for (int i = 0; i < 80; i++) {
    double mid = (lo + hi) * .5;
    if (mid == lo || mid == hi) {
      break;
    }
    if (ziran_kernel_value(kind, mid, 1) < target) {
      lo = mid;
    } else {
      hi = mid;
    }
  }
  return (p > .5 ? -.5 : .5) * (lo + hi);
}

/* Both standard deviations must be positive. */
static inline double ziran_normal_overlap(double m, double s, double u, double v) {
  if (s == v) {
    return erfc(fabs(m - u) / (2 * sqrt(2) * s));
  }
  double dv = v * v - s * s, a = m * v * v - u * s * s,
         b = s * v * sqrt((m - u) * (m - u) + dv * log((v * v) / (s * s)));
  double overlap = 1;
  for (int sign = -1; sign <= 1; sign += 2) {
    double x = (a + sign * b) / dv;
    overlap -= fabs(ziran_kernel_value(ZIRAN_KERNEL_GAUSSIAN, (x - m) / s, 1) -
                    ziran_kernel_value(ZIRAN_KERNEL_GAUSSIAN, (x - u) / v, 1));
  }
  return overlap;
}

#endif
