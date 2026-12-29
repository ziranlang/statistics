#ifndef ZIRAN_STATISTICS_DENSITY_H
#define ZIRAN_STATISTICS_DENSITY_H
#include "../math/special.h"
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

/* Integrate from -1 to -1+t. Factoring out the leading power avoids
 * subtracting nearly equal values at the edge of the kernel. */
static inline double ziran_kernel_tail(int kind, double t) {
  double t2 = t * t;
  switch (kind) {
  case ZIRAN_KERNEL_RECTANGULAR:
    return .5 * t;
  case ZIRAN_KERNEL_TRIANGULAR:
    return .5 * t2;
  case ZIRAN_KERNEL_PARABOLIC:
    return .25 * t2 * (3 - t);
  case ZIRAN_KERNEL_QUARTIC:
    return t2 * t * (20 + t * (-15 + 3 * t)) / 16;
  case ZIRAN_KERNEL_TRIWEIGHT:
    return t2 * t2 * (70 + t * (-84 + t * (35 - 5 * t))) / 32;
  default: {
    double s = sin((ZIRAN_DENSITY_PI / 4) * t);
    return s * s;
  }
  }
}

/* Probability between zero and x for the two higher-degree kernels. */
static inline double ziran_kernel_center(int kind, double x) {
  double t = x * x;
  if (kind == ZIRAN_KERNEL_QUARTIC) {
    return x * (15. / 16 + t * (-5. / 8 + t * 3. / 16));
  }
  return 35. / 32 * x * (1 + t * (-1 + t * (.6 - t / 7)));
}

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
  double edge = 1 - fabs(x);
  if (cdf) {
    if (fabs(x) < .5) {
      if (kind == ZIRAN_KERNEL_QUARTIC || kind == ZIRAN_KERNEL_TRIWEIGHT) {
        return .5 + ziran_kernel_center(kind, x);
      }
      if (kind == ZIRAN_KERNEL_COSINE) {
        return .5 * (1 + sin((ZIRAN_DENSITY_PI / 2) * x));
      }
    }
    double tail = ziran_kernel_tail(kind, edge);
    return x > 0 ? 1 - tail : tail;
  }
  switch (kind) {
  case ZIRAN_KERNEL_RECTANGULAR:
    return .5;
  case ZIRAN_KERNEL_TRIANGULAR:
    return edge;
  case ZIRAN_KERNEL_PARABOLIC:
    return .75 * (1 - t);
  case ZIRAN_KERNEL_QUARTIC:
    return 15. / 16 * (1 - t) * (1 - t);
  case ZIRAN_KERNEL_TRIWEIGHT:
    return 35. / 32 * (1 - t) * (1 - t) * (1 - t);
  default:
    return (ZIRAN_DENSITY_PI / 4) * cos((ZIRAN_DENSITY_PI / 2) * x);
  }
}

/* Invert the smaller mass measured from either the median or the edge.
 * In both coordinates the derivative is the density at the current point. */
static inline double ziran_kernel_distance(int kind, double p) {
  int quartic = kind == ZIRAN_KERNEL_QUARTIC;
  double peak = quartic ? 15. / 16 : 35. / 32;
  int center = p >= .25;
  double target = center ? .5 - p : p;
  double t;
  if (center) {
    t = target / peak;
  } else {
    if (p < 0x1p-220) {
      return 1; /* Even the fourth root rounds away when subtracted from 1. */
    }
    /* Interpolate t/u between its leading-power limit and 1 at the median. */
    double u = quartic ? cbrt(2 * p) : sqrt(sqrt(2 * p));
    double scale = quartic ? cbrt(2. / 5) : sqrt(sqrt(8. / 35));
    t = u * (scale + (1 - scale) * u);
  }
  for (int i = 0; i < 3; ++i) {
    double w = center ? 1 - t * t : t * (2 - t);
    double density = peak * w * w * (quartic ? 1 : w);
    double mass = center ? ziran_kernel_center(kind, t) : ziran_kernel_tail(kind, t);
    double error = mass - target;
    /* Halley's correction with f''/(2 f') = degree * w'/(2 w). */
    double slope = (quartic ? 2 : 3) * (center ? -t : 1 - t);
    t -= error * w / (density * w - slope * error);
  }
  return center ? t : 1 - t;
}

/* Inverse CDF for 0 < p < 1. */
static inline double ziran_kernel_quantile(int kind, double p) {
  if (p == .5) {
    return 0;
  }
  double tail = p > .5 ? 1 - p : p, sign = p > .5 ? 1 : -1;
  switch (kind) {
  case ZIRAN_KERNEL_GAUSSIAN:
    return sign * (sqrt(2) * ziran_special_inverse_erfc(2 * tail));
  case ZIRAN_KERNEL_LOGISTIC:
    return log(p / (1 - p));
  case ZIRAN_KERNEL_SIGMOID:
    if (tail < 0x1p-30) {
      /* Avoid rounding the product pi*tail/2 to a subnormal before log. */
      return -sign * (log(tail) + log(ZIRAN_DENSITY_PI / 2));
    }
    return -sign * log(tan((ZIRAN_DENSITY_PI / 2) * tail));
  case ZIRAN_KERNEL_RECTANGULAR:
    return 2 * p - 1;
  case ZIRAN_KERNEL_TRIANGULAR:
    return (2 * p - 1) / (1 + sqrt(2 * tail));
  case ZIRAN_KERNEL_PARABOLIC:
    /* Solve 3x - x^3 = 4p - 2 by the triple-angle identity. */
    if (tail < .125) {
      double angle = (2. / 3) * asin(sqrt(tail));
      return sign * (cos(angle) - sqrt(3) * sin(angle));
    }
    return 2 * sin(asin(2 * p - 1) / 3);
  case ZIRAN_KERNEL_QUARTIC:
  case ZIRAN_KERNEL_TRIWEIGHT:
    return sign * ziran_kernel_distance(kind, tail);
  default:
    return tail < .125 ? sign * (1 - (4 / ZIRAN_DENSITY_PI) * asin(sqrt(tail)))
                       : (2 / ZIRAN_DENSITY_PI) * asin(2 * p - 1);
  }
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
