#ifndef ZIRAN_STATISTICS_MOMENTS_H
#define ZIRAN_STATISTICS_MOMENTS_H
#include <math.h>
#include <stddef.h>

/* Contiguous observations. Callers validate sample sizes and choose the
 * divisor for sample or population statistics. */
static inline double ziran_mean(const double *x, size_t n) {
  double sum = 0;
  for (size_t i = 0; i < n; i++) {
    sum += x[i];
  }
  return n ? sum / n : NAN;
}

static inline double ziran_centered_product(const double *x, const double *y, size_t n,
                                            double mx, double my) {
  double result = 0;
  for (size_t i = 0; i < n; i++) {
    result += (x[i] - mx) * (y[i] - my);
  }
  return result;
}

/* Fill a symmetric row-major matrix. Workspace holds one mean per row.
 * Compute each pair only once, including when normalizing to correlation. */
static inline void ziran_covariance_matrix(const double *x, size_t rows, size_t width,
                                           double divisor, int normalize, double *means,
                                           double *matrix) {
  for (size_t i = 0; i < rows; i++) {
    means[i] = ziran_mean(x + i * width, width);
    for (size_t j = 0; j <= i; j++) {
      double v = divisor > 0 ? ziran_centered_product(x + i * width, x + j * width,
                                                      width, means[i], means[j]) /
                                   divisor
                             : NAN;
      matrix[i * rows + j] = matrix[j * rows + i] = v;
    }
  }
  if (normalize) {
    for (size_t i = 0; i < rows; i++) {
      means[i] = sqrt(matrix[i * rows + i]);
    }
    for (size_t i = 0; i < rows; i++) {
      for (size_t j = 0; j <= i; j++) {
        double r = matrix[i * rows + j] / (means[i] * means[j]);
        matrix[i * rows + j] = matrix[j * rows + i] = r > 1 ? 1 : r < -1 ? -1 : r;
      }
    }
  }
}
#endif
