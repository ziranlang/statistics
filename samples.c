#include <math.h>
#include <stdio.h>
#include <ziran_value.h>

/* The exported functions mirror the historical native bindings one to one:
   same validation messages, same mutation of the caller's array, same
   rounding. */

static void require_array(zx_value values, const char *message) {
  if (!zxv_is_array(values)) {
    zxv_throw(zxv_string(message));
  }
}

/* Names a value the way the native runtime names argument types. */
static zx_value argument_type(zx_value value) {
  if (zxv_equal(value, zxv_undefined()) || zxv_equal(value, zxv_null())) {
    return zxv_string("nil");
  }
  zx_value type = zxv_typeof(value);
  if (zxv_equal(type, zxv_string("object"))) {
    return zxv_string("table");
  }
  return type;
}

static double element_number(zx_value values, double index, const char *function) {
  zx_value item = zxv_get(values, zxv_number(index));
  if (!zxv_is_number(item)) {
    char position[48];
    snprintf(position, sizeof position, "bad argument #%.0f to '", index + 1);
    zx_value message = zxv_string(position);
    message = zxv_concat(message, zxv_string(function));
    message = zxv_concat(message, zxv_string("' (number expected, got "));
    message = zxv_concat(message, argument_type(item));
    message = zxv_concat(message, zxv_char(')'));
    zxv_throw(message);
  }
  return zxv_as_number(item);
}

double zx_statistics_average100(zx_value values) {
  require_array(values, "statistics.average100 requires an array");
  double length = zxv_length(values);
  if (length == 0) {
    return -1;
  }
  double sum = 0;
  for (double i = 0; i < length; i++) {
    sum += element_number(values, i, "statistics.average100");
  }
  return floor((sum * 100 + floor(length / 2)) / length);
}

void zx_statistics_append_sample(zx_value values, double value, double limit) {
  require_array(values, "statistics.appendSample requires an array");
  if (limit < 1) {
    return;
  }
  double length = zxv_length(values);
  if (length < limit) {
    zxv_set(values, zxv_number(length), zxv_number(value));
    return;
  }
  for (double i = 1; i < length; i++) {
    zxv_set(values, zxv_number(i - 1), zxv_get(values, zxv_number(i)));
  }
  zxv_set(values, zxv_number(length - 1), zxv_number(value));
}

double zx_statistics_circular_cut(zx_value values, double period) {
  require_array(values, "statistics.circularCut requires an array");
  double length = zxv_length(values);
  if (length < 2 || period <= 0) {
    return -1;
  }
  zx_value sorted = zxv_array();
  for (double i = 0; i < length; i++) {
    double value = element_number(values, i, "statistics.circularCut");
    double at = zxv_length(sorted);
    while (at > 0 && zxv_as_number(zxv_get(sorted, zxv_number(at - 1))) > value) {
      zxv_set(sorted, zxv_number(at), zxv_get(sorted, zxv_number(at - 1)));
      at--;
    }
    zxv_set(sorted, zxv_number(at), zxv_number(value));
  }
  double longest = zxv_as_number(zxv_get(sorted, zxv_number(0))) + period -
                   zxv_as_number(zxv_get(sorted, zxv_number(length - 1)));
  double cut = -1;
  for (double i = 1; i < length; i++) {
    double gap = zxv_as_number(zxv_get(sorted, zxv_number(i))) -
                 zxv_as_number(zxv_get(sorted, zxv_number(i - 1)));
    if (gap > longest) {
      longest = gap;
      cut = zxv_as_number(zxv_get(sorted, zxv_number(i)));
    }
  }
  return cut;
}
