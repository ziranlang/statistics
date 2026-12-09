#include "zx/runtime.h"

#include <math.h>
#include <string.h>

static ZxValue samples(const ZxValue *args, size_t count, const char *function) {
  if (!count || args[0].type != ZX_ARRAY) {
    zx_error("%s requires an array", function);
  }
  return args[0];
}

static ZxValue average100(ZxRuntime *r, ZxValue self, const ZxValue *args,
                          size_t count) {
  (void)r;
  (void)self;
  ZxHeap *values = samples(args, count, "statistics.average100").heap;
  size_t length = values->length;
  if (!length) {
    return zx_number(-1);
  }
  double sum = 0;
  for (size_t i = 0; i < length; i++) {
    sum += zx_check_number(values->items, length, i, "statistics.average100");
  }
  return zx_number(floor((sum * 100 + floor((double)length / 2)) / (double)length));
}

static ZxValue append_sample(ZxRuntime *r, ZxValue self, const ZxValue *args,
                             size_t count) {
  (void)self;
  ZxValue values = samples(args, count, "statistics.appendSample");
  double value = zx_check_number(args, count, 1, "statistics.appendSample");
  double limit = zx_check_number(args, count, 2, "statistics.appendSample");
  size_t length = values.heap->length;
  if (limit < 1) {
    return zx_void();
  }
  if ((double)length < limit) {
    zx_set(r, values, zx_number(length), zx_number(value));
  } else {
    if (length > 1) {
      memmove(values.heap->items, values.heap->items + 1,
              (length - 1) * sizeof(ZxValue));
    }
    zx_set(r, values, zx_number((double)length - 1), zx_number(value));
  }
  return zx_void();
}

static ZxValue circular_cut(ZxRuntime *r, ZxValue self, const ZxValue *args,
                            size_t count) {
  (void)self;
  ZxHeap *values = samples(args, count, "statistics.circularCut").heap;
  double period = zx_check_number(args, count, 1, "statistics.circularCut");
  size_t length = values->length;
  if (length < 2 || period <= 0) {
    return zx_number(-1);
  }
  ZxValue *sorted = zx_array(r, values->items, length).heap->items;
  for (size_t i = 0; i < length; i++) {
    double value = zx_check_number(values->items, length, i, "statistics.circularCut");
    size_t at = i;
    while (at > 0 && sorted[at - 1].number > value) {
      sorted[at] = sorted[at - 1];
      at--;
    }
    sorted[at] = zx_number(value);
  }
  double longest = sorted[0].number + period - sorted[length - 1].number;
  double cut = -1;
  for (size_t i = 1; i < length; i++) {
    double gap = sorted[i].number - sorted[i - 1].number;
    if (gap > longest) {
      longest = gap;
      cut = sorted[i].number;
    }
  }
  return zx_number(cut);
}

void zx_statistics_register(ZxRuntime *r, void *platform) {
  (void)platform;
  zx_register_native(r, "statistics.average100", average100);
  zx_register_native(r, "statistics.appendSample", append_sample);
  zx_register_native(r, "statistics.circularCut", circular_cut);
}
