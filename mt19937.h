#ifndef ZIRAN_MT19937_H
#define ZIRAN_MT19937_H
#include <stdint.h>
#include <stddef.h>

#define ZIRAN_MT_WORDS 624

/* MT19937 init_by_array. The key has at least one 32-bit word. */
static void ziran_mt_seed(uint32_t *state, const uint32_t *key, size_t length) {
  state[0] = 19650218;
  for (int i = 1; i < ZIRAN_MT_WORDS; i++) {
    uint32_t last = state[i - 1];
    state[i] = 1812433253U * (last ^ (last >> 30)) + i;
  }
  unsigned i = 1, j = 0;
  for (int pass = 0; pass < 2; pass++) {
    size_t rounds = pass                      ? ZIRAN_MT_WORDS - 1
                    : length > ZIRAN_MT_WORDS ? length
                                              : ZIRAN_MT_WORDS;
    for (size_t step = 0; step < rounds; step++) {
      uint32_t prev = state[i - 1];
      uint32_t factor = pass ? 1566083941U : 1664525U;
      uint32_t delta = pass ? 0U - i : key[j] + j;
      state[i] = (state[i] ^ ((prev ^ (prev >> 30)) * factor)) + delta;
      if (++i == ZIRAN_MT_WORDS) {
        state[0] = state[ZIRAN_MT_WORDS - 1];
        i = 1;
      }
      j = (j + 1) % length;
    }
  }
  state[0] = 0x80000000U;
}

/* The recurrence uses newly written words once the 397-word offset wraps. */
static void ziran_mt_twist(uint32_t *state) {
  for (int i = 0; i < ZIRAN_MT_WORDS; i++) {
    uint32_t pair = (state[i] & 0x80000000U) |
                    (state[i + 1 == ZIRAN_MT_WORDS ? 0 : i + 1] & 0x7fffffffU);
    uint32_t offset =
        state[i < ZIRAN_MT_WORDS - 397 ? i + 397 : i - (ZIRAN_MT_WORDS - 397)];
    state[i] = offset ^ (pair >> 1) ^ ((pair & 1) ? 0x9908b0dfU : 0);
  }
}

static uint32_t ziran_mt_temper(uint32_t x) {
  x ^= x >> 11;
  x ^= (x << 7) & 0x9d2c5680U;
  x ^= (x << 15) & 0xefc60000U;
  return x ^ (x >> 18);
}

#endif
