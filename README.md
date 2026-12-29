# Statistics

`samples.ts` exposes the three sample helpers through direct imports from
`samples.c`. The C implementation compiles into ZX, so every runner executes
the same code with no host provider. TypeScript contains the typed bindings;
`samples.c.d.ts` provides editor declarations for the C imports.

`average100` returns the mean of an array scaled to integer hundredths (empty
arrays return -1); `appendSample` keeps a running sample array under a limit by
appending, or shifting the oldest entry out once full; `circularCut` sorts a
periodic series and returns the timestamp starting its longest empty arc, with
-1 for wrap-around ties or too few samples.

`density.h` uses the shared C99 inverse erfc in `ziran/math` for Gaussian
quantiles. Reflecting the smaller tail before scaling it by two retains the
input precision near zero and one. `NormalDist` and Gaussian kernel sampling
use this same path.

Bounded kernel sampling uses direct inverses for rectangular, triangular,
parabolic and cosine densities. Quartic and triweight sampling uses three
Halley steps on the integrated polynomial. Measuring probability from the
nearer edge or the median preserves small tail probabilities and small
quantiles. The SDK checks both limits in `tests/benchmarks/core/direct.c`.
