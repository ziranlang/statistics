import { native } from "ziran/host";

// Integer hundredths match persisted goal benchmarks without decimal drift.
export const average100: (values: number[]) => number = native("statistics.average100");

export const appendSample: (values: number[], value: number, limit: number) => void =
  native("statistics.appendSample");

// Cut a periodic series at its longest empty arc. A wrap-around tie needs no cut.
export const circularCut: (values: number[], period: number) => number = native(
  "statistics.circularCut"
);
