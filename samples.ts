import {
  zx_statistics_average100,
  zx_statistics_append_sample,
  zx_statistics_circular_cut
} from "./samples.c";

// Integer hundredths match persisted goal benchmarks without decimal drift.
export const average100 = zx_statistics_average100 as (values: number[]) => number;

export const appendSample = zx_statistics_append_sample as (
  values: number[],
  value: number,
  limit: number
) => void;

// Cut a periodic series at its longest empty arc. A wrap-around tie needs no cut.
export const circularCut = zx_statistics_circular_cut as (
  values: number[],
  period: number
) => number;
