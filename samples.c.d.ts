export declare function zx_statistics_average100(values: number[]): number;

export declare function zx_statistics_append_sample(
  values: number[],
  value: number,
  limit: number
): void;

export declare function zx_statistics_circular_cut(
  values: number[],
  period: number
): number;
