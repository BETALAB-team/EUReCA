# District postprocessing and deferred export

Same 1,000-building seed 1729 district, 1,800 zones and 8,760 Venice hours
for all six runs. Shading was disabled to isolate the output path. Each run
used a fresh Python process and Numba cache. All buildings used the accelerated
solver. Timings are seconds from script startup through City.simulate,
including compilation, sizing, district CSVs and GeoJSON. No individual
building CSVs were written in that interval.

| Model | Output handling | District time | End to end |
|---|---|---:|---:|
| 1C | Previous implementation | 93.77 | 141.56 |
| 1C | Retain building traces for later export | 9.53 | 53.78 |
| 1C | Summaries only | 7.99 | 48.53 |
| 2C | Previous implementation | 107.36 | 153.06 |
| 2C | Retain building traces for later export | 10.53 | 56.86 |
| 2C | Summaries only | 8.79 | 52.71 |

The baseline is the local branch at 4caae81, including the floor area and
thermal mass corrections. District time is elapsed time outside loads and
building calls within City.simulate. The archive writer overlaps the solver,
so the end-to-end column captures its full impact. These are single runs on
a shared Windows machine. Some testing ran concurrently. Treat differences
of a few seconds with caution.

Retained records occupied 1.395 GB for 1C and 1.388 GB for 2C. After each run,
exporting the first five buildings took 1.64 s and 1.50 s respectively.
This cost is separate from the table. The original implementation discarded
these traces. Summaries-only mode also discards them.

The CSV summary tables and GeoJSON building properties were compared to
the baseline for both models and both output modes. Maximum absolute
numeric differences were under 3e-10. Summation order can change the last
digits. All district electricity vectors were finite. Existing battery
state-of-charge normalization warnings occurred in these runs.

[Full measurements](district-export-timings.csv) · [Benchmark](benchmark_district.py)

Run each configuration in a fresh process. Use a separate output directory
for each variant. To reproduce the baseline, copy the benchmark script into
the benchmarks directory at 4caae81 and omit the summaries-only flag.

~~~sh
python benchmarks/benchmark_district.py 1C off --out deferred --save-outputs
python benchmarks/benchmark_district.py 1C off --out summary --summary-only --save-outputs
python benchmarks/benchmark_district.py 2C off --out deferred --save-outputs
python benchmarks/benchmark_district.py 2C off --out summary --summary-only --save-outputs
~~~
