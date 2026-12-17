# EUReCA annual benchmark for 1,000 buildings

Each model ran in a separate process with an empty Numba cache. Both used the same [synthetic district](synthetic-1000.geojson) with 1,800 zones and Venice weather. Each building ran for 1,200 warm-up hours and 8,760 reported hours. All 1,000 buildings used the compiled solver on both passes.

## Time breakdown

| Elapsed seconds | 1C | 2C |
|---|---:|---:|
| Imports, configuration and dataset generation | 5.361 | 13.855 |
| City, geometry, weather and templates | 31.900 | 34.610 |
| Load preparation and equipment sizing | 31.369 | 65.692 |
| Numba import and benchmark setup | 1.077 | 1.878 |
| First pass including checks and compilation | 15.684 | 46.346 |
| **Total from script start through first pass** | 85.390 | 162.381 |

| Simulation detail in seconds | 1C | 2C |
|---|---:|---:|
| First pass inside Building.simulate, including JIT | 14.970 | 41.016 |
| Time in Numba compilation events within that pass | 4.550 | 5.059 |
| First pass excluding measured compilation | 10.420 | 35.957 |
| Warm pass inside Building.simulate | 9.391 | 34.020 |
| Warm pass including checks and cleanup | 10.081 | 39.253 |

The compiler time is already included in the first pass. The warm pass restored the initial tank charge and AHU schedules, then simulated each building again. No warm calls compiled. The outer loop also checks hourly electricity values, totals them, records timings and releases each DataFrame.

## Warm latency per building

| Metric | 1C | 2C |
|---|---:|---:|
| mean (ms) | 9.391 | 34.020 |
| median (ms) | 9.472 | 33.718 |
| p90 (ms) | 11.086 | 37.886 |
| p95 (ms) | 11.659 | 41.691 |
| max (ms) | 20.229 | 62.891 |
| Calls at or below 10 ms | 642 / 1,000 | 0 / 1,000 |

| Archetype, 200 buildings each | Median 1C (ms) | Median 2C (ms) |
|---|---:|---:|
| Dicea | 7.118 | 30.229 |
| Piovego | 9.035 | 31.378 |
| RB3 | 10.111 | 34.937 |
| RB4 | 10.031 | 34.741 |
| TorreArchimede | 10.176 | 35.016 |

## Independent 2C repeat

A second process used an empty cache and a byte-identical GeoJSON. Its first pass spent 41.821 s inside the simulation calls, including 4.688 s compiling. The warm pass took 35.082 s in the calls, 3.1% above the original 34.020 s. The median was 34.577 ms and p95 was 42.921 ms. No building met the 10 ms limit. Annual electricity totals matched the original run for all 1,000 buildings. The full first run including setup and checks took 153.014 s.

[Repeat timings](repeat/2C-buildings.csv) · [Repeat summary](repeat/2C-summary.json)

## Scope and reproducibility

The generator varies footprint dimensions, rotation, height and floor count using seed 1729. It uses five example building types on a 75 m grid. Mutual shading was disabled. Results include full in-memory DataFrames with 71 or 82 columns. The benchmark excludes district aggregation, hourly file exports and interpreter startup. It runs serially on an Intel Xeon E5-2640 v3 with one numerical library thread.

Annual electricity totals matched exactly between passes for every building within each model. Each pass emitted 73 invalid-division warnings while normalizing battery state of charge. The electricity checks passed, but they do not validate every output column.

Run from the checkout with the speed extra installed. Each command overwrites its corresponding measurements.

```sh
python benchmarks/stock.py 1C
python benchmarks/stock.py 2C
```

Python 3.12.16, NumPy 2.2.2, pandas 2.2.3 and Numba 0.61.2.

[1C timings](1C-buildings.csv) · [2C timings](2C-buildings.csv) · [1C summary](1C-summary.json) · [2C summary](2C-summary.json) · [Benchmark script](../stock.py)
