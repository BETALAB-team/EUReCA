# Selecting district shading by building count

The first consistent warm crossover was **75 buildings**. With Numba enabled,
dynamic mode uses legacy below 75 and lobe at 75 and above. This is a rule of
thumb for one hourly year on this machine. A different layout, processor,
weather grid or number of repeated queries can move the crossover. There is
no runtime profiling or double calculation. Set `lobe_min_buildings` to a
local threshold, or select `lobe` explicitly when fractional shading matters
at any size.

## Timing results

Seconds in City.geometric_preprocessing, including overlap checks and
8,760-step shading. A lobe run includes fitting and weather evaluation.
These times exclude workbook loading, thermal loads and building simulation.
The CSV column `city_s` measures full City construction, including geometry.
The `query_s` column is the portion of lobe geometry time spent evaluating
weather. Legacy combines these operations.

| Buildings | Legacy (s) | Accelerated lobe (s) | Original lobe (s) |
|---:|---:|---:|---:|
| 1 | 0.003 | 0.015 | 0.014 |
| 5 | 0.052 | 0.076 | 3.497 |
| 10 | 0.111 | 0.153 | 9.178 |
| 25 | 0.295 | 0.399 | 25.719 |
| 40 | 0.485 | 0.673 | – |
| 50 | 0.794 | 0.883 | 68.280 |
| 75 | 1.708 | 1.286 | – |
| 100 | 2.554 | 1.939 | 265.917 |
| 250 | 7.936 | 6.424 | – |
| 500 | 17.657 | 13.640 | – |
| 1,000 | 35.829 | 26.846 | – |

The 5, 40, 50, 75 and 100 rows use [three-run medians](shading-crossover.csv)
for both current methods. The first 5-building run includes disk-cache loading.
Other current rows use single warm runs from the [small](shading-fast.csv) and
[large](shading-scale.csv) sweeps. The [original](shading.csv) column is one
run per size before acceleration. At 50 buildings the early single runs were
close, but legacy won all three repeats. At 75 and 100 lobe won every repeat.

**First use costs extra.** The first 5-building lobe run in the small sweep
took 22.17 s including compilation, then 0.076 s in the same process.
In a fresh process with a populated disk cache the first 10-building run
took 0.854 s. The policy targets repeated warm runs. A one-off cold run can
favor legacy even on a large district.

These Windows measurements used Numba 0.61.2, Python 3.12, up to 8 fitting
threads and one OpenBLAS thread. The stock generator uses seed 1729, 75 m
spacing, 40 columns and rotated footprints. The second row of buildings starts
at 41, so count and density both influence these results. The legacy search
uses the example's 100 m tolerance and lobe uses its original 250 m radius.
The shading physics differ. Timings are for the available methods as shipped.

## Fractional output check

The acceleration uses convex polygon clipping, analytic derivatives for
bounded least squares, parallel fitting by receiver and a compiled evaluation
of the packed lobes. The SciPy and Shapely version remains available without
Numba. The optimizer can converge to different parameters.

For [25 buildings and 205 receivers](shading-accuracy.json), 40,335 surface-hours
had shadow in either implementation. Of these, 40,331 had fractional sunlit
values in the optimized run. Mean absolute change was 0.0094 percentage
points, the 99th percentile was 0.108 points and the maximum was 5.912 points.
91 surface-hours differed by more than one percentage point. Night and fully
clear hours in both implementations are excluded. This comparison checks
agreement with the previous lobe implementation. It does not establish
accuracy against measured shading or quantify annual energy error.

## Reproduction

Install the speed extra and run from the checkout. For a cold measurement,
start with an empty directory in `NUMBA_CACHE_DIR`. Keep that directory for
subsequent runs. Set `OPENBLAS_NUM_THREADS=1` before starting Python.

~~~sh
python benchmarks/shading.py --counts 5 1 5 10 25 50 100 --out small.csv
python benchmarks/shading.py --counts 10 40 50 75 100 250 500 1000 --out scale.csv
python benchmarks/shading.py --counts 5 40 50 75 100 --repeat 3 --out crossover.csv
python benchmarks/shading.py --reference --counts 1 5 10 25 50 100 --out reference.csv
python benchmarks/shading_accuracy.py --count 25 --out accuracy.json
~~~
