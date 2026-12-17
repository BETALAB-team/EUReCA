# Preprocessing 1,000 buildings

The same [synthetic district](../synthetic-1000.geojson) was used before and after the changes. It contains 1,800 thermal zones. The serial benchmark uses Venice weather and disables mutual shading. Preprocessing includes city construction, weather, templates, geometry, load calculation and equipment sizing. It excludes Python startup, dataset generation, JIT compilation and simulation.

| Stage in seconds | 1C before | 1C after | 2C before | 2C after | 2C repeat |
|---|---:|---:|---:|---:|---:|
| City construction | 31.90 | 9.85 | 34.61 | 10.23 | 10.42 |
| Loads and sizing | 31.37 | 12.60 | 65.69 | 10.59 | 10.85 |
| **Preprocessing** | **63.27** | **22.45** | **100.30** | **20.81** | **21.27** |
| Warm simulation calls | 9.39 | 9.79 | 34.02 | 11.34 | 11.19 |
| Script start through first pass, including compilation and checks | 85.39 | 50.53 | 162.38 | 45.36 | 45.25 |

Times are single runs on a shared machine. The repeat used a separate process and an empty compiler cache. JIT compilation took 4.29 s for 1C and 4.82 s for 2C after optimization. The warm simulation still exceeds the 10 ms mean target for 2C.

The district now filters neighbors by horizontal distance before checking intersections, reuses weather and window calculations per load pass, and sizes cooling with one matrix inversion per zone. The 2C solver reuses a temporary workspace across zones. The deterministic hot-water schedule and monthly calendar are shared by timestep.

Annual electricity totals matched the original results exactly for every building on both passes of each model. A separate 25-building comparison matched the original numeric zone arrays, design powers and hourly results byte for byte. Battery state-of-charge warnings remain. These checks do not independently validate the physics.

## Reproduce from the checkout

Keep the original results separate by specifying a new output directory.

```sh
python benchmarks/stock.py 1C --out benchmarks/stock-results/new
python benchmarks/stock.py 2C --out benchmarks/stock-results/new
```

[Original benchmark](../README.md) · [1C summary](1C-summary.json) · [2C summary](2C-summary.json) · [2C repeat](2C-repeat.json) · [1C timings](1C-buildings.csv) · [2C timings](2C-buildings.csv)
