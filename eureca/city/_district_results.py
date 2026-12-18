"""Streaming district calculations and export of retained building results."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import shutil
import tempfile
from zipfile import ZipFile

import numpy as np
import pandas as pd

from eureca.building._result_export import write_building_csv

LOADS = ("TZ sensible load [kW]", "TZ latent load [kW]", "TZ AHU pre heater load [kW]",
         "TZ AHU post heater load [kW]", "TZ DHW demand [kW]")
FUELS = ("Gas", "Oil", "Wood", "Coal", "Solar", "Grid Electricity")
ENERGY = ("Given to Grid", "Primary Energy", "Primary Non-Renewable Energy") + tuple(
    f"{fuel} Primary {kind} Energy" for kind in ("Non-Renewable", "Renewable") for fuel in FUELS
)
ENERGY_OUTPUT = ("Net PV production to grid", "Total Primary Energy",
                 "Non-Renewable Primary Energy") + ENERGY[3:]
SCOPES = tuple((fuel, scope) for scope in (1, 2, 3) for fuel in (*FUELS[:-1], "Grid"))
CONSUMPTION = ("Gas consumption [Sm3]", "Electric Load [MW]", "Oil consumption [L]",
               "Wood consumption [kg]")
MONTHLY = ("gas consumption [Sm3]", "electric consumption [MWh]", "oil consumption [L]",
           "wood consumption [kg]", "Heating Demand [MWh]", "Cooling Demand [MWh]")
COLUMNS = (*CONSUMPTION, *LOADS, *(f"{name} [MW]" for name in ENERGY_OUTPUT[:3]),
           "CO2 Emission [ton CO2]", *(f"{name} [MW]" for name in ENERGY_OUTPUT[3:]),
           *(f"{fuel} CO2 Emission Scope {scope} [ton CO2]" for fuel, scope in SCOPES))


class DistrictResults:
    """Reduce each building once. Keep only the district vectors and monthly totals."""

    def __init__(self, config):
        self.steps = config.ts_per_hour
        self.index = pd.date_range(config.start_date, periods=config.number_of_time_steps,
                                   freq=f"{config.time_step}s")
        periods = self.index.to_period("M")
        self.starts = np.flatnonzero(~periods.duplicated())
        self.months = [self.index[i].month_name() for i in self.starts] + ["Total"]
        self.hourly = {k: np.zeros(len(self.index)) for k in COLUMNS}
        self.summaries = {}

    def add(self, key, building, frame):
        if isinstance(frame, dict):
            # Building.simulate(return_arrays=True) stores time by zone.
            if any(len(values) != len(self.index) for values in frame.values()):
                raise ValueError(f"Unexpected result length for building {key}")
            groups = {label: values.T for label, values in frame.items()}
            matrix = None
        else:
            if len(frame) != len(self.index):
                raise ValueError(f"Unexpected result length for building {key}")
            groups = {}
            matrix = frame.to_numpy().T
            for label, values in zip(frame.columns.get_level_values(0), matrix):
                groups.setdefault(label, []).append(values)
        dst = self.hourly
        for label, source in (("Gas consumption [Sm3]", "Heating system gas consumption [Sm3]"),
                              ("Oil consumption [L]", "Heating system oil consumption [L]"),
                              ("Wood consumption [kg]", "Heating system wood consumption [kg]")):
            dst[label] += groups[source][0]
        electric = sum(groups[f"{source} electric consumption [kWh]"][0]
                       for source in ("Heating system", "Cooling system", "Appliances", "AHU"))
        dst[CONSUMPTION[1]] += electric / 1000 * self.steps
        for source, target in zip(ENERGY, ENERGY_OUTPUT):
            dst[target+" [MW]"] += self.steps * groups[source+" [kWh]"][0] / 1000
        dst["CO2 Emission [ton CO2]"] += groups["CO2 Emission [kg CO2]"][0] / 1000 / self.steps
        for fuel, scope in SCOPES:
            # Grid has a double space in Building's public column labels. Other
            # fuels already carry the conversion used by the legacy district sum.
            prefix = "Grid " if fuel == "Grid" else fuel
            values = groups[f"{prefix} CO2 Emission Scope {scope} [kg CO2]"][0]
            dst[f"{fuel} CO2 Emission Scope {scope} [ton CO2]"] += values / 1000 if fuel == "Grid" else values

        heating = np.zeros(len(self.index))
        cooling = np.zeros(len(self.index))
        for metric in LOADS:
            # Split signs before summing, including simultaneous heating and cooling.
            for values in groups[metric]:
                dst[metric] += np.where(np.isnan(values), 0., values)
                heating += np.fmax(values, 0.)
                cooling += np.fmin(values, 0.)

        def monthly(v):
            return np.add.reduceat(np.where(np.isnan(v), 0., v), self.starts)

        totals = np.zeros((len(self.months), len(MONTHLY)))
        for j, fuel in enumerate(("gas", "electric", "oil", "wood")):
            for label, arrays in groups.items():
                if fuel + " consumption" in label:
                    for values in arrays:
                        totals[:-1, j] += monthly(values)
        totals[:-1, 4] = monthly(heating / self.steps)
        totals[:-1, 5] = monthly(cooling / self.steps)
        totals[-1] = totals[:-1].sum(axis=0)
        totals[:, [1, 4, 5]] /= 1000
        zones = {f"TZ {z.name}": {k: float(v) for k, v in z.get_zone_info().items()}
                 for z in building._thermal_zones_list}
        zone_totals = {}
        for zone in zones.values():
            for field, value in zone.items():
                if pd.notna(value):
                    zone_totals[field] = zone_totals.get(field, 0.) + float(value)
        zones["Total"] = zone_totals
        info = {"TZ info": zones, **zone_totals}
        for month, row in zip(self.months, totals):
            info.update({f"{month} {name}": float(v) for name, v in zip(MONTHLY, row)})
        self.summaries[key] = info
        return matrix

    def finish(self, geojson):
        hourly = pd.DataFrame(self.hourly, index=self.index, copy=False)
        buildings = pd.DataFrame.from_dict(self.summaries, orient="index")
        return hourly, pd.concat([geojson.set_index("new_id"), buildings], axis=1)


def export_summaries(city, config, folder, *, csv=True, geojson=True):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    buildings = city.buildings_summary
    if geojson:
        buildings.to_file(folder/"Buildings_summary.geojson", driver="GeoJSON")
    if csv:
        first = folder/"District_hourly_summary.csv"
        city.district_hourly_results.to_csv(first, sep=";")
        shutil.copyfile(first, folder/"District_hourly_summary2.csv")
        buildings.drop(columns="geometry").to_csv(folder/"Buildings_summary.csv", sep=";")
        city.make_district_summary(city.district_hourly_results, config, folder/"District_summary.csv")


class BuildingArchive:
    """LZ4-compressed Arrow records in an indexed ZIP, temporary unless a path is given."""

    def __init__(self, directory=None):
        self._temp = tempfile.TemporaryDirectory(prefix="eureca-") if directory is None else None
        self.path = Path(self._temp.name if self._temp else directory).resolve()
        if not self._temp:
            self.path.mkdir(parents=True, exist_ok=False)
        self.names = {}
        self._file = ZipFile(self.path/"results.zip", "x")
        self._writer = ThreadPoolExecutor(max_workers=1)
        self._pending = None

    def add(self, key, name, frame, matrix):
        key = str(key)
        if key in self.names:
            raise ValueError(f"Duplicate building ID {key}")
        # Bound memory to one pending frame while the next building runs.
        if self._pending is not None:
            self._pending.result()
        # Reuse the column vectors already materialized for the district.
        # Avoid creating a pandas Series and doing a MultiIndex lookup per column.
        self._pending = self._writer.submit(self._write, len(self.names), matrix,
                                            frame.columns.tolist(), tuple(frame.dtypes))
        self.names[key] = name

    def _write(self, index, matrix, columns, dtypes):
        import pyarrow as pa
        # A separate Arrow record per building preserves column types. A single
        # indexed file avoids opening thousands of files or retaining all frames.
        arrays = [pa.array(values.astype(dtype, copy=False)) for values, dtype in zip(matrix, dtypes)]
        batch = pa.record_batch(arrays, names=[str(i) for i in range(len(columns))])
        batch = batch.replace_schema_metadata({b"columns": json.dumps(columns).encode()})
        sink = pa.BufferOutputStream()
        options = pa.ipc.IpcWriteOptions(compression="lz4", use_threads=False)
        with pa.ipc.new_file(sink, batch.schema, options=options) as writer:
            writer.write_batch(batch)
        self._file.writestr(f"{index}.arrow", sink.getvalue())

    def finish(self):
        self._writer.shutdown()
        if self._pending is not None:
            self._pending.result()
            self._pending = None
        self._file.writestr("buildings.json", json.dumps(self.names))
        self._file.close()

    def close(self):
        self._writer.shutdown()
        self._file.close()
        if self._temp is not None:
            self._temp.cleanup()


def _read_frame(data):
    import pyarrow as pa
    with pa.ipc.open_file(pa.BufferReader(data)) as reader:
        batch = reader.get_batch(0)
        labels = json.loads(batch.schema.metadata[b"columns"])
        frame = pd.DataFrame({i: col.to_numpy() for i, col in enumerate(batch.columns)}, copy=False)
        frame.columns = pd.MultiIndex.from_tuples([tuple(label) for label in labels])
        return frame


def export_building_csv(archive, output_folder, building_ids=None):
    """Export a completed archive without loading the City or running any solver."""
    archive, folder = Path(archive), Path(output_folder)
    with ZipFile(archive/"results.zip") as source:
        names = json.loads(source.read("buildings.json"))
        if isinstance(building_ids, (str, int)):
            building_ids = [building_ids]
        selected = set(names) if building_ids is None else set(map(str, building_ids))
        missing = selected.difference(names)
        if missing:
            raise KeyError(f"Unknown building IDs: {sorted(missing)}")
        folder.mkdir(parents=True, exist_ok=True)
        files = []
        counts = Counter(name.casefold() for name in names.values())
        for i, (key, name) in enumerate(names.items()):
            if key in selected:
                suffix = f" ({key})" if counts[name.casefold()] > 1 else ""
                path = folder/f"Results {name}{suffix}.csv"
                if path.parent != folder:
                    raise ValueError(f"Invalid building name {name!r}")
                write_building_csv(_read_frame(source.read(f"{i}.arrow")), path)
                files.append(path)
        return files
