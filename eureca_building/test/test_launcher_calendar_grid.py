"""Verify the district launchers' positional weather coverage check."""

import json
import subprocess
import sys
from datetime import datetime, timedelta, timezone
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest

from eureca.building.weather import _validate_simulation_grid


ROOT = Path(__file__).resolve().parents[2]
INPUTS = ROOT / "examples" / "district" / "inputs"


def _config(start, end, steps):
    duration = timedelta(seconds=3600 // steps)
    year_start = datetime(start.year, 1, 1)
    count = (end - start) // duration + 1
    offset = (start - year_start) // duration
    return SimpleNamespace(
        start_date=start,
        start_time_step=offset,
        final_time_step=offset + count,
        time_step=duration.seconds,
        number_of_time_steps_year=365 * 24 * steps - (steps - 1),
    )


def _weather_index(year, steps, *, skip_leap_day=False):
    zone = timezone(timedelta(hours=1))
    start = datetime(year, 1, 1, tzinfo=zone)
    last = datetime(year, 12, 31, 23, tzinfo=zone)
    step = timedelta(seconds=3600 // steps)
    return pd.DatetimeIndex([
        start + step * slot
        for slot in range((last - start) // step + 1)
        if not (
            skip_leap_day
            and (start + step * slot).date() == datetime(year, 2, 29).date()
        )
    ])


@pytest.mark.parametrize(
    "start, end, steps, skip_leap_day",
    [
        (datetime(2023, 2, 28, 22), datetime(2023, 3, 1, 2), 1, False),
        (datetime(2023, 1, 1), datetime(2023, 1, 1, 23, 30), 2, False),
        (datetime(2025, 2, 28, 22), datetime(2025, 3, 1, 2), 4, False),
        (datetime(2025, 12, 31, 22), datetime(2025, 12, 31, 23), 4, False),
        (datetime(2024, 2, 27, 21), datetime(2024, 2, 28, 23), 1, True),
    ],
)
def test_accepts_aligned_partial_windows(start, end, steps, skip_leap_day):
    config = _config(start, end, steps)
    index = _weather_index(start.year, steps, skip_leap_day=skip_leap_day)
    _validate_simulation_grid(index, config)


def test_detects_misaligned_interior_sample_even_when_endpoints_match():
    config = _config(datetime(2025, 3, 1), datetime(2025, 3, 1, 2), 4)
    index = _weather_index(2025, 4).tolist()
    index[config.start_time_step + 1] += timedelta(minutes=1)
    with pytest.raises(ValueError, match=r"expected .*03-01 00:15:00; weather has .*00:16:00"):
        _validate_simulation_grid(pd.DatetimeIndex(index), config)


def test_detects_off_grid_start():
    config = _config(datetime(2025, 2, 28, 22, 7), datetime(2025, 2, 28, 23, 7), 4)
    with pytest.raises(ValueError, match=r"expected .*22:07:00; weather has .*22:00:00"):
        _validate_simulation_grid(_weather_index(2025, 4), config)


def test_detects_unsupported_year_end_tail():
    config = _config(datetime(2025, 12, 31, 22), datetime(2025, 12, 31, 23, 45), 4)
    with pytest.raises(ValueError, match=r"35040\).*35037 weather samples and 35037 schedule slots"):
        _validate_simulation_grid(_weather_index(2025, 4), config)


@pytest.mark.parametrize(
    "launcher, steps, message",
    [
        (
            "eureca.city", 1,
            "expected 2024-02-29 00:00:00; weather has 2024-03-01 00:00:00",
        ),
        ("eureca_ubem", 4, "35133 weather samples and 35037 schedule slots"),
    ],
)
def test_public_launchers_reject_misaligned_real_epw(tmp_path, launcher, steps, message):
    settings = json.loads((INPUTS / "Example_District_Config.json").read_bytes())
    settings["simulation settings"].update({
        "simulation reference year": "2024",
        "time steps per hour": str(steps),
        "start date": "02-28 22:00",
        "final date": "03-01 02:00",
    })
    config = tmp_path / "config.json"
    config.write_text(json.dumps(settings), encoding="utf-8")
    output = tmp_path / "output"
    result = subprocess.run(
        [
            sys.executable, "-B", "-m", launcher, "--input-dir", str(INPUTS),
            "--config", str(config), "--output-dir", str(output),
        ],
        cwd=ROOT, capture_output=True, text=True, timeout=60,
    )
    assert result.returncode != 0
    assert f"ValueError: Simulation calendar grid" in result.stderr
    assert message in result.stderr
    assert not list(output.glob("*.csv"))
