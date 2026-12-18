"""Verify the AHU humidity-control flag through the Excel schedule loader."""

from pathlib import Path
from types import SimpleNamespace

from numpy.testing import assert_array_equal
from openpyxl import load_workbook
import pytest

from eureca.building import schedule
from eureca.city import end_uses


WORKBOOK = Path(__file__).resolve().parents[2] / "examples/district/inputs/Schedules_total.xlsx"
FLAGS = {
    "native_false": False,
    "native_true": True,
    "text_false": "False",
    "text_true": "True",
    "spaced_false": " fAlSe ",
    "spaced_true": " TrUe ",
    "numeric_zero": 0,
    "numeric_one": 1,
    "numeric_other": -2,
    "numeric_fraction": 0.5,
    "text_zero": "0",
    "text_one": "1",
    "blank": None,
    "empty_text": "",
    "spaces": "   ",
    "text_na": "NA",
    "malformed": "maybe",
    "text_no": "No",
    "uncached_formula": "=FALSE()",
}


@pytest.fixture(scope="module")
def flag_workbook(tmp_path_factory):
    book = load_workbook(WORKBOOK)
    general = book["GeneralData"]
    profile = book["residential"]
    flag_column = next(cell.column for cell in general[1] if cell.value == "AHU humidity control")
    for name in book.sheetnames:
        if name not in ("GeneralData", "residential"):
            del book[name]
    metadata = [cell.value for cell in general[3]]
    for row, (name, value) in enumerate(FLAGS.items(), start=3):
        book.copy_worksheet(profile).title = name
        for column, scalar in enumerate(metadata, start=1):
            general.cell(row, column).value = scalar
        general.cell(row, 1).value = name
        general.cell(row, flag_column).value = value
    del book["residential"]
    assert general.cell(2, flag_column).value == "[Bool]"
    path = tmp_path_factory.mktemp("ahu-flags") / "flags.xlsx"
    book.save(path)
    return path


@pytest.fixture(scope="module")
def loaded_flags(flag_workbook):
    config = SimpleNamespace(
        simulation_reference_year=2023, ts_per_hour=1, number_of_time_steps_year=8760,
        heating_season_end_time_step=1000, cooling_season_start_time_step=3000,
        cooling_season_end_time_step=6500, heating_season_start_time_step=7500,
    )
    with pytest.MonkeyPatch.context() as monkeypatch:
        monkeypatch.setattr(end_uses, "CONFIG", config)
        monkeypatch.setattr(schedule, "CONFIG", config)
        return {name: use.air_handling_unit_system for name, use in end_uses.load_schedules(flag_workbook).items()}


def test_text_humidity_flags_match_native_excel_booleans(loaded_flags):
    for text, native in (
        ("text_false", "native_false"), ("spaced_false", "native_false"),
        ("text_true", "native_true"), ("spaced_true", "native_true"),
    ):
        actual, expected = loaded_flags[text], loaded_flags[native]
        assert actual["ahu_humidity_control"] is expected["ahu_humidity_control"] is FLAGS[native], text
        for key in ("ahu_availability", "ahu_supply_temperature", "ahu_supply_humidity"):
            assert_array_equal(actual[key].schedule, expected[key].schedule, err_msg=text)


def test_other_workbook_flags_keep_legacy_truth_values(loaded_flags):
    expected = {
        "numeric_zero": False, "numeric_one": True, "numeric_other": True, "numeric_fraction": True,
        "text_zero": True, "text_one": True, "blank": True, "empty_text": True,
        "spaces": True, "text_na": True, "malformed": True, "text_no": True, "uncached_formula": True,
    }
    for name, truth in expected.items():
        assert loaded_flags[name]["ahu_humidity_control"] is truth, name
