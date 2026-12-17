from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]


def test_legacy_dataset_paths_match_organized_examples():
    legacy_inputs = ROOT / "eureca_ubem" / "Input"
    examples = ROOT / "examples"
    datasets = [
        "district/variants/padua/Example_District.geojson",
        "district/variants/padua/Schedules_Padova_QGIS_Output.xlsx",
        "datasets/envelopes/URBEM_archetypes_EURECA.xlsx",
        "datasets/envelopes/tabula_sverige.xlsx",
        "templates/eureca_input_final_blank.xlsx",
    ]

    for location in datasets:
        dataset = examples / location
        compatibility_copy = legacy_inputs / dataset.name
        assert dataset.read_bytes() == compatibility_copy.read_bytes(), location
