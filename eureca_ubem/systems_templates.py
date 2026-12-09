"""Load parametric heating and cooling system templates from Excel."""

__author__ = "Enrico Prataviera"
__credits__ = ["Enrico Prataviera"]
__license__ = "MIT"
__version__ = "0.1"
__maintainer__ = "Enrico Prataviera"

import os
import logging

import pandas as pd
import numpy as np

from eureca_building.config import CONFIG
from eureca_building.systems import (
    CoolingFromParams,
    HeatingFromParams,
    hvac_cooling_systems_classes,
    hvac_heating_systems_classes,
)

def load_system_templates(path):
    """Read system templates and register their names as HVAC system types.

    Parameters
    ----------
    path : str
        Path to the spreadsheet containing heating and cooling system definitions.

    Returns
    -------
    dict
        Dictionary with two keys: 'heating_systems_templates' and 'cooling_systems_templates',
        each mapping template names to parameter dictionaries.

    Notes
    -----
    Populates `hvac_heating_systems_classes` and `hvac_cooling_systems_classes`
    with template keys mapped to parametric constructors.
    """
    sheets = pd.read_excel(path, sheet_name=None, header=[0], index_col=[0], skiprows=0)
    heating_templates = _templates_by_name(sheets["HeatingSystems"])
    cooling_templates = _templates_by_name(sheets["CoolingSystems"])

    for template_name in heating_templates:
        hvac_heating_systems_classes[template_name] = HeatingFromParams
    for template_name in cooling_templates:
        hvac_cooling_systems_classes[template_name] = CoolingFromParams

    return {
        "heating_systems_templates": heating_templates,
        "cooling_systems_templates": cooling_templates,
    }


def _templates_by_name(sheet):
    """Use the first column as both the lookup key and the template name."""
    sheet["name"] = sheet.index
    return sheet.to_dict(orient="index")


if __name__ == "__main__":
    path = os.path.join(".", "Input", "systems.xlsx")
    final_info = load_system_templates(path)
