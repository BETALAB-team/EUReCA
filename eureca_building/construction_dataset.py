"""
This module includes a ConstructionDataset, a container class for materials, constructions, and windows
"""

__author__ = "Enrico Prataviera"
__credits__ = ["Enrico Prataviera"]
__license__ = "MIT"
__version__ = "0.1"
__maintainer__ = "Enrico Prataviera"

import pandas as pd
import numpy as np

from eureca_building.construction import Construction
from eureca_building.window import SimpleWindow
from eureca_building.material import Material, AirGapMaterial
from eureca_building.exceptions import WrongConstructionType, WrongMaterialType


class ConstructionDataset:
    """Materials, constructions, and windows used in a project.

    Attributes
    ----------
    materials_dict : dict
        Dict: dictionary with all Materials
    constructions_dict : dict
        Dict: dictionary with all Constructions
    windows_dict : dict
        Dict: dictionary with all Windows
    """

    def __init__(self):
        """Generates the ConstructionDataset and the list of materials,
        contructions, and windows
        """

        self.materials_dict = {}
        self.constructions_dict = {}
        self.windows_dict = {}

    @classmethod
    def read_excel(cls, file):
        """Read materials, windows, and constructions from an Excel workbook.

        Parameters
        ----------
        file : str
            Path to a workbook containing Materials, Windows, and Constructions sheets.

        Returns
        -------
        eureca_building.construction_dataset.ConstructionDataset
            Dataset with entries keyed by the first column of each sheet.
        """
        dataset = cls()

        data = pd.read_excel(file, sheet_name=None, index_col=0)

        windows = data["Windows"]
        for window_id in windows.index:
            win = windows.loc[window_id]
            dataset.windows_dict[window_id] = SimpleWindow(
                name=win["name"],
                u_value=win["U [W/(m²K)]"],
                solar_heat_gain_coef=win["Solar_Heat_Gain_Coef [-]"],
                visible_transmittance=win["visible_transmittance [-]"],
                frame_factor=win["frame_factor [-]"],
                shading_coef_int=win["shading_coef_int [-]"],
                shading_coef_ext=win["shading_coef_ext [-]"],
            )
        materials = data["Materials"]
        for material_id in materials.index:
            mat = materials.loc[material_id]
            if mat["Material_type"] == "Opaque":
                dataset.materials_dict[material_id] = Material(
                    name=mat["name"],
                    thick=mat["Thickness [m]"],
                    cond=mat["Conductivity [W/(m K)]"],
                    spec_heat=mat["Specific_heat [J/(kg K)]"],
                    dens=mat["Density [kg/m³]"],
                )
            elif mat["Material_type"] == "AirGapMaterial":
                dataset.materials_dict[material_id] = AirGapMaterial(
                    name=mat["name"],
                    thermal_resistance=mat["Thermal_resistance [(m2 K)/W]"],
                )
            else:
                raise WrongMaterialType(
                    f"Material {mat['name']}, invalid material type"
                )
        constructions = data["Constructions"]
        material_columns = [f"material_{layer}_id" for layer in range(1, 11)]
        weight_classes = ("Very heavy", "Heavy", "Medium", "Light", "Very light")
        for construction_id in constructions.index:
            row = constructions.loc[construction_id]
            layers = [
                dataset.materials_dict[row[column]]
                for column in material_columns
                if column in row and str(row[column]) != "nan"
            ]

            u_value = row["U-value [W/(m2 K)]"]
            if isinstance(u_value, (int, float)) and row["Weight class"] in weight_classes:
                dataset.constructions_dict[construction_id] = Construction.from_U_value(
                    row["name"],
                    u_value=float(u_value),
                    weight_class=row["Weight class"],
                    construction_type=row["type"],
                )
            elif layers:
                dataset.constructions_dict[construction_id] = Construction(
                    row["name"],
                    materials_list=layers,
                    construction_type=row["type"],
                )
        return dataset
