"""Load building envelope archetypes and their construction assemblies."""

__author__ = "Enrico Prataviera"
__credits__ = ["Enrico Prataviera"]
__license__ = "MIT"
__version__ = "0.1"
__maintainer__ = "Enrico Prataviera"

import pandas as pd

from eureca_building.construction_dataset import ConstructionDataset
from eureca_building.construction import Construction
from eureca_building.window import SimpleWindow

def load_envelopes(path):
    """Load envelope archetypes from a construction workbook.

    Parameters
    ----------
    path : str
        Path to the workbook containing the Envelopes sheet and construction data.

    Returns
    -------
    dict
        EnvelopeType objects keyed by name. Rows with invalid or incomplete
        construction references are skipped.
    """

    if not isinstance(path, str):
        raise TypeError(f'load_envelopes function, input path is not a string. path type: {type(path)}')

    construction_dataset = ConstructionDataset.read_excel(path)

    try:
        envelopes = pd.read_excel(path, sheet_name="Envelopes", header=[0], index_col=[0])
    except FileNotFoundError:
        raise FileNotFoundError(f'ERROR Failed to open the archetype xlsx file {path}... Insert a proper path')

    constructions = construction_dataset.constructions_dict
    # URBEM sometimes repeats an exterior ID for an interior surface.
    # Require a unique, correctly typed pair in the same archetype.
    interiors = {}
    for assembly in constructions.values():
        if assembly.construction_type in ("IntCeiling", "IntWall"):
            key = (assembly.construction_type, assembly.name)
            interiors.setdefault(key, []).append(assembly)

    def interior(row, inside, outside, element):
        assembly = constructions[row[inside]]
        prefix = f"{row['name']}_{element}"
        if (row[inside] == row[outside] and assembly.construction_type == outside
                and assembly.name == f"{prefix}_Asim"):
            matches = interiors.get((inside, f"{prefix}_Sim"), ())
            if len(matches) == 1:
                return matches[0]
        return assembly

    envelopes_by_name = {}
    for envelope_id in envelopes.index:
        try:
            row = envelopes.loc[envelope_id]
            envelope = EnvelopeType(
                name=row["name"],
                roof=constructions[row["Roof"]],
                ground_floor=constructions[row["GroundFloor"]],
                interior_ceiling=interior(row, "IntCeiling", "GroundFloor", "floor"),
                external_wall=constructions[row["ExtWall"]],
                interior_wall=interior(row, "IntWall", "ExtWall", "wall"),
                window=construction_dataset.windows_dict[row["Window"]],
            )
            envelopes_by_name[envelope.name] = envelope

        except (KeyError, TypeError, ValueError):
            # Some archetypes refer to assemblies missing from the workbook.
            continue
    return envelopes_by_name

class EnvelopeType(object):
    """Construction assemblies and glazing for one envelope archetype."""

    def __init__(self,
                 name: str,
                 roof: Construction,
                 ground_floor: Construction,
                 interior_ceiling: Construction,
                 external_wall: Construction,
                 interior_wall: Construction,
                 window: SimpleWindow,
                 ):
        """Create an envelope and derive its interior floor from its ceiling.

        Parameters
        ----------
        name : str
            Name
        roof : eureca_building.construction.Construction
            roof construction obj
        ground_floor: eureca_building.construction.Construction
            ground_floor construction obj
        interior_ceiling: eureca_building.construction.Construction
            Ceiling construction. Its layers are reversed to create the interior floor.
        external_wall: eureca_building.construction.Construction
            external_wall construction obj
        interior_wall: eureca_building.construction.Construction
            interior_wall construction obj
        window: eureca_building.window.SimpleWindow
            Glazing and frame properties.
        """

        self.name = name
        self.roof = roof
        self.ground_floor = ground_floor
        self.external_wall = external_wall
        self.interior_wall = interior_wall
        self.interior_ceiling = interior_ceiling
        self.interior_floor = Construction(
            name=self.interior_ceiling.name + "_flipped",
            materials_list=list(reversed(self.interior_ceiling.materials_list)),
            construction_type="IntFloor",
        )
        self.window = window
