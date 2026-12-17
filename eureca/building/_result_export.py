"""CSV output shared by immediate and deferred timestep exports."""
import os

import numpy as np


def write_building_csv(frame, path):
    """Preserve the two level header, integer columns, two decimals and blank NaNs."""
    types = frame.dtypes
    if not all(dtype.kind in "fi" for dtype in types):
        frame.to_csv(path, float_format="%.2f", index=False, sep=";")
        return
    # Format one numeric row at a time in C, avoiding per-cell Python callbacks.
    pattern = ";".join("%.2f" if dtype.kind == "f" else "%d" for dtype in types) + os.linesep
    with open(path, "w", encoding="utf-8", newline="") as stream:
        frame.iloc[:0].to_csv(stream, index=False, sep=";")
        values = frame.to_numpy()
        for start in range(0, len(values), 512):
            block = "".join(pattern % tuple(row) for row in values[start:start+512])
            stream.write(block.replace("nan", ""))
