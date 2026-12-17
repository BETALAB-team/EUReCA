"""Choose a shading method before constructing any caster geometry."""

BACKENDS = ("legacy", "lobe", "dynamic")
# First consistent warm crossover on the synthetic district. See benchmarks/shading.md.
LOBE_MIN_BUILDINGS = 75


def validate_backend(backend, lobe_min_buildings):
    if backend not in BACKENDS:
        raise ValueError(f"shading_backend must be one of {BACKENDS}")
    if lobe_min_buildings is not None and (type(lobe_min_buildings) is not int or lobe_min_buildings < 1):
        raise ValueError("lobe_min_buildings must be a positive integer")


def select_backend(backend, count, lobe_min_buildings=None):
    """Manual choices always win. Dynamic can use a local crossover if supplied."""
    validate_backend(backend, lobe_min_buildings)
    if backend != "dynamic":
        return backend
    if lobe_min_buildings is not None:
        return "lobe" if count >= lobe_min_buildings else "legacy"
    if count < LOBE_MIN_BUILDINGS:
        return "legacy"
    # The unaccelerated SciPy calibration is expensive even for small districts.
    from eureca.building.geometry import directional_lobes
    return "lobe" if directional_lobes._kernels is not None else "legacy"
