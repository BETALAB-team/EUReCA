"""Shared progress display for district preparation and simulation."""
import sys
from time import monotonic


def _progress(items, label, *, total=None):
    """Show completed items in terminals and Spyder, keeping redirected logs quiet."""
    stream = sys.stdout
    interactive = type(stream).__module__.startswith(("ipykernel.", "spyder_kernels."))
    if not (interactive or getattr(stream, "isatty", lambda: False)()):
        yield from items
        return

    if total is None:
        total = len(items)
    if not total:
        return

    def draw(done):
        filled = 40 * done // max(total, 1)
        bar = "#" * filled + "-" * (40 - filled)
        print(f"\r{label} [{bar}] {done}/{total}", end="", file=stream, flush=True)

    draw(0)
    refresh = monotonic()
    try:
        for done, item in enumerate(items, 1):
            yield item
            if done == total or monotonic() >= refresh:
                draw(done)
                refresh = monotonic() + 0.08
    finally:
        print(file=stream, flush=True)
