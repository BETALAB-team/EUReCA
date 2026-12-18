"""Atomic writes for numeric district caches."""
from contextlib import contextmanager
import os
from pathlib import Path
import tempfile


@contextmanager
def atomic_file(path):
    """Readers only see complete archives, including during concurrent runs."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as tmp:
        name = Path(tmp.name)
    try:
        with name.open("wb") as stream:
            yield stream
        os.replace(name, path)
    finally:
        name.unlink(missing_ok=True)
