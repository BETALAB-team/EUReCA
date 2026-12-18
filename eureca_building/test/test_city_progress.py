"""Progress reports completed buildings without changing the simulation order."""
from io import StringIO
import sys

import pytest


@pytest.mark.parametrize("target", ["terminal", "spyder", "redirected"])
def test_progress_output(target, monkeypatch, tmp_path):
    from eureca.config import CONFIG
    monkeypatch.setattr(CONFIG, "output_path", str(tmp_path))
    from eureca.city.city import _progress

    class Stream(StringIO):
        def isatty(self):
            return target == "terminal"

    if target == "spyder":
        Stream.__module__ = "ipykernel.iostream"
    stream = Stream()
    monkeypatch.setattr(sys, "stdout", stream)
    items = _progress(["A", "B"], "Building simulation")
    assert next(items) == "A"
    assert "1/2" not in stream.getvalue()
    assert next(items) == "B"
    assert "2/2" not in stream.getvalue()
    assert list(items) == []
    if target == "redirected":
        assert stream.getvalue() == ""
    else:
        assert "0/2" in stream.getvalue()
        assert stream.getvalue().endswith("2/2\n")
