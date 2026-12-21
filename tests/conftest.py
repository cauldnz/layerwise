"""Slicing is the default when a slicer is found. The tests check the solver on fixed figures, so they run on the wall and
infill estimate whatever is installed, except the ones marked `slicer`, which slice on purpose."""
import pytest

def pytest_configure(config):
    config.addinivalue_line("markers", "slicer: the test slices, so it keeps the slicer the environment has")

@pytest.fixture(autouse=True)
def _no_slicer(request, monkeypatch):
    if request.node.get_closest_marker("slicer") is None: monkeypatch.setenv("LAYERWISE_SLICER", "off")
