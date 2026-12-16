import importlib.metadata

import structview


def test_package_metadata() -> None:
    assert structview.__name__ == "structview"
    assert importlib.metadata.version("structview")
