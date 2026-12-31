import realqec


def test_version_comes_from_rust_extension() -> None:
    from realqec import _core

    assert realqec.__version__ == _core.__version__
    assert realqec.__version__ == "0.1.0"
