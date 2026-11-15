import importlib.util
import pathlib
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]


def _load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "bin" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="session")
def shift_mod():
    return _load("make_shifted_mt_reference")


@pytest.fixture(scope="session")
def report_mod():
    return _load("mito_report")


@pytest.fixture(scope="session")
def rcrs():
    return ROOT / "tests" / "data" / "rCRS_chrM.fasta"
