"""Locations of the EQ3/6 v8.0a files used by the verification scripts.

The EQ3/6 database and test library are not redistributed with Reaction.  Download them from
github.com/LLNL/EQ3_6 ("EQ3_6v80a Windows PC.zip" and "EQ3_6v8.0a TestLibrary PC.zip"), unpack, and set

    REACTION_EQ36_DIR    the Eq3_6v8.0a folder (contains DB/data0.cmp)
    REACTION_EQ36_TESTS  the test library folder (contains 3tlib_cmp/)

the same variables the test suite uses (tests/conftest.py).  Without them the app's data folder is used.
"""
import os
import sys
from pathlib import Path

from reaction.app import config


def data0_cmp() -> Path:
    root = os.environ.get("REACTION_EQ36_DIR")
    path = Path(root) / "DB" / "data0.cmp" if root else config.external_dir() / "EQ36_DB" / "data0.cmp"
    if not path.exists():
        sys.exit(f"data0.cmp not found at {path}: set REACTION_EQ36_DIR (see the docstring of _paths.py)")
    return path


def eq3_library() -> Path:
    root = os.environ.get("REACTION_EQ36_TESTS")
    path = (Path(root) if root else config.external_dir() / "EQ36_tests") / "3tlib_cmp"
    if not path.is_dir():
        sys.exit(f"3tlib_cmp not found at {path}: set REACTION_EQ36_TESTS (see the docstring of _paths.py)")
    return path
