"""
_runtime.py — repo path anchor.

Every pipeline script imports this module so that all paths resolve relative
to the repository root instead of the original author's absolute paths.

Layout assumed:
    <repo>/src/_runtime.py          (this file)
    <repo>/runtime/data/M_base      (base RBA model)
    <repo>/runtime/data/proteome    (UniProt proteome + cosine CSVs)
    <repo>/runtime/outputs          (all generated outputs land here)
"""

import os

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(SRC_DIR)

RUNTIME = os.path.join(REPO_ROOT, "runtime")
DATA_DIR = os.path.join(RUNTIME, "data")
OUTPUTS_DIR = os.path.join(RUNTIME, "outputs")

BASE_MODEL = os.path.join(DATA_DIR, "M_base")
PROTEOME_DIR = os.path.join(DATA_DIR, "proteome")


def _rp(*parts):
    """Resolve a path relative to the runtime directory."""
    return os.path.join(RUNTIME, *parts)
