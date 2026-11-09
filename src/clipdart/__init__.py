"""CLIP-DART-Claude: differential RBP-RNA binding from eCLIP/CLIP count data.

DART = Decomposed, Adaptive-Resolution Test.  See docs/METHODS.md.
"""
__version__ = "0.2.0"

from .io import Dataset, make_dataset, read_inputs  # noqa: E402,F401
from .model import DartConfig, DartResult, run_dart, gene_level  # noqa: E402,F401
