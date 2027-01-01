"""Reads the two copies of a person's HBB gene and says what they carry."""

from hbb.call import Call, call
from hbb.clinvar import ClinVar
from hbb.reference import load
from hbb.variants import Reference, Variant

__all__ = ["Call", "ClinVar", "Reference", "Variant", "call", "load"]
__version__ = "2.0.0"
