"""Inflow performance: gas.py (pseudo-pressure, non-Darcy skin; M2) and
oil.py (Darcy + Vogel composite; M4)."""

from wellsim.core.ipr.gas import GasIPR, PseudoPressure

__all__ = ["GasIPR", "PseudoPressure"]
