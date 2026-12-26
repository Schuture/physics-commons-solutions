"""Dimensional switching model for the PC-002639 partial result."""

from .wall_kinetics import dw_velocity, wall_law
from .ramp_solver import Ramp, solve_ramp_switching

__all__ = ["dw_velocity", "wall_law", "Ramp", "solve_ramp_switching"]
