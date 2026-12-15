"""Physical and oilfield constants, the one home for every module (audit N1).

Field units throughout: psi, ft, lbm, s, bbl, gal. Each value is defined once here and
imported, never re-typed. Unit-conversion factors for input parsing (bar, kPa, m, ...) live in
``core/units.py``; they are conversions, not physics.
"""

from __future__ import annotations

__all__ = [
    "G_C", "FT3_PER_BBL", "LBM_PER_FT3_PER_PPG", "GPM_PER_FT3S", "HHP_DIVISOR",
    "P_ATM", "P_SC", "P_EXIT_DEFAULT",
    "PSI_PER_PPG_FT", "PSI_PER_PPG_FT_EXACT", "MUD_PSI_FT_PER_LBM_FT3",
]

G_C = 32.174  # lbm ft / (lbf s2), gravitational conversion constant (and g in ft/s2)
FT3_PER_BBL = 5.614583333  # 42 gal x 231 in3 / 1728 in3/ft3
LBM_PER_FT3_PER_PPG = 7.480519480  # 1728 / 231 gal per ft3: 1 ppg in lbm/ft3, exact
GPM_PER_FT3S = 448.8311688  # 60 s x 1728 / 231
HHP_DIVISOR = 1714.0  # hydraulic hp = p psi x q gpm / 1714

# Atmospheric pressures. Two meanings, kept apart on purpose:
P_ATM = 14.696  # psia, the atmosphere: an EMW is gauge, p = P_ATM + 0.052 EMW TVD
P_SC = 14.696  # psia, standard conditions for gas volumes (scf), with 60 degF
P_EXIT_DEFAULT = 14.7  # psia, the case default exit pressure and the psig -> psia offset

# Hydrostatic gradient per ppg (audit S1, owner's decision 2026-12-15). Every figure in ppg
# converts to psi with 0.052, the rig-standard kill-sheet constant: EMWs (LOT/FIT, pore and
# fracture gradients, kick intensity, ECD/EMW read-outs, margins) and the hydrostatic of a
# drilling-mud or kill-fluid column, so a hand calc on a kill sheet reproduces the result.
# Mud and kill-fluid columns are integrated from density in lbm/ft3 (mass, PVT and friction stay
# on the exact LBM_PER_FT3_PER_PPG); their gravity term is rho * MUD_PSI_FT_PER_LBM_FT3,
# i.e. rho / 143.86 in place of rho / 144. Gas, formation-liquid and multiphase production
# columns are not mud weights and keep the physical rho / 144 (PSI_PER_PPG_FT_EXACT per ppg).
PSI_PER_PPG_FT = 0.052
PSI_PER_PPG_FT_EXACT = LBM_PER_FT3_PER_PPG / 144.0
MUD_PSI_FT_PER_LBM_FT3 = PSI_PER_PPG_FT / LBM_PER_FT3_PER_PPG
