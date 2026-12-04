"""Parâmetros científicos e nomes de variáveis (alterações devem ser documentadas)."""
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / 'data'
ALPHA = 0.05
KW_B, KW_SEED = 49_999, 42
SP_B, SP_SEED = 9_999, 2026
PAIR_B = 19_999
SC_LIMITS = (2., 4.)
SI_LIMITS = (1.25, 1.50)
SLOPE = ('Low', 'Medium', 'High')
SINUOSITY = ('Low', 'Intermediate', 'High')
GROUPS = ('All', *SLOPE)
# Identificadores originais mantidos para a semente CRC32 do notebook matriz.
VARIABLES = {
    'Sc_percent': 'Sc (%)', 'SI_pre': 'SI', 'Ict': 'Ict',
    'ωpre_W_m2': 'ωpre (W/m²)', 'ωpos_W_m2': 'ωpost (W/m²)',
    'U_W_m': 'Ω (W/m)', 'prof_m': 'Flood depth (m)', 'Ic': 'IC',
}
AXIS_LABELS = {
    'Sc_percent': 'Catchment slope, $S_c$ (%)', 'SI_pre': 'Pre-event channel sinuosity (SI)',
    'Ict': 'Bridge constriction index ($I_{ct}$)',
    'ωpre_W_m2': 'Specific stream power, $\\omega_{pre}$ (W m$^{-2}$)',
    'ωpos_W_m2': 'Specific stream power, $\\omega_{post}$ (W m$^{-2}$)',
    'U_W_m': 'Total stream power, $\\Omega$ (W m$^{-1}$)',
    'prof_m': 'Flood depth (m)', 'Ic': 'Operational confinement index (IC)',
}
COLORS = dict(zip(SLOPE, ('#0072B2', '#D55E00', '#009E73')))
MARKERS = dict(zip(SLOPE, ('o', 's', '^')))
