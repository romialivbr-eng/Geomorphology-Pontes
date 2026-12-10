"""Study settings and fixed Monte Carlo seeds."""
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / 'data'
KW_B, KW_SEED = 49_999, 42
SP_B = 9_999
MIN_RHO = 0.70
CONTEXT_ALPHA = 0.38
SC_LIMITS = (2., 4.)
SLOPE = ('Low', 'Medium', 'High')
GROUPS = ('All', *SLOPE)
RESPONSES = ('Wr', 'Wpost_Weq')
RESPONSE_LABELS = {'Wr': r'$W_r$', 'Wpost_Weq': r'$W_{post}/W_{eq}$'}
HYDRAULIC_VARIABLES = ('Omega', 'omega_pre')
VARIABLES = {
    'Sc': 'Sc (%)', 'SI': 'SI', 'Ict': 'Ict',
    'omega_pre': 'ωpre (W/m²)', 'omega_post': 'ωpost (W/m²)',
    'Omega': 'Ω (W/m)', 'hf': 'Flood depth (m)', 'IC': 'IC',
}
# Fixed numerical seeds from the original analysis, in GROUPS order.
SP_SEEDS = {'Sc': (2273532854, 369778583, 2399342081, 4161027691), 'SI': (3878555433, 3212301150, 645833400, 1366929986), 'Ict': (656900053, 135724029, 2434772371, 3860372777), 'omega_pre': (876222245, 259154314, 2524647428, 3783016566), 'omega_post': (607422829, 3207281823, 639790329, 1361403267), 'Omega': (2943975600, 2521417455, 255915689, 2017977875), 'hf': (1702840886, 280628510, 2310233208, 4273236994), 'IC': (485678488, 862197078, 2859295936, 3714741290)}
AXIS_LABELS = {
    'Sc': 'Catchment slope, $S_c$ (%)', 'SI': 'Pre-event channel sinuosity (SI)',
    'Ict': 'Bridge constriction index ($I_{ct}$)',
    'omega_pre': r'Specific stream power, $\omega_{pre}$ (W m$^{-2}$)',
    'omega_post': r'Specific stream power, $\omega_{post}$ (W m$^{-2}$)',
    'Omega': r'Total stream power, $\Omega$ (W m$^{-1}$)',
    'hf': 'Flood depth (m)', 'IC': 'Operational confinement index (IC)',
}
COLORS = dict(zip(SLOPE, ('#0072B2', '#D55E00', '#009E73')))
MARKERS = dict(zip(SLOPE, ('o', 's', '^')))
