"""Validate site identifiers, classes and physical data consistency."""
import numpy as np
from .config import VARIABLES, SLOPE
from .dados import fig6_order, classify_slope


def validate_study(df):
    if len(df) != 24 or df.Bridge.nunique() != 24:
        raise ValueError('Expected 24 distinct sites')
    cols = ['Wr', *VARIABLES, 'Qpeak','Sf','Wpre','Weq','Wpost','Wflow','Abasin','Wpost_Weq']
    if not np.isfinite(df[cols].to_numpy()).all():
        raise ValueError('Missing or nonfinite data')
    if (df[cols].drop(columns=['Sc','SI']) <= 0).any().any():
        raise ValueError('Expected positive physical indicators')
    if (df.Sc < 0).any() or (df.SI < 1).any():
        raise ValueError('Sc or SI outside physical limits')
    counts = df.Slope_class.value_counts().reindex(SLOPE, fill_value=0)
    if counts.tolist() != [8,8,8] or not classify_slope(df.Sc).eq(df.Slope_class).all():
        raise ValueError('Incorrect slope classification')
    for actual, expected, tol, label in [
        (df.Ict, df.Wpre/df.Weq, 1e-7, 'Ict'),
        (df.Wr, df.Wpost/df.Wpre, 6e-9, 'Wr'),
        (df.IC, df.Wflow/df.Wpre, 0.00501, 'IC'),
        (df.Wpost_Weq, df.Wpost/df.Weq, 1e-10, 'Wpost_Weq'),
    ]:
        if not np.allclose(actual, expected, rtol=0, atol=tol):
            raise ValueError(f'Inconsistent {label}')
    for actual, expected in [(df.omega_pre, df.Omega/df.Wpre), (df.omega_post, df.Omega/df.Wpost)]:
        if np.max(np.abs(actual-expected)/actual) > 0.001:
            raise ValueError('Inconsistent specific stream power')
    fig6_order(df)
    return {'N':len(df), 'classes':dict(counts), 'ausentes':0}
