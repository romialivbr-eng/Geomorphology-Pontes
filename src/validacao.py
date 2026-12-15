"""Check physical definitions, identifiers and missing measurements."""
import numpy as np
import pandas as pd
from .config import VARIABLES, SLOPE
from .dados import SITE_ORDER, classify_slope


def validate_study(df):
    if len(df) != 24 or set(df.Code) != set(SITE_ORDER) or not df.Bridge.is_unique:
        raise ValueError('Invalid site identifiers')
    cols = ['Wr', *VARIABLES, 'b','Wref_pre','Wpost','Wflow','Sf','Qpeak','gamma','Abasin']
    if not np.isfinite(df[cols]).all().all() or (df[cols] <= 0).any().any():
        raise ValueError('Missing or invalid primary values')
    if (df.SI < 1).any() or not classify_slope(df.Sc).eq(df.Slope_class).all():
        raise ValueError('Invalid sinuosity or slope class')
    if df.Slope_class.value_counts().reindex(SLOPE).tolist() != [8,8,8]:
        raise ValueError('Invalid class sizes')
    expected = dict(Omega=df.gamma*df.Qpeak*df.Sf, Wr=df.Wpost/df.Wref_pre,
                    Ict=df.b/df.Wref_pre, IC=df.Wflow/df.Wref_pre,
                    omega_pre=df.Omega/df.Wref_pre, omega_post=df.Omega/df.Wpost,
                    Wr_ref=df.Wref_post/df.Wref_pre, Aw=df.Wpost/df.Wref_post)
    for name, values in expected.items():
        if not np.allclose(df[name], values, rtol=1e-12, atol=0, equal_nan=True):
            raise ValueError(f'Inconsistent {name}')
    paired = df.Wref_post.notna()
    if (df.loc[paired,'Wref_post'] <= 0).any() or not paired.eq(df.n_Wref_post.gt(0)).all():
        raise ValueError('Invalid post-event width or count')
    if not paired.eq(df.Image_date_post.notna()).all():
        raise ValueError('Missing post-event image date')
    if not (pd.to_datetime(df.Image_date_pre) < '2024-04-29').all() or not (pd.to_datetime(df.loc[paired,'Image_date_post']) > '2024-05-05').all():
        raise ValueError('Check image dates')
    return {'N':len(df), 'paired':int(paired.sum())}
