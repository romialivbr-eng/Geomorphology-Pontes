"""Dataset loading and slope classification."""
import numpy as np
import pandas as pd
from .config import DATA, SC_LIMITS, SLOPE


def classify_slope(series):
    a,b = SC_LIMITS
    return pd.Series(np.select([series.lt(a), series.le(b)], SLOPE[:2], default=SLOPE[2]), index=series.index)


def load_bridges(data_dir=DATA):
    return pd.read_csv(data_dir / 'table_1.csv', sep=';', float_precision='round_trip')


SITE_ORDER = ('IB01','IB02','IB03','IB04','IB05','VM01','VM02','VM04','VM05','VM03','VM06','VM07','VM08','VM09','VM10','VM11','VM12','IB06','IB07','IB08','VM13','VM14','VM15','VM16')


def permutation_order(df):
    return df.set_index('Code').loc[list(SITE_ORDER)].reset_index()
