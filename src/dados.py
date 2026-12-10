"""Read the study CSV and classify catchment slope."""
import numpy as np
import pandas as pd
from .config import DATA, SC_LIMITS, SLOPE


def read_numeric(path, fields):
    df = pd.read_csv(path, sep=';', dtype=str, encoding='utf-8-sig', keep_default_na=False)
    missing = set(['Bridge', *fields]) - set(df)
    if missing:
        raise ValueError(f'{path.name}: missing columns: {sorted(missing)}')
    df['Bridge'] = df.Bridge.str.strip()
    if df.empty or df.Bridge.eq('').any() or df.Bridge.duplicated().any():
        raise ValueError(f'{path.name}: empty data or invalid site IDs')
    for col in fields:
        df[col] = pd.to_numeric(df[col], errors='raise')
        if not np.isfinite(df[col]).all():
            raise ValueError(f'{path.name}: nonfinite value in {col}')
    return df


def classify_slope(series):
    a, b = SC_LIMITS
    return pd.Series(np.select([series.lt(a), series.le(b)], SLOPE[:2], default=SLOPE[2]),
                     index=series.index, dtype='string').where(series.notna())


def load_bridges(data_dir=DATA):
    fields = ['Sc','SI','omega_pre','omega_post','Omega','hf','IC','Wr','Ict',
              'Wpre','Weq','Wpost','Wflow','Sf','Qpeak','Abasin','Wpost_Weq']
    return read_numeric(data_dir / 'table_1.csv', fields)


# Original input order for the Fig. 6 Monte Carlo sequence.
FIG6_SITES = ['São João', 'Santiago', 'São Vicente', 'Quevedos', 'Cacequi', 'Invernadinha', 'R-SC-287', 'Itaara', 'E. Pedro Fernandes', 'Três Barras Jusante', 'Manoel Alvez', 'R. Querino Rosa', 'Est. Daniel Rizzi', 'E. dos Piasentins', 'Veado', 'R. Fontoura Ilha', 'Linha Sete', 'Barbosa', 'Quilombo', 'Santo Antônio', 'Toaldo', 'Giacomini', 'Lobato Upstream', 'Lobato Downstream']


def fig6_order(df):
    if set(FIG6_SITES) != set(df.Bridge):
        raise ValueError('IDs da Fig. 6 diferentes da base')
    return df.set_index('Bridge').loc[FIG6_SITES].reset_index()
