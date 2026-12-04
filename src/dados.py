"""Leitura dos dados, classificação e harmonização documentada do Ict."""
import numpy as np
import pandas as pd
from .config import DATA, VARIABLES, SC_LIMITS, SI_LIMITS, SLOPE, SINUOSITY


def read_numeric(path, fields, id_col='Ponte'):
    """CSV ';', UTF-8/BOM, vírgula ou ponto decimal. Vazios → NaN; erros não são imputados."""
    df = pd.read_csv(path, sep=';', dtype=str, encoding='utf-8-sig', keep_default_na=False)
    missing = set([id_col, *fields]) - set(df)
    if missing:
        raise ValueError(f'{path.name}: colunas ausentes: {sorted(missing)}')
    df[id_col] = df[id_col].str.strip()
    if df.empty or df[id_col].eq('').any() or df[id_col].duplicated().any():
        raise ValueError(f'{path.name}: base vazia, ID ausente ou duplicado')
    for col in fields:
        df[col] = pd.to_numeric(df[col].str.strip().str.replace(',', '.', regex=False).replace('', np.nan), errors='raise')
        if np.isinf(df[col]).any():
            raise ValueError(f'{path.name}: valor infinito em {col}')
    return df


def classify(series, limits, labels, inclusive_upper=True):
    """Sc: <2, [2,4], >4; SI: <1.25, [1.25,1.50), ≥1.50. NaN fica ausente."""
    a, b = limits
    second = series.le(b) if inclusive_upper else series.lt(b)
    values = np.select([series.lt(a), second], labels[:2], default=labels[2])
    return pd.Series(values, index=series.index, dtype='string').where(series.notna())


def load_bridges(data_dir=DATA):
    """Preserva a ordem original da matriz; não usa Grupo_Cluster para definir Sc."""
    df = read_numeric(data_dir / 'pontes_original.csv', ['Wr', *VARIABLES])
    df['Ict_original'] = df['Ict']
    df['Ict'] = 1 / df['Ict_original']  # Weq/Wpre → Wpre/Weq (Eq. do manuscrito)
    df['Slope'] = classify(df.Sc_percent, SC_LIMITS, SLOPE)
    df['Sinuosity'] = classify(df.SI_pre, SI_LIMITS, SINUOSITY, inclusive_upper=False)
    return df


def fig6_order(df, data_dir=DATA):
    """Reproduz a ordem de linhas histórica da Fig. 6, sem trocar os valores da base."""
    ref = read_numeric(data_dir / 'referencia_fig6.csv', ['Wr', 'Sc_percent'])
    if set(ref.Ponte) != set(df.Ponte):
        raise ValueError('IDs da referência Fig. 6 diferentes da base')
    ordered = df.set_index('Ponte').loc[ref.Ponte].reset_index()
    if not np.allclose(ordered[['Wr','Sc_percent']], ref[['Wr','Sc_percent']], rtol=0, atol=6e-9, equal_nan=True):
        raise ValueError('Valores da Fig. 6 incompatíveis com a base principal')
    return ordered


def load_pair(path=DATA / 'exemplo_duas_variaveis.csv'):
    """Entrada genérica Ponte;X;Y, preservada do notebook de duas variáveis."""
    return read_numeric(path, ['X','Y'])


def with_full_ic(df, data_dir=DATA):
    """Cópia para sensibilidade: IC sem o arredondamento a duas casas da matriz."""
    ref=read_numeric(data_dir/'resumo_geometria.csv',['IC'],id_col='Bridge')
    out=df.copy();out['Ic']=ref.set_index('Bridge').loc[df.Ponte,'IC'].to_numpy()
    return out
