"""Validações explícitas para o estudo e conferência de fontes auxiliares."""
import numpy as np
import pandas as pd
from .config import DATA, VARIABLES, SLOPE
from .dados import read_numeric, fig6_order, load_pair


def validate_study(df, data_dir=DATA):
    """Valida a amostra congelada e devolve indicadores de auditoria (sem remover linhas)."""
    if len(df) != 24 or df.Ponte.nunique() != 24:
        raise ValueError('O estudo original exige 24 pontes distintas.')
    cols = ['Wr', *VARIABLES]
    if df[cols].isna().any().any():
        raise ValueError('A base congelada tem ausências; revisar antes de alterar o estudo.')
    if not np.isfinite(df[cols].to_numpy()).all():
        raise ValueError('Dados não finitos.')
    if (df[['Wr','Ict','Ic','ωpre_W_m2','ωpos_W_m2','U_W_m','prof_m']] <= 0).any().any():
        raise ValueError('Indicadores físicos positivos esperados.')
    if (df.Sc_percent < 0).any() or (df.SI_pre < 1).any():
        raise ValueError('Sc ou SI fora dos limites físicos.')
    counts = df.Slope.value_counts().reindex(SLOPE, fill_value=0)
    if counts.tolist() != [8,8,8] or not df.Slope.eq(df.Grupo_Sc).all():
        raise ValueError('Classificação de Sc não corresponde ao desenho original.')
    g = read_numeric(data_dir / 'resumo_geometria.csv', ['Weq','w','SI pre','IC','Ict','ωpre  (W/m2)','ωpos (W/m2)'], id_col='Bridge')
    if set(g.Bridge) != set(df.Ponte):
        raise ValueError('IDs do resumo não correspondem à base.')
    g = g.set_index('Bridge').loc[df.Ponte].reset_index()
    for actual, expected, tol, label in [
        (df.Ict, g.w/g.Weq, 1e-7, 'Ict'), (df.SI_pre,g['SI pre'],1e-7,'SI'),
        (df.Ic,g.IC,0.00501,'IC'), (df['ωpos_W_m2'],g['ωpos (W/m2)'],1e-7,'ωpost'),
    ]:
        if not np.allclose(actual, expected, rtol=0, atol=tol):
            raise ValueError(f'Inconsistência em {label}')
    # A coluna ωpre do resumo contém números de outra ordem de grandeza; não é utilizada.
    rel = np.max(np.abs(df['ωpre_W_m2'] - df.U_W_m/g.w)/df['ωpre_W_m2'])
    rel_post = np.max(np.abs(df['ωpos_W_m2'] - df['ωpre_W_m2']/df.Wr)/df['ωpos_W_m2'])
    if max(rel,rel_post)>0.001:
        raise ValueError('Identidades de potência incompatíveis com o arredondamento esperado.')
    ref = fig6_order(df,data_dir)
    pair = load_pair(data_dir/'exemplo_duas_variaveis.csv').set_index('Ponte').loc[df.Ponte]
    if not np.allclose(pair[['X','Y']],df[['Sc_percent','Wr']],rtol=0,atol=6e-9):
        raise ValueError('Exemplo X,Y diferente de Sc,Wr.')
    return {'N':len(df),'classes':dict(counts),'ausentes':int(df[cols].isna().sum().sum()),
            'cluster_antigo':df.Grupo_Cluster.value_counts().sort_index().to_dict(),
            'ordem_fig6_diferente':not ref.Ponte.equals(df.Ponte),
            'erro_rel_omega_pre':float(rel),'erro_rel_omega_post':float(rel_post)}
