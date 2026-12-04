"""Tabelas pandas, exibidas diretamente pelo Jupyter; nenhum arquivo de saída."""
import pandas as pd
from .config import VARIABLES, GROUPS


def kw_summary(result):
    """Estatística descritiva e soma dos postos, 4 casas para não mascarar diferenças."""
    return result['summary'].set_index('Class').round(4)


def kw_tests(**results):
    """Resumo comparável de H, empates, p e tamanho de efeito baseado em postos."""
    keys={'n':'N','df':'df','H_raw':'H raw','C':'Tie correction','H':'H','p':'p permutation','p_chi2':'p χ²',
          'eta2_H':'η²H','B':'B','extreme':'Extreme','mc_se':'MC SE','excluded':'Excluded'}
    return pd.DataFrame({name:{label:r[key] for key,label in keys.items()} for name,r in results.items()}).T.round(6)


def sp_matrix(result,metrics=('rho','p'),groups=GROUPS):
    """Tabela ampla (linha=variável, coluna=grupo e métrica); valores originais não arredondados no cálculo."""
    idx=list(dict.fromkeys(result.variable)); result=result.set_index(['variable','group']); out={}
    for g in groups:
        for metric in metrics:
            vals=[result.loc[(v,g),metric] if (v,g) in result.index else float('nan') for v in idx]
            out[(g,metric)]=vals
    df=pd.DataFrame(out,index=[VARIABLES.get(v,v) for v in idx]);df.index.name='Indicator'
    df.columns=pd.MultiIndex.from_tuples(df.columns,names=['Sample','Metric'])
    return df.round(4)


def sp_details(result):
    """Tabela longa de auditoria, com n, exclusões e métodos distintos."""
    cols=['variable','group','n','excluded','rho','p','p_exact','q_BH','p_Holm','q_BH_preferred','status']
    d=result[cols].copy();d['variable']=d.variable.map(VARIABLES).fillna(d.variable)
    return d.round(6).reset_index(drop=True)


def selected(result, pairs):
    """Linhas escolhidas por pares (indicador, grupo), na ordem fornecida."""
    indexed=result.set_index(['variable','group']);return indexed.loc[pairs].reset_index()
