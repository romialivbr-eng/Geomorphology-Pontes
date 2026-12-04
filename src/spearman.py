"""Spearman bilateral por permutação; matriz principal e análise genérica de pares."""
from functools import lru_cache
from itertools import permutations
import math
import zlib
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from .config import SP_B, SP_SEED, PAIR_B, GROUPS, VARIABLES
from .estatistica import adjust_p


@lru_cache(maxsize=6)
def _permutation_indices(n):
    """Todas as permutações de índices; n≤8, incluindo multiplicidades de empates."""
    return np.fromiter((i for perm in permutations(range(n)) for i in perm),dtype=np.intp,count=math.factorial(n)*n).reshape(-1,n)


def correlation(x,y,*,B=SP_B,seed=SP_SEED,min_n=4,exact_small=True, sampler="sort_random"):
    """Pares completos, postos médios, p Monte Carlo e p exato opcional para n≤8."""
    x=np.asarray(x,float);y=np.asarray(y,float)
    if x.shape != y.shape or x.ndim != 1 or B < 1:
        raise ValueError('Pares ou B inválidos')
    if sampler not in ('sort_random', 'permutation'):
        raise ValueError('Amostrador inválido.')
    if np.isinf(x).any() or np.isinf(y).any(): raise ValueError('Valor infinito.')
    valid=np.isfinite(x)&np.isfinite(y);a=rankdata(x[valid]);b=rankdata(y[valid]);n=len(a)
    out=dict(n=n,excluded=len(x)-n,rho=np.nan,p=np.nan,p_exact=np.nan,extreme=None,B=B,seed=seed,status='ok')
    if n<min_n: return dict(out,status='insufficient pairs')
    a-=a.mean();b-=b.mean();den=np.linalg.norm(a)*np.linalg.norm(b)
    if not den: return dict(out,status='constant variable')
    rho=float(np.clip(a@b/den,-1,1)); limit=abs(rho)-1e-12; rng=np.random.default_rng(seed); e=0
    # Mesmo esquema de sorteio e lotes do notebook matriz original.
    for start in range(0,B,1000):
        size = min(1000, B-start)
        if sampler == 'sort_random':
            indices = np.argsort(rng.random((size, n)), axis=1)
        else:
            indices = np.array([rng.permutation(n) for _ in range(size)])
        e+=int(np.count_nonzero(np.abs(b[indices]@a/den)>=limit))
    exact=np.nan
    if exact_small and n<=8:
        ix=_permutation_indices(n);exact=np.count_nonzero(np.abs(b[ix]@a/den)>=limit)/len(ix)
    return dict(out,rho=rho,p=(e+1)/(B+1),p_exact=exact,extreme=e)


def matrix(df,variables=VARIABLES,group_col='Slope',legacy=False):
    """Matriz X×Wr. legacy=True audita os clusters antigos (não usar no artigo)."""
    groups=[('All','Geral',df)]
    if legacy:
        groups += [(f'Cluster {i}',f'Cluster {i}',df[df.Grupo_Cluster.astype(str)==str(i)]) for i in (1,2,3)]
    else:
        groups += [(g,f'Cluster {i}',df[df[group_col]==g]) for i,g in enumerate(GROUPS[1:],1)]
    rows=[]
    for v in variables:
        for label,seed_label,d in groups:
            seed=SP_SEED+zlib.crc32(f'{v}|{seed_label}'.encode('utf-8'))
            x=d['Ict_original'] if legacy and v=='Ict' else d[v]
            rows.append(dict(variable=v,group=label,**correlation(x,d.Wr,seed=seed,exact_small=not legacy)))
    out=pd.DataFrame(rows);out['q_BH']=adjust_p(out.p);out['p_Holm']=adjust_p(out.p,'Holm')
    out['p_preferred']=out.p_exact.fillna(out.p)
    out['q_BH_preferred']=adjust_p(out.p_preferred)
    return out


def pair_analysis(df,x='X',y='Y',groups=None,B=PAIR_B,seed=SP_SEED):
    """Análise de qualquer par; grupos opcionais por IDs, sem duplicar X/Y.

    n≥3 como no notebook de duas variáveis. Usa p exato até 8 e MC acima disso.
    Grupos podem sobrepor-se (exploratórios); valida todos os IDs.
    """
    if df.Ponte.duplicated().any(): raise ValueError('IDs duplicados.')
    subsets={'All':df}
    for name,ids in (groups or {}).items():
        ids=list(ids)
        if name=='All' or len(ids)!=len(set(ids)) or not set(ids)<=set(df.Ponte):
            raise ValueError(f'Grupo inválido: {name}')
        subsets[name]=df[df.Ponte.isin(ids)]
    rows=[]
    for index,(name,d) in enumerate(subsets.items()):
        # Modo genérico preserva o protocolo original de sorteio por permutation.
        r = correlation(d[x], d[y], B=B, seed=seed+index, min_n=3,
                        sampler='permutation')
        rows.append(dict(group=name,**r))
    out=pd.DataFrame(rows);out['p_used']=out.p_exact.fillna(out.p);return out
