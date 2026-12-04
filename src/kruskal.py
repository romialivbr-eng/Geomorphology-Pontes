"""Kruskal–Wallis por postos médios, permutação e pós-teste condicional."""
import numpy as np
import pandas as pd
from scipy.stats import rankdata, kruskal, chi2, norm
from itertools import combinations
from .config import KW_B, KW_SEED, ALPHA
from .estatistica import adjust_p


def _h(ranks, sizes, c):
    n=len(ranks); sums=np.add.reduceat(ranks,np.r_[0,np.cumsum(sizes)[:-1]])
    return max(0.,(12*np.sum(sums**2/sizes)/(n*(n+1))-3*(n+1))/c)


def run_kw(df, group_col, labels, B=KW_B, seed=KW_SEED):
    """Exclui apenas pares Wr/grupo ausentes; mantém ordem, tamanhos e empates."""
    d=df[['Wr',group_col]].dropna(); n=len(d); k=len(labels)
    if B<1 or k<2 or not d[group_col].isin(labels).all():
        raise ValueError('Configuração inválida de grupos/permutações.')
    w=d.Wr.to_numpy(float); g=d[group_col].to_numpy(); r=rankdata(w)
    if not np.isfinite(w).all(): raise ValueError('Wr não finito.')
    sizes=np.array([(g==label).sum() for label in labels]);
    if np.any(sizes==0) or n<=k: raise ValueError('Grupos vazios ou N insuficiente.')
    counts=np.unique(w,return_counts=True)[1]; c=1-sum(int(t)**3-int(t) for t in counts)/(n**3-n)
    if c<=0: raise ValueError('Todos os valores de Wr são iguais.')
    sums=np.array([r[g==label].sum() for label in labels]); raw=12*np.sum(sums**2/sizes)/(n*(n+1))-3*(n+1); h=max(0.,raw/c)
    assert np.isclose(h,kruskal(*[w[g==label] for label in labels]).statistic,atol=1e-12)
    rng=np.random.default_rng(seed)
    # Mesmo gerador e permutação por sorteio do código original. Lotes só aceleram H.
    extreme=0
    for start in range(0,B,2000):
        batch=np.array([rng.permutation(r) for _ in range(min(2000,B-start))])
        R=np.add.reduceat(batch,np.r_[0,np.cumsum(sizes)[:-1]],axis=1)
        hp=(12*np.sum(R**2/sizes,axis=1)/(n*(n+1))-3*(n+1))/c
        extreme+=int(np.count_nonzero(hp>=h-1e-12))
    p=(extreme+1)/(B+1)
    summary=[]
    for label,size,R in zip(labels,sizes,sums):
        v=w[g==label]; q1,med,q3=np.quantile(v,[.25,.5,.75]);
        summary.append({'Class':label,'n':size,'Min':v.min(),'Q1':q1,'Median':med,'Q3':q3,'IQR':q3-q1,'Max':v.max(),'Rank sum':R})
    return dict(H=h,H_raw=raw,C=c,n=n,k=k,df=k-1,excluded=len(df)-n,p=p,p_chi2=chi2.sf(h,k-1),B=B,seed=seed,extreme=extreme,
                mc_se=np.sqrt(p*(1-p)/B),eta2_H=max(0.,(h-k+1)/(n-k)),summary=pd.DataFrame(summary),ranks=r,groups=g,values=w)


def dunn_if_significant(result, alpha=ALPHA):
    """Dunn bilateral por postos globais e correção Holm, somente se omnibus p<alpha."""
    if result['p']>=alpha: return None
    n=result['n']; variance=n*(n+1)/12*result['C']; rows=[]
    for a,b in combinations(result['summary'].to_dict('records'),2):
        z=(a['Rank sum']/a['n']-b['Rank sum']/b['n'])/np.sqrt(variance*(1/a['n']+1/b['n']))
        rows.append({'A':a['Class'],'B':b['Class'],'z':z,'p':2*norm.sf(abs(z))})
    out=pd.DataFrame(rows);out['p Holm']=adjust_p(out.p,'Holm');return out
