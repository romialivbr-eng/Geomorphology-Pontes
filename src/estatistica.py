"""Pequenas funções comuns de inferência."""
import numpy as np


def adjust_p(values, method='BH'):
    """Benjamini–Hochberg ou Holm; exclui NaN da família e restaura posições."""
    p = np.asarray(values,dtype=float)
    if method not in ('BH','Holm'):
        raise ValueError('Método deve ser BH ou Holm.')
    valid = np.isfinite(p)
    if ((p[valid]<0)|(p[valid]>1)).any():
        raise ValueError('p fora de [0,1].')
    idx=np.flatnonzero(valid); order=idx[np.argsort(p[idx],kind='stable')]; m=len(order)
    out=np.full(p.shape,np.nan)
    if m:
        rank=np.arange(1,m+1)
        raw=p[order]*m/rank if method=='BH' else p[order]*(m-rank+1)
        adj=np.minimum.accumulate(raw[::-1])[::-1] if method=='BH' else np.maximum.accumulate(raw)
        out[order]=np.clip(adj,0,1)
    return out
