"""Two-sided Spearman permutation tests for Table 3."""
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from .config import SP_B, SP_SEEDS, GROUPS, VARIABLES, RESPONSES


def correlation(x, y, *, B=SP_B, seed=2026):
    """Average ranks, two-sided Monte Carlo p with the plus-one correction."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    if x.shape != y.shape or x.ndim != 1 or B < 1:
        raise ValueError('Invalid pairs or permutation count')
    if not np.isfinite(x).all() or not np.isfinite(y).all() or len(x) < 4:
        raise ValueError('At least four finite pairs required')
    a, b = rankdata(x), rankdata(y)
    a -= a.mean(); b -= b.mean()
    den = np.linalg.norm(a) * np.linalg.norm(b)
    if not den:
        raise ValueError('Constant variable')
    rho = float(np.clip(a @ b / den, -1, 1))
    rng = np.random.default_rng(seed)
    extreme = 0
    for start in range(0, B, 1000):
        size = min(1000, B-start)
        indices = np.argsort(rng.random((size, len(a))), axis=1)
        extreme += int(np.count_nonzero(np.abs(b[indices] @ a / den) >= abs(rho)-1e-12))
    return dict(n=len(a), rho=rho, p=(extreme+1)/(B+1), B=B, seed=seed, extreme=extreme)


def matrix(df, *, response="Wr"):
    """The same eight indicators for either width ratio."""
    if response not in RESPONSES:
        raise ValueError(f"Unknown response: {response}")
    rows = []
    for v in VARIABLES:
        for i, group in enumerate(GROUPS):
            d = df if group == 'All' else df[df.Slope_class == group]
            rows.append(dict(response=response, variable=v, group=group,
                             **correlation(d[v], d[response], seed=SP_SEEDS[v][i])))
    return pd.DataFrame(rows)
