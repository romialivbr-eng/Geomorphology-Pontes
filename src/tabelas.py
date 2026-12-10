"""Tables displayed by the two notebooks."""
import pandas as pd
from .config import VARIABLES, GROUPS


def kw_summary(result):
    return result['summary'].set_index('Class').round(4)


def sp_matrix(result):
    out = result.pivot(index='variable', columns='group', values=['rho','p'])
    columns = pd.MultiIndex.from_product([GROUPS, ['rho','p']], names=['Sample','Metric'])
    out = out.swaplevel(axis=1).reindex(index=result.variable.drop_duplicates().tolist(), columns=columns)
    out.index = out.index.map(VARIABLES)
    out.index.name = 'Indicator'
    return out.round(4)
