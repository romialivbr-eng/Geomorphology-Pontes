"""Publication figures for the two width ratios and supplementary relationships."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator
from scipy.stats import theilslopes
from .config import COLORS, MARKERS, SLOPE, AXIS_LABELS, RESPONSES, RESPONSE_LABELS, HYDRAULIC_VARIABLES, MIN_RHO, GROUPS, CONTEXT_ALPHA


def style():
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.labelsize':10,
        'axes.titlesize':10,'axes.linewidth':.8,'xtick.direction':'out','ytick.direction':'out',
        'figure.dpi':150,'figure.facecolor':'white','axes.facecolor':'white','svg.fonttype':'none',
        'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})


def _base(ax, response):
    ax.axhline(1, color='gray', linestyle=':', linewidth=.8, zorder=0)
    ax.set_ylabel(RESPONSE_LABELS[response]); ax.tick_params(length=3, width=.8)
    ax.margins(x=.07, y=.13)


def boxplot(df, results):
    """Two Tukey boxplots, with each observation shown once (horizontal offsets only)."""
    style()
    fig, axes = plt.subplots(1, 2, figsize=(9, 4.4), sharey=True, layout='constrained')
    positions = np.arange(1, len(SLOPE)+1)
    for i, (ax, response) in enumerate(zip(axes, RESPONSES)):
        values = [df.loc[df.Slope_class==g, response].to_numpy() for g in SLOPE]
        ax.boxplot(values, positions=positions, widths=.48, whis=1.5,
            patch_artist=True, showfliers=False, showmeans=False,
            boxprops={'facecolor':'#E4E4E4','edgecolor':'black','linewidth':1},
            medianprops={'color':'black','linewidth':1.5},
            whiskerprops={'color':'black','linestyle':'--','linewidth':1},
            capprops={'color':'black','linewidth':1})
        for pos, group in zip(positions, SLOPE):
            d = df.loc[df.Slope_class==group].sort_values([response,'Bridge'])
            # Deterministic offsets; y values are never changed.
            x = pos + np.random.default_rng(42+int(pos)).permutation(np.linspace(-.17,.17,len(d)))
            ax.scatter(x, d[response], marker=MARKERS[group], s=29, color=COLORS[group],
                       edgecolor='black', linewidth=.3, alpha=.88, zorder=3)
        _base(ax,response)
        ax.spines[['top','right']].set_visible(True)
        ax.set_xticks(positions, [f'{g}\n(n={len(v)})' for g,v in zip(SLOPE, values)])
        ax.set_xlabel('Catchment slope class')
        r=results[response]
        ax.set_title(f'({chr(97+i)})',loc='left',fontweight='bold')
        ax.set_title(f'H = {r["H"]:.3f}; p = {r["p"]:.4f}',loc='right',fontsize=9)
        ax.yaxis.set_major_locator(MultipleLocator(1))
    axes[0].set_ylim(min(.5, df[list(RESPONSES)].min().min()-.15), df[list(RESPONSES)].max().max()+.45)
    return fig


def _legend(fig):
    handles=[Line2D([0],[0],marker=MARKERS[g],linestyle='none',markerfacecolor=COLORS[g],
                    markeredgecolor='black',markeredgewidth=.25,markersize=6,label=f'{g}-gradient') for g in SLOPE]
    fig.legend(handles=handles,loc='lower center',ncol=3,frameon=False,bbox_to_anchor=(.5,.008),fontsize=9)


def _fit(ax, d, v, response, color, log_axis=False):
    x=d[v].to_numpy(); y=d[response].to_numpy()
    if len(x)>=3 and np.unique(x).size>1:
        fit=theilslopes(y,x,method='separate')
        xx=np.geomspace(x.min(),x.max(),150) if log_axis else np.linspace(x.min(),x.max(),100)
        ax.plot(xx, fit.intercept+fit.slope*xx, color=color, ls='--', lw=1.15, alpha=.85,zorder=2)


def hydraulic_panels(df, results):
    """Supplementary 2 × 2 hydraulic panels; x axis logarithmic, fits on untransformed data."""
    style(); fig, axes=plt.subplots(2,2,figsize=(9,7.7),sharey=True,sharex='col')
    for i, (response,v) in enumerate((r,v) for r in RESPONSES for v in HYDRAULIC_VARIABLES):
        ax=axes.flat[i]; _base(ax,response); ax.set_xscale('log')
        for g in SLOPE:
            d=df[df.Slope_class==g]
            ax.scatter(d[v],d[response],marker=MARKERS[g],s=30,alpha=.9,
                       color=COLORS[g],edgecolor='black',linewidth=.3,zorder=3)
            _fit(ax,d,v,response,COLORS[g],log_axis=True)
        row=results[(results.response==response)&(results.variable==v)&(results.group=='All')].iloc[0]
        ax.text(.03,.97,rf'All sites: $\rho$ = {row.rho:.3f}; p = {row.p:.4f}',
                transform=ax.transAxes,va='top',ha='left',fontsize=9,
                bbox=dict(facecolor='white',edgecolor='none',alpha=.9,pad=2))
        ax.set_title(f'({chr(97+i)})',loc='left',fontweight='bold')
        if i>=2: ax.set_xlabel(AXIS_LABELS[v])
        if i%2: ax.set_ylabel('')
    fit_min = min(np.min(line.get_ydata()) for ax in axes.flat for line in ax.lines)
    axes[0,0].set_ylim(min(.4,df[list(RESPONSES)].min().min()-.2,fit_min-.08),df[list(RESPONSES)].max().max()+.8)
    axes[0,0].yaxis.set_major_locator(MultipleLocator(1))
    _legend(fig); fig.tight_layout(rect=(0,.05,1,1)); return fig


def strong_correlations(results, min_rho=MIN_RHO):
    """Select all response/predictor/sample combinations by absolute Spearman rho."""
    if not 0 <= min_rho <= 1:
        raise ValueError('min_rho must be between 0 and 1')
    return results.loc[results.rho.abs() >= min_rho].copy()


def scatter_panels(df, results, min_rho=MIN_RHO):
    """Exploratory panels for strong associations; all sites are shown, with the selected sample highlighted."""
    style()
    selected = strong_correlations(results, min_rho)
    if selected.empty:
        fig = plt.figure(figsize=(7, 2))
        fig.text(.5, .5, f'No associations with |ρ| ≥ {min_rho:.2f}', ha='center')
        return fig
    n = len(selected)
    cols = min(2, n)
    rows = (n + cols - 1) // cols
    fig, axes = plt.subplots(rows, cols, figsize=(4.6*cols, 3.25*rows),
                             squeeze=False, layout='constrained')
    for i, (ax, row) in enumerate(zip(axes.flat, selected.itertuples())):
        response, v, group = row.response, row.variable, row.group
        _base(ax, response)
        d = df if group == 'All' else df[df.Slope_class == group]
        log_axis = v in ('Omega', 'omega_pre', 'omega_post') and (df[v] > 0).all()
        if log_axis:
            ax.set_xscale('log')
        for g in SLOPE:
            subset = df[df.Slope_class == g]
            highlight = group == 'All' or g == group
            ax.scatter(subset[v], subset[response], marker=MARKERS[g], s=32,
                       color=COLORS[g], edgecolor='black', linewidth=.3,
                       alpha=1.0 if highlight else CONTEXT_ALPHA,
                       zorder=4 if highlight else 1)
        _fit(ax, d, v, response, COLORS.get(group, '#333333'), log_axis=log_axis)
        ax.set_xlabel(AXIS_LABELS[v])
        ax.set_title(f'({chr(97+i)})', loc='left', fontweight='bold')
        ax.set_title(f'{group} (n={len(d)})', loc='right', fontsize=9)
        ax.text(.03,.97,rf'$\rho$ = {row.rho:.3f}; p = {row.p:.4f}',
                transform=ax.transAxes, va='top', ha='left', fontsize=9,
                bbox=dict(facecolor='white',edgecolor='none',alpha=.9,pad=2))
    for ax in list(axes.flat)[n:]:
        fig.delaxes(ax)
    fig.get_layout_engine().set(rect=(0, .045, 1, .955))
    _legend(fig)
    return fig


def supplementary_panels(df):
    """Original four contextual Wr relationships, retained as supplementary material."""
    panels=[('hf','Low'),('IC','Medium'),('Ict','Medium'),('SI','High')]
    style(); fig,axes=plt.subplots(2,2,figsize=(8.5,7.55),sharey=True)
    for i,(ax,(v,highlight)) in enumerate(zip(axes.flat,panels)):
        _base(ax,'Wr')
        for g in SLOPE:
            d=df[df.Slope_class==g]
            ax.scatter(d[v],d.Wr,marker=MARKERS[g],s=28,alpha=.88 if g==highlight else .38,
                       color=COLORS[g],edgecolor='black',linewidth=.25,zorder=3)
        _fit(ax,df[df.Slope_class==highlight],v,'Wr',COLORS[highlight])
        if v=='Ict': ax.axvline(1,color='gray',ls=':',lw=.65)
        ax.set_xlabel(AXIS_LABELS[v]); ax.set_title(f'({chr(97+i)})',loc='left',fontweight='bold')
        ax.xaxis.set_major_locator(MultipleLocator({'hf':2,'IC':10,'Ict':.5,'SI':.2}[v]))
        if i%2: ax.set_ylabel('')
    fit_min = min(np.min(line.get_ydata()) for ax in axes.flat for line in ax.lines if np.all(np.isfinite(line.get_ydata())))
    axes[0,0].set_ylim(min(.8,fit_min-.08),5.5); axes[0,0].yaxis.set_major_locator(MultipleLocator(1))
    _legend(fig); fig.tight_layout(rect=(0,.05,1,1)); return fig
