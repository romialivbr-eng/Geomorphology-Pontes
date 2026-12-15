"""Plotting functions."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import theilslopes
from .config import COLORS, MARKERS, SLOPE, AXIS_LABELS, MIN_RHO, CONTEXT_ALPHA


def style():
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.labelsize':10,
        'axes.linewidth':.8,'xtick.direction':'out','ytick.direction':'out',
        'figure.dpi':150,'figure.facecolor':'white','axes.facecolor':'white','svg.fonttype':'none',
        'axes.spines.top':False,'axes.spines.right':False})


def save(fig, name, directory='outputs'):
    from pathlib import Path
    directory = Path(directory)
    directory.mkdir(exist_ok=True, parents=True)
    for extension in ('png','svg'):
        fig.savefig(directory / f'{name}.{extension}', dpi=300, bbox_inches='tight')


def _boxes(ax, values, positions, width=.48, color='#E4E4E4'):
    ax.boxplot(values, positions=positions, widths=width, whis=1.5, patch_artist=True,
               showfliers=False, boxprops=dict(facecolor=color,edgecolor='black',linewidth=1),
               medianprops=dict(color='black',linewidth=1.5),
               whiskerprops=dict(color='black',linestyle='--'),capprops=dict(color='black'))


def _points(ax, values, position, group, width=.17, color=None, marker=None):
    x = position + np.random.default_rng(42+int(position*10)).permutation(np.linspace(-width,width,len(values)))
    ax.scatter(x,values,marker=marker or MARKERS[group],s=30,color=color or COLORS[group],
               edgecolor='black',linewidth=.3,alpha=.88,zorder=3)


def boxplot(df):
    style(); fig, ax = plt.subplots(figsize=(5.2,4.3),layout='constrained')
    pos=np.arange(1,4)
    values=[df.loc[df.Slope_class==g,'Wr'].to_numpy() for g in SLOPE]
    _boxes(ax,values,pos)
    for p,g,v in zip(pos,SLOPE,values): _points(ax,v,p,g)
    ax.axhline(1,color='gray',ls=':',lw=.8,zorder=0)
    ax.set_xticks(pos,[f'{g}\n(n={len(v)})' for g,v in zip(SLOPE,values)])
    ax.set(xlabel='Catchment slope class',ylabel=r'$W_r$')
    ax.spines[['top','right']].set_visible(True)
    return fig


def _legend(fig):
    handles=[Line2D([0],[0],marker=MARKERS[g],ls='none',markerfacecolor=COLORS[g],
                    markeredgecolor='black',markeredgewidth=.3,markersize=6,label=g) for g in SLOPE]
    fig.legend(handles=handles,loc='lower center',ncol=3,frameon=False,bbox_to_anchor=(.5,.005))


def _scatter(ax,df,variable,group):
    log_axis=variable in ('Omega','omega_pre','omega_post')
    if log_axis: ax.set_xscale('log')
    ax.axhline(1,color='gray',ls=':',lw=.8,zorder=0)
    for g in SLOPE:
        d=df[df.Slope_class==g]; highlight=group=='All' or g==group
        ax.scatter(d[variable],d.Wr,marker=MARKERS[g],s=32,color=COLORS[g],edgecolor='black',
                   linewidth=.3,alpha=1 if highlight else CONTEXT_ALPHA,zorder=4 if highlight else 1)
    # Theil–Sen on original values; plot positive fitted values only.
    d=df if group=='All' else df[df.Slope_class==group]
    x=d[variable].to_numpy(); y=d.Wr.to_numpy()
    if np.unique(x).size>1:
        fit=theilslopes(y,x,method='separate')
        xx=np.geomspace(x.min(),x.max(),200) if log_axis else np.linspace(x.min(),x.max(),200)
        yy=fit.intercept+fit.slope*xx
        ax.plot(xx,np.where(yy>0,yy,np.nan),color=COLORS.get(group,'#333333'),ls='--',lw=1.2,zorder=2)
    ax.set(xlabel=AXIS_LABELS[variable],ylabel=r'$W_r$')
    ax.set_ylim(0, max(ax.get_ylim()[1], df.Wr.max()*1.18))


def strong_correlations(results,min_rho=MIN_RHO):
    if not 0<=min_rho<=1: raise ValueError('Invalid rho threshold')
    return results.loc[results.rho.abs()>=min_rho].copy()


def _panels(df,rows):
    style(); n=len(rows)
    if not n:
        fig,ax=plt.subplots(figsize=(5,2)); ax.axis('off'); ax.text(.5,.5,'No strong correlations',ha='center'); return fig
    cols=min(n,2); nr=(n+cols-1)//cols
    fig,axes=plt.subplots(nr,cols,figsize=(4.8*cols,3.5*nr),squeeze=False)
    for ax,row in zip(axes.flat,rows.itertuples()):
        _scatter(ax,df,row.variable,row.group)
        ax.set_title(f'{row.group} (n={row.n})',loc='right',fontsize=9)
        ax.text(.03,.97,rf'$\rho$ = {row.rho:.3f}; p = {row.p:.4f}',transform=ax.transAxes,va='top',fontsize=9,
                bbox=dict(facecolor='white',edgecolor='none',alpha=.9,pad=2))
    for ax in list(axes.flat)[n:]: fig.delaxes(ax)
    _legend(fig); fig.tight_layout(rect=(0,.065,1,1)); return fig


def hydraulic_panels(df,results):
    rows=results[(results.group=='All') & results.variable.isin(('Omega','omega_pre'))].set_index('variable').loc[['Omega','omega_pre']].reset_index()
    return _panels(df,rows)


def scatter_panels(df,results,min_rho=MIN_RHO):
    return _panels(df,strong_correlations(results,min_rho))


def reference_widths(df):
    style()
    d=df.dropna(subset=['Wref_post']).copy()
    d['Slope_class']=pd.Categorical(d.Slope_class,categories=SLOPE,ordered=True)
    d=d.sort_values(['Slope_class','Wref_pre'],ascending=[True,False]).reset_index(drop=True)
    fig,ax=plt.subplots(figsize=(7.6,6.4),layout='constrained')
    y=np.arange(len(d)); h=.34
    ax.barh(y-h/2,d.Wref_pre,height=h,color='#64748B',label=r'$W_{ref,pre}$',zorder=3)
    ax.barh(y+h/2,d.Wref_post,height=h,color='#0072B2',label=r'$W_{ref,post}$',zorder=3)
    ax.set_yticks(y,d.Code); ax.invert_yaxis()
    for tick,g in zip(ax.get_yticklabels(),d.Slope_class): tick.set_color(COLORS[g])
    for i in range(1,len(d)):
        if d.Slope_class.iloc[i]!=d.Slope_class.iloc[i-1]: ax.axhline(i-.5,color='#BBBBBB',lw=.8)
    ax.set_xlabel('Width (m)'); ax.grid(axis='x',alpha=.2); ax.set_axisbelow(True)
    ax.legend(loc='lower right',frameon=False)
    return fig
