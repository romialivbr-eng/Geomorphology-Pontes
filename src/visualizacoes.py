"""Figuras acadêmicas em inglês, exibidas inline (não grava PNG/SVG)."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter, MultipleLocator
from scipy.stats import theilslopes
from .config import COLORS, MARKERS, SLOPE, AXIS_LABELS


def style():
    """Estilo comum, fundo branco, paleta acessível e símbolos distintos."""
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.labelsize':10,
        'axes.titlesize':10,'axes.linewidth':.8,'xtick.direction':'out','ytick.direction':'out',
        'figure.dpi':150,'figure.facecolor':'white','axes.facecolor':'white','svg.fonttype':'none',
        'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})


def _base(ax):
    ax.axhline(1,color='gray',linestyle=':',linewidth=.65,alpha=.65,zorder=0)
    ax.set_ylabel(r'Width ratio ($W_r$)');ax.tick_params(length=3,width=.8)
    ax.margins(x=.07,y=.13)


def boxplot(result, labels, xlabel):
    """Boxplot de Tukey em cinza; círculo vazio identifica outlier."""
    style()
    fig, ax = plt.subplots(figsize=(5.5, 4.4), layout='constrained')
    values = [result['values'][result['groups'] == g] for g in labels]
    positions = np.arange(1, len(labels) + 1)
    ax.boxplot(values, positions=positions, widths=.46, whis=1.5,
        patch_artist=True, showfliers=True, showmeans=False,
        boxprops={'facecolor': '#D3D3D3', 'edgecolor': 'black', 'linewidth': 1.1},
        medianprops={'color': 'black', 'linewidth': 1.5},
        whiskerprops={'color': 'black', 'linestyle': '--', 'linewidth': 1.0},
        capprops={'color': 'black', 'linewidth': 1.0},
        flierprops={'marker': 'o', 'markerfacecolor': 'none',
                    'markeredgecolor': 'black', 'markeredgewidth': 1.0,
                    'markersize': 6, 'linestyle': 'none'})
    ax.spines[['top', 'right']].set_visible(True)
    ax.set_xticks(positions, labels)
    ax.set(xlabel=xlabel, ylabel='Width ratio (Wr)',
           ylim=(min(.84, min(map(np.min, values))-.1), max(5.25, max(map(np.max, values))+.18)))
    ax.yaxis.set_major_locator(MultipleLocator(.5))
    ax.tick_params(length=4, width=.8)
    outlier = Line2D([], [], marker='o', linestyle='none', color='black',
                     markerfacecolor='none', markersize=6, label='Outlier')
    ax.legend(handles=[outlier], loc='upper left', frameon=False, fontsize=9,
              handletextpad=.4)
    return fig


def _legend(fig):
    handles=[Line2D([0],[0],marker=MARKERS[g],linestyle='none',markerfacecolor=COLORS[g],
                    markeredgecolor='black',markeredgewidth=.25,markersize=5,label=f'{g}-gradient') for g in SLOPE]
    fig.legend(handles=handles,loc='lower center',ncol=3,frameon=False,bbox_to_anchor=(.5,.015),fontsize=9,columnspacing=1.8,handletextpad=.4)


def scatter_panels(df,result,panels):
    """Cada painel contém (variável, classe destacada ou None, eixo log). Ajustes Theil–Sen.

    Na figura principal, todos os eixos são lineares. Se logx for True, o ajuste usa log10(X).
    Todos os pontos permanecem visíveis, inclusive outras classes (mais claras).
    """
    style();fig,axes=plt.subplots(2,2,figsize=(8.5,7.55),sharey=True,squeeze=False)
    for i,(ax,(v,highlight,logx)) in enumerate(zip(axes.flat,panels)):
        data=df.dropna(subset=[v,'Wr','Slope']);_base(ax)
        if logx:
            if (data[v]<=0).any(): raise ValueError('Escala log exige X positivo.')
            ax.set_xscale('log');ax.xaxis.set_major_locator(FixedLocator([1,2,5,10,20,50]));ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:g}'));ax.xaxis.set_minor_formatter(NullFormatter())
        for g in SLOPE:
            d=data[data.Slope==g];ax.scatter(d[v],d.Wr,marker=MARKERS[g],s=28,alpha=.88 if highlight in (None,g) else .38,
                facecolors=COLORS[g],edgecolors='black',linewidth=.25,zorder=3)
        if highlight:
            d=data[data.Slope==highlight]; x=d[v].to_numpy();y=d.Wr.to_numpy()
            if len(x)>=3 and np.unique(x).size>1:
                transformed=np.log10(x) if logx else x; fit=theilslopes(y,transformed,method='separate');
                xx=np.geomspace(x.min(),x.max(),100) if logx else np.linspace(x.min(),x.max(),100)
                yy = fit.intercept + fit.slope * (np.log10(xx) if logx else xx)
                ax.plot(xx, yy, color=COLORS[highlight], ls='--', dashes=(4,3), lw=1.0, alpha=.8, zorder=2)
        if v=='Ict': ax.axvline(1,color='gray',ls=':',lw=.65,alpha=.65,zorder=0)
        ax.set_xlabel(AXIS_LABELS[v]); ax.set_title(f'({chr(97+i)})',loc='left',fontweight='bold',fontsize=11,pad=5)
        ax.margins(x=.06)
        if not logx:
            step = {'prof_m':2,'Ic':10,'Ict':.5,'SI_pre':.2}.get(v)
            if step is not None: ax.xaxis.set_major_locator(MultipleLocator(step))
            if v == 'SI_pre': ax.set_xlim(min(.995,data[v].min()-.02),max(1.9,data[v].max()+.02))
        if i%2: ax.set_ylabel('')
    axes[0, 0].set_ylim(min(.8,float(df.Wr.min())-.1), max(5.5,float(df.Wr.max())+.15))
    axes[0, 0].yaxis.set_major_locator(MultipleLocator(1))
    _legend(fig);fig.tight_layout(rect=(0,.065,1,1),w_pad=2.1,h_pad=2.0);return fig


def pair_plot(df,x,y,groups=None,xlabel=None,ylabel=None):
    """Gráfico reutilizável do modo de duas variáveis, sem duplicar dados nos arquivos."""
    style();fig,ax=plt.subplots(figsize=(6,4),layout='constrained');d=df.dropna(subset=[x,y])
    ax.scatter(d[x],d[y],c='#A0A0A0' if groups else COLORS['Low'],s=32,label='All')
    for i,(name,ids) in enumerate((groups or {}).items()):
        g=d[d.Ponte.isin(ids)];ax.scatter(g[x],g[y],s=38,marker=('o','s','^','D')[i%4],label=name)
    if groups: ax.legend(frameon=False)
    ax.set(xlabel=xlabel or x,ylabel=ylabel or y);return fig
