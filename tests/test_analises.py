import unittest
import numpy as np
from scipy.stats import kruskal, spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from src.dados import load_bridges, permutation_order
from src.validacao import validate_study
from src.kruskal import run_kw
from src.spearman import matrix, correlation
from src.tabelas import sp_matrix
from src.visualizacoes import boxplot, hydraulic_panels, scatter_panels, strong_correlations, reference_widths

class StudyTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data=load_bridges()
        cls.kw=run_kw(permutation_order(cls.data))
        cls.sp=matrix(cls.data)

    def test_dataset(self):
        self.assertEqual(validate_study(self.data), {'N':24,'paired':18})
        self.assertEqual(self.data.Code.nunique(),24)

    def test_definitions(self):
        d=self.data
        np.testing.assert_allclose(d.Wr,d.Wpost/d.Wref_pre)
        np.testing.assert_allclose(d.Ict,d.b/d.Wref_pre)
        np.testing.assert_allclose(d.IC,d.Wflow/d.Wref_pre)
        np.testing.assert_allclose(d.Aw,d.Wr/d.Wr_ref,equal_nan=True)
        self.assertEqual(int((d.Aw>1).sum()),16)

    def test_kruskal(self):
        d=self.data; r=self.kw
        self.assertAlmostEqual(r['H'],kruskal(*[d.loc[d.Slope_class==g,'Wr'] for g in ['Low','Medium','High']]).statistic)
        self.assertEqual(r['B'],49999)
        self.assertEqual(r['p'],(r['extreme']+1)/(r['B']+1))

    def test_spearman(self):
        self.assertEqual(len(self.sp),32)
        self.assertEqual(set(self.sp.response),{'Wr'})
        for r in self.sp.itertuples():
            d=self.data if r.group=='All' else self.data[self.data.Slope_class==r.group]
            self.assertAlmostEqual(r.rho,spearmanr(d[r.variable],d.Wr).statistic)
            self.assertEqual(r.p,(r.extreme+1)/(r.B+1))
        self.assertEqual(sp_matrix(self.sp).shape,(8,8))

    def test_permutation_repeatability(self):
        x=[1,2,3,4,5]; y=[1,2,5,3,4]
        self.assertEqual(correlation(x,y,B=99,seed=42),correlation(x,y,B=99,seed=42))

    def test_boxplots(self):
        fig=boxplot(self.data); ax=fig.axes[0]
        self.assertEqual(sum(len(c.get_offsets()) for c in ax.collections),24)
        self.assertEqual(ax.get_title(),'')
        plt.close(fig)

    def test_width_scatter(self):
        import json
        from pathlib import Path
        import pandas as pd
        notebook = json.loads((Path(__file__).resolve().parents[1] / 'kruskal_wallis.ipynb').read_text())
        cell = ''.join(notebook['cells'][-1]['source'])
        shown=[]
        saved=[]
        exec(cell, {'dados':self.data, 'plt':plt, 'pd':pd,
                    'save':lambda fig,name:saved.append((fig,name)),
                    'display':shown.append})
        fig, name = saved[0]
        self.assertEqual(name,'b_vs_Leq')
        self.assertIs(shown[0],fig)
        self.assertAlmostEqual(shown[1].rho.iloc[0],spearmanr(self.data.Wref_pre,self.data.b).statistic,places=6)
        ax=fig.axes[0]
        self.assertEqual(ax.get_xlabel(),r'$L_{eq}$ (m)')
        self.assertEqual(ax.get_ylabel(),r'$b$ (m)')
        self.assertEqual(len(ax.collections),3)
        self.assertEqual(len(ax.patches),0)
        self.assertEqual(len(ax.containers),0)
        self.assertEqual(ax.get_title(),'')
        for collection,group in zip(ax.collections,('Low','Medium','High')):
            expected=self.data.loc[self.data.Slope_class==group,['Wref_pre','b']]
            np.testing.assert_allclose(collection.get_offsets(),expected.to_numpy())
        self.assertEqual(len(ax.lines),0)
        plt.close(fig)

    def test_scatter(self):
        for fig,n in [(hydraulic_panels(self.data,self.sp),2),(scatter_panels(self.data,self.sp),len(strong_correlations(self.sp)))]:
            self.assertEqual(len(fig.axes),n)
            for ax in fig.axes:
                self.assertEqual(sum(len(c.get_offsets()) for c in ax.collections),24)
            plt.close(fig)

    def test_reference_widths(self):
        fig=reference_widths(self.data); ax=fig.axes[0]
        self.assertEqual(len(ax.patches),36)
        self.assertEqual(set(t.get_text() for t in ax.get_yticklabels()),set(self.data.dropna(subset=['Wref_post']).Code))
        plt.close(fig)

if __name__=='__main__': unittest.main()
