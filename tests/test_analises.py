"""Regression tests for the two reported statistical analyses."""
import unittest
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, kruskal
from src.config import SLOPE, VARIABLES, GROUPS, SP_SEEDS, SP_B, CONTEXT_ALPHA
from src.dados import load_bridges, fig6_order, classify_slope
from src.validacao import validate_study
from src.kruskal import run_kw
from src.spearman import matrix, correlation
from src.tabelas import sp_matrix
from src.visualizacoes import boxplot, scatter_panels, strong_correlations, hydraulic_panels, supplementary_panels
import matplotlib.pyplot as plt


class Analyses(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.df = load_bridges()
        cls.sp = matrix(cls.df)
        cls.kw = run_kw(fig6_order(cls.df))
        cls.kw_ref = run_kw(fig6_order(cls.df), response="Wpost_Weq")
        cls.sp_ref = matrix(cls.df, response="Wpost_Weq")

    def test_base(self):
        self.assertEqual(list(validate_study(self.df)['classes'].values()), [8,8,8])
        self.assertEqual(set(self.df.columns), set('Bridge Slope_class Sc Abasin Material Wpre Weq Ict SI Sf Qpeak hf Wflow IC Omega omega_pre omega_post Wpost Wr Wpost_Weq'.split()))

    def test_reference_width_ratio(self):
        np.testing.assert_allclose(self.df.Wpost_Weq, self.df.Wpost/self.df.Weq, rtol=0, atol=1e-10)
        bad = self.df.copy()
        bad.loc[0, 'Wpost_Weq'] += 0.1
        with self.assertRaisesRegex(ValueError, 'Wpost_Weq'):
            validate_study(bad)

    def test_boundaries(self):
        self.assertEqual(classify_slope(pd.Series([1.99,2,4,4.01])).tolist(), ['Low','Medium','Medium','High'])

    def test_kruskal(self):
        r = self.kw
        self.assertAlmostEqual(r['H'],4.422691637630668,12)
        self.assertAlmostEqual(r['p'],.10932,10)
        self.assertEqual(r['summary']['Rank sum'].tolist(),[79,134,87])
        self.assertAlmostEqual(r['H'],kruskal(*[self.df.loc[self.df.Slope_class==g,'Wr'] for g in SLOPE]).statistic,12)

    def test_spearman_matrix(self):
        rho=np.array([[.111,.595,-.167,.120],[-.144,-.262,-.071,-.452],[-.026,-.310,-.476,-.048],[-.033,-.286,.214,.048],[-.311,-.286,-.167,-.476],[-.027,-.333,.108,.143],[-.320,-.857,-.386,-.238],[.034,-.238,.874,.548]])
        p=np.array([[.6032,.1261,.7122,.7846],[.5078,.5271,.8825,.2765],[.9041,.4641,.2446,.9335],[.8794,.4906,.6154,.9342],[.1400,.4999,.7103,.2438],[.8976,.4282,.8165,.7567],[.1305,.0125,.3464,.5875],[.8731,.5741,.0076,.1748]])
        np.testing.assert_array_equal(self.sp.rho.to_numpy().reshape(8,4).round(3),rho)
        np.testing.assert_allclose(self.sp.p.to_numpy().reshape(8,4),p,atol=1e-12,rtol=0)
        for row in self.sp.itertuples():
            d=self.df if row.group=='All' else self.df[self.df.Slope_class==row.group]
            self.assertAlmostEqual(row.rho,spearmanr(d[row.variable],d.Wr).statistic,12)
        self.assertEqual((self.sp.p<.05).sum(),2)

    def test_kruskal_reference(self):
        r = self.kw_ref
        self.assertAlmostEqual(r['H'], 6.755, 12)
        self.assertAlmostEqual(r['p'], .02764, 10)
        self.assertEqual(r['summary']['Rank sum'].tolist(), [89,141,70])
        self.assertAlmostEqual(r['H'], kruskal(*[self.df.loc[self.df.Slope_class==g,'Wpost_Weq'] for g in SLOPE]).statistic, 12)

    def test_spearman_reference(self):
        self.assertEqual(len(self.sp_ref), 32)
        self.assertEqual(self.sp_ref.variable.unique().tolist(), list(VARIABLES))
        self.assertEqual(list(zip(self.sp_ref.variable, self.sp_ref.group)),
                         [(v, g) for v in VARIABLES for g in GROUPS])
        rho = np.array([[-.078,.881,-.286,.012], [.009,.333,-.595,-.024],
                        [.552,.310,.452,.571], [-.286,-.095,-.095,-.571],
                        [-.488,-.095,-.167,-.857], [-.171,-.238,.204,-.429],
                        [-.196,-.952,-.313,-.643], [-.190,-.524,.659,.333]])
        p = np.array([[.7148,.0076,.5116,.9897], [.9710,.4192,.1321,.9788],
                      [.0069,.4602,.2670,.1451], [.1747,.8400,.8382,.1528],
                      [.0162,.8383,.7020,.0096], [.4120,.5815,.6402,.3026],
                      [.3556,.0013,.4423,.0905], [.3720,.1882,.0909,.4290]])
        np.testing.assert_array_equal(self.sp_ref.rho.to_numpy().reshape(8,4).round(3), rho)
        np.testing.assert_allclose(self.sp_ref.p.to_numpy().reshape(8,4), p, rtol=0, atol=1e-12)
        for row in self.sp_ref.itertuples():
            d = self.df if row.group=='All' else self.df[self.df.Slope_class==row.group]
            self.assertAlmostEqual(row.rho, spearmanr(d[row.variable], d.Wpost_Weq).statistic, 12)
            self.assertEqual(row.n, len(d))
            self.assertEqual(row.B, SP_B)
            self.assertEqual(row.seed, SP_SEEDS[row.variable][GROUPS.index(row.group)])
        self.assertEqual(sp_matrix(self.sp_ref).shape, (8,8))
        self.assertEqual((self.sp_ref.p < .05).sum(), 5)

    def test_plot_data(self):
        results = {'Wr': self.kw, 'Wpost_Weq': self.kw_ref}
        f = boxplot(self.df, results)
        try:
            self.assertEqual(len(f.axes), 2)
            for ax, response in zip(f.axes, results):
                for points, g in zip(ax.collections, SLOPE):
                    np.testing.assert_allclose(np.sort(points.get_offsets()[:,1]), np.sort(self.df.loc[self.df.Slope_class==g,response]))
                self.assertEqual(sum(len(c.get_offsets()) for c in ax.collections), 24)
                self.assertEqual(len(ax.texts), 0)
        finally: plt.close(f)
        f = hydraulic_panels(self.df, pd.concat([self.sp,self.sp_ref]))
        try:
            self.assertEqual(len(f.axes), 4)
            for ax, (response,v) in zip(f.axes, [(r,v) for r in results for v in ['Omega','omega_pre']]):
                self.assertEqual(ax.get_xscale(),'log')
                self.assertEqual(len(ax.collections),3)
                for points,g in zip(ax.collections,SLOPE):
                    np.testing.assert_allclose(points.get_offsets(),self.df.loc[self.df.Slope_class==g,[v,response]].to_numpy())
        finally: plt.close(f)
        f = supplementary_panels(self.df)
        self.assertEqual(len(f.axes),4)
        plt.close(f)

    def test_strong_panels(self):
        results = pd.concat([self.sp, self.sp_ref], ignore_index=True)
        selected = strong_correlations(results)
        self.assertEqual(list(zip(selected.response, selected.variable, selected.group)),
                         [('Wr','hf','Low'), ('Wr','IC','Medium'),
                          ('Wpost_Weq','Sc','Low'), ('Wpost_Weq','omega_post','High'),
                          ('Wpost_Weq','hf','Low')])
        f = scatter_panels(self.df, results)
        try:
            self.assertEqual(len(f.axes), 5)
            for ax, row in zip(f.axes, selected.itertuples()):
                d = self.df[self.df.Slope_class == row.group]
                self.assertEqual(len(ax.collections), 3)
                self.assertEqual(sum(len(c.get_offsets()) for c in ax.collections), 24)
                for points, g in zip(ax.collections, SLOPE):
                    subset = self.df[self.df.Slope_class == g]
                    np.testing.assert_allclose(points.get_offsets(),
                                               subset[[row.variable, row.response]].to_numpy())
                    self.assertEqual(points.get_alpha(), 1.0 if g == row.group else CONTEXT_ALPHA)
                self.assertEqual(len(ax.lines), 2)  # reference and fit
                self.assertAlmostEqual(min(ax.lines[1].get_xdata()), d[row.variable].min())
                self.assertAlmostEqual(max(ax.lines[1].get_xdata()), d[row.variable].max())
        finally: plt.close(f)
        f = scatter_panels(self.df, results, 1.0)
        try: self.assertEqual(len(f.axes), 0)
        finally: plt.close(f)

    def test_invalid_pairs(self):
        for x,y in [([1,1,1,1],[1,2,3,4]), ([1,2],[2,1]), ([1,2,3,np.nan],[1,2,3,4])]:
            with self.assertRaises(ValueError): correlation(x,y,B=9)

    def test_duplicate_id(self):
        with self.assertRaises(ValueError): validate_study(pd.concat([self.df,self.df.iloc[:1]]))


if __name__=='__main__': unittest.main()
