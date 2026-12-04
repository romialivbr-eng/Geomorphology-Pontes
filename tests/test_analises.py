"""Regression tests using the manuscript's published precision and independent checks."""
import unittest
import itertools
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, kruskal
from src.config import SLOPE, SINUOSITY, SC_LIMITS, SI_LIMITS
from src.dados import load_bridges, fig6_order, classify, with_full_ic, load_pair
from src.validacao import validate_study
from src.kruskal import run_kw, dunn_if_significant
from src.spearman import matrix, correlation, pair_analysis
from src.estatistica import adjust_p


class Analyses(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.df = load_bridges()
        cls.sp = matrix(cls.df)
        cls.kw = run_kw(fig6_order(cls.df), 'Slope', SLOPE)

    def test_base(self):
        audit=validate_study(self.df)
        self.assertEqual(list(audit['classes'].values()), [8,8,8])
        self.assertEqual(audit['ausentes'],0)
        self.assertEqual(audit['cluster_antigo'],{'1':8,'2':11,'3':5})

    def test_boundaries(self):
        self.assertEqual(classify(pd.Series([1.99,2,4,4.01]),SC_LIMITS,SLOPE).tolist(), ['Low','Medium','Medium','High'])
        self.assertEqual(classify(pd.Series([1.24,1.25,1.49,1.5]),SI_LIMITS,SINUOSITY,False).tolist(),['Low','Intermediate','Intermediate','High'])

    def test_kruskal(self):
        r=self.kw
        self.assertAlmostEqual(r['H'],4.422691637630668,12)
        self.assertAlmostEqual(r['p'],.10932,10)
        self.assertEqual(r['summary']['Rank sum'].tolist(),[79,134,87])
        self.assertAlmostEqual(r['p_chi2'],np.exp(-r['H']/2),12)
        self.assertIsNone(dunn_if_significant(r))
        self.assertAlmostEqual(run_kw(self.df,'Slope',SLOPE)['p'],.10796,10)
        si=run_kw(fig6_order(self.df),'Sinuosity',SINUOSITY)
        self.assertAlmostEqual(si['H'],3.749794108330691,12)
        self.assertAlmostEqual(si['p'],.15438,10)

    def test_spearman_matrix(self):
        rho=np.array([[.111,.595,-.167,.120],[-.144,-.262,-.071,-.452],[-.026,-.310,-.476,-.048],[-.033,-.286,.214,.048],[-.311,-.286,-.167,-.476],[-.027,-.333,.108,.143],[-.320,-.857,-.386,-.238],[.034,-.238,.874,.548]])
        p=np.array([[.6032,.1261,.7122,.7846],[.5078,.5271,.8825,.2765],[.9041,.4641,.2446,.9335],[.8794,.4906,.6154,.9342],[.1400,.4999,.7103,.2438],[.8976,.4282,.8165,.7567],[.1305,.0125,.3464,.5875],[.8731,.5741,.0076,.1748]])
        np.testing.assert_array_equal(self.sp.rho.to_numpy().reshape(8,4).round(3),rho)
        np.testing.assert_allclose(self.sp.p.to_numpy().reshape(8,4),p,atol=1e-12,rtol=0)
        for row in self.sp.itertuples():
            d=self.df if row.group=='All' else self.df[self.df.Slope==row.group]
            self.assertAlmostEqual(row.rho,spearmanr(d[row.variable],d.Wr).statistic,12)
        self.assertEqual((self.sp.p<.05).sum(),2)
        self.assertEqual((self.sp.q_BH<.05).sum(),0)
        self.assertEqual((self.sp.p_Holm<.05).sum(),0)
        nominal=self.sp[self.sp.p<.05]
        np.testing.assert_allclose(nominal.p_exact,[432/40320,320/40320])

    def test_exact_small_ties(self):
        x=np.array([1,1,3,4]);y=np.array([2,4,4,1]);r=correlation(x,y,B=99)
        obs=abs(spearmanr(x,y).statistic)
        brute=np.mean([abs(spearmanr(x,v).statistic)>=obs-1e-12 for v in itertools.permutations(y)])
        self.assertAlmostEqual(r['p_exact'],brute,12)

    def test_missing_constant(self):
        r=correlation([1,2,3,4,np.nan],[1,3,2,4,6],B=99)
        self.assertEqual((r['n'],r['excluded']),(4,1))
        self.assertEqual(correlation([1,1,1,1],[1,2,3,4],B=9)['status'],'constant variable')
        self.assertEqual(correlation([1,2],[2,1],B=9)['status'],'insufficient pairs')
        self.assertTrue(np.isnan(correlation([1,1,1,1],[1,2,3,4],B=9)['p']))
        d=pd.DataFrame({'Wr':[1.,2.,3.,4.,np.nan],'g':['a','a','b','b','b']})
        self.assertEqual(run_kw(d,'g',['a','b'],B=99)['excluded'],1)
        with self.assertRaises(ValueError): run_kw(d.assign(Wr=1),'g',['a','b'],B=9)
        with self.assertRaises(ValueError): run_kw(d,'g',['a','b','c'],B=9)

    def test_adjustments(self):
        np.testing.assert_allclose(adjust_p([.01,.04,.03,np.nan]),[.03,.04,.04,np.nan],equal_nan=True)
        np.testing.assert_allclose(adjust_p([.01,.04,.03], 'Holm'),[.03,.06,.06])

    def test_dunn_conditional(self):
        d=pd.DataFrame({'Wr':np.arange(15.),'g':np.repeat(['a','b','c'],5)})
        r=run_kw(d,'g',['a','b','c'],B=999)
        self.assertLess(r['p'],.05)
        p=dunn_if_significant(r)
        self.assertEqual(len(p),3)
        self.assertTrue((p['p Holm']>=p.p).all())

    def test_ic_sensitivity(self):
        r=matrix(with_full_ic(self.df),variables=['Ic']).query("group=='Medium'").iloc[0]
        self.assertAlmostEqual(r.rho,.8809523809523809,12)
        self.assertAlmostEqual(r.p,.0070,12)

    def test_generic(self):
        d=load_pair();r=pair_analysis(d)
        self.assertAlmostEqual(r.iloc[0].rho,spearmanr(d.X,d.Y).statistic,12)
        self.assertAlmostEqual(r.iloc[0].p_used,.60515,12)
        with self.assertRaises(ValueError): pair_analysis(d,groups={'invalid':['not an id']},B=9)

    def test_duplicate_id(self):
        with self.assertRaises(ValueError): validate_study(pd.concat([self.df,self.df.iloc[:1]]))


if __name__=='__main__': unittest.main()
