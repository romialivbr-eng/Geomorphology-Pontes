# Geomorphology-Pontes

Data and statistical code for 24 bridge-constrained river sections in Rio Grande do Sul, Brazil (April–May 2024 flood).

## Files

- `data/table_1.csv`: single site-level dataset (corresponding to manuscript Table 2) for statistical analyses, including the derived reference-width ratio Wpost/Weq.
- `kruskal_wallis.ipynb`: both width ratios by slope class, with all observations overlaid (Figure 5).
- `spearman.ipynb`: rank correlations of both width ratios with the same eight indicators, and Theil–Sen fits (Figure 6 and supplementary figures).
- `src/`: analysis, data loading, validation and plotting functions.
- `tests/`: reproducibility tests.

## Data dictionary

The CSV file uses UTF-8 with BOM, semicolon delimiters and decimal points. The site order follows Table 2; the original order for the Kruskal–Wallis permutation test is retained in `src/dados.py`.

| Column | Definition / unit |
|---|---|
| Bridge | Bridge section ID |
| Slope_class | Low (Sc < 2%), Medium (2% ≤ Sc ≤ 4%), High (Sc > 4%) |
| Sc | Catchment slope (%) |
| Abasin | Catchment area (km²) |
| Material | Dominant material |
| Wpre | Pre-event bridge-opening width (m) |
| Weq | Pre-event reference channel width (m) |
| Ict | Wpre/Weq |
| SI | Pre-event channel sinuosity |
| Sf | Friction slope (m/m) |
| Qpeak | Peak discharge (m³/s) |
| hf | Flood depth (m) |
| Wflow | Reconstructed flood-flow width (m), derived as described below |
| IC | Wflow/Wpre, rounded to two decimal places in the original statistical matrix |
| Omega | Total stream power (W/m) |
| omega_pre, omega_post | Specific stream power (W/m²) |
| Wpost | Post-event channel width (m) |
| Wr | Wpost/Wpre |
| Wpost_Weq | Wpost/Weq |

Abasin, Material, Qpeak, Sf and Wpost use the precision available in Table 2. Wpre and Weq use the original geometry dataset; the statistical indicators retain the original analysis precision. Ict uses Wpre/Weq. Wflow was derived using the unrounded IC from the original geometry dataset, so dividing Wflow by Wpre recovers IC within its rounding precision. Sf and Qpeak are rounded table values; they may not exactly reconstruct Omega. Wpost_Weq is calculated from Wpost and Weq in the same file; Weq is a reference width, not proof of geomorphic equilibrium.

## Reproduce

Run from the repository root (Python 3.13):

```bash
python -m venv .venv
# Activate the virtual environment before installing:
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python -m jupyter lab
```

Open and run both notebooks. Kruskal–Wallis uses 49,999 permutations and seed 42. Spearman uses 9,999 two-sided permutations for each indicator and sample; fixed numeric seeds in `src/config.py` reproduce the original Monte Carlo values. The permutation p-values use (E+1)/(B+1). Table 3 reports nominal p-values (α = 0.05), not adjusted p-values. Both response ratios use the same Kruskal–Wallis procedure. For both Wr and Wpost/Weq, Spearman correlations are evaluated against Sc, SI, Ict, omega_pre, omega_post, Omega, hf and IC for all sites and each slope class (32 tests per response, 64 total). The original 32 Wr correlations and the previous 8 Wpost/Weq correlations are preserved. The same fixed seeds are reused for matching predictors and samples. Theil–Sen fits are descriptive, calculated on untransformed x and y; power axes use logarithmic scales for visualization. Figure 6 displays only associations with absolute Spearman rho at least `MIN_RHO = 0.70` (configurable in `src/config.py`), showing all 24 sites in each panel, with the selected sample highlighted and the other classes shown at `CONTEXT_ALPHA = 0.38` (configurable in `src/config.py`). The Theil–Sen fit, sample size, rho and nominal p-value refer only to the selected sample. This is an exploratory selection, not a significance filter. Figures are saved in the ignored `outputs/` directory as PNG and SVG. The original contextual and four hydraulic panels are retained as supplementary figures. The analysis assumes exchangeability under the null; spatial dependence and mathematical coupling may limit interpretation.

Expected results: Wr Kruskal–Wallis H = 4.42269, p = 0.10932; Wpost/Weq H = 6.755, p = 0.02764. The 32 Wr correlations (two nominally significant) and 32 Wpost/Weq correlations (five nominally significant) are reported. Shared widths can induce mathematical coupling, notably for Wpost/Weq vs Ict (Weq) and omega_post (Wpost); the nominal p-values are exploratory and not corrected for multiple comparisons. The Spearman notebook displays both full correlation tables, independent of the figure threshold. For all sites, Wpost/Weq vs Omega: rho = -0.17134, p = 0.4120; Wpost/Weq vs omega_pre: rho = -0.28609, p = 0.1747.
