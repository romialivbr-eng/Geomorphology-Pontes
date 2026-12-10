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

