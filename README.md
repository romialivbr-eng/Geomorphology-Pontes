# Geomorphology-Pontes

## Structure

```text
data/table_1.csv
src/
tests/
kruskal_wallis.ipynb
spearman.ipynb
amplification.ipynb
requirements.txt
```

The CSV contains 24 sites identified by `Code`, with paired reference widths available for 18 sites. Blank post-event values indicate missing measurements. Image dates are recorded separately; post-event images span 2024–2026. `src/` contains data validation, statistical routines and plotting functions. `tests/` checks data consistency and analysis execution. The notebooks generate PNG (300 dpi) and SVG files in `outputs/`.

## Indicators

| Field | Definition | Unit |
|---|---|---|
| `b` | Bridge opening width | m |
| `Wref_pre`, `Wref_post` | Pre- and post-event reference widths | m |
| `Wpost` | Post-event width at bridge section | m |
| `Wflow` | Flood-flow width | m |
| `Wr` | Wpost / Wref_pre | — |
| `Wr_ref` | Wref_post / Wref_pre | — |
| `Aw` | Wr / Wr_ref = Wpost / Wref_post | — |
| `Ict` | b / Wref_pre | — |
| `IC` | Wflow / Wref_pre | — |
| `Omega` | gamma × Qpeak × Sf | W/m |
| `omega_pre` | Omega / Wref_pre | W/m² |
| `omega_post` | Omega / Wpost | W/m² |
| `Sc`, `Sf` | Catchment slope; friction slope | %, m/m |
| `Qpeak`, `hf` | Peak discharge; flood depth | m³/s, m |
| `SI`, `Abasin` | Pre-event sinuosity; catchment area | —, km² |

`gamma = 9810 N/m³`. Kruskal–Wallis (49,999 permutations) and Spearman (9,999 permutations, two-sided) use Wr and fixed seeds. Slope classes: Sc < 2%, 2% ≤ Sc ≤ 4%, Sc > 4%. Spearman p-values are nominal; shared widths can induce mathematical coupling. `MIN_RHO` in `src/config.py` controls the exploratory correlation selection. Theil–Sen fits use untransformed values. Aw is descriptive, not a causal estimate.

## Run

```bash
python -m pip install -r requirements.txt
python -m unittest discover -s tests
jupyter lab
```

Run the notebooks from the repository root.
