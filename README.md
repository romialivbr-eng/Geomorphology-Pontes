# Geomorphology — análise estatística das 24 seções de pontes

Projeto de análise do alargamento relativo durante a inundação extrema de abril–maio de 2024 no Rio Grande do Sul. As análises são exploratórias e utilizam como variável resposta o alargamento relativo `Wr = Wpost/Wpre`, em que Wpre corresponde à abertura pré-evento da ponte.

O projeto reúne dois notebooks Jupyter: Kruskal–Wallis para a comparação do alargamento entre classes de declividade e Spearman para a investigação das associações entre os indicadores e Wr. As tabelas e figuras são exibidas nos próprios notebooks, sem exportação de resultados para arquivos externos.

## 1. Como executar

Recomenda-se **Python 3.13** (os notebooks foram executados com Python 3.13.7). Na raiz do projeto, crie um ambiente virtual e instale as dependências:

```bash
python -m venv .venv
```

Ative o ambiente:

- Linux/macOS: `source .venv/bin/activate`
- Windows (PowerShell): `.venv\Scripts\Activate.ps1`

```bash
python -m pip install -r requirements.txt
python -m jupyter lab
```

Abra `kruskal_wallis.ipynb` ou `spearman.ipynb` no JupyterLab e selecione o kernel do ambiente virtual. Para recalcular os resultados, utilize **Restart Kernel and Run All Cells**, observadas as pendências descritas abaixo.

## 2. Estrutura

```text
.
├── kruskal_wallis.ipynb  # Comparação por classes de declividade e Figura 6
├── spearman.ipynb        # Matriz de correlação, ajustes e Figura 7
├── requirements.txt      # Dependências com versões fixadas
├── README.md
└── .gitignore
```

Os notebooks também dependem dos módulos Python de `src/` e dos dados carregados por esses módulos. Esses componentes não acompanharam os arquivos disponibilizados para a revisão deste README; portanto, sua estrutura atual e disponibilidade não puderam ser verificadas. A instalação de `requirements.txt` não substitui esses módulos e dados locais.

## 3. Dados e classes de declividade

A amostra utilizada contém 24 seções de pontes, sem valores ausentes nos resultados armazenados. As classes são recalculadas a partir da declividade Sc, em vez de utilizar os clusters históricos.

| Classe | Declividade (Sc) | n |
|---|---|---:|
| Low | Sc < 2% | 8 |
| Medium | 2% ≤ Sc ≤ 4% | 8 |
| High | Sc > 4% | 8 |

Os indicadores da matriz de Spearman são:

| Indicador | Definição / unidade |
|---|---|
| Sc | Declividade (%) |
| SI | Sinuosidade pré-evento (adimensional) |
| Ict | Razão Wpre/Weq (adimensional) |
| ωpre | Potência específica do escoamento referenciada à largura pré-evento (W/m²) |
| ωpost | Potência específica do escoamento referenciada à largura pós-evento (W/m²) |
| Ω | Potência do escoamento por unidade de comprimento do canal (W/m) |
| hf | Profundidade da inundação (m) |
| IC | Razão entre a largura do fluxo de inundação e Wpre (adimensional) |

Conforme a documentação dos notebooks, o Ict é invertido em memória em relação à base histórica, que o registra como Weq/Wpre. Os valores de ωpre da matriz são conferidos em relação a Ω/Wpre e ωpost × Wr.

## 4. Kruskal–Wallis (`kruskal_wallis.ipynb`)

Compara as distribuições de Wr entre as três classes de declividade. O notebook apresenta medidas descritivas (mínimo, quartis, mediana, IQR, máximo e soma dos postos) e o boxplot da Figura 6.

### Método

- Estatística H calculada por postos, com correção para empates.
- Valor-p principal estimado por 49.999 permutações de Monte Carlo, com semente 42 e tamanhos de grupos fixos.
- Valor-p assintótico pela distribuição qui-quadrado para comparação.
- Tamanho de efeito por postos: η²H = max(0, (H − k + 1)/(N − k)).
- Critério de significância nominal de 5%; pós-teste de Dunn com ajuste de Holm, previsto apenas quando o teste global é significativo.

A Figura 6 apresenta caixas delimitadas por Q1 e Q3, mediana e whiskers definidos pelo critério de 1,5 IQR. Os outliers são mantidos na análise.

**Resultado armazenado para Sc:** H = 4,42269; p por permutação = 0,10932; η²H = 0,11537. Não houve significância nominal a 5%.

> **Pendência de execução:** a análise complementar de Kruskal–Wallis por sinuosidade foi retirada das células de cálculo, mas a última célula ainda utiliza a variável `si`, que não é definida no notebook atual. A tabela conjunta armazenada é uma saída de execução anterior. Para executar o notebook integralmente em um kernel novo, é necessário adequar essa última célula à análise por declividade. A análise complementar por SI não faz parte do fluxo atual de cálculo.

## 5. Spearman (`spearman.ipynb`)

Avalia a associação monotônica entre Wr e oito indicadores, tanto na amostra total (n = 24) quanto em cada classe de declividade (n = 8), totalizando 32 comparações.

### Método

- Coeficiente de Spearman (ρ), calculado a partir dos postos médios.
- Teste bilateral com 9.999 permutações de Monte Carlo e semente derivada de 2026 e do identificador de cada comparação.
- Verificação por permutação exata nas classes de oito pontes (8! = 40.320 permutações); a amostra total permanece com Monte Carlo.
- Ajustes de Benjamini–Hochberg (BH) e Holm sobre as 32 comparações.
- Apresentação dos valores de ρ, p nominal, p exato nas classes e q de BH nas tabelas do notebook.

Nos resultados armazenados, duas associações apresentam p nominal inferior a 0,05: profundidade da inundação na classe Low e IC na classe Medium. Nenhuma permanece significativa após os ajustes de multiplicidade.

### Figura 7

A figura apresenta quatro relações selecionadas com Wr:

| Painel | Indicador | Classe destacada |
|---|---|---|
| (a) | Profundidade da inundação | Low |
| (b) | IC | Medium |
| (c) | Ict | Medium |
| (d) | SI pré-evento | High |

Cada painel contém as 24 observações. As linhas tracejadas representam ajustes descritivos de Theil–Sen para a classe destacada, restritos à faixa observada. Os quatro eixos X são lineares. A linha horizontal indica Wr = 1 e, no painel (c), a linha vertical indica Ict = 1.

As dispersões dos outros quatro indicadores (Sc, ωpre, ωpost e Ω), sem ajustes, podem ser exibidas alterando `MOSTRAR_COMPLEMENTARES` para `True`. Por padrão, somente a figura principal é exibida.

## 6. Limitações e interpretação

Os testes não exigem normalidade, mas a interpretação dos valores-p depende da intercambialidade das observações. A possível dependência espacial entre pontes e o compartilhamento de componentes matemáticos entre alguns indicadores e Wr devem ser considerados. As associações são exploratórias e não implicam causalidade. A ausência de significância não demonstra igualdade entre classes ou ausência de associação.

Os resultados citados neste README correspondem às saídas armazenadas nos notebooks; não foram recalculados durante a revisão da documentação.
