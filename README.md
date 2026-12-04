# Geomorphology — análise estatística das 24 seções de pontes

Projeto de reprodução das análises de alargamento relativo durante a inundação extrema de abril–maio de 2024 no Rio Grande do Sul. A documentação está em português; eixos, legendas e cabeçalhos das tabelas científicas estão em inglês para facilitar a reutilização no manuscrito. Os dois notebooks contêm as saídas executadas. Nenhum script salva tabelas ou figuras de resultados em arquivos externos.

## 1. Como executar

Recomendado: **Python 3.13** (versão testada). Outras versões de Python não foram testadas aqui. Abra um terminal na raiz do projeto.

```bash
python -m venv .venv
# Linux/macOS:
source .venv/bin/activate
# Windows PowerShell (em vez da linha anterior):
# .venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python -m jupyter lab
```

No JupyterLab, abra `kruskal_wallis.ipynb` e `spearman.ipynb`, selecione o kernel do ambiente virtual e use **Restart Kernel and Run All Cells**. Se necessário, registre o kernel com `python -m ipykernel install --user --name geomorphology --display-name "Python (Geomorphology)"` e selecione-o. A execução usa os caminhos relativos à raiz do projeto. Não mova os notebooks sem os módulos e os dados.

Para executar novamente e atualizar as próprias saídas dos notebooks, sem criar arquivos de resultados separados:

```bash
python -m jupyter nbconvert --to notebook --execute --inplace kruskal_wallis.ipynb
python -m jupyter nbconvert --to notebook --execute --inplace spearman.ipynb
```

As versões estão fixadas para a reprodução. A execução original e esta reorganização usam geradores pseudoaleatórios com sementes fixas; pequenas diferenças de bibliotecas/arquitetura ou ordem de linhas podem afetar simulações. Os testes verificam os valores do estudo. A planilha original não é necessária para executar o projeto. Não publique os dados antes de confirmar com os coautores a autorização de compartilhamento e a política de dados da revista.

## 2. Estrutura

```text
projeto_estatistico_geomorphology/
├── kruskal_wallis.ipynb       # análise principal Sc e análise complementar SI
├── spearman.ipynb             # matriz, valores-p, sensibilidade e dispersões
├── data/
│   ├── pontes_original.csv    # matriz original de 24 pontes (ordem preservada)
│   ├── referencia_fig6.csv    # ordem histórica e valores de Sc, Wr de maior precisão
│   ├── resumo_geometria.csv   # referência auxiliar: Weq, Wpre, SI, IC e ωpost
│   └── exemplo_duas_variaveis.csv # entrada do modo genérico Sc × Wr
├── src/
│   ├── config.py             # parâmetros, rótulos e sementes
│   ├── dados.py              # leitura, classificação e orientação de Ict
│   ├── validacao.py          # conferência da amostra e das fontes
│   ├── estatistica.py        # ajustes de p compartilhados
│   ├── kruskal.py            # H, permutação, efeito e Dunn condicional
│   ├── spearman.py           # matriz, permutação exata e análise genérica
│   ├── tabelas.py            # tabelas copiáveis
│   └── visualizacoes.py      # boxplots e dispersões
├── tests/test_analises.py     # verificações automatizadas
├── requirements.txt
├── README.md
└── .gitignore
```

## 3. Dados e proveniência

### 3.1. Fontes efetivamente examinadas

- `Kruskal_Wallis_Declividade_Sinuosidade.ipynb`: **único notebook Kruskal–Wallis localizado**. Contém dois testes (Sc e SI), não dois métodos diferentes. O script `Fig6_boxplot_Wr.py` também calculava H e p para produzir a figura. Não há justificativa para duplicar a implementação do teste. Os dois agrupamentos são preservados num único notebook, com Sc principal e SI complementar.
- `Spearman_Matriz_Variaveis.ipynb`: matriz de oito indicadores × Wr, geral e por grupos. O CSV com nome `dados_spearman_matriz.csv` solicitado pelo código não estava disponível com esse nome; a matriz original salva pôde ser comparada usando os dados de `dados_kruskal_declividade_sinuosidade.csv`, cujos coeficientes históricos correspondem aos resultados impressos. Não foi possível verificar a ordem exata do CSV perdido.
- `Spearman_Duas_Variaveis.ipynb`: análise de um par e grupos opcionais; preservada como função reutilizável `pair_analysis`, sem terceiro notebook. O exemplo fornecido é Sc × Wr, já presente na matriz. Não havia saída executada nessa cópia; foi reproduzido o cálculo a partir do código e CSV. O modo genérico aceita grupos por IDs (evita duplicação de valores de X/Y em vários arquivos).
- `Fig6_boxplot_Wr.py`, `Fig7_Spearman.py`, `Fig7_Ict_SI.py`: a lógica útil dos gráficos foi incorporada. Os gráficos antigos de Spearman a/b ajustavam mínimos quadrados (`np.polyfit`), e c/d não tinham regressão. A versão atual usa Theil–Sen nos quatro painéis selecionados, de acordo com a versão de quatro painéis do manuscrito; linhas são descritivas, não evidência inferencial.
- `dados_kruskal_declividade_sinuosidade.csv`: cópia byte a byte em `data/pontes_original.csv`. A versão `_grupos_corrigidos.csv` contém os mesmos valores e a mesma ordem, mas muda `Grupo_Cluster` em 20 linhas. A nova classificação deriva de Sc; não se usa o cluster histórico para o artigo. A versão corrigida torna-se redundante e não é duplicada na entrega.
- `dados_Fig6_Wr.csv`: cópia em `data/referencia_fig6.csv`. Valores de Sc e Wr de maior precisão e ordem de linhas histórica. O programa verifica a correspondência por ID e valores (tolerância absoluta 6×10⁻⁹), sem substituir os valores da matriz principal. Os postos são idênticos para ambas as precisões.
- `Resumo_pontes.csv`: cópia em `data/resumo_geometria.csv`. `Resumo_pontes.xlsx`, aba Resumo, também foi examinado. As duas versões têm uma coluna rotulada ωpre com valores incompatíveis com a potência específica: CSV entre aproximadamente 0,0007 e 0,0767, XLSX entre aproximadamente 0,00026 e 0,0489, em geral com escalas de declividade e não W/m². Não se usa essa coluna em nenhum cálculo. O CSV e XLSX diferem nessa coluna em todas as 24 linhas. Os valores ωpre da matriz são consistentes com Ω/Wpre (erro relativo máximo ~0,013%) e com ωpost×Wr; isso valida a consistência algébrica, não a origem hidrológica dos dados. O XLSX original é dispensável na execução e não foi duplicado no pacote.
- `dados_geral_spearman.csv`: exemplo genérico preservado em `data/exemplo_duas_variaveis.csv`. Sc e Wr correspondem à matriz, dentro da precisão registrada.

### 3.2. Dicionário dos dados principais

| Coluna de origem | Símbolo | Definição / unidade |
|---|---|---|
| Ponte | ID | Identificação única da seção de ponte |
| Wr | Wr | Wpost/Wpre, adimensional; Wpre é a abertura pré-evento, não necessariamente a largura natural |
| Sc_percent | Sc | Declividade usada no agrupamento, %; a definição geomorfológica final deve ser conferida no manuscrito |
| SI_pre | SI | Sinuosidade da linha central pré-evento, adimensional |
| Ict | Ict | **Na fonte:** Weq/Wpre; em memória, invertido para Wpre/Weq, como no manuscrito |
| ωpre_W_m2 | ωpre | Ω/Wpre, W/m²; potência do evento referenciada à largura pré-evento |
| ωpos_W_m2 | ωpost | Ω/Wpost, W/m²; potência do evento referenciada à largura pós-evento |
| U_W_m | Ω | Potência total por comprimento de canal, W/m |
| prof_m | hf | Profundidade reconstruída da inundação, m |
| Ic | IC | Largura do fluxo de inundação/Wpre; não equivale a confinamento geomorfológico de vale |
| Grupo_Cluster | — | Classificação antiga, apenas auditoria |
| Grupo_Sc | — | Classificação histórica de declividade, verificada contra Sc |

`Slope` e `Sinuosity` são variáveis derivadas em memória. A orientação de Ict foi conferida contra Weq e w (Wpre) no resumo. A inversão altera o sinal de ρ, não a magnitude nem o p bilateral. O CSV original permanece intocado. A precisão da matriz (incluindo IC com duas casas decimais) é preservada na análise principal. A análise de sensibilidade usa IC com precisão maior, sem mudar os demais campos.

### 3.3. Classificação, ausências e validação

- Sc: Low <2%; Medium 2%≤Sc≤4%; High >4%. Usa o número de origem sem arredondar para classificação. Tamanhos 8/8/8.
- SI complementar: Low <1,25; Intermediate 1,25≤SI<1,50; High ≥1,50. Tamanhos 11/8/5; preservado do notebook antigo. Não é uma nova estratificação na matriz do manuscrito, nem se apresenta como classificação universal.
- Na base congelada: 24 IDs únicos, nenhuma ausência nos nove campos analíticos. Se houver alterações incompatíveis com a amostra, a validação interrompe a execução. Leitores aceitam vírgula ou ponto decimal; vazios tornam-se NaN; números malformados, IDs duplicados e infinitos são erros. Não há imputação, exclusão de outliers ou arredondamento antes do cálculo. Funções genéricas excluem apenas pares incompletos e reportam n/exclusões; Spearman não calcula p/ρ para variáveis constantes ou n<4 (matriz) / n<3 (modo genérico).

## 4. Metodologia estatística

### Kruskal–Wallis

- H₀: distribuições de Wr iguais entre classes, sob intercambialidade das observações. H₁: pelo menos uma distribuição difere. Só se interpreta como comparação de localização/medianas se as distribuições têm formas semelhantes. Não exige normalidade. As observações precisam ser independentes; as classes são fixas e mutuamente exclusivas. A amostra é pequena e selecionada por evidências, não aleatória regional.
- Postos médios para empates; H corrigido por C, conferido com `scipy.stats.kruskal`. p principal por 49.999 permutações dos postos com tamanhos fixos; semente 42; p=(E+1)/(B+1). Aproximação χ² é comparação, não substituição. A simulação mais longa (999.999 permutações) é apenas sensibilidade, com erro-padrão Monte Carlo indicado. Não é p exato.
- Efeito: η²H = max(0,(H−k+1)/(N−k)), estimativa de efeito por postos (alguns textos usam nomenclatura distinta); não é fração da variância observada de Wr na escala física. Sem classes universais de magnitude.
- Pós-teste: Dunn bilateral, variância de postos corrigida por empates e p normal assintótico, com Holm dentro da família de pares, apenas se o teste omnibus for nominalmente significativo. Nenhum dos dois testes atuais aciona o pós-teste. Sc é análise principal; SI é complementar. Holm para os dois omnibus é apresentado como sensibilidade caso sejam tratados como uma família.
- Quartis: quantis lineares do NumPy (equivalentes ao método 7); boxplot de Tukey, whiskers até observações dentro de 1,5 IQR. Pontos fora dos whiskers permanecem na amostra. O boxplot principal usa caixas cinza, traços pretos e círculos vazios com legenda Outlier, sem pontos individuais, título estatístico ou linha de referência adicional. O boxplot complementar de SI pode ser ativado no notebook (`MOSTRAR_BOXPLOT_SI = True`).

### Spearman

- H₀ da permutação: independência/intercambialidade dos pareamentos X–Wr; teste bilateral por |ρ|. ρ é correlação de Pearson dos postos médios, mede associação monotônica, não causalidade nem necessariamente linearidade. Não exige normalidade; empate tratado por posto médio. Ausência de associação detectada não prova ausência de efeito. As correlações entre indicadores não são independentes.
- **Reprodução principal:** 9.999 permutações de Wr, p=(E+1)/(B+1). Semente 2026 + CRC32 de `variável|grupo` (identificadores históricos `Geral`, `Cluster 1`, `Cluster 2`, `Cluster 3`; rótulos visíveis All/Low/Medium/High). O algoritmo original gera permutações ordenando números aleatórios em lotes de 1000. Isso preserva os 32 p do manuscrito. O p bilateral usa |ρ|≥|ρobs|−10⁻¹².
- **Sensibilidade:** para cada classe com n=8, enumera 8!=40.320 permutações de índices (inclusive multiplicidades dos empates). p exato E/40.320, sem correção +1, sem semente. A análise geral continua Monte Carlo (24! é inviável por enumeração direta). Esta alternativa é mais precisa para as classes pequenas, mas não substitui silenciosamente os valores do artigo.
- Ajustes: BH sobre os 32 testes válidos (família conjunta, não apenas significativos), Holm como controle de erro familiar conservador. BH exige independência ou certas dependências positivas para sua garantia formal; a estrutura de dependência aqui não é comprovada. Holm é válido sob dependência arbitrária dos p válidos. Resultados também dependem da validade da intercambialidade. Reportam-se p nominais e q BH; nenhum permanece abaixo de 0,05. Os ajustes não tornam os estudos causais nem corrigem dependência espacial.
- Modo de duas variáveis (opcional): `pair_analysis` conserva n mínimo 3, p exato se n≤8, 19.999 permutações acima disso, semente 2026+índice do grupo. Não confundir esse protocolo com a matriz de 9.999 permutações. Grupos são definidos por IDs e podem sobrepor-se; não usar para inferir diferenças entre grupos.
- ωpost=ωpre/Wr; IC e Wr compartilham Wpre; Ict contém Wpre no numerador enquanto Wr contém Wpre no denominador. As correlações são descritivas e podem ser matematicamente acopladas. As pontes do mesmo rio/bacia podem ter respostas dependentes; não há base completa de blocos hidrológicos para permutação restrita. Todos os p são condicionais à intercambialidade, não prova de independência espacial.
- Theil–Sen: mediana das inclinações entre pares com X diferentes e intercepto mediana(Y)−inclinação×mediana(X), implementado por `scipy.stats.theilslopes(method='separate')`. Nos quatro painéis selecionados, ajuste só para a classe destacada e dentro do intervalo observado. Na Figura 7 revisada, os quatro eixos X são lineares, inclusive IC, conforme a referência visual enviada. O ajuste de IC é calculado na escala original (não em log10). Esta alteração afeta somente a representação e o ajuste descritivo; não altera ρ nem os valores-p. Ajustes descritivos mesmo quando p nominal≥0,05; não há teste de inclinação ou intervalo de confiança apresentado. As dispersões dos outros quatro indicadores sem ajuste são opcionais (`MOSTRAR_COMPLEMENTARES = True`); por padrão, somente a Figura 7 é exibida. Não há heatmap redundante com a matriz.

## 5. Comparação e decisões de revisão

Os valores são calculados nos notebooks; os números de referência abaixo documentam a auditoria.

| Análise | Referência salva | Reorganização |
|---|---|---|
| KW, Sc | H=4,422692; p=0,10932 | Idêntico usando ordem da Fig. 6; 0,10796 na ordem da matriz |
| KW, SI | H=3,749794; p=0,15438 | Idêntico usando ordem Fig. 6; 0,15506 na ordem da matriz |
| KW, Sc, 999.999 permutações | Não usado no manuscrito | p=0,107873; sensibilidade |
| Spearman, matriz do manuscrito | 32 coeficientes e p | 32/32 reproduzidos na precisão publicada |
| Flood depth, Low | ρ=−0,857; p=0,0125 | Mesmo p MC; exato 0,010714 |
| IC, Medium | ρ=0,874; p=0,0076 | Mesmo p MC; exato 0,007937 |
| IC, Medium com maior precisão | Não usado no manuscrito | ρ=0,880952; p MC=0,0070; p exato=0,007242 |
