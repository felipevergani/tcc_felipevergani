# Aprendizado de Máquina na Modelagem de Dados Censurados: Estoque de Carbono do Solo em Profundidade

Trabalho de Conclusão de Curso — Bacharelado em Ciência da Computação
Universidade Tecnológica Federal do Paraná (UTFPR), Câmpus Santa Helena, 2026

**Autor:** Felipe Brun Vergani
**Orientador:** Prof. Dr. Davi Marcondes Rocha
**Coorientador:** Prof. Dr. Alessandro Samuel-Rosa

Este repositório contém o código-fonte completo do pipeline de modelagem (Apêndice A do TCC), os dados de entrada e as figuras finais do trabalho.

---

## Resumo

O carbono orgânico do solo constitui o maior reservatório terrestre de carbono, mas sua quantificação em profundidade é limitada pela censura à direita: muitos perfis de solo são amostrados apenas até camadas superficiais, de modo que o estoque medido representa somente um valor mínimo do estoque real, e tratá-lo como exato leva à subestimação sistemática. Este trabalho teve como objetivo avaliar a aplicabilidade de métodos de aprendizado de máquina para dados censurados na modelagem do estoque de carbono orgânico do solo até 30 e 100 cm de profundidade, a partir de 15.011 perfis do Repositório Brasileiro de Dados do Solo, nos quais a censura atingiu 24,2% e 65,3% dos perfis, respectivamente. Dois métodos que tratam a censura, o Random Survival Forest e o Random Forest ponderado pela probabilidade inversa de censura (IPC-RF), foram comparados com o Random Forest treinado com todos os perfis, o Random Forest treinado apenas com os perfis completos e um Modelo Aditivo Generalizado de profundidade variável, sob validação cruzada espacial e com 89 covariáveis ambientais e espaciais. A capacidade de recuperar o estoque dos perfis censurados foi avaliada também por simulação, com censura imposta a perfis completos, e foram quantificadas a eficiência computacional e a incerteza das predições. Ignorar a censura levou à subestimação do estoque, que chegou a 41% nos perfis censurados artificialmente no limite de 100 cm. O IPC-RF apresentou a maior concordância nos dois limites, com coeficiente de correlação de concordância de 0,403 em 30 cm e de 0,257 em 100 cm, reduziu de 29,2% para 11,9% a proporção de predições abaixo do valor já observado nos perfis censurados e teve o menor erro nos cenários de censura informativa, mas superestimou o estoque quando a censura foi aleatória. O Random Survival Forest produziu curvas de sobrevivência informativas, porém teve o pior desempenho na predição pontual e o maior custo computacional. Os intervalos de predição de 90% do IPC-RF cobriram 89,0% e 87,3% dos perfis completos. Conclui-se que a correção da censura reduz a subestimação do estoque de carbono em profundidade, embora o melhor tratamento dependa do mecanismo de censura, e o IPC-RF foi selecionado como modelo final.

**Palavras-chave:** carbono orgânico do solo; aprendizado de máquina; dados censurados; análise de sobrevivência; pedometria.

## Abstract

Soil organic carbon is the largest terrestrial carbon pool, but its quantification at depth is limited by right censoring: many soil profiles are sampled only to shallow layers, so the measured stock represents only a lower bound of the true stock, and treating it as exact leads to systematic underestimation. This study aimed to evaluate the applicability of machine learning methods for censored data in modeling soil organic carbon stocks down to 30 and 100 cm depth, using 15,011 profiles from the Brazilian Soil Data Repository, in which censoring affected 24.2% and 65.3% of the profiles, respectively. Two methods that account for censoring, Random Survival Forest and Random Forest weighted by the inverse probability of censoring (IPC-RF), were compared with Random Forest trained on all profiles, Random Forest trained only on complete profiles, and a variable-depth Generalized Additive Model, under spatial cross-validation and with 89 environmental and spatial covariates. The ability to recover the stock of censored profiles was also assessed by simulation, with censoring imposed on complete profiles, and computational efficiency and prediction uncertainty were quantified. Ignoring censoring led to underestimation of the stock, which reached 41% in the artificially censored profiles at the 100 cm limit. IPC-RF achieved the highest agreement at both limits, with a concordance correlation coefficient of 0.403 at 30 cm and 0.257 at 100 cm, reduced the proportion of predictions below the already observed value in censored profiles from 29.2% to 11.9%, and had the lowest error in the informative censoring scenarios, but overestimated the stock when censoring was random. Random Survival Forest produced informative survival curves, but had the worst point prediction performance and the highest computational cost. The 90% prediction intervals of IPC-RF covered 89.0% and 87.3% of the complete profiles. It is concluded that correcting for censoring reduces the underestimation of soil carbon stocks at depth, although the best treatment depends on the censoring mechanism, and IPC-RF was selected as the final model.

**Keywords:** soil organic carbon; machine learning; censored data; survival analysis; pedometrics.

---

## Modelos comparados

| Modelo | Tratamento da censura | Pacote |
|---|---|---|
| Random Forest (RF) | Ignora: valores censurados tratados como exatos | `ranger` |
| RF com perfis completos | Descarta os perfis censurados | `ranger` |
| Random Survival Forest (RSF) | Incorpora ao algoritmo (estoque como "tempo"; média restrita até o p95) | `randomForestSRC` |
| **IPC-RF (modelo final)** | Corrige por pesos de probabilidade inversa de censura (Kaplan-Meier) | `ranger` + `survival` |
| GAM de profundidade variável | Contorna: usa as camadas observadas de cada perfil | `mgcv` |

Configuração comum: 500 árvores, *mtry* = *p*/3, validação cruzada espacial em 10 dobras agrupadas por conjunto de dados de origem, limites de 0–30 e 0–100 cm. A incerteza do IPC-RF é estimada por Quantile Regression Forest com os pesos da própria floresta (IP de 50, 80, 90 e 95%).

## Estrutura do repositório

```
TestesProjeto.Rproj   abrir este arquivo no RStudio (define a raiz do projeto)
data/raw/             dados de entrada (versionados)
data/processed/       dados intermediários gerados pelos scripts (.rds; não versionados)
R/                    funções reutilizáveis
scripts/              pipeline numerado (rodar em ordem)
outputs/figuras_finais/  figuras do TCC (PNG, 300 dpi)
outputs/tabelas/      tabelas geradas (.csv; não versionadas, recriadas pelos scripts)
outputs/logs/         cópia do Console de cada script (não versionada)
```

Todos os scripts usam caminhos relativos à raiz do projeto (`here::i_am("scripts/<nome>.R")`). Nenhum arquivo é gravado dentro de `scripts/`.

### Funções (`R/`)

| Arquivo | Conteúdo |
|---|---|
| `helper.R` | funções auxiliares de leitura e resumo dos dados de solo (adaptadas do SoilData, por A. Samuel-Rosa) |
| `metricas.R` | RMSE, MAE, CCC, viés, R², achatamento e violação do limite inferior |
| `cumulativas.R` | covariáveis cumulativas do SoilGrids até o limite L |
| `eficiencia.R` | medição de tempo, CPU e pico de memória em processo separado |
| `tema_figuras.R` | padrão visual das figuras (cores fixas por modelo e bioma) |
| `log.R` | gravação do Console em `outputs/logs/` |

## Ordem de execução

| Script | O que faz | Tempo aprox.* |
|---|---|---|
| `00_ambiente.R` | registra hardware, versões e define o número de núcleos | < 1 min |
| `01_eda.R` | análise exploratória, censura por limite e bioma, Tabela 1 | — |
| `02_preprocess.R` | limpeza, covariáveis (54 base + 30 SoilGrids + 5 cumulativas), imputação KNN, dobras | — |
| `02b_imputacao_knn.R` | comparação dos valores imputados (KNN × missForest) | — |
| `03_baseline_rf.R` | RF de referência (conjuntos base e ampliado) | ≈ 40 min |
| `03b_sensibilidade.R` | sensibilidade do RF à imputação e aos hiperparâmetros | — |
| `04_rsf.R` | Random Survival Forest | ≈ 4 h |
| `04b_sensibilidade.R` | sensibilidade do RSF (100 cm) | ≈ 6–9 h |
| `04c_rsf_probabilistico.R` | saída probabilística do RSF (Harrell, Brier com IPCW) | ≈ 17 min |
| `05_ipc_rf.R` | IPC-RF e RF com perfis completos | ≈ 17 min |
| `06_gam.R` | GAM de profundidade variável | ≈ 2 min |
| `06b_sensibilidade_gam.R` | sensibilidade do GAM (interações, escala log, Tweedie) | ≈ 47 min |
| `07_benchmark.R` | consolidação das métricas, comparação pareada por dobra, biomas e eficiência | ≈ 15 s |
| `08_simulacao.R` | simulação de censura (12 cenários × 5 modelos) | ≈ 9 h |
| `08b_incerteza.R` | intervalos de predição do IPC-RF (QRF ponderada) | ≈ 16 min |
| `09_figuras_finais.R` | figuras finais a partir das tabelas | — |
| `10_documentar_preditores.R` | inventário das covariáveis e importância por permutação do IPC-RF | — |

\* Tempos medidos no equipamento descrito abaixo, com 7 núcleos (— = não registrado).

## Ambiente computacional

Todos os resultados do TCC foram obtidos em:

| Item | Valor |
|---|---|
| Processador | AMD Ryzen 7 3700U (4 núcleos físicos, 8 lógicos) |
| Núcleos usados pelos modelos | 7 |
| Memória RAM | 18 GB |
| Sistema operacional | Windows 10, 64 bits |
| R | 4.5.0 |
| ranger | 0.18.0 |
| randomForestSRC | 3.6.2 |
| mgcv | 1.9.1 |
| survival | 3.8.3 |
| VIM | 7.0.0 |
| data.table | 1.17.8 |
| callr / ps | 3.7.6 / 1.9.1 |

Demais pacotes: `here`, `ggplot2`, `ragg`, `scales`, `patchwork`, `sf`, `geobr`, `missRanger`, `matrixStats`, `rstudioapi`.

Instalação dos pacotes no R:

```r
install.packages(c("here", "data.table", "ranger", "randomForestSRC", "survival",
                   "mgcv", "VIM", "missRanger", "callr", "ps", "matrixStats",
                   "ggplot2", "ragg", "scales", "patchwork", "sf", "geobr", "rstudioapi"))
```

O `00_ambiente.R` grava a configuração da máquina em `outputs/tabelas/00_ambiente.csv` e `outputs/00_sessionInfo.txt`. A eficiência computacional (tempo, CPU e memória) é medida com cada ajuste em um processo separado do R, para que o pico de memória corresponda apenas àquele modelo.

## Dados

- **Perfis de solo:** `data/raw/c3_2026_03_27_soildata_soc_modeling_survival.csv`, base processada do Repositório Brasileiro de Dados do Solo (SoilData) que alimenta a Coleção 3 do MapBiomas Solo. Dados de treinamento: MAPBIOMAS. *Training Field Soil Data for Annual Mapping of Soil Organic Carbon Stock (0–30 cm) in Brazil, 1985–2024 (MapBiomas Soil Collection 3, Beta Version)*. SoilData, 2025. doi:10.60502/SoilData/IUZOAK.
- **Limites dos biomas:** `data/raw/biomas_ibge2019.gpkg`, IBGE (2019), obtido pelo pacote `geobr`.
- **Após a limpeza:** 15.011 perfis e 48.333 camadas (1.000 pseudoamostras removidas).
- **Variável resposta:** estoque cumulativo de carbono orgânico do solo (g/m²) até 30 e 100 cm. Um perfil é completo quando atinge o limite ou o contato lítico, e censurado à direita quando a amostragem termina antes do limite sem atingir a rocha.

## Como citar

VERGANI, F. B. ROCHA, D. M. ROSA, A. S. **Aprendizado de máquina na modelagem de dados censurados**: estoque de carbono do solo em profundidade. 2026. Trabalho de Conclusão de Curso (Bacharelado em Ciência da Computação) – Universidade Tecnológica Federal do Paraná, Santa Helena, 2026.
