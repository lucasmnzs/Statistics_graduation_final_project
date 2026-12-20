# SVM para detecção de câncer de mama

**Trabalho de Conclusão de Curso, Bacharelado em Estatística, Universidade de Brasília (UnB), 2025**
Autor: Lucas Menezes e Silva · Orientador: Prof. Felipe Sousa Quintino

Aplicação de **Máquinas de Vetores de Suporte (SVM)** para classificar tumores de mama como benignos ou malignos a partir de atributos morfológicos das células. O trabalho une a fundamentação matemática do SVM (margem rígida e flexível, dual de Lagrange, condições KKT e funções kernel) à implementação em R.

> **Natureza do trabalho:** estudo **acadêmico** sobre uma **base pública histórica**. O modelo tem caráter experimental, não foi validado clinicamente e não substitui o diagnóstico médico.

## 1. Problema

Em triagem de câncer de mama, cada erro tem um custo diferente: um **falso positivo** (tumor benigno classificado como maligno) gera exames, biópsias e ansiedade desnecessários, e um **falso negativo** (tumor maligno classificado como benigno) atrasa o tratamento. O objetivo do trabalho foi **reduzir os falsos positivos sem perder acurácia**. Por isso, os hiperparâmetros foram escolhidos pelo **menor número de falsos positivos na validação**.

## 2. Dados

| Item | Detalhe |
|---|---|
| Base | **Breast Cancer Wisconsin (Original)**, [UCI Machine Learning Repository](https://archive.ics.uci.edu/dataset/15/breast+cancer+wisconsin+original), carregada pelo pacote `mlbench` (`data("BreastCancer")`) |
| Tamanho | 699 amostras; **683** depois de remover as 16 com valores ausentes (444 benignas e 239 malignas) |
| Variáveis | 9 atributos citológicos com notas de 1 a 10: espessura do aglomerado, uniformidade do tamanho e da forma celular, adesão marginal, tamanho da célula epitelial, núcleos desprotegidos, cromatina suave, nucléolos normais e mitoses |
| Alvo | `Class`: `benign` ou `malignant` |

Esta é a versão **Original** da base (9 atributos discretos). Ela é diferente da versão *Diagnostic* (30 atributos contínuos extraídos de imagens).

## 3. Metodologia

1. **Preparação:** remoção dos ausentes e conversão dos atributos para numérico.
2. **Divisão estratificada** (`set.seed(64324)`): 35% para treino, cerca de 20% para validação e cerca de 45% para teste (**309 amostras**).
3. **Busca de hiperparâmetros** em grade (`gamma` de 0,1 a 2 e `cost` de 1 a 6) para os kernels **linear, radial, sigmoide e polinomial**, escolhendo a combinação com **menos falsos positivos na validação**.
4. **Modelos finais:** SVM com kernel **polinomial** (grau 3, `gamma` = 0,1, `cost` = 1) e com kernel **linear**, os dois com validação cruzada de 10 folds no treino.
5. **Avaliação no teste:** matriz de confusão, acurácia, sensibilidade, especificidade, F1, Kappa, **AUC-ROC** e **estatística KS**, além do **teste de McNemar** para comparar os modelos.
6. **Importância das variáveis:** queda de acurácia ao retirar cada variável.
7. **PCA:** projeção nas duas primeiras componentes (75% da variância), usada para **visualizar** as fronteiras de decisão em 2D.

## 4. Resultados (conjunto de teste, 309 amostras)

| Métrica | SVM linear | **SVM polinomial (escolhido)** |
|---|---|---|
| Acurácia | 96,4% | **95,1%** |
| AUC-ROC | 0,997 | **0,997** |
| Estatística KS | 0,971 | **0,966** |
| Kappa | 0,921 | **0,890** |
| **Falsos positivos** (benigno → maligno) | 3 | **1** |
| Falsos negativos (maligno → benigno) | 8 | **14** |
| Malignos identificados (recall da classe maligna) | 92,6% | **87,0%** |
| Benignos identificados corretamente (especificidade) | 98,5% | **99,5%** |

**Leitura:**
- Os dois modelos separam muito bem as classes (AUC de 0,997 e KS acima de 0,96).
- O **kernel polinomial foi escolhido** porque cumpre o objetivo do trabalho: apenas **1 falso positivo** em 309 amostras.
- **Há uma troca:** o polinomial erra mais casos malignos (14 contra 8 do linear). Num uso clínico real, em que deixar passar um tumor maligno costuma ser o erro mais grave, o limiar de decisão precisaria ser recalibrado. Também seria preciso definir, junto com especialistas da área, qual erro priorizar.

> **Nota técnica:** a função `confusionMatrix` do `caret` usa `benign` como classe positiva (primeiro nível do fator). Por isso, na saída do R, a "Sensitivity" (0,995 no polinomial) se refere aos **benignos**. A tabela acima traz as métricas do ponto de vista da classe **maligna**, que é a de interesse clínico.

**Variáveis mais importantes** (queda de acurácia ao retirar a variável): núcleos desprotegidos (`Bare.nuclei`), uniformidade da forma celular (`Cell.shape`), adesão marginal (`Marg.adhesion`) e cromatina suave (`Bl.cromatin`). São atributos usados por patologistas para avaliar malignidade.

**PCA:** as duas primeiras componentes explicam cerca de 75% da variância e mostram boa separação visual entre as classes. Os modelos treinados nesse espaço 2D servem **só para visualizar** as fronteiras de decisão e não substituem os modelos com as 9 variáveis.

## 5. Como reproduzir

Pré-requisito: R 4.x (opcionalmente, RStudio).

```r
# Clone o repositório e abra o .Rmd no RStudio, ou rode no R:
rmarkdown::render("SVM_CancerDeMama_TCC_LucasMenezes - Final.Rmd")
```

O próprio `.Rmd` instala os pacotes que faltarem: `mlbench`, `e1071`, `caret`, `dplyr`, `ggplot2`, `reshape2`, `pROC`, `gridExtra` e `scales`. Os dados vêm do pacote `mlbench`, então não é preciso baixar nenhum arquivo.

Os resultados dos modelos principais (linear e polinomial) foram reproduzidos em dez/2026 com R 4.5.2 e batem com os do texto do TCC. Os modelos de visualização no espaço PCA podem variar um pouco conforme a versão dos pacotes.

## 6. Estrutura

```
tcc-R-code/
├── README.md
└── SVM_CancerDeMama_TCC_LucasMenezes - Final.Rmd   análise completa: dados, busca de hiperparâmetros, modelos, métricas, importância e PCA
```

## 7. Limitações

- Base pequena (683 amostras), antiga e com apenas 9 atributos discretos.
- Não houve validação externa nem clínica: os resultados valem para esta base.
- O critério de escolha (menos falsos positivos) aumenta os falsos negativos, como mostra a seção 4.
- Os escores do SVM não foram calibrados como probabilidades.

## 8. Stack

R · e1071 (SVM) · caret · pROC · ggplot2 · dplyr · R Markdown

## Referências

- Wolberg, W. H.; Mangasarian, O. L. (1990). *Multisurface method of pattern separation for medical diagnosis applied to breast cytology.* PNAS, 87(23), 9193-9196.
- UCI Machine Learning Repository: Breast Cancer Wisconsin (Original).
- Johnson, R. A.; Wichern, D. W. (2002). *Applied Multivariate Statistical Analysis.* Prentice Hall.

---

📫 [LinkedIn](https://www.linkedin.com/in/olucasmnzs) · [GitHub](https://github.com/lucasmnzs) · [Portfolio] (https://lucas-menezes.netlify.app/)
