# Código da Dissertação de Mestrado
Este repositório reúne o código em R desenvolvido no âmbito da dissertação de mestrado *Análise comparativa de estimadores de volatilidade: impacto no apreçamento de opções, na modelação estocástica e na medição de risco*.

## Organização dos ficheiros
A pasta `RMarkdown` contém três ficheiros R Markdown (.Rmd), que permitem reproduzir os cálculos, as simulações e os gráficos da dissertação:
- **01_estimadores_e_simulacao_gbm.Rmd** — Comparação dos estimadores de volatilidade Histórico, Parkinson, Garman–Klass e Rogers–Satchell, aplicação ao modelo de Black–Scholes e simulações de movimento Browniano geométrico.
- **02_modelos_SV.Rmd** — Estimação de parâmetros dos modelos de volatilidade estocástica Hull–White, Heston, Ornstein–Uhlenbeck e Ornstein–Uhlenbeck geométrico, simulação de trajetórias e análise de risco.
- **03_calibracao_heston.Rmd** — Calibração do modelo de Heston a preços de opções da Tesla e comparação com o modelo de Black–Scholes.

Esta pasta contém também o ficheiro `tesla_options.xlsx`, com os dados de opções e as taxas de juro utilizadas na calibração, incluindo os cálculos de interpolação.

A pasta `Resultados` contém os documentos Markdown (.md) gerados a partir dos respetivos ficheiros R Markdown, permitindo consultar diretamente o código, os resultados numéricos e os gráficos, sem necessidade de executar o código:
- [01 — Estimadores de Volatilidade e Simulação GBM](Resultados/01_estimadores_e_simulacao_gbm.md)
- [02 — Modelos de Volatilidade Estocástica](Resultados/02_modelos_SV.md)
- [03 — Calibração do Modelo de Heston](Resultados/03_calibracao_heston.md)

As respetivas pastas de figuras contêm os gráficos gerados durante a execução dos documentos.
