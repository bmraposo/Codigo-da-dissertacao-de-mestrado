Estimadores de Volatilidade e Simulação GBM
================
Bernardo Raposo

# Abordagem com Dados Reais

## Bibliotecas

``` r
library(tidyquant)
```

    ## Registered S3 method overwritten by 'quantmod':
    ##   method            from
    ##   as.zoo.data.frame zoo

    ## ── Attaching core tidyquant packages ─────────────────────── tidyquant 1.0.11 ──
    ## ✔ PerformanceAnalytics 2.0.8      ✔ TTR                  0.24.4
    ## ✔ quantmod             0.4.28     ✔ xts                  0.14.1
    ## ── Conflicts ────────────────────────────────────────── tidyquant_conflicts() ──
    ## ✖ zoo::as.Date()                 masks base::as.Date()
    ## ✖ zoo::as.Date.numeric()         masks base::as.Date.numeric()
    ## ✖ PerformanceAnalytics::legend() masks graphics::legend()
    ## ✖ quantmod::summary()            masks base::summary()
    ## ℹ Use the conflicted package (<http://conflicted.r-lib.org/>) to force all conflicts to become errors

``` r
library(dplyr)
```

    ## 
    ## ######################### Warning from 'xts' package ##########################
    ## #                                                                             #
    ## # The dplyr lag() function breaks how base R's lag() function is supposed to  #
    ## # work, which breaks lag(my_xts). Calls to lag(my_xts) that you type or       #
    ## # source() into this session won't work correctly.                            #
    ## #                                                                             #
    ## # Use stats::lag() to make sure you're not using dplyr::lag(), or you can add #
    ## # conflictRules('dplyr', exclude = 'lag') to your .Rprofile to stop           #
    ## # dplyr from breaking base R's lag() function.                                #
    ## #                                                                             #
    ## # Code in packages is not affected. It's protected by R's namespace mechanism #
    ## # Set `options(xts.warn_dplyr_breaks_lag = FALSE)` to suppress this warning.  #
    ## #                                                                             #
    ## ###############################################################################
    ## 
    ## Attaching package: 'dplyr'
    ## 
    ## The following objects are masked from 'package:xts':
    ## 
    ##     first, last
    ## 
    ## The following objects are masked from 'package:stats':
    ## 
    ##     filter, lag
    ## 
    ## The following objects are masked from 'package:base':
    ## 
    ##     intersect, setdiff, setequal, union

``` r
library(ggplot2)
```

## Cálculo das estimativas de volatilidade

``` r
calculo_vol <- function(ticker, from_date, to_date) { 
  # Recolha de dados
  dados <- tq_get(ticker, from = from_date, to = to_date) %>%
    select(date, open, high, low, close) %>%
    arrange(date) %>%
    mutate(
      u = log(high / open),
      d = log(low / open),
      c = log(close / open),
      li = log(high / low)) 
  
  dados <- dados %>%
    mutate(log_ret = log(close / lag(close)))
  
  dados <- na.omit(dados)  
  
  n_dias <- nrow(dados)
  
  # Método histórico
  sigma_historica <- sd(dados$log_ret) * sqrt(252)
  
  # Método - Parkinson
  const_park <- 1 / (4 * log(2)) 
  D_l <- (const_park / nrow(dados)) * sum(dados$li^2)
  sigma_parkinson <- sqrt(D_l) * sqrt(252)
  
  # Garman-Klass
  termos_gk <- 0.5 * (dados$u - dados$d)^2 - (2 * log(2) - 1) * dados$c^2
  var_media_gk <- mean(termos_gk)
  sigma_gk <- sqrt(var_media_gk) * sqrt(252)
  
  # Rogers-Satchell
  termos_rs <- dados$u * (dados$u - dados$c) + dados$d * (dados$d - dados$c)
  var_media_rs <- mean(termos_rs)
  sigma_rs <- sqrt(var_media_rs) * sqrt(252)
  
  print(
    ggplot(dados, aes(x = date, y = close)) +
      geom_line(color = "blue", size = 0.8) +
      labs(title = paste("Gráfico -", ticker),
           subtitle = paste("De", from_date, "a", to_date),
           x = "Data", y = "Preço") +
      theme_minimal() +
      theme(plot.title = element_text(face = "bold"))
  )
  return(data.frame(
    n_observacoes = n_dias,
    ticker = ticker,
    vol_parkinson = sigma_parkinson,
    vol_gk = sigma_gk,
    vol_rs = sigma_rs,
    vol_historica = sigma_historica,
    ultimo_preco = tail(dados$close, 1) 
  ))
}

tsla_vol <- calculo_vol("TSLA", from_date = "2025-01-01", to_date = "2026-01-01");
```

    ## Warning: Using `size` aesthetic for lines was deprecated in ggplot2 3.4.0.
    ## ℹ Please use `linewidth` instead.
    ## This warning is displayed once every 8 hours.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

![](01_estimadores_e_simulacao_gbm_files/figure-gfm/unnamed-chunk-2-1.png)<!-- -->

``` r
tsla_vol 
```

    ##   n_observacoes ticker vol_parkinson    vol_gk    vol_rs vol_historica
    ## 1           249   TSLA     0.5062784 0.4986403 0.4949104     0.6302458
    ##   ultimo_preco
    ## 1       449.72

``` r
meta_vol <- calculo_vol("META", from_date = "2025-01-01", to_date = "2026-01-01");meta_vol 
```

![](01_estimadores_e_simulacao_gbm_files/figure-gfm/unnamed-chunk-2-2.png)<!-- -->

    ##   n_observacoes ticker vol_parkinson   vol_gk   vol_rs vol_historica
    ## 1           249   META     0.2960492 0.295269 0.298729     0.3778376
    ##   ultimo_preco
    ## 1       660.09

``` r
nvda_vol <- calculo_vol("NVDA", from_date = "2025-01-01", to_date = "2026-01-01");nvda_vol 
```

![](01_estimadores_e_simulacao_gbm_files/figure-gfm/unnamed-chunk-2-3.png)<!-- -->

    ##   n_observacoes ticker vol_parkinson    vol_gk    vol_rs vol_historica
    ## 1           249   NVDA      0.387035 0.3796416 0.3764472     0.4984168
    ##   ultimo_preco
    ## 1        186.5

``` r
AMD_vol <- calculo_vol("AMD", from_date = "2025-01-01", to_date = "2026-01-01");AMD_vol 
```

![](01_estimadores_e_simulacao_gbm_files/figure-gfm/unnamed-chunk-2-4.png)<!-- -->

    ##   n_observacoes ticker vol_parkinson    vol_gk    vol_rs vol_historica
    ## 1           249    AMD     0.4312599 0.4224446 0.4141552     0.5892415
    ##   ultimo_preco
    ## 1       214.16

``` r
Cola_vol <- calculo_vol("KO",  from_date = "2025-01-01", to_date = "2026-01-01"); Cola_vol 
```

![](01_estimadores_e_simulacao_gbm_files/figure-gfm/unnamed-chunk-2-5.png)<!-- -->

    ##   n_observacoes ticker vol_parkinson    vol_gk    vol_rs vol_historica
    ## 1           249     KO     0.1547748 0.1569746 0.1577368      0.176561
    ##   ultimo_preco
    ## 1        69.91

``` r
McDonalds_vol <- calculo_vol("MCD",  from_date = "2025-01-01", to_date = "2026-01-01"); McDonalds_vol 
```

![](01_estimadores_e_simulacao_gbm_files/figure-gfm/unnamed-chunk-2-6.png)<!-- -->

    ##   n_observacoes ticker vol_parkinson    vol_gk    vol_rs vol_historica
    ## 1           249    MCD     0.1689392 0.1717211 0.1742522     0.1862281
    ##   ultimo_preco
    ## 1       305.63

``` r
amzn_vol <- calculo_vol("AMZN",  from_date = "2025-01-01", to_date = "2026-01-01"); amzn_vol 
```

![](01_estimadores_e_simulacao_gbm_files/figure-gfm/unnamed-chunk-2-7.png)<!-- -->

    ##   n_observacoes ticker vol_parkinson    vol_gk    vol_rs vol_historica
    ## 1           249   AMZN     0.2668549 0.2650473 0.2651469     0.3433164
    ##   ultimo_preco
    ## 1       230.82

``` r
nike_vol <- calculo_vol("NKE",  from_date = "2025-01-01", to_date = "2026-01-01"); nike_vol 
```

![](01_estimadores_e_simulacao_gbm_files/figure-gfm/unnamed-chunk-2-8.png)<!-- -->

    ##   n_observacoes ticker vol_parkinson    vol_gk    vol_rs vol_historica
    ## 1           249    NKE     0.2942702 0.2908334 0.2882114     0.4206885
    ##   ultimo_preco
    ## 1        63.71

``` r
BankAmerica_vol <- calculo_vol("BAC",  from_date = "2025-01-01", to_date = "2026-01-01"); BankAmerica_vol 
```

![](01_estimadores_e_simulacao_gbm_files/figure-gfm/unnamed-chunk-2-9.png)<!-- -->

    ##   n_observacoes ticker vol_parkinson    vol_gk    vol_rs vol_historica
    ## 1           249    BAC     0.2311723 0.2384251 0.2383751      0.271156
    ##   ultimo_preco
    ## 1           55

``` r
JNJ_vol <- calculo_vol("JNJ",  from_date = "2025-01-01", to_date = "2026-01-01"); JNJ_vol 
```

![](01_estimadores_e_simulacao_gbm_files/figure-gfm/unnamed-chunk-2-10.png)<!-- -->

    ##   n_observacoes ticker vol_parkinson    vol_gk    vol_rs vol_historica
    ## 1           249    JNJ     0.1718312 0.1715729 0.1704449     0.1966044
    ##   ultimo_preco
    ## 1       206.95

## Apreçamento de opções de compra

Volatilidades implícitas de mercado observadas a 02/01/2026. Fonte:
AlphaQuery (<https://www.alphaquery.com/>)

``` r
#Fórmula de Black-Scholes - Call
Call <- function(S,K,TT,r,sigma){
  d1 <- (log(S/K)+(r+sigma^2/2)*TT)/(sigma*sqrt(TT))
  d2 <- d1-sigma*sqrt(TT)
  price <- S*pnorm(d1)-exp(-r*TT)*K*pnorm(d2)
  return(price)
}

precos_calls <- function(S, sigma, r = 0.01, T = 1) {
  K <- c(
    ITM = 0.97 * S,
    ATM = S,
    OTM = 1.03 * S
  )
  
  Call(S, K, T, r, sigma)
}

S <- tail(tsla_vol$ultimo_preco, 1);S 
```

    ## [1] 449.72

``` r
# sigmas a usar
vol_parkinson_tsla <- tsla_vol$vol_parkinson;vol_parkinson_tsla 
```

    ## [1] 0.5062784

``` r
vol_gk_tsla <- tsla_vol$vol_gk; vol_gk_tsla
```

    ## [1] 0.4986403

``` r
vol_rs_tsla <- tsla_vol$vol_rs; vol_rs_tsla
```

    ## [1] 0.4949104

``` r
vol_historica_tsla <- tsla_vol$vol_historica;vol_historica_tsla 
```

    ## [1] 0.6302458

``` r
# Preço de Calls para TSLA - usando sigma_parkinson 
precos_calls(S, vol_parkinson_tsla)
```

    ##      ITM      ATM      OTM 
    ## 97.28119 91.67911 86.38430

``` r
# Preço de Calls para TSLA - usando sigma_historica 
precos_calls(S, vol_historica_tsla)
```

    ##      ITM      ATM      OTM 
    ## 118.1580 112.9275 107.9395

``` r
# Preço de Calls para TSLA - usando sigma_gk 
precos_calls(S, vol_gk_tsla)
```

    ##      ITM      ATM      OTM 
    ## 95.98419 90.35819 85.04446

``` r
# Preço de Calls para TSLA - usando sigma_rs 
precos_calls(S, vol_rs_tsla)
```

    ##      ITM      ATM      OTM 
    ## 95.35043 89.71270 84.38974

``` r
# Preço de Calls para TSLA - usando sigma_implicita - 0.4796
vol_imp_tsla <- 0.4796;vol_imp_tsla
```

    ## [1] 0.4796

``` r
precos_calls(S, vol_imp_tsla)
```

    ##      ITM      ATM      OTM 
    ## 92.74628 87.06001 81.69915

``` r
# Preço de Calls para JNJ: 
JNJ_vol
```

    ##   n_observacoes ticker vol_parkinson    vol_gk    vol_rs vol_historica
    ## 1           249    JNJ     0.1718312 0.1715729 0.1704449     0.1966044
    ##   ultimo_preco
    ## 1       206.95

``` r
# sigmas a usar
vol_parkinson_JNJ <- JNJ_vol$vol_parkinson;vol_parkinson_JNJ 
```

    ## [1] 0.1718312

``` r
vol_historica_JNJ <- JNJ_vol$vol_historica;vol_historica_JNJ 
```

    ## [1] 0.1966044

``` r
vol_gk_JNJ <- JNJ_vol$vol_gk; vol_gk_JNJ
```

    ## [1] 0.1715729

``` r
vol_rs_JNJ <- JNJ_vol$vol_rs; vol_rs_JNJ
```

    ## [1] 0.1704449

``` r
S2 <- tail(JNJ_vol$ultimo_preco, 1);S2 
```

    ## [1] 206.95

``` r
# Preço de Calls para JNJ - usando os vários sigmas
precos_calls(S2,vol_historica_JNJ)
```

    ##      ITM      ATM      OTM 
    ## 20.32146 17.17552 14.40270

``` r
precos_calls(S2,vol_parkinson_JNJ)
```

    ##      ITM      ATM      OTM 
    ## 18.37339 15.15205 12.35766

``` r
precos_calls(S2,vol_gk_JNJ)
```

    ##      ITM      ATM      OTM 
    ## 18.35314 15.13094 12.33635

``` r
precos_calls(S2,vol_rs_JNJ)
```

    ##      ITM      ATM      OTM 
    ## 18.26472 15.03878 12.24326

``` r
# Preço de Calls para JNJ - usando sigma_implicita - 0.2133
vol_imp_jnj <- 0.2133;vol_imp_jnj
```

    ## [1] 0.2133

``` r
precos_calls(S2,vol_imp_jnj)
```

    ##      ITM      ATM      OTM 
    ## 21.63922 18.53825 15.78106

``` r
# META
meta_vol
```

    ##   n_observacoes ticker vol_parkinson   vol_gk   vol_rs vol_historica
    ## 1           249   META     0.2960492 0.295269 0.298729     0.3778376
    ##   ultimo_preco
    ## 1       660.09

``` r
vol_historica_meta <- meta_vol$vol_historica;vol_historica_meta 
```

    ## [1] 0.3778376

``` r
vol_parkinson_meta <- meta_vol$vol_parkinson;vol_parkinson_meta
```

    ## [1] 0.2960492

``` r
vol_gk_meta <- meta_vol$vol_gk; vol_gk_meta
```

    ## [1] 0.295269

``` r
vol_rs_meta <- meta_vol$vol_rs; vol_rs_meta
```

    ## [1] 0.298729

``` r
S3 <- tail(meta_vol$ultimo_preco, 1);S3 
```

    ## [1] 660.09

``` r
# Preço de Calls para META 
precos_calls(S3,vol_historica_meta)
```

    ##       ITM       ATM       OTM 
    ## 110.58471 101.73620  93.50041

``` r
precos_calls(S3,vol_parkinson_meta)
```

    ##      ITM      ATM      OTM 
    ## 89.92861 80.61850 72.09535

``` r
precos_calls(S3,vol_gk_meta)
```

    ##      ITM      ATM      OTM 
    ## 89.73132 80.41641 71.89058

``` r
precos_calls(S3,vol_rs_meta)
```

    ##      ITM      ATM      OTM 
    ## 90.60626 81.31256 72.79861

``` r
# Preço de Calls para META - usando sigma_implicita - 0.3759
vol_imp_meta <- 0.3759;vol_imp_meta
```

    ## [1] 0.3759

``` r
precos_calls(S3,vol_imp_meta)
```

    ##       ITM       ATM       OTM 
    ## 110.09631 101.23761  92.99491

``` r
# NVDA 
nvda_vol
```

    ##   n_observacoes ticker vol_parkinson    vol_gk    vol_rs vol_historica
    ## 1           249   NVDA      0.387035 0.3796416 0.3764472     0.4984168
    ##   ultimo_preco
    ## 1        186.5

``` r
vol_historica_nvda <- nvda_vol$vol_historica;vol_historica_nvda 
```

    ## [1] 0.4984168

``` r
vol_parkinson_nvda <- nvda_vol$vol_parkinson;vol_parkinson_nvda 
```

    ## [1] 0.387035

``` r
vol_gk_nvda <- nvda_vol$vol_gk; vol_gk_nvda
```

    ## [1] 0.3796416

``` r
vol_rs_nvda <- nvda_vol$vol_rs; vol_rs_nvda
```

    ## [1] 0.3764472

``` r
S4 <- tail(nvda_vol$ultimo_preco, 1);S4 
```

    ## [1] 186.5

``` r
# Preço de Calls para NVDA  
precos_calls(S4,vol_historica_nvda)
```

    ##      ITM      ATM      OTM 
    ## 39.78914 37.45573 35.25189

``` r
precos_calls(S4,vol_parkinson_nvda)
```

    ##      ITM      ATM      OTM 
    ## 31.89908 29.41259 27.09497

``` r
precos_calls(S4,vol_gk_nvda)
```

    ##      ITM      ATM      OTM 
    ## 31.37276 28.87540 26.55030

``` r
precos_calls(S4,vol_rs_nvda)
```

    ##      ITM      ATM      OTM 
    ## 31.14528 28.64318 26.31486

``` r
# Preço de Calls para NVDA - usando sigma_implicita - 0.3647
vol_imp_nvda <- 0.3647;vol_imp_nvda
```

    ## [1] 0.3647

``` r
precos_calls(S4,vol_imp_nvda)
```

    ##      ITM      ATM      OTM 
    ## 30.30834 27.78863 25.44848

``` r
# AMD
AMD_vol
```

    ##   n_observacoes ticker vol_parkinson    vol_gk    vol_rs vol_historica
    ## 1           249    AMD     0.4312599 0.4224446 0.4141552     0.5892415
    ##   ultimo_preco
    ## 1       214.16

``` r
vol_historica_AMD <- AMD_vol$vol_historica;vol_historica_AMD 
```

    ## [1] 0.5892415

``` r
vol_parkinson_AMD <- AMD_vol$vol_parkinson;vol_parkinson_AMD 
```

    ## [1] 0.4312599

``` r
vol_gk_AMD <- AMD_vol$vol_gk; vol_gk_AMD
```

    ## [1] 0.4224446

``` r
vol_rs_AMD <- AMD_vol$vol_rs; vol_rs_AMD
```

    ## [1] 0.4141552

``` r
S5 <- tail(AMD_vol$ultimo_preco, 1);S5 
```

    ## [1] 214.16

``` r
# Preço de Calls para AMD 
precos_calls(S5,vol_historica_AMD)
```

    ##      ITM      ATM      OTM 
    ## 52.99775 50.44987 48.02630

``` r
precos_calls(S5,vol_parkinson_AMD)
```

    ##      ITM      ATM      OTM 
    ## 40.23838 37.45540 34.84570

``` r
precos_calls(S5,vol_gk_AMD)
```

    ##      ITM      ATM      OTM 
    ## 39.52016 36.72308 34.10304

``` r
precos_calls(S5,vol_rs_AMD)
```

    ##      ITM      ATM      OTM 
    ## 38.84430 36.03383 33.40409

``` r
# Preço de Calls para AMD - usando sigma_implicita - 0.4963
vol_imp_AMD <- 0.4963;vol_imp_AMD
```

    ## [1] 0.4963

``` r
precos_calls(S5,vol_imp_AMD)
```

    ##      ITM      ATM      OTM 
    ## 45.51903 42.83639 40.30319

``` r
# KO
Cola_vol
```

    ##   n_observacoes ticker vol_parkinson    vol_gk    vol_rs vol_historica
    ## 1           249     KO     0.1547748 0.1569746 0.1577368      0.176561
    ##   ultimo_preco
    ## 1        69.91

``` r
vol_historica_Cola <- Cola_vol$vol_historica;vol_historica_Cola 
```

    ## [1] 0.176561

``` r
vol_parkinson_Cola <- Cola_vol$vol_parkinson;vol_parkinson_Cola 
```

    ## [1] 0.1547748

``` r
vol_gk_Cola <- Cola_vol$vol_gk; vol_gk_Cola
```

    ## [1] 0.1569746

``` r
vol_rs_Cola <- Cola_vol$vol_rs; vol_rs_Cola
```

    ## [1] 0.1577368

``` r
S6 <- tail(Cola_vol$ultimo_preco, 1);S6 
```

    ## [1] 69.91

``` r
# Preço de Calls para KO  
precos_calls(S6,vol_historica_Cola)
```

    ##      ITM      ATM      OTM 
    ## 6.332090 5.249073 4.306428

``` r
precos_calls(S6,vol_parkinson_Cola)
```

    ##      ITM      ATM      OTM 
    ## 5.756193 4.647663 3.699210

``` r
precos_calls(S6,vol_gk_Cola)
```

    ##      ITM      ATM      OTM 
    ## 5.814149 4.708399 3.760493

``` r
precos_calls(S6,vol_rs_Cola)
```

    ##      ITM      ATM      OTM 
    ## 5.834241 4.729443 3.781728

``` r
# Preço de Calls para KO - usando sigma_implicita - 0.1376
vol_imp_Cola <- 0.1376;vol_imp_Cola
```

    ## [1] 0.1376

``` r
precos_calls(S6,vol_imp_Cola)
```

    ##      ITM      ATM      OTM 
    ## 5.305682 4.173432 3.221100

``` r
# MCD
McDonalds_vol
```

    ##   n_observacoes ticker vol_parkinson    vol_gk    vol_rs vol_historica
    ## 1           249    MCD     0.1689392 0.1717211 0.1742522     0.1862281
    ##   ultimo_preco
    ## 1       305.63

``` r
vol_historica_McD <- McDonalds_vol$vol_historica;vol_historica_McD 
```

    ## [1] 0.1862281

``` r
vol_parkinson_McD <- McDonalds_vol$vol_parkinson;vol_parkinson_McD 
```

    ## [1] 0.1689392

``` r
vol_gk_McD <- McDonalds_vol$vol_gk; vol_gk_McD
```

    ## [1] 0.1717211

``` r
vol_rs_McD <- McDonalds_vol$vol_rs; vol_rs_McD
```

    ## [1] 0.1742522

``` r
S7 <- tail(McDonalds_vol$ultimo_preco, 1);S7 
```

    ## [1] 305.63

``` r
# Preço de Calls para MCD  
precos_calls(S7,vol_historica_McD)
```

    ##      ITM      ATM      OTM 
    ## 28.80447 24.11394 20.00521

``` r
precos_calls(S7,vol_parkinson_McD)
```

    ##      ITM      ATM      OTM 
    ## 26.79965 22.02802 17.89771

``` r
precos_calls(S7,vol_gk_McD)
```

    ##      ITM      ATM      OTM 
    ## 27.12163 22.36372 18.23676

``` r
precos_calls(S7,vol_rs_McD)
```

    ##      ITM      ATM      OTM 
    ## 27.41481 22.66914 18.54526

``` r
# Preço de Calls para MCD - usando sigma_implicita - 0.1618
vol_imp_McD <- 0.1618;vol_imp_McD
```

    ## [1] 0.1618

``` r
precos_calls(S7,vol_imp_McD)
```

    ##      ITM      ATM      OTM 
    ## 25.97460 21.16642 17.02779

``` r
# AMZN
amzn_vol
```

    ##   n_observacoes ticker vol_parkinson    vol_gk    vol_rs vol_historica
    ## 1           249   AMZN     0.2668549 0.2650473 0.2651469     0.3433164
    ##   ultimo_preco
    ## 1       230.82

``` r
vol_historica_amzn <- amzn_vol$vol_historica;vol_historica_amzn 
```

    ## [1] 0.3433164

``` r
vol_parkinson_amzn <- amzn_vol$vol_parkinson;vol_parkinson_amzn 
```

    ## [1] 0.2668549

``` r
vol_gk_amzn <- amzn_vol$vol_gk; vol_gk_amzn
```

    ## [1] 0.2650473

``` r
vol_rs_amzn <- amzn_vol$vol_rs; vol_rs_amzn
```

    ## [1] 0.2651469

``` r
S8 <- tail(amzn_vol$ultimo_preco, 1);S8 
```

    ## [1] 230.82

``` r
# Preço de Calls para AMZN 
precos_calls(S8,vol_historica_amzn)
```

    ##      ITM      ATM      OTM 
    ## 35.62357 32.46431 29.54154

``` r
precos_calls(S8,vol_parkinson_amzn)
```

    ##      ITM      ATM      OTM 
    ## 28.86458 25.54378 22.52880

``` r
precos_calls(S8,vol_gk_amzn)
```

    ##      ITM      ATM      OTM 
    ## 28.70476 25.37974 22.36264

``` r
precos_calls(S8,vol_rs_amzn)
```

    ##      ITM      ATM      OTM 
    ## 28.71357 25.38878 22.37180

``` r
# Preço de Calls para AMZN - usando sigma_implicita - 0.2953
vol_imp_amzn <- 0.2953;vol_imp_amzn
```

    ## [1] 0.2953

``` r
precos_calls(S8,vol_imp_amzn)
```

    ##      ITM      ATM      OTM 
    ## 31.37995 28.12278 25.14151

``` r
# NIKE
nike_vol
```

    ##   n_observacoes ticker vol_parkinson    vol_gk    vol_rs vol_historica
    ## 1           249    NKE     0.2942702 0.2908334 0.2882114     0.4206885
    ##   ultimo_preco
    ## 1        63.71

``` r
vol_historica_nike <- nike_vol$vol_historica;vol_historica_nike 
```

    ## [1] 0.4206885

``` r
vol_parkinson_nike <- nike_vol$vol_parkinson;vol_parkinson_nike 
```

    ## [1] 0.2942702

``` r
vol_gk_nike <- nike_vol$vol_gk; vol_gk_nike
```

    ## [1] 0.2908334

``` r
vol_rs_nike <- nike_vol$vol_rs; vol_rs_nike
```

    ## [1] 0.2882114

``` r
S9 <- tail(nike_vol$ultimo_preco, 1);S9 
```

    ## [1] 63.71

``` r
# Preço de Calls para NIKE  
precos_calls(S9,vol_historica_nike)
```

    ##      ITM      ATM      OTM 
    ## 11.71418 10.88125 10.10121

``` r
precos_calls(S9,vol_parkinson_nike)
```

    ##      ITM      ATM      OTM 
    ## 8.636231 7.736588 6.913369

``` r
precos_calls(S9,vol_gk_nike)
```

    ##      ITM      ATM      OTM 
    ## 8.552345 7.650647 6.826292

``` r
precos_calls(S9,vol_rs_nike)
```

    ##      ITM      ATM      OTM 
    ## 8.488346 7.585068 6.759848

``` r
# Preço de Calls para NIKE - usando sigma_implicita - 0.2895
vol_imp_nike <- 0.2895;vol_imp_nike
```

    ## [1] 0.2895

``` r
precos_calls(S9,vol_imp_nike)
```

    ##      ITM      ATM      OTM 
    ## 8.519800 7.617299 6.792504

``` r
# BAC 
BankAmerica_vol
```

    ##   n_observacoes ticker vol_parkinson    vol_gk    vol_rs vol_historica
    ## 1           249    BAC     0.2311723 0.2384251 0.2383751      0.271156
    ##   ultimo_preco
    ## 1           55

``` r
vol_historica_bac <- BankAmerica_vol$vol_historica;vol_historica_bac 
```

    ## [1] 0.271156

``` r
vol_parkinson_bac <- BankAmerica_vol$vol_parkinson;vol_parkinson_bac 
```

    ## [1] 0.2311723

``` r
vol_gk_bac <- BankAmerica_vol$vol_gk; vol_gk_bac
```

    ## [1] 0.2384251

``` r
vol_rs_bac <- BankAmerica_vol$vol_rs; vol_rs_bac
```

    ## [1] 0.2383751

``` r
S10 <- tail(BankAmerica_vol$ultimo_preco, 1);S10 
```

    ## [1] 55

``` r
# Preço de Calls para BAC - usando sigma_historica 
precos_calls(S10,vol_historica_bac)
```

    ##      ITM      ATM      OTM 
    ## 6.968498 6.179589 5.462377

``` r
precos_calls(S10,vol_parkinson_bac)
```

    ##      ITM      ATM      OTM 
    ## 6.126585 5.314211 4.586091

``` r
precos_calls(S10,vol_gk_bac)
```

    ##      ITM      ATM      OTM 
    ## 6.279184 5.471327 4.745138

``` r
precos_calls(S10,vol_rs_bac)
```

    ##      ITM      ATM      OTM 
    ## 6.278131 5.470244 4.744041

``` r
# Preço de Calls para BAC - usando sigma_implicita - 0.2501
vol_imp_bac <- 0.2501;vol_imp_bac
```

    ## [1] 0.2501

``` r
precos_calls(S10,vol_imp_bac)
```

    ##      ITM      ATM      OTM 
    ## 6.524959 5.724111 5.001079

# Abordagem com Dados simulados

## Simulação de trajetórias de preços - GBM

``` r
sim_trajetoria <- function(S0, mu, sigma, dias, passos_dia, delta_t) {
  n <- dias * passos_dia 
  
  retornos <- rnorm(n, mean = (mu - 0.5 * sigma^2) * delta_t, sd = sigma * sqrt(delta_t))
  log_precos <- c(log(S0), cumsum(retornos) + log(S0)) 
  precos <- exp(log_precos)
  
  precos_por_dia <- matrix(precos[-1], nrow = passos_dia)  
  fechos <- precos_por_dia[passos_dia, ] 
  aberturas <- c(S0, fechos[1:(dias-1)]) 
  maximos <- apply(precos_por_dia, 2, max) 
  minimos <- apply(precos_por_dia, 2, min)
  
  return(data.frame( 
    dia = 1:dias,
    open = aberturas,
    high = maximos,
    low = minimos,
    close = fechos
  ))
}
```

## Implementação dos estimadores de volatilidade

``` r
estimar_volatilidades <- function(dados) { 
  
  # Parkinson
  li <- log(dados$high / dados$low)
  const_park <- 1 / (4 * log(2)) 
  D_l <- (const_park / nrow(dados)) * sum(li^2)
  sigma_parkinson <- sqrt(D_l) * sqrt(252) 
  
  # Histórico
  log_ret <- diff(log(dados$close)) 
  sigma_historica <- sd(log_ret) * sqrt(252) 
  
  # variáveis para GK e RS
  u <- log(dados$high / dados$open)
  d <- log(dados$low / dados$open)
  c <- log(dados$close / dados$open)
  
  # Garman-Klass
  termos_gk <- 0.5 * (u - d)^2 - (2 * log(2) - 1) * c^2
  var_media_gk <- mean(termos_gk)
  sigma_gk <- sqrt(var_media_gk) * sqrt(252)
  
  # Rogers-Satchell 
  termos_rs <- u * (u - c) + d * (d - c)
  var_media_rs <- mean(termos_rs)
  sigma_rs <- sqrt(var_media_rs) * sqrt(252)
  
  return(c(vol_parkinson = sigma_parkinson, 
           vol_historica = sigma_historica,
           vol_gk = sigma_gk,
           vol_rs = sigma_rs))
}
```

## Definição dos parâmetros e cenários de simulação

- sigma_real = 0.2, 0.4, 0.6, 0.8, 1.0
- passos_dia = 100 e 1000

Alterar os dois parâmetros abaixo para reproduzir cada cenário.

``` r
set.seed(110)
nsimul <- 1000 

S0 <- 100 
mu <- 0.5 
dias <- 252

sigma_real <- 1 
passos_dia <- 100 

delta_t <- 1/(dias*passos_dia)
```

## Execução da simulação de Monte Carlo

``` r
vols_parkinson <- numeric(nsimul)
vols_historica <- numeric(nsimul)
vols_gk <- numeric(nsimul)       
vols_rs <- numeric(nsimul)

for (i in 1:nsimul) {
  traj <- sim_trajetoria(S0, mu, sigma_real, dias, passos_dia, delta_t) 
  vols <- estimar_volatilidades(traj) 
  vols_parkinson[i] <- vols[1]
  vols_historica[i] <- vols[2]
  vols_gk[i] <- vols[3]          
  vols_rs[i] <- vols[4]          
}
```

## Avaliação do desempenho dos estimadores

``` r
mean(vols_historica)
```

    ## [1] 0.9982703

``` r
mean(vols_parkinson)  
```

    ## [1] 0.9301568

``` r
mean(vols_gk)
```

    ## [1] 0.9021735

``` r
mean(vols_rs)
```

    ## [1] 0.9031777

``` r
sigma_real
```

    ## [1] 1

``` r
# enviesamento
enviesamento_historica <- mean(vols_historica) - sigma_real;enviesamento_historica
```

    ## [1] -0.001729655

``` r
enviesamento_parkinson <- mean(vols_parkinson) - sigma_real;enviesamento_parkinson
```

    ## [1] -0.06984319

``` r
enviesamento_gk <- mean(vols_gk) - sigma_real;enviesamento_gk
```

    ## [1] -0.09782649

``` r
enviesamento_rs <- mean(vols_rs) - sigma_real;enviesamento_rs
```

    ## [1] -0.0968223

``` r
# desvios padrão
sd(vols_historica) 
```

    ## [1] 0.04349071

``` r
sd(vols_parkinson) 
```

    ## [1] 0.01908454

``` r
sd(vols_gk)
```

    ## [1] 0.01565525

``` r
sd(vols_rs)
```

    ## [1] 0.01851858

``` r
# variância
sd(vols_historica)^2
```

    ## [1] 0.001891442

``` r
sd(vols_parkinson)^2 
```

    ## [1] 0.0003642197

``` r
sd(vols_gk)^2
```

    ## [1] 0.0002450869

``` r
sd(vols_rs)^2
```

    ## [1] 0.0003429377

``` r
# EQM - método histórico:
enviesamento_historica^2
```

    ## [1] 2.991705e-06

``` r
EQM_historica <- enviesamento_historica^2 + var(vols_historica);EQM_historica 
```

    ## [1] 0.001894434

``` r
# EQM -  Parkinson:
enviesamento_parkinson^2
```

    ## [1] 0.004878071

``` r
EQM_parkinson <- enviesamento_parkinson^2 + var(vols_parkinson);EQM_parkinson 
```

    ## [1] 0.005242291

``` r
# EQM - Garman-Klass
enviesamento_gk^2
```

    ## [1] 0.009570021

``` r
EQM_gk <- enviesamento_gk^2 + var(vols_gk);EQM_gk
```

    ## [1] 0.009815108

``` r
# EQM - Rogers-Satchell
enviesamento_rs^2
```

    ## [1] 0.009374559

``` r
EQM_rs <- enviesamento_rs^2 + var(vols_rs);EQM_rs
```

    ## [1] 0.009717496

``` r
resumo_final <- data.frame(
  Metodo = c("Histórico", "Parkinson", "Garman-Klass", "Rogers-Satchell"),
  Media = c(mean(vols_historica), mean(vols_parkinson), mean(vols_gk), mean(vols_rs)),
  Enviesamento = c(enviesamento_historica, enviesamento_parkinson, enviesamento_gk, enviesamento_rs),
  Desvio_Padrao = c(sd(vols_historica), sd(vols_parkinson), sd(vols_gk), sd(vols_rs)),
  Variancia = c(var(vols_historica), var(vols_parkinson), var(vols_gk), var(vols_rs)),
  EQM = c(EQM_historica, EQM_parkinson, EQM_gk, EQM_rs)
)

print(resumo_final)
```

    ##            Metodo     Media Enviesamento Desvio_Padrao    Variancia         EQM
    ## 1       Histórico 0.9982703 -0.001729655    0.04349071 0.0018914419 0.001894434
    ## 2       Parkinson 0.9301568 -0.069843192    0.01908454 0.0003642197 0.005242291
    ## 3    Garman-Klass 0.9021735 -0.097826486    0.01565525 0.0002450869 0.009815108
    ## 4 Rogers-Satchell 0.9031777 -0.096822304    0.01851858 0.0003429377 0.009717496
