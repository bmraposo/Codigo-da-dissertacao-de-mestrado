Modelos de Volatilidade Estocástica - Estimação, Simulação de
Trajetórias e Medição de Risco
================
Bernardo Raposo

# Bibliotecas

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

# Obtenção das séries de variância diária

``` r
calculo_var_diaria <- function(ticker, from_date, to_date) {
  
  # Recolha de dados
  dados <- tq_get(ticker, from = from_date, to = to_date) %>%
    select(date, open, high, low, close) %>%
    arrange(date) %>%
    mutate(
      u = log(high / open),
      d = log(low / open),
      c = log(close / open),
      li = log(high / low)
    ) %>%
    na.omit()
  
  # Parkinson
  dados <- dados %>%
    mutate(
      var_park = (1 / (4 * log(2))) * li^2)
  
  # Garman-Klass
  dados <- dados %>%
    mutate(var_gk = 0.5 * (u - d)^2 -(2*log(2)-1)*c^2)
  
  # Rogers-Satchell
  dados <- dados %>%
    mutate(var_rs = u * (u - c) + d * (d - c))
  
  
  print(
    ggplot(dados, aes(x = date, y = close)) +
      geom_line(color = "blue", size = 0.6) +
      labs(title = paste("Gráfico -", ticker),
           subtitle = paste("De", from_date, "a", to_date),
           x = "Data", y = "Preço") +
      theme_minimal() +
      theme(plot.title = element_text(face = "bold"))
  )
  
  return(dados %>%
           select(date, open, high, low, close, var_park, var_gk, var_rs))
}

tsla_var_diaria <- calculo_var_diaria("TSLA", from_date = "2025-01-01", to_date = "2026-01-01")
```

    ## Warning: Using `size` aesthetic for lines was deprecated in ggplot2 3.4.0.
    ## ℹ Please use `linewidth` instead.
    ## This warning is displayed once every 8 hours.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

![](02_modelos_SV_files/figure-gfm/unnamed-chunk-2-1.png)<!-- -->

``` r
# Estatisticas descritivas das series de variância diária - park, gk, rs
summary(tsla_var_diaria$var_park)
```

    ##      Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
    ## 8.853e-05 3.706e-04 5.860e-04 1.017e-03 1.128e-03 1.509e-02

``` r
summary(tsla_var_diaria$var_gk)
```

    ##      Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
    ## 5.146e-05 3.754e-04 6.688e-04 9.868e-04 1.108e-03 1.250e-02

``` r
summary(tsla_var_diaria$var_rs)
```

    ##      Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
    ## 1.543e-05 3.519e-04 6.718e-04 9.720e-04 1.168e-03 1.287e-02

``` r
sd(tsla_var_diaria$var_park)
```

    ## [1] 0.001538288

``` r
sd(tsla_var_diaria$var_gk)
```

    ## [1] 0.001247963

``` r
sd(tsla_var_diaria$var_rs)
```

    ## [1] 0.00119002

``` r
# Estatisticas descritivas das series de volatilidade diária - park, gk, rs
summary(sqrt(tsla_var_diaria$var_park))
```

    ##     Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
    ## 0.009409 0.019250 0.024208 0.028042 0.033580 0.122835

``` r
summary(sqrt(tsla_var_diaria$var_gk))
```

    ##     Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
    ## 0.007174 0.019375 0.025860 0.028260 0.033280 0.111800

``` r
summary(sqrt(tsla_var_diaria$var_rs))
```

    ##     Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
    ## 0.003929 0.018758 0.025919 0.028021 0.034181 0.113436

``` r
sd(sqrt(tsla_var_diaria$var_park))
```

    ## [1] 0.01521402

``` r
sd(sqrt(tsla_var_diaria$var_gk))
```

    ## [1] 0.01374502

``` r
sd(sqrt(tsla_var_diaria$var_rs))
```

    ## [1] 0.01369435

# Estimação dos parâmetros dos modelos

## Hull-White

``` r
estimacao_param_hw <- function(V, delta = 1) { 
  
  # calculo r_i
  r <- diff(log(V))
  
  n <- length(r)
  
  # média amostral dos retornos logarítmicos 
  r_bar <- mean(r)
  
  # estimador de sigma 
  soma_quadrados <- sum((r - r_bar)^2)
  sigma2_mle <- soma_quadrados / (n * delta)
  sigma_mle  <- sqrt(sigma2_mle)
  
  # estimador de alpha 
  alpha_mle <- (r_bar / delta) + 0.5 * sigma2_mle
  
  return(list(
    alpha = alpha_mle, 
    sigma   = sigma_mle  
  ))
}

estimacao_param_hw(tsla_var_diaria$var_park)
```

    ## $alpha
    ## [1] 0.4145783
    ## 
    ## $sigma
    ## [1] 0.9208195

``` r
estimacao_param_hw(tsla_var_diaria$var_gk)
```

    ## $alpha
    ## [1] 0.3561196
    ## 
    ## $sigma
    ## [1] 0.8580251

``` r
estimacao_param_hw(tsla_var_diaria$var_rs)
```

    ## $alpha
    ## [1] 0.5035287
    ## 
    ## $sigma
    ## [1] 1.01751

## Heston

``` r
estimacao_param_heston <- function(V, delta = 1) { 
  
  # V_i e V_{i+1}
  V_i  <- V[-length(V)]
  V_ip <- V[-1]
  
  n <- length(V_i)
  
  # cálculos auxiliares
  sum_Vi        <- sum(V_i)
  sum_inv_Vi    <- sum(1 / V_i) 
  sum_Vip_invVi <- sum(V_ip / V_i) 
  
  # estimador de alpha
  num <- sum(V_ip) * sum_inv_Vi - n * sum_Vip_invVi
  den <- sum_Vi * sum_inv_Vi - n^2
  
  alpha_hat <- -(1 / delta) * log(num / den)
  
  # estimador de beta
  beta_hat <- (sum_Vip_invVi - n * exp(-alpha_hat * delta)) /
    ((1 - exp(-alpha_hat * delta)) * sum_inv_Vi)
  
  # estimador de sigma^2
  aux <- V_ip -
    V_i * exp(-alpha_hat * delta) -
    beta_hat * (1 - exp(-alpha_hat * delta))
  
  num_sigma <- 2 * alpha_hat * sum((aux^2) / V_i)
  
  den_sigma <- 2 * n * exp(-alpha_hat * delta) * (1 - exp(-alpha_hat * delta)) +
    (exp(-alpha_hat * delta) - 1)^2 * beta_hat * sum_inv_Vi
  
  sigma2_hat <- num_sigma / den_sigma
  sigma_hat  <- sqrt(sigma2_hat)
  
  return(list(
    alpha = alpha_hat,
    beta  = beta_hat,
    sigma = sigma_hat
  ))
}

estimacao_param_heston(tsla_var_diaria$var_park)
```

    ## $alpha
    ## [1] 0.4893348
    ## 
    ## $beta
    ## [1] 0.001011651
    ## 
    ## $sigma
    ## [1] 0.03890409

``` r
estimacao_param_heston(tsla_var_diaria$var_gk)
```

    ## $alpha
    ## [1] 0.4689226
    ## 
    ## $beta
    ## [1] 0.0009801922
    ## 
    ## $sigma
    ## [1] 0.03297935

``` r
estimacao_param_heston(tsla_var_diaria$var_rs)
```

    ## $alpha
    ## [1] 0.9192602
    ## 
    ## $beta
    ## [1] 0.0009694463
    ## 
    ## $sigma
    ## [1] 0.04208924

## Ornstein-Uhlenbeck

``` r
estimacao_param_OU <- function(V, delta = 1) {
  
  # V_i e V_{i+1}
  V_i  <- V[-length(V)] 
  V_ip <- V[-1] 
  
  n <- length(V_i)
  
  # somatórios
  Sx  <- sum(V_i)
  Sy  <- sum(V_ip)
  Sxx <- sum(V_i^2)
  Sxy <- sum(V_i * V_ip)
  
  # estimador de alpha
  alpha_hat <- -(1 / delta) * log((n * Sxy - Sy * Sx) / (n * Sxx - Sx^2))
  
  # estimador de beta
  beta_hat <- (Sy * Sxx - Sxy * Sx) /
    (n * (Sxx - Sxy) + Sx * (Sy - Sx))
  
  # estimador de sigma^2
  aux <- V_ip -
    V_i * exp(-alpha_hat * delta) -
    beta_hat * (1 - exp(-alpha_hat * delta))
  
  sigma2_hat <- ((2 * alpha_hat) /
                   (n * (1 - exp(-2 * alpha_hat * delta)))) * sum(aux^2)
  
  sigma_hat <- sqrt(sigma2_hat)
  
  return(list(
    alpha = alpha_hat,
    beta  = beta_hat,
    sigma = sigma_hat
  ))
}

estimacao_param_OU(tsla_var_diaria$var_park)
```

    ## $alpha
    ## [1] 0.8495623
    ## 
    ## $beta
    ## [1] 0.001014549
    ## 
    ## $sigma
    ## [1] 0.002005484

``` r
estimacao_param_OU(tsla_var_diaria$var_gk)
```

    ## $alpha
    ## [1] 0.7046075
    ## 
    ## $beta
    ## [1] 0.000982884
    ## 
    ## $sigma
    ## [1] 0.001482001

``` r
estimacao_param_OU(tsla_var_diaria$var_rs)
```

    ## $alpha
    ## [1] 0.9671235
    ## 
    ## $beta
    ## [1] 0.0009696366
    ## 
    ## $sigma
    ## [1] 0.0016554

## Ornstein-Uhlenbeck Geométrico

``` r
estimacao_param_GOU <- function(V, delta = 1) {
  
  # transformação de variável
  X <- log(V)
  
  # X_i e X_{i+1} 
  X_i  <- X[-length(X)]  
  X_ip <- X[-1]  
  
  n <- length(X_i) 
  
  # somatórios
  Sx  <- sum(X_i)
  Sy  <- sum(X_ip)
  Sxx <- sum(X_i^2)
  Sxy <- sum(X_i * X_ip)
  
  # estimador de alpha 
  alpha_hat <- -(1 / delta) * log((n * Sxy - Sy * Sx) / (n * Sxx - Sx^2))
  
  # estimador de beta 
  beta_hat <- (Sy * Sxx - Sxy * Sx) / 
    (n * (Sxx - Sxy) + Sx * (Sy - Sx))
  
  # estimador de sigma^2 
  phi <- exp(-alpha_hat * delta)
  aux <- X_ip - X_i * phi - beta_hat * (1 - phi)
  
  sigma2_hat <- ((2 * alpha_hat) / 
                   (n * (1 - exp(-2 * alpha_hat * delta)))) * sum(aux^2)
  
  sigma_hat <- sqrt(sigma2_hat)
  
  return(list(
    alpha = alpha_hat, 
    beta  = beta_hat,  
    sigma = sigma_hat  
  ))
}

estimacao_param_GOU(tsla_var_diaria$var_park)
```

    ## $alpha
    ## [1] 0.7203154
    ## 
    ## $beta
    ## [1] -7.37903
    ## 
    ## $sigma
    ## [1] 1.093851

``` r
estimacao_param_GOU(tsla_var_diaria$var_gk)
```

    ## $alpha
    ## [1] 0.6604221
    ## 
    ## $beta
    ## [1] -7.342249
    ## 
    ## $sigma
    ## [1] 1.00843

``` r
estimacao_param_GOU(tsla_var_diaria$var_rs)
```

    ## $alpha
    ## [1] 0.85963
    ## 
    ## $beta
    ## [1] -7.37864
    ## 
    ## $sigma
    ## [1] 1.251412

## Cálculo de $\mu$ e $\rho$

- Base: Série de variâncias diárias de Rogers-Satchell (var_rs)

``` r
log_retornos <- diff(log(tsla_var_diaria$close)) 

# calculo \mu 
mu_diario     <- mean(log_retornos, na.rm = TRUE) + 
  0.5 * mean(tsla_var_diaria$var_rs[-nrow(tsla_var_diaria)],
             na.rm = TRUE); mu_diario
```

    ## [1] 0.001172025

``` r
mu_anualizado <- mu_diario * 252; mu_anualizado 
```

    ## [1] 0.2953503

``` r
# Calculo rho 
choque_preco <- function(log_retornos, mu, V, delta = 1){
  Z_S <- (log_retornos - (mu - 0.5 * V) * delta) / sqrt(V * delta)
  return(Z_S)
}

V_preco <- tsla_var_diaria$var_rs[-nrow(tsla_var_diaria)] 

# choque do preço - igual pra todos os modelos 
Z_S <- choque_preco(log_retornos, mu_diario, V_preco,1)


# O choque da variância (Z_V) é diferente para cada modelo 

# Modelo HW 

choque_var_hw <- function(V, alpha, sigma, delta = 1){
  delta_log_V <- diff(log(V))
  
  Z_V <- (delta_log_V - (alpha - 0.5 * sigma^2) * delta) / 
    (sigma * sqrt(delta))
  
  return(Z_V)
}

param_hw_rs <- estimacao_param_hw(tsla_var_diaria$var_rs);param_hw_rs
```

    ## $alpha
    ## [1] 0.5035287
    ## 
    ## $sigma
    ## [1] 1.01751

``` r
Z_V_hw <- choque_var_hw(tsla_var_diaria$var_rs, param_hw_rs$alpha,
                        param_hw_rs$sigma)
rho_hw <- cor(Z_S, Z_V_hw);rho_hw
```

    ## [1] -0.181596

``` r
# Modelo Heston 
choque_var_he <- function(V, alpha, beta, sigma, delta = 1){
  V_t  <- V[-length(V)] 
  
  V_pos <- pmax(V_t, 0)
  
  delta_V <- diff(V)
  
  Z_V <- (delta_V - alpha * (beta - V_pos) * delta) /
    (sigma * sqrt(V_pos * delta))
  return(Z_V)
}

param_he_rs <- estimacao_param_heston(tsla_var_diaria$var_rs);param_he_rs
```

    ## $alpha
    ## [1] 0.9192602
    ## 
    ## $beta
    ## [1] 0.0009694463
    ## 
    ## $sigma
    ## [1] 0.04208924

``` r
Z_V_he <- choque_var_he(tsla_var_diaria$var_rs, param_he_rs$alpha, 
                        param_he_rs$beta, param_he_rs$sigma)

rho_he <- cor(Z_S, Z_V_he);rho_he  
```

    ## [1] -0.1871685

``` r
# Modelo OU 
choque_var_ou <- function(V, alpha, beta, sigma, delta = 1){
  
  V_t <- V[-length(V)]      
  delta_V <- diff(V)        
  
  Z_V <- (delta_V - alpha * (beta - V_t) * delta) /
    (sigma * sqrt(delta))
  
  return(Z_V)
}

param_ou_rs <- estimacao_param_OU(tsla_var_diaria$var_rs);param_ou_rs
```

    ## $alpha
    ## [1] 0.9671235
    ## 
    ## $beta
    ## [1] 0.0009696366
    ## 
    ## $sigma
    ## [1] 0.0016554

``` r
Z_V_ou <- choque_var_ou(tsla_var_diaria$var_rs, param_ou_rs$alpha, 
                        param_ou_rs$beta, param_ou_rs$sigma)

rho_ou <- cor(Z_S, Z_V_ou);rho_ou
```

    ## [1] -0.1222925

``` r
# Modelo GOU 
choque_var_gou <- function(V, alpha, beta, sigma, delta = 1){
  
  X <- log(V)
  
  X_t <- X[-length(X)]      
  delta_X <- diff(X)        
  
  Z_X <- (delta_X - alpha * (beta - X_t) * delta) /
    (sigma * sqrt(delta))
  
  return(Z_X)
}

param_gou_rs <- estimacao_param_GOU(tsla_var_diaria$var_rs);param_gou_rs
```

    ## $alpha
    ## [1] 0.85963
    ## 
    ## $beta
    ## [1] -7.37864
    ## 
    ## $sigma
    ## [1] 1.251412

``` r
# choque do logaritmo da variância
Z_X_gou <- choque_var_gou(tsla_var_diaria$var_rs, param_gou_rs$alpha, 
                          param_gou_rs$beta, param_gou_rs$sigma)

rho_gou <- cor(Z_S, Z_X_gou);rho_gou
```

    ## [1] -0.0944966

``` r
# Resumindo
rho_hw 
```

    ## [1] -0.181596

``` r
rho_he 
```

    ## [1] -0.1871685

``` r
rho_ou 
```

    ## [1] -0.1222925

``` r
rho_gou 
```

    ## [1] -0.0944966

## Valores iniciais ($S_0$ e $V_0$)

O último preço e a última variância da amostra servem de ponto de
partida

``` r
S0 <- tail(tsla_var_diaria$close, 1);S0
```

    ## [1] 449.72

``` r
V0 <- tail(tsla_var_diaria$var_rs, 1);V0 
```

    ## [1] 2.889912e-05

# Simulação de trajetórias

## Definição dos parâmetros e geração dos choques

``` r
set.seed(110)
S0                  
```

    ## [1] 449.72

``` r
N_sim   <- 10000     
N_steps <- 252 # no fim diminuir para 50 dias para testar a sensibilidade ao horizonte temporal em Hull-White     
delta_t   <- 1      
mu <- mu_diario  

# Função auxiliar: geração de variáveis aleatórias correlacionadas

# Gerar matrizes de ruído para 10000 simulações x 252 dias
# Z1: Choque no Preço
# Z2: Choque na Variância (Correlacionado com Z1)

gerar_choques <- function(n_sim, n_steps, rho_hw, rho_he, rho_ou, rho_gou) {
  
  epsilon1 <- matrix(rnorm(n_sim * n_steps), nrow = n_sim, ncol = n_steps)
  epsilon2 <- matrix(rnorm(n_sim * n_steps), nrow = n_sim, ncol = n_steps)
  
  # Formulas de Z1, Z2_hw, Z2_he, Z2_ou, Z2_gou - transformação de Cholesky
  Z1 <- epsilon1
  Z2_hw  <- rho_hw  * epsilon1 + sqrt(1-rho_hw^2 ) * epsilon2
  Z2_he  <- rho_he  * epsilon1 + sqrt(1-rho_he^2 ) * epsilon2
  Z2_ou  <- rho_ou  * epsilon1 + sqrt(1-rho_ou^2 ) * epsilon2
  Z2_gou <- rho_gou * epsilon1 + sqrt(1-rho_gou^2) * epsilon2
  
  return(list(Z1 = Z1, Z2_hw = Z2_hw, Z2_he = Z2_he, Z2_ou = Z2_ou, 
              Z2_gou = Z2_gou))
}

choques <- gerar_choques(N_sim, N_steps, rho_hw, rho_he, rho_ou, rho_gou)
mat_Z1 <- choques$Z1
mat_Z2_hw  <- choques$Z2_hw
mat_Z2_he  <- choques$Z2_he
mat_Z2_ou  <- choques$Z2_ou
mat_Z2_gou <- choques$Z2_gou
```

## Modelo Hull-White

``` r
param_hw_rs
```

    ## $alpha
    ## [1] 0.5035287
    ## 
    ## $sigma
    ## [1] 1.01751

``` r
alpha_hw <- param_hw_rs$alpha;alpha_hw # dividir por 252 para testar a sensibilidade aos parâmetros 
```

    ## [1] 0.5035287

``` r
sigma_hw <- param_hw_rs$sigma;sigma_hw # dividir por sqrt(252) testar a sensibilidade aos parâmetros
```

    ## [1] 1.01751

``` r
# Matrizes para guardar resultados
S_hw <- matrix(NA, nrow=N_sim, ncol=N_steps+1); S_hw[,1] <- S0
V_hw <- matrix(NA, nrow=N_sim, ncol=N_steps+1); V_hw[,1] <- V0

for(t in 1:N_steps) {
  sqrt_V <- sqrt(V_hw[, t])
  
  # atualizar preço 
  S_hw[, t+1] <- S_hw[, t] * exp((mu - 0.5 * V_hw[, t]) * delta_t + sqrt_V * sqrt(delta_t) * mat_Z1[, t])
  
  # atualizar variância
  V_hw[, t+1] <- V_hw[, t] * exp((alpha_hw - 0.5 * sigma_hw^2) * delta_t + sigma_hw * sqrt(delta_t) * mat_Z2_hw[, t])
}
```

## Modelo Heston

``` r
param_he_rs
```

    ## $alpha
    ## [1] 0.9192602
    ## 
    ## $beta
    ## [1] 0.0009694463
    ## 
    ## $sigma
    ## [1] 0.04208924

``` r
alpha_he <- param_he_rs$alpha;alpha_he     
```

    ## [1] 0.9192602

``` r
beta_he  <- param_he_rs$beta;beta_he      
```

    ## [1] 0.0009694463

``` r
sigma_he <- param_he_rs$sigma;sigma_he     
```

    ## [1] 0.04208924

``` r
S_he <- matrix(NA, nrow=N_sim, ncol=N_steps+1); S_he[,1] <- S0
V_he <- matrix(NA, nrow=N_sim, ncol=N_steps+1); V_he[,1] <- V0

for(t in 1:N_steps) {
  
  # garantir que não há raiz de números negativos
  V_t <- pmax(V_he[, t], 0) 
  sqrt_V <- sqrt(V_t)
  
  # atualizar preço
  S_he[, t+1] <- S_he[, t] * exp((mu - 0.5 * V_t) * delta_t + sqrt_V * sqrt(delta_t) * mat_Z1[, t])
  
  # atualizar variância 
  V_next <- V_he[, t] + alpha_he * (beta_he - V_t) * delta_t + sigma_he * sqrt_V * sqrt(delta_t) * mat_Z2_he[, t]
  V_he[, t+1] <- pmax(V_next,0)
}
```

## Modelo Ornstein-Uhlenbeck

``` r
param_ou_rs
```

    ## $alpha
    ## [1] 0.9671235
    ## 
    ## $beta
    ## [1] 0.0009696366
    ## 
    ## $sigma
    ## [1] 0.0016554

``` r
alpha_ou <- param_ou_rs$alpha;alpha_ou 
```

    ## [1] 0.9671235

``` r
beta_ou  <- param_ou_rs$beta;beta_ou     
```

    ## [1] 0.0009696366

``` r
sigma_ou <- param_ou_rs$sigma;sigma_ou   
```

    ## [1] 0.0016554

``` r
S_ou <- matrix(NA, nrow=N_sim, ncol=N_steps+1); S_ou[,1] <- S0
V_ou <- matrix(NA, nrow=N_sim, ncol=N_steps+1); V_ou[,1] <- V0

for(t in 1:N_steps) {
  V_t <- V_ou[, t]
  sqrt_V <- sqrt(pmax(V_t, 0)) 
  
  # atualizar preço
  S_ou[, t+1] <- S_ou[, t] * exp((mu - 0.5 * pmax(V_t, 0)) * delta_t + sqrt_V * sqrt(delta_t) * mat_Z1[, t])
  
  # atualizar variância 
  V_ou[, t+1] <- V_t + alpha_ou * (beta_ou - V_t) * delta_t + sigma_ou * sqrt(delta_t) * mat_Z2_ou[, t]
}
```

## Modelo Ornstein-Uhlenbeck Geométrico

``` r
alpha_gou <- param_gou_rs$alpha;alpha_gou 
```

    ## [1] 0.85963

``` r
beta_gou  <- param_gou_rs$beta;beta_gou  
```

    ## [1] -7.37864

``` r
sigma_gou <- param_gou_rs$sigma;sigma_gou   
```

    ## [1] 1.251412

``` r
S_gou <- matrix(NA, nrow=N_sim, ncol=N_steps+1); S_gou[,1] <- S0
V_gou <- matrix(NA, nrow=N_sim, ncol=N_steps+1); V_gou[,1] <- V0

for(t in 1:N_steps) {
  V_t <- V_gou[, t]
  sqrt_V <- sqrt(V_t) 
  
  # Atualizar Preço 
  S_gou[, t+1] <- S_gou[, t] * exp((mu - 0.5 * V_t) * delta_t + sqrt_V * sqrt(delta_t) * mat_Z1[, t])
  
  # Atualizar Variância
  log_V_t <- log(V_t)
  log_V_next <- log_V_t + alpha_gou * (beta_gou - log_V_t) * delta_t + sigma_gou * sqrt(delta_t) * mat_Z2_gou[, t]
  
  V_gou[, t+1] <- exp(log_V_next)
}
```

# Gráficos das trajetórias

``` r
library(ggplot2)
library(reshape2)

plot_trajectories <- function(matriz, model_name, param, y_label = "Preço Simulado (USD)", ylim_range = NULL) {
  
  # Seleciona as primeiras 10 trajetórias
  df_plot <- as.data.frame(t(matriz[1:10, , drop = FALSE])) 
  df_plot$Time <- 0:(nrow(df_plot) - 1)
  df_long <- melt(df_plot, id="Time")
  
  p <- ggplot(df_long, aes(x=Time, y=value, group=variable)) +
               geom_line(alpha=0.45, color="blue", linewidth = 0.4) +
               geom_hline(yintercept = param, linetype="dashed", color="red") +
               labs(y = y_label, x = "Dias (t)") +
               theme_minimal() + 
               theme(
                    axis.title = element_text(size = 16, color = "black"),
                    axis.text = element_text(size = 12, color = "black"),
                    axis.line = element_line(color = "black", linewidth = 0.35),
                    axis.ticks = element_line(color = "black", linewidth = 0.35),
                    axis.ticks.length = grid::unit(2, "mm"),
                    panel.grid.major = element_line(color = "grey90", linewidth = 0.4),
                    panel.grid.minor = element_blank())
  if (!is.null(ylim_range)) { 
    p <- p + coord_cartesian(ylim = ylim_range)
  }
  
  print(p)
}

min_ou <- min(V_ou[1:10, ]);min_ou
```

    ## [1] -0.004270758

``` r
max_heston <- max(V_he[1:10, ]);max_heston
```

    ## [1] 0.009584678

``` r
lims <- c(min_ou * 0.9, max_heston * 1.1);lims
```

    ## [1] -0.003843682  0.010543145

## Trajetórias de Preço para cada modelo

``` r
plot_trajectories(S_hw, "Hull-White", S0, "Preço (USD)")
```

![](02_modelos_SV_files/figure-gfm/unnamed-chunk-15-1.png)<!-- -->

``` r
plot_trajectories(S_he, "Heston", S0,"Preço (USD)")
```

![](02_modelos_SV_files/figure-gfm/unnamed-chunk-15-2.png)<!-- -->

``` r
plot_trajectories(S_ou, "Ornstein-Uhlenbeck", S0, "Preço (USD)")
```

![](02_modelos_SV_files/figure-gfm/unnamed-chunk-15-3.png)<!-- -->

``` r
plot_trajectories(S_gou, "Geométrico Ornstein-Uhlenbeck (GOU)", S0, "Preço (USD)")
```

![](02_modelos_SV_files/figure-gfm/unnamed-chunk-15-4.png)<!-- --> \##
Trajetórias de Variância para cada modelo

``` r
plot_trajectories(V_hw, "Hull-White", V0, "Variância Diária")
```

![](02_modelos_SV_files/figure-gfm/unnamed-chunk-16-1.png)<!-- -->

``` r
plot_trajectories(V_he, "Heston", V0, "Variância Diária", lims) 
```

![](02_modelos_SV_files/figure-gfm/unnamed-chunk-16-2.png)<!-- -->

``` r
plot_trajectories(V_ou, "Ornstein-Uhlenbeck", V0, "Variância Diária",lims)
```

![](02_modelos_SV_files/figure-gfm/unnamed-chunk-16-3.png)<!-- -->

``` r
plot_trajectories(V_gou, "Geométrico Ornstein-Uhlenbeck (GOU)", V0, "Variância Diária")
```

![](02_modelos_SV_files/figure-gfm/unnamed-chunk-16-4.png)<!-- --> \#
Estatísticas descritivas das simulações

``` r
S_hw_final <- S_hw[, ncol(S_hw)]
summary(S_hw_final)
```

    ##     Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
    ##      0.0      0.0    455.6    481.7    613.5 531432.0

``` r
V_hw_final <- V_hw[, ncol(V_hw)]
summary(V_hw_final)
```

    ##      Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
    ## 0.000e+00 0.000e+00 0.000e+00 1.618e+16 0.000e+00 1.285e+20

``` r
S_he_final <- S_he[, ncol(S_he)]
summary(S_he_final)
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##   67.07  365.16  524.95  607.67  759.38 4194.38

``` r
V_he_final <- V_he[, ncol(V_he)]
summary(V_he_final)
```

    ##      Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
    ## 0.0000000 0.0003187 0.0008912 0.0011699 0.0016516 0.0088585

``` r
S_ou_final <- S_ou[, ncol(S_ou)]
summary(S_ou_final)
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##   65.01  360.70  522.05  605.21  754.65 4955.07

``` r
V_ou_final <- V_ou[, ncol(V_ou)]
summary(V_ou_final)
```

    ##       Min.    1st Qu.     Median       Mean    3rd Qu.       Max. 
    ## -0.0055582 -0.0001565  0.0009827  0.0009601  0.0020709  0.0076794

``` r
S_gou_final <- S_gou[, ncol(S_gou)]
summary(S_gou_final)
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##   49.76  348.53  511.78  604.86  761.93 3874.98

``` r
V_gou_final <- V_gou[, ncol(V_gou)]
summary(V_gou_final)
```

    ##      Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
    ## 3.205e-06 2.644e-04 6.327e-04 1.363e-03 1.446e-03 1.054e-01

``` r
S_esperado <- S0*exp(mu*252);S_esperado # próximo da media dos preços simulados
```

    ## [1] 604.2424

``` r
# Contar quantas trajetórias colapsaram para menos de 1 dólar
trajetorias_mortas <- sum(S_hw_final < 1, na.rm = TRUE)
percentagem_morte <- (trajetorias_mortas / length(S_hw_final)) * 100

cat("Número de trajetórias que colapsaram:", trajetorias_mortas, "\n")
```

    ## Número de trajetórias que colapsaram: 3846

``` r
cat("Percentagem de colapso:", round(percentagem_morte, 2), "%\n")
```

    ## Percentagem de colapso: 38.46 %

# Avaliação de Risco: VaR e Expected Shortfall

``` r
calcular_risco <- function(S_matrix, nome_modelo) {
  
  precos_finais <- S_matrix[, ncol(S_matrix)]
  retornos <- (precos_finais / S0) - 1
  
  var_95 <- quantile(retornos, 0.05) 
  es_95 <- mean(retornos[retornos <= var_95])
  
  var_99 <- quantile(retornos, 0.01)
  es_99 <- mean(retornos[retornos <= var_99])
  
  return(data.frame(
    Modelo = nome_modelo,
    VaR_95 = round(var_95 * -100, 2),
    ES_95 = round(es_95 * -100, 2),
    VaR_99 = round(var_99 * -100, 2),
    ES_99 = round(es_99 * -100, 2)
  ))
}

tabela_risco <- rbind(
  calcular_risco(S_he, "Heston"),
  calcular_risco(S_ou, "Ornstein-Uhlenbeck"),
  #calcular_risco(S_hw, "Hull-White"),
  calcular_risco(S_gou, "Ornstein-Uhlenbeck Geom.")
)
print(tabela_risco)
```

    ##                       Modelo VaR_95 ES_95 VaR_99 ES_99
    ## 5%                    Heston  52.27 61.92  67.74 73.38
    ## 5%1       Ornstein-Uhlenbeck  54.18 63.36  69.04 74.33
    ## 5%2 Ornstein-Uhlenbeck Geom.  57.70 66.71  72.48 77.54

# VaR e ES teórico

``` r
calcular_risco_teorico <- function(mu, beta, gamma, T_dias = 252) {
  
  sigma_bs <- sqrt(beta) 
  media_teorica <- (mu - 0.5 * sigma_bs^2) * T_dias
  desvio_teorico <- sigma_bs * sqrt(T_dias)
  
  quantil_log <- qnorm(gamma, mean = media_teorica, sd = desvio_teorico)
  var_teorico <- -(exp(quantil_log) - 1) * 100
  
  z_gamma <- qnorm(gamma)
  fator_exp <- exp(media_teorica + 0.5 * desvio_teorico^2)
  es_teorico <- (1 - (fator_exp / gamma) * pnorm(z_gamma - desvio_teorico)) * 100
  
  resultados <- data.frame(
    Nivel_confianca = paste0((1- gamma) * 100, "%"),
    VaR_Teorico = round(var_teorico, 2),
    ES_Teorico = round(es_teorico, 2)
  )
  
  return(resultados)
}

risco_95_he <- calcular_risco_teorico(mu, beta_he, 0.05);risco_95_he
```

    ##   Nivel_confianca VaR_Teorico ES_Teorico
    ## 1             95%       47.26      56.43

``` r
risco_99_he <- calcular_risco_teorico(mu, beta_he, 0.01);risco_99_he
```

    ##   Nivel_confianca VaR_Teorico ES_Teorico
    ## 1             99%       62.34       67.8

``` r
risco_95_ou <- calcular_risco_teorico(mu, beta_ou, 0.05);risco_95_ou
```

    ##   Nivel_confianca VaR_Teorico ES_Teorico
    ## 1             95%       47.27      56.44

``` r
risco_99_ou <- calcular_risco_teorico(mu, beta_ou, 0.01);risco_99_ou
```

    ##   Nivel_confianca VaR_Teorico ES_Teorico
    ## 1             99%       62.35       67.8

``` r
# Para GOU
beta_gou_var <- exp(beta_gou + (sigma_gou^2/(4*alpha_gou)));beta_gou_var
```

    ## [1] 0.0009846712

``` r
risco_95_gou <- calcular_risco_teorico(mu, beta_gou_var, 0.05);risco_95_gou
```

    ##   Nivel_confianca VaR_Teorico ES_Teorico
    ## 1             95%       47.69      56.85

``` r
risco_99_gou <- calcular_risco_teorico(mu, beta_gou_var, 0.01);risco_99_gou
```

    ##   Nivel_confianca VaR_Teorico ES_Teorico
    ## 1             99%       62.75      68.19
