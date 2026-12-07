Calibração de Heston
================
Bernardo Raposo

# Fórmula semifechada de heston

## Função caracteristica ($f_j$)

``` r
heston_char_func <- function(phi, S0, K, r, T, V0, alpha, beta, sigma, rho, j) {
  
  # u_j e b_j 
  if (j == 1) {
    u <- 0.5    
    b <- alpha - rho * sigma
  } else {
    u <- -0.5
    b <- alpha
  }
  
  i <- 0 + 1i
  
  # d_j
  d <- sqrt((rho * sigma * phi * i - b)^2 - (sigma^2) * (2 * u * phi * i - phi^2))
  
  # g_j
  g <- (b - rho * sigma * phi * i + d) / (b - rho * sigma * phi * i - d)
  
  # D_j
  D_j <- ((b - rho * sigma * phi * i + d) / sigma^2) * ((1 - exp(d * T)) / (1 - g * exp(d * T)))
  
  # C_j
  C_j <- r * phi * i * T + (alpha * beta / sigma^2) * (
    (b - rho * sigma * phi * i + d) * T - 2 * log((1 - g * exp(d * T)) / (1 - g))
  )
  
  x <- log(S0)
  
  # Função Característica f_j
  f_j <- exp(C_j + D_j * V0 + i * phi * x)
  
  return(f_j)
}
```

## Cálculo do integrando de $P_j$

``` r
heston_integrand <- function(phi, S0, K, r, T, V0, alpha, beta, sigma, rho, j) {
  i <- 0 + 1i
  
  # Chamada da função característica
  f_j <- heston_char_func(phi, S0, K, r, T, V0, alpha, beta, sigma, rho, j)
  
  # Expressão de dentro do integral
  expr <- exp(-i * phi * log(K)) * f_j / (i * phi)
  
  return(Re(expr))
}
```

## Função principal de apreçamento ($C_0$)

``` r
heston_call_price <- function(S0, K, r, T, V0, alpha, beta, sigma, rho) {
  
  limit <- 64 # para evitar overflow 
  
  # P_1 
  int_1 <- integrate(heston_integrand, lower = 1e-6, upper = limit, 
                     S0=S0, K=K, r=r, T=T, V0=V0, alpha=alpha, beta=beta, sigma=sigma, rho=rho
                     , j=1, subdivisions = 2000, stop.on.error = FALSE)
  P1 <- 0.5 + (1 / pi) * int_1$value
  
  # P_2 
  int_2 <- integrate(heston_integrand, lower = 1e-6, upper = limit, 
                     S0=S0, K=K, r=r, T=T, V0=V0, alpha=alpha, beta=beta, sigma=sigma, rho=rho
                     , j=2, subdivisions = 2000, stop.on.error = FALSE)
  P2 <- 0.5 + (1 / pi) * int_2$value
  
  C0 <- S0 * P1 - K * exp(-r * T) * P2
  
  return(C0)
}
```

# Calibração do modelo de Heston

## Preparação da tabela de preços de opções

``` r
library(readxl)  

options_data <- read_excel("tesla_options.xlsx", sheet = "Data_R")
names(options_data)[names(options_data) == "Time_to_Maturity_T"] <- "T"
names(options_data)[names(options_data) == "Risk_Free_Rate_r"] <- "r"

colunas_para_eliminar <- c("Last_Trade_Date", "Last_Price", "Change", "%_Change", 
                           "Volume", "Open_Interest", "Implied_Volatility", "Maturity_Date")

options_data <- options_data[, !(names(options_data) %in% colunas_para_eliminar)]
options_data$Option_Type <- as.factor(options_data$Option_Type)

str(options_data)
```

    ## tibble [144 × 8] (S3: tbl_df/tbl/data.frame)
    ##  $ Contract_Name: chr [1:144] "TSLA260807C00405000" "TSLA260807C00410000" "TSLA260807C00415000" "TSLA260807C00420000" ...
    ##  $ Option_Type  : Factor w/ 2 levels "Call","Put": 1 1 1 1 1 1 1 1 1 1 ...
    ##  $ r            : num [1:144] 0.0369 0.0369 0.0369 0.0369 0.0369 0.0369 0.0369 0.0369 0.0369 0.0369 ...
    ##  $ T            : num [1:144] 0.0849 0.0849 0.0849 0.0849 0.0849 ...
    ##  $ Strike       : num [1:144] 405 410 415 420 425 430 435 440 445 450 ...
    ##  $ Bid          : num [1:144] 22.4 20.1 18.1 16.1 14.4 ...
    ##  $ Ask          : num [1:144] 22.7 20.4 18.3 16.4 14.6 ...
    ##  $ Market_Price : num [1:144] 22.5 20.3 18.2 16.2 14.5 ...

``` r
S0 <- 402.90;S0 # preço de fecho do dia 7/7/2026 da Tesla
```

    ## [1] 402.9

## Formula semi-fechada para tratar calls e puts

``` r
heston_price_universal <- function(Option_Type, S0, K, r, T, V0, alpha, beta, sigma, rho) {
  
  # Calcula sempre o preço da Call primeiro 
  C0 <- heston_call_price(S0, K, r, T, V0, alpha, beta, sigma, rho)
  
  if (Option_Type == "Put") {
    # Aplica a Paridade Put-Call
    P0 <- C0 - S0 + K * exp(-r * T)
    return(P0)
  } else {
    return(C0)
  }
}
```

## Parâmetros iniciais para calibração e cálculo do SSE

``` r
rho_he <- -0.187168542401559 # Valor estimado no ficheiro 02_modelos_SV.Rmd
params_init <- c(V0 = 0.25, alpha = 2, beta = 0.25, 
                 sigma = 0.5, rho = rho_he);params_init 
```

    ##         V0      alpha       beta      sigma        rho 
    ##  0.2500000  2.0000000  0.2500000  0.5000000 -0.1871685

``` r
heston_sse <- function(params, data, S0) {
  
  V0    <- params[1]
  alpha <- params[2]
  beta  <- params[3]
  sigma <- params[4]
  rho   <- params[5]
  
  model_prices <- mapply(FUN = heston_price_universal,
                         Option_Type = as.character(data$Option_Type),
                         K = data$Strike,
                         r = data$r,
                         T = data$T,
                         MoreArgs = list(S0 = S0, V0 = V0, alpha = alpha, 
                                         beta = beta, sigma = sigma, rho = rho))
  # Cálculo do SSE
  sse <- sum((data$Market_Price - model_prices)^2)
  
  return(sse)
}

lower_bounds <- c(1e-4, 1e-4, 1e-4, 1e-4, -0.99)
upper_bounds <- c(10.0, 300.0, 20.0, 20.0, 0.99)
```

## Execução da calibração

``` r
fit_heston <- optim(
  par = params_init,                
  fn = heston_sse,                  
  data = options_data,              
  S0 = S0,                          
  method = "L-BFGS-B",              
  lower = lower_bounds,
  upper = upper_bounds,
  control = list(trace = 1,          
                 maxit = 1000)      
)
```

    ## iter   10 value 83.142985
    ## iter   20 value 49.003720
    ## iter   30 value 44.195379
    ## iter   40 value 42.469101
    ## iter   50 value 41.275850
    ## iter   60 value 40.555328
    ## iter   70 value 40.101069
    ## iter   80 value 39.467802
    ## iter   90 value 39.114134
    ## iter  100 value 39.067263
    ## iter  110 value 39.064988
    ## iter  120 value 38.811657
    ## iter  130 value 38.574670
    ## iter  140 value 38.117720
    ## iter  150 value 37.678642
    ## iter  160 value 37.159628
    ## iter  170 value 36.203145
    ## iter  180 value 34.200454
    ## iter  190 value 32.096182
    ## iter  200 value 30.219279
    ## iter  210 value 29.646371
    ## iter  220 value 29.626166
    ## iter  230 value 29.618148
    ## iter  240 value 29.555618
    ## iter  250 value 29.519269
    ## final  value 29.518831 
    ## converged

``` r
# Resultados
print(fit_heston$par)
```

    ##        V0     alpha      beta     sigma       rho 
    ## 0.2282437 2.0660565 0.3569678 1.7976228 0.0285709

``` r
sse_final <- fit_heston$value;sse_final
```

    ## [1] 29.51883

``` r
N <- nrow(options_data);N
```

    ## [1] 144

``` r
rmse_final <- sqrt(sse_final/N);rmse_final
```

    ## [1] 0.4527603

``` r
cat("SSE:", fit_heston$value, "\n")
```

    ## SSE: 29.51883

``` r
cat("RMSE: $", round(rmse_final, 4), "\n")
```

    ## RMSE: $ 0.4528

## Comparação entre preços calibrados e preços de mercado

``` r
library(ggplot2)

fit_heston$par
```

    ##        V0     alpha      beta     sigma       rho 
    ## 0.2282437 2.0660565 0.3569678 1.7976228 0.0285709

``` r
V0_cal    <- fit_heston$par[1]
alpha_cal <- fit_heston$par[2]
beta_cal  <- fit_heston$par[3]
sigma_cal <- fit_heston$par[4]
rho_cal   <- fit_heston$par[5]

options_data$Model_Price <- mapply(
  FUN = heston_price_universal,
  Option_Type = as.character(options_data$Option_Type),
  K = options_data$Strike,
  r = options_data$r,
  T = options_data$T,
  MoreArgs = list(S0 = S0, V0 = V0_cal, alpha = alpha_cal, 
                  beta = beta_cal, sigma = sigma_cal, rho = rho_cal)
)

fit_heston$value
```

    ## [1] 29.51883

``` r
reg <- lm(Model_Price ~ Market_Price, data = options_data)
summary(reg)
```

    ## 
    ## Call:
    ## lm(formula = Model_Price ~ Market_Price, data = options_data)
    ## 
    ## Residuals:
    ##     Min      1Q  Median      3Q     Max 
    ## -0.9179 -0.3698  0.1317  0.2912  1.1343 
    ## 
    ## Coefficients:
    ##               Estimate Std. Error t value Pr(>|t|)    
    ## (Intercept)  -0.014280   0.068998  -0.207    0.836    
    ## Market_Price  0.999316   0.001434 696.898   <2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Residual standard error: 0.4536 on 142 degrees of freedom
    ## Multiple R-squared:  0.9997, Adjusted R-squared:  0.9997 
    ## F-statistic: 4.857e+05 on 1 and 142 DF,  p-value: < 2.2e-16

``` r
plot_fit <- ggplot(options_data, aes(x = Market_Price, y = Model_Price, color = Option_Type)) +
  geom_point(alpha = 0.7, size = 2.5) +
  
  geom_abline(slope = 1, intercept = 0, color = "black", linetype = "dashed", linewidth = 1) +
  labs(
    x = "Preço de Mercado (USD)",
    y = "Preço Estimado pelo Modelo (USD)",
    color = "Tipo de Opção"
  ) +
  scale_color_manual(values = c("Call" = "#1b9e77", "Put" = "#d95f02")) +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 12, color = "darkgray"),
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    axis.title = element_text(face = "bold"),
    axis.line = element_line(color = "black", linewidth = 0.35),
    axis.ticks = element_line(color = "black", linewidth = 0.35),
    axis.ticks.length = grid::unit(2, "mm")
  )

print(plot_fit)
```

![](03_calibracao_heston_files/figure-gfm/unnamed-chunk-8-1.png)<!-- -->
\## Análise dos resíduos

``` r
options_data$Residual <- options_data$Model_Price - options_data$Market_Price

plot_residuals <- ggplot(options_data, aes(x = Strike, y = Residual, color = Option_Type)) +
  geom_point(alpha = 0.7, size = 2.5) +
  geom_hline(yintercept = 0, color = "black", linetype = "dashed", linewidth = 1) +
  labs(
    x = "Preço de Exercício (USD)",
    y = "Resíduo (USD)",
    color = "Tipo de Opção"
  ) +
  scale_color_manual(values = c("Call" = "#1b9e77", "Put" = "#d95f02")) +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 12, color = "darkgray"),
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    axis.title = element_text(face = "bold"),
    axis.line = element_line(color = "black", linewidth = 0.35),
    axis.ticks = element_line(color = "black", linewidth = 0.35),
    axis.ticks.length = grid::unit(2, "mm")
  )

print(plot_residuals)
```

![](03_calibracao_heston_files/figure-gfm/unnamed-chunk-9-1.png)<!-- -->

``` r
# Spread medio da amostra 
spreads_absolutos <- options_data$Ask - options_data$Bid
mean_spread_abs <- mean(spreads_absolutos, na.rm = TRUE)
cat("Spread Médio: $", round(mean_spread_abs, 2), "\n")
```

    ## Spread Médio: $ 0.49

## Apreçamento de opções de compra com o modelo calibrado

``` r
# parâmetros 
S0 <- 402.90 
strikes <- c(0.97 * S0, S0, 1.03 * S0);strikes
```

    ## [1] 390.813 402.900 414.987

``` r
r <- 0.0406  
T_mat <- 1

V0_cal    
```

    ##        V0 
    ## 0.2282437

``` r
alpha_cal 
```

    ##    alpha 
    ## 2.066057

``` r
beta_cal  
```

    ##      beta 
    ## 0.3569678

``` r
sigma_cal 
```

    ##    sigma 
    ## 1.797623

``` r
rho_cal
```

    ##       rho 
    ## 0.0285709

``` r
p_he_cal_ITM <- heston_call_price(S0, strikes[1], r, T_mat, V0_cal, alpha_cal, beta_cal, sigma_cal, rho_cal);p_he_cal_ITM
```

    ## [1] 91.5301

``` r
p_he_cal_ATM <- heston_call_price(S0, strikes[2], r, T_mat, V0_cal, alpha_cal, beta_cal, sigma_cal, rho_cal);p_he_cal_ATM
```

    ## [1] 86.31835

``` r
p_he_cal_OTM <- heston_call_price(S0, strikes[3], r, T_mat, V0_cal, alpha_cal, beta_cal, sigma_cal, rho_cal);p_he_cal_OTM
```

    ## [1] 81.43294

# Comparação do apreçamento de Heston e Black-Scholes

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

calculo_vol <- function(ticker, from_date, to_date) { 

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
  
  sigma_historica <- sd(dados$log_ret) * sqrt(252)
  
  const_park <- 1 / (4 * log(2)) 
  D_l <- (const_park / nrow(dados)) * sum(dados$li^2)
  sigma_parkinson <- sqrt(D_l) * sqrt(252)
  
  termos_gk <- 0.5 * (dados$u - dados$d)^2 - (2 * log(2) - 1) * dados$c^2
  var_media_gk <- mean(termos_gk)
  sigma_gk <- sqrt(var_media_gk) * sqrt(252)
  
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

tsla_vol_heston <- calculo_vol("TSLA", from_date = "2025-07-07", to_date = "2026-07-08"); tsla_vol_heston 
```

    ## Warning: Using `size` aesthetic for lines was deprecated in ggplot2 3.4.0.
    ## ℹ Please use `linewidth` instead.
    ## This warning is displayed once every 8 hours.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

![](03_calibracao_heston_files/figure-gfm/unnamed-chunk-11-1.png)<!-- -->

    ##   n_observacoes ticker vol_parkinson    vol_gk    vol_rs vol_historica
    ## 1           251   TSLA     0.3814257 0.3788479 0.3744885     0.4478339
    ##   ultimo_preco
    ## 1        402.9

``` r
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

precos_calls(S0,tsla_vol_heston$vol_parkinson,r = 0.0406) 
```

    ##      ITM      ATM      OTM 
    ## 73.67200 68.07508 62.84093

``` r
precos_calls(S0,tsla_vol_heston$vol_gk,r = 0.0406) 
```

    ##      ITM      ATM      OTM 
    ## 73.28609 67.67860 62.43642

``` r
precos_calls(S0,tsla_vol_heston$vol_rs,r = 0.0406) 
```

    ##      ITM      ATM      OTM 
    ## 72.63345 67.00796 61.75212

``` r
p_he_cal_ITM
```

    ## [1] 91.5301

``` r
p_he_cal_ATM
```

    ## [1] 86.31835

``` r
p_he_cal_OTM
```

    ## [1] 81.43294
