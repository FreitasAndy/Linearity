library(ggplot2)

# Linear x quadrático
set.seed(123) # Para garantir replicabilidade
x <- seq(0, 100, by = 5)
y <- 10 + 0.5 * x - 0.005 * x^2 + rnorm(length(x), 0, 2)

# Gráfico dos dados
plot(x, y, xlab = "Quantidade de Adubo", ylab = "Produtividade Agrícola")

# Modelo linear inadequado
modelo_linear <- lm(y ~ x)
abline(modelo_linear, col = "red")

# Modelo quadrático adequado
modelo_quadratico <- lm(y ~ x + I(x^2))
lines(x, predict(modelo_quadratico), col = "blue")

# Comparação dos modelos
summary(modelo_linear)
summary(modelo_quadratico)


# linear x log
set.seed(456)
x <- 1:50
y <- 100 / (1 + 9 * exp(-0.2 * x)) + rnorm(length(x), 0, 5)
mock.d1 <- cbind(x,y)
ggplot(mock.d1)+
  aes(x, y)+
  geom_point() +
  theme_bw() 


# Gráfico dos dados
plot(x, y, xlab = "Tempo", ylab = "População")


# Modelo linear inadequado
modelo_linear <- lm(y ~ x)
abline(modelo_linear, col = "red")

# Modelo logístico adequado
modelo_logistico <- nls(y ~ K / (1 + (K / y0 - 1) * exp(-r * x)),
                        start = list(K = 200, y0 = 100, r = 0.1))
lines(x, predict(modelo_logistico), col = "blue")
legend("topleft", legend = c("Linear", "Logistic"), col = c("red", "blue"), lwd = 2)


# Comparação dos modelos
summary(modelo_linear)
summary(modelo_logistico)



#Linear x Exponential
set.seed(789)
dose <- seq(0, 100, by = 5)
response <- 50 * (1 - exp(-0.05 * dose)) + rnorm(length(dose), 0, 2)

# Plotting the data
plot(dose, response, xlab = "Drug Dosage", ylab = "Therapeutic Response")

# Fitting a linear model
linear_model <- lm(response ~ dose)
abline(linear_model, col = "red")

# Fitting a nonlinear (exponential) model
nonlinear_model <- nls(response ~ a * (1 - exp(-b * dose)), 
                       start = list(a = 50, b = 0.05))
lines(dose, predict(nonlinear_model), col = "blue")


## linear x quadratic
set.seed(1011)
age <- seq(10, 80, by = 5)
reaction_time <- 0.5 + 0.02 * age^2 + rnorm(length(age), 0, 0.1)

# Plotting the data
plot(age, reaction_time, xlab = "Age", ylab = "Reaction Time")

# Fitting a linear model
linear_model <- lm(reaction_time ~ age)
abline(linear_model, col = "red")

# Fitting a quadratic model
quadratic_model <- lm(reaction_time ~ age + I(age^2))
lines(age, predict(quadratic_model), col = "blue")


# linear x quadratic
set.seed(1213)
temp <- seq(0, 35, by = 1)
sales <- 100 + 5 * temp - 0.1 * temp^2 + rnorm(length(temp), 0, 10)

# Plotting the data
plot(temp, sales, xlab = "Temperature", ylab = "Ice Cream Sales")

# Fitting a linear model
linear_model <- lm(sales ~ temp)
abline(linear_model, col = "red")

# Fitting a quadratic model
quadratic_model <- lm(sales ~ temp + I(temp^2))
lines(temp, predict(quadratic_model), col = "blue")

summary(linear_model)
summary(quadratic_model)

######





# Set seed for reproducibility
set.seed(123)

# Generate data with a quadratic relationship
x <- seq(from = -5, to = 5, length.out = 100)
y <- x^2 + rnorm(100, mean = 0, sd = 5)

# Fit linear model
model_linear <- lm(y ~ x)

# Fit quadratic model
model_quadratic <- lm(y ~ x + I(x^2))

# Print summary of linear model
summary(model_linear)
summary(model_quadratic)

# Plot the data and both models
plot(x, y, main = "Linear vs. Quadratic Regression")
abline(model_linear, col = "red", lwd = 2)
lines(x, predict(model_quadratic), col = "blue", lwd = 2)
legend("topleft", legend = c("Linear", "Quadratic"), col = c("red", "blue"), lwd = 2)












###------!


# =========================
# 0. Setup
# =========================
set.seed(123)

library(ggplot2)
library(dplyr)
library(broom)
library(patchwork)
library(magrittr)

# Helper: AIC table
model_metrics <- function(...) {
  models <- list(...)
  data.frame(
    Model = names(models),
    AIC = sapply(models, AIC),
    BIC = sapply(models, BIC)
  )
}

# =========================
# 1. MICROBIAL GROWTH (LOGISTIC)
# =========================

# Simulate logistic growth
time <- seq(0, 24, length.out = 80)
K <- 1.2   # carrying capacity
r <- 0.5   # growth rate
t0 <- 10   # inflection

growth_true <- K / (1 + exp(-r * (time - t0)))
growth_obs <- growth_true + rnorm(length(time), sd = 0.05)

growth_df <- data.frame(time, biomass = growth_obs)

# Linear model
lm_growth <- lm(biomass ~ time, data = growth_df)

# Nonlinear logistic model
nls_growth <- nls(
  biomass ~ K / (1 + exp(-r * (time - t0))),
  data = growth_df,
  start = list(K = 1, r = 0.3, t0 = 8)
)

# Predictions
growth_df <- growth_df %>%
  mutate(
    pred_linear = predict(lm_growth),
    pred_logistic = predict(nls_growth)
  )

# =========================
# FIGURE 1: Growth
# =========================

p1 <- ggplot(growth_df, aes(time, biomass)) +
  geom_point(alpha = 0.6) +
  geom_line(aes(y = pred_linear), linetype = "dashed") +
  geom_line(aes(y = pred_logistic)) +
  labs(
    title = "Microbial Growth: Linear vs Logistic Model",
    subtitle = "Linear fit is significant but biologically misspecified",
    y = "Biomass (OD)",
    x = "Time"
  ) +
  theme_minimal()

# =========================
# 2. DOSE–RESPONSE (SIGMOID)
# =========================

dose <- seq(0.01, 100, length.out = 80)

# Hill function
Emax <- 1
EC50 <- 10
hill <- 2

response_true <- Emax * dose^hill / (EC50^hill + dose^hill)
response_obs <- response_true + rnorm(length(dose), sd = 0.03)

dose_df <- data.frame(dose, response = response_obs)

# Linear model (on log-dose)
lm_dose <- lm(response ~ log10(dose), data = dose_df)

# Nonlinear model
nls_dose <- nls(
  response ~ Emax * dose^hill / (EC50^hill + dose^hill),
  data = dose_df,
  start = list(Emax = 1, EC50 = 5, hill = 1)
)

# Predictions
dose_df <- dose_df %>%
  mutate(
    pred_linear = predict(lm_dose),
    pred_sigmoid = predict(nls_dose)
  )

# =========================
# FIGURE 2: Dose–response
# =========================

p2 <- ggplot(dose_df, aes(dose, response)) +
  geom_point(alpha = 0.6) +
  geom_line(aes(y = pred_linear), linetype = "dashed") +
  geom_line(aes(y = pred_sigmoid)) +
  scale_x_log10() +
  labs(
    title = "Dose–Response: Linear vs Sigmoidal Model",
    subtitle = "Linear fit appears significant but misses saturation and thresholds",
    y = "Response",
    x = "Dose (log scale)"
  ) +
  theme_minimal()

# =========================
# 3. RESIDUAL DIAGNOSTICS
# =========================

growth_df$resid_linear <- resid(lm_growth)
growth_df$resid_logistic <- resid(nls_growth)

resid_plot <- ggplot(growth_df, aes(time, resid_linear)) +
  geom_point() +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(
    title = "Residual Structure (Linear Model)",
    subtitle = "Systematic pattern indicates model misspecification",
    y = "Residuals",
    x = "Time"
  ) +
  theme_minimal()

resid_plot2 <- ggplot(growth_df, aes(time, resid_logistic)) +
  geom_point() +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(
    title = "Residual Structure (Logistic Model)",
    subtitle = "Residuals are randomly distributed",
    y = "Residuals",
    x = "Time"
  ) +
  theme_minimal()

# =========================
# 4. MODEL COMPARISON TABLES
# =========================

growth_metrics <- model_metrics(
  Linear = lm_growth,
  Logistic = nls_growth
)

dose_metrics <- model_metrics(
  Linear = lm_dose,
  Sigmoid = nls_dose
)

print("Growth model comparison:")
print(growth_metrics)

print("Dose-response model comparison:")
print(dose_metrics)

# =========================
# 5. COMBINE FIGURES
# =========================

figure_main <- p1 / p2
figure_residuals <- resid_plot / resid_plot2

# Save figures
ggsave("Figure1_2_main.svg", figure_main, width = 8, height = 10, dpi = 300)
ggsave("Figure3_residuals.svg", figure_residuals, width = 8, height = 10, dpi = 300)






library(ggplot2)

set.seed(123)

# Número de observações
n <- 2500

# Variável X
x <- c(
  rnorm(round(n * 0.45), mean = 60, sd = 10),
  rnorm(round(n * 0.35), mean = 90, sd = 12),
  rnorm(n - round(n * 0.45) - round(n * 0.35), mean = 130, sd = 12)
)

# Tendência linear
trend <- 0.08 * x

# Estrutura não linear
nonlinear <- 6 * sin(x / 15) + 4 * cos(x / 8)

# Ruído
noise <- rnorm(length(x), mean = 0, sd = 8)

# Variável Y
y <- trend + nonlinear + noise + 8

dados <- data.frame(
  Surface = x,
  Consumption = y
)

r <- cor(dados$Surface, dados$Consumption)

fig32 <- ggplot(dados, aes(Surface, Consumption)) +
  geom_point(
    colour = "#4C72B0",
    alpha = 0.5,
    size = 2.8
  ) +
  geom_smooth(
    method = "lm",
    se = FALSE,
    colour = "red",
    linewidth = 1.8
  ) +
  annotate(
    "text",
    x = 95,
    y = max(dados$Consumption) + 2,
    label = paste0(
      "n = ", nrow(dados),
      ", r = ", round(r, 3),
      ", year = 2021"
    ),
    size = 6
  ) +
  theme_bw(base_size = 18) +
  labs(
    x = "Surface",
    y = "TotalYearConsumption"
  )


ggsave("./Figures/Figure_testing.svg", fig32, width = 8, height = 10, dpi = 300)







library(ggplot2)

set.seed(123)

n <- 2500

# Distribuição de X em três regiões densas
x <- c(
  x <- c(
    rnorm(round(n * 0.45), mean = 60, sd = 10),
    rnorm(round(n * 0.35), mean = 90, sd = 12),
    rnorm(n - round(n * 0.45) - round(n * 0.35), mean = 130, sd = 12)
  )

)

# Relação verdadeiramente não linear
y <- 15 +
  0.12*x -
  0.0007*(x-90)^2 +
  4*sin(x/10) +
  rnorm(length(x),0,6)

dados <- data.frame(
  Surface = x,
  Consumption = y
)

r <- cor(dados$Surface,dados$Consumption)

ig34 <- ggplot(dados, aes(Surface, Consumption)) +
    geom_point(
    colour="#4C72B0",
    alpha=0.45,
    size=2.8
  ) +
  
  ## Tendência que realmente representa os dados
  geom_smooth(
    method="loess",
    se=FALSE,
    colour="red",
    linewidth=2
  ) +
  
  annotate(
    "text",
    x=95,
    y=max(dados$Consumption)+2,
    label=paste0(
      "n = ",n,
      ", r = ",round(r,3),
      ", year = 2021"
    ),
    size=6
  ) +
  
  labs(
    x="Surface",
    y="TotalYearConsumption"
  ) +
  
  theme_bw(base_size=18)


ggsave("./Figures/Figure_testing2.svg", ig34, width = 8, height = 10, dpi = 300)

