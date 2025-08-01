############ Trabalho Modelos lineares generalizados e aplicações ############

library(survival)
library(caret)
library(GGally)
library(ggplot2)
library(rpart)
library(rpart.plot)
library(glmnet)
library(pROC)
library(rcompanion)

?gbsg
str(gbsg)

attach(gbsg)

#gbsg$status <- factor(gbsg$status, labels = c("Alive without recurrence", "Recurrence or death"))
gbsg$meno <- factor(gbsg$meno, labels = c("Pre", "Post"))    
gbsg$hormon <- factor(gbsg$hormon, labels = c("No", "Yes"))  
gbsg$grade <- factor(gbsg$grade, labels = c("1", "2", "3"))
gbsg$status <- factor(gbsg$status, labels = c("NoRecurrence", "Recurrence"))
any(is.na(gbsg))

str(gbsg)

#***************************************************************************************#
#Análise exploratória
#***************************************************************************************#

#Verificar distribuição das idades


# Estatística descritiva para variáveis quantitativas (mais simples)
library(psych)
describe(gbsg[, c("age", "size", "nodes", "pgr", "er")])

#tabelas de frequencia variáveis categoricas

# Tabelas de frequências relativas (em %)
prop.table(table(gbsg$meno)) * 100
prop.table(table(gbsg$hormon)) * 100
prop.table(table(gbsg$grade)) * 100
prop.table(table(gbsg$status)) * 100


#graficos

library(ggplot2)
library(scales)  # para a função percent()


# Estado (Recidiva) variável dependente

freq_status <- as.data.frame(prop.table(table(gbsg$status)) * 100)
colnames(freq_status) <- c("Categoria", "Percentagem")

ggplot(freq_status, aes(x = Categoria, y = Percentagem)) +
  geom_col(fill = "darkgray") +
  geom_text(aes(label = paste0(round(Percentagem, 1), "%")), vjust = -0.5) +
  labs(title = "Distribuição Percentual da Recidiva", x = "Estado", y = "Percentagem") +
  ylim(0, 100) +
  theme_minimal()


#Menopausa

# Calcular percentagens
freq_meno <- as.data.frame(prop.table(table(gbsg$meno)) * 100)
colnames(freq_meno) <- c("Menopausa", "Percentagem")

# Gráfico com percentagens corretas
ggplot(freq_meno, aes(x = Menopausa, y = Percentagem)) +
  geom_col(fill = "darkgray") +
  geom_text(aes(label = paste0(round(Percentagem, 1), "%")), vjust = -0.5) +
  labs(title = "Distribuição Percentual da Menopausa",
       x = "Menopausa", y = "Percentagem") +
  ylim(0, 100) +
  theme_minimal()

# Tratamento Hormonal

freq_hormon <- as.data.frame(prop.table(table(gbsg$hormon)) * 100)
colnames(freq_hormon) <- c("Categoria", "Percentagem")

ggplot(freq_hormon, aes(x = Categoria, y = Percentagem)) +
  geom_col(fill = "darkgray") +
  geom_text(aes(label = paste0(round(Percentagem, 1), "%")), vjust = -0.5) +
  labs(title = "Distribuição Percentual do Tratamento Hormonal", x = "Tratamento", y = "Percentagem") +
  ylim(0, 100) +
  theme_minimal()

# Grau Histológico

freq_grade <- as.data.frame(prop.table(table(gbsg$grade)) * 100)
colnames(freq_grade) <- c("Categoria", "Percentagem")

ggplot(freq_grade, aes(x = Categoria, y = Percentagem)) +
  geom_col(fill = "darkgray") +
  geom_text(aes(label = paste0(round(Percentagem, 1), "%")), vjust = -0.5) +
  labs(title = "Distribuição Percentual do Grau Histológico", x = "Grau", y = "Percentagem") +
  ylim(0, 100) +
  theme_minimal()

#______________________________________________________________________________________________
#associação entre variável dependente e independentes testes parametricos ou não parametricos

library(car)

# Lista de variáveis contínuas
variaveis_continuas <- c("age", "size", "nodes", "pgr", "er")

# Funções auxiliares
teste_normalidade <- function(x, grupo) {
  p_norm <- shapiro.test(x[grupo == "NoRecurrence"])$p.value
  p_norm2 <- shapiro.test(x[grupo == "Recurrence"])$p.value
  return(c(p_norm, p_norm2))
}

teste_homocedasticidade <- function(x, grupo) {
  p_levene <- leveneTest(x ~ grupo)$"Pr(>F)"[1]
  return(p_levene)
}

# Aplicar testes
resultados <- data.frame(
  Variável = variaveis_continuas,
  Normalidade_NoRecurrence = NA,
  Normalidade_Recurrence = NA,
  Homocedasticidade = NA,
  Teste_Sugerido = NA
)

for (i in 1:length(variaveis_continuas)) {
  var <- variaveis_continuas[i]
  normalidade <- teste_normalidade(gbsg_modelo[[var]], gbsg_modelo$status)
  homocedasticidade <- teste_homocedasticidade(gbsg_modelo[[var]], gbsg_modelo$status)
  
  resultados$Normalidade_NoRecurrence[i] <- ifelse(normalidade[1] > 0.05, "Sim", "Não")
  resultados$Normalidade_Recurrence[i] <- ifelse(normalidade[2] > 0.05, "Sim", "Não")
  resultados$Homocedasticidade[i] <- ifelse(homocedasticidade > 0.05, "Sim", "Não")
  
  if (all(normalidade > 0.05) & homocedasticidade > 0.05) {
    resultados$Teste_Sugerido[i] <- "Paramétrico (t-teste)"
  } else {
    resultados$Teste_Sugerido[i] <- "Não paramétrico (Mann-Whitney)"
  }
}

# Ver resultados
print(resultados)

# testes de Mann-Whitney
wilcox.test(age ~ status, data = gbsg_modelo)
wilcox.test(size ~ status, data = gbsg_modelo)
wilcox.test(nodes ~ status, data = gbsg_modelo)
wilcox.test(pgr ~ status, data = gbsg_modelo)
wilcox.test(er ~ status, data = gbsg_modelo)

# Para 'grade' (3 níveis)
table_grade <- table(gbsg_modelo$grade, gbsg_modelo$status)
chisq.test(table_grade)

# Para 'hormon' (2 níveis)
table_hormon <- table(gbsg_modelo$hormon, gbsg_modelo$status)
chisq.test(table_hormon)  # ou fisher.test(table_hormon) se algum valor for <5

# Para 'meno' (2 níveis)
table_meno <- table(gbsg_modelo$meno, gbsg_modelo$status)
chisq.test(table_meno)    # ou fisher.test(table_meno)

#____________________________________________________________________________#

#Matriz de correlação entre variáveis quantitativas

vars_quant <- gbsg[, c("age", "size", "nodes", "pgr", "er", "rfstime")]

ggpairs(
  vars_quant,
  title = "Matriz de correlação entre variáveis quantitativas",
  upper = list(continuous = wrap("cor", size = 3, colour = "black")),
  lower = list(continuous = wrap("points", alpha = 0.5)),
  diag = list(continuous = wrap("densityDiag"))
) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5)
  )

#Distribuição de recidiva por tratamento hormonal

table(gbsg$hormon, gbsg$status)

ggplot(gbsg, aes(x = hormon, fill = status)) +
  geom_bar(position = "fill") +
  labs(x = "Tratamento hormonal", y = "Proporção", fill = "Status",
       title = "Proporção de recidiva por tratamento hormonal") +
  scale_y_continuous(labels = scales::percent)


#Número de gânglios linfáticos positivos por Grau histológico e estado de recidiva

# Criar gráfico

ggplot(gbsg, aes(x = grade, y = nodes, color = status)) +
  geom_jitter(width = 0.2, alpha = 0.6) +
  labs(
    title = "Nº de Gânglios Positivos por Grau Histológico e Status",
    x = "Grau Histológico",
    y = "Nº de Gânglios"
  ) +
  theme_minimal()


#Distribuição do tamanho do tumor por grau histológico e estado de recidiva na base 

# Criar o gráfico boxplot
ggplot(gbsg, aes(x = grade, y = size, fill = status)) +
  geom_boxplot(position = position_dodge(0.8), alpha = 0.8) +
  labs(
    title = "Tamanho do Tumor por Grau Histológico e Status",
    x = "Grau Histológico",
    y = "Tamanho (mm)"
  ) +
  theme_minimal()



#***************************************************************************************#
#Teste do melhor modelo
#***************************************************************************************#


modelo1 <- glm(
  status ~ age + size + nodes + pgr + er + hormon + meno + grade,
  data = gbsg,
  family = binomial(link = "logit")
)

modelo2 <- glm(
  status ~ age + size + nodes + pgr + er + hormon + meno + grade,
  data = gbsg,
  family = binomial(link = "probit")
)


modelo3 <- glm(
  status ~ age + size + nodes + pgr + er + hormon + meno + grade,
  data = gbsg,
  family = binomial(link = "cloglog")
)




selec=data.frame(ajuste=c("logit","probit","cloglog"),aic=c(AIC(modelo1), AIC(modelo2), AIC(modelo3)), logLik=c(logLik(modelo1), logLik(modelo2), logLik(modelo3)))

#***************************************************************************************#
#Construção do modelo
#***************************************************************************************#



modelo <- glm(
  status ~ age + size + nodes + pgr + er + hormon + meno + grade,
  data = gbsg,
  family = binomial(link = "logit")
)

summary(modelo)




#****************************************************************************************#
## Escolher as variáveis mais importantes - Setpwise ##
#****************************************************************************************#

modelo_completo <- glm(status ~ age + size + nodes + pgr + er + hormon + meno + grade,
                       data = gbsg, family = binomial)

modelo_step <- step(modelo_completo, direction = "both", trace = TRUE)
summary(modelo_step)

#****************************************************************************************#
#*Vif
#****************************************************************************#

car::vif(modelo_step)


#****************************************************************************************#
#*Análise de Resíduos
#****************************************************************************#

residuos <- quantile(residuals(modelo_step, type = "deviance"))

windows()

qqnorm(residuals(modelo_step, type = "deviance"),
       main = "Q-Q plot dos resíduos de deviance",
       col = "darkblue", pch = 16)
qqline(residuals(modelo_step, type = "deviance"), col = "red", lwd = 2)


#****************************************************************************************#
## Métricas - Modelo completo vs reduzido ##
#****************************************************************************************#

AIC(modelo_completo, modelo_step)

anova(modelo_completo, modelo_step, test = "Chisq")

##Pseudo R²

nagelkerke(modelo_step)
nagelkerke(modelo_completo)




#Matriz de confusão


# Pacotes necessários
library(caret)


set.seed(123)

# Divisão treino/teste (80%/20%)
idx <- createDataPartition(gbsg$status, p = 0.8, list = FALSE)
gbsg_train <- gbsg[idx, ]
gbsg_test <- gbsg[-idx, ]

# Ajustar o modelo completo
modelo_completo <- glm(status ~ age + size + nodes + pgr + er + hormon + meno + grade,
                       data = gbsg_train, family = binomial)

# Ajustar modelo stepwise
modelo_step <- step(modelo_completo, direction = "both", trace = FALSE)

# Previsões no conjunto de teste
prob_completo_test <- predict(modelo_completo, newdata = gbsg_test, type = "response")
prob_step_test <- predict(modelo_step, newdata = gbsg_test, type = "response")

# Classificação (limiar de 0.5)
class_completo_test <- ifelse(prob_completo_test >= 0.5, "Recurrence", "NoRecurrence")
class_step_test <- ifelse(prob_step_test >= 0.5, "Recurrence", "NoRecurrence")

# Garantir que os fatores têm os níveis certos
class_completo_test <- factor(class_completo_test, levels = levels(gbsg$status))
class_step_test <- factor(class_step_test, levels = levels(gbsg$status))
status_test <- gbsg_test$status

# Matrizes de confusão
conf_completo_test <- confusionMatrix(class_completo_test, status_test, positive = "Recurrence")
conf_step_test <- confusionMatrix(class_step_test, status_test, positive = "Recurrence")

# Tabela de comparação
metrics <- data.frame(
  Modelo = c("Completo", "Stepwise"),
  Acuracia = c(conf_completo_test$overall["Accuracy"],
               conf_step_test$overall["Accuracy"]),
  Sensibilidade = c(conf_completo_test$byClass["Sensitivity"],
                    conf_step_test$byClass["Sensitivity"]),
  Especificidade = c(conf_completo_test$byClass["Specificity"],
                     conf_step_test$byClass["Specificity"])
)

# Resultados
print(conf_completo_test)
print(conf_step_test)
print(metrics)



#****************************************************************************************#


#****************************************************************************************#
Caso Clínico: C/Modelo Stepwise
#****************************************************************************************#

modelo_step <- step(modelo_completo, direction = "both", trace = TRUE)
summary(modelo_step)

coef_step <- coef(modelo_step)

# Valores do caso clínico 
# nodes = 1, pgr = 50, hormonYes = 1, menoPost = 0, grade2 = 1, grade3 = 0
valores <- c(
  `(Intercept)` = 1,
  nodes = 1,
  pgr = 50,
  hormonYes = 1,
  menoPost = 0,
  grade2 = 1,
  grade3 = 0
)

# Calcular o log-odds (log(p/(1-p)))
log_odds <- sum(coef_step * valores)

# Calcular a probabilidade prevista
prob <- 1 / (1 + exp(-log_odds))

# Mostrar resultados
cat("Log-odds (log(p/(1-p))) =", round(log_odds, 4), "\n")
cat("Probabilidade prevista de recidiva ou morte =", round(prob, 4), "\n")



# Como varia a probabilidade de recidiva se a paciente não tiver sido submetida a tratamento hormonal?

coef(modelo_step)
paciente1 <- data.frame(
                        nodes = 1,
                        pgr = 50,
                        hormon = factor("No", levels = c("No", "Yes")),
                        meno = factor("Pre", levels = c("Pre", "Post")),
                        grade = factor(2, levels = c(1, 2, 3)))

p1 <- predict(modelo_step, newdata = paciente1, type = "response")
cat("1. Probabilidade sem tratamento hormonal:", round(p1,4), "\n")

#Se uma paciente pré-menopausa tem os mesmos valores para as demais variáveis do perfil da paciente hipotética, qual é a diferença na probabilidade 
#estimada em relação a uma paciente pós-menopausa?

#Paciente :pré-menopausa
paciente_pre <- data.frame(

  nodes = 1,
  pgr = 50,
  hormon = factor("Yes", levels = c("No", "Yes")),     
  meno = factor("Pre", levels = c("Pre", "Post")),     # Pré-menopausa
  grade = factor("2", levels = c("1", "2", "3"))        
)

#Pacienre: pós-menopausa
paciente_pos <- paciente_pre
paciente_pos$meno <- factor("Post", levels = c("Pre", "Post"))  # pós-menopausa

prob_pre <- predict(modelo_step, newdata = paciente_pre, type = "response")
prob_pos <- predict(modelo_step, newdata = paciente_pos, type = "response")


diferenca <- prob_pos - prob_pre

Selet=data.frame( Menopausa= c( " Pré-menopausa", " Pós-menopausa"),
                  Probabilidade=c(prob_pre, prob_pos), Diferença=c(diferenca))


#odds ratio e odds


# Coeficiente do tratamento hormonal (hormonYes)
coef_hormonal <- coef(modelo_step)["hormonYes"]

# Razão de chances (Odds Ratio)
odds_ratio_hormon <- exp(coef_hormonal)

# Criar paciente hipotética com tratamento hormonal = "yes"
paciente_hormon <- data.frame(
  
  nodes = 1,
  pgr = 50,
  hormon = factor("Yes", levels = c("No", "Yes")),
  meno = factor("Pre", levels = c("Pre", "Post")),
  grade = factor("2", levels = c("1", "2", "3"))
)
# Estimar probabilidade de recidiva para esta paciente
p_hormon <- predict(modelo_step, newdata = paciente_hormon, type = "response")

# Calcular chance odds
odds_hormon<- p_hormon / (1 - p_hormon)

odds_hormon/p_hormon
