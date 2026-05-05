library(mgcv)          # for GAM
library(caret)         # for R² and other caret functions
library(Metrics)       # for RMSE
library(stats)         # for AIC
library(gridExtra)
library(patchwork)     # for combining plots
library(lmtest)
library(randtests)
library(nlme)
library(qgam)
library(gratia)        # for draw() and smooth plotting
library(modelsummary)  # for Viewer pane output
library(kableExtra)
library(grid)
library(ggplot2)

###########################################################################
#########################################################################

#################### sECTION 1
###################  SET SOURCE DIRECTORY AND IMPORT DATA

# Set your working directory
# setwd("C:/Users/PC/OneDrive/Desktop/Documents...
# Import the CSV file
dsd_data <- read.csv("DS_D_Model_data.csv", header = TRUE, stringsAsFactors = FALSE)

###########################################################################
#########################################################################

#################### sECTION 2

###################  VIEW DATA


# View the first few rows
head(dsd_data)

# View structure
str(dsd_data)




###########################################################################
#########################################################################

#################### sECTION 3

###################  CREATE SEPARATE DATA FOR MODEL 1 AND MODEL 2 (ROW LENGTHS)


# Filter for Model 1: rows with non-missing DBH and DSoB
dsd_dsob <- dsd_data[!is.na(dsd_data$DBH) & !is.na(dsd_data$DSoB), ]

# Filter for Model 2: rows with non-missing DBH and DSuB
dsd_dsub <- dsd_data[!is.na(dsd_data$DBH) & !is.na(dsd_data$DSuB), ]

# Check row counts
cat("Model 1 (DSoB) rows:", nrow(dsd_dsob), "\n")
cat("Model 2 (DSuB) rows:", nrow(dsd_dsub), "\n")



#################### sECTION 4

###################  TEST SITE INTERACTION EFFECTS


# Fit Model 1 with interaction
model1_interaction <- lm(DBH ~ DSoB * factor(Site), data = dsd_dsob)

# View summary
summary(model1_interaction)



########### FOR DSuB MODEL

# Fit Model 1 with interaction
model2_interaction <- lm(DBH ~ DSuB * factor(Site), data = dsd_dsub)

# View summary
summary(model2_interaction)



# Filtered datasets
dsd_dsob <- dsd_data %>% filter(!is.na(DBH) & !is.na(DSoB))
dsd_dsub <- dsd_data %>% filter(!is.na(DBH) & !is.na(DSuB))

# Overall sample sizes
n1 <- nrow(dsd_dsob)
n2 <- nrow(dsd_dsub)

#
###########################################################################
#########################################################################

#################### SECTION 5:  FIT INITIAL MODEL



# Initial GAM/AGAM
agam_dsob <- qgam(DBH ~ s(DSoB, k=15, bs="cr") + factor(Site), data=dsd_dsob, qu=0.5)

###########################################################################
#########################################################################

#################### sECTION 6

# Create binary indicators NOTE! DEPENDING ON YOUR DATA SIZE RANGE
dsd_dsob$Small <- as.numeric(dsd_dsob$DBH <= 10)
dsd_dsob$Medium <- as.numeric(dsd_dsob$DBH > 10 & dsd_dsob$DBH <= 20)
dsd_dsob$Large <- as.numeric(dsd_dsob$DBH > 20)

# Fit model with separate smooths
agam_dsob <- gam(DBH ~
                   s(DSoB, by = Small, k = 15) +
                   s(DSoB, by = Medium, k = 15) +
                   s(DSoB, by = Large, k = 15) +
                   factor(Site),
                 data = dsd_dsob,
                 family = gaussian(link = "identity"))


summary(agam_dsob)


dharm_residuals <- simulateResiduals(fittedModel = agam_dsob, n = 1000)

# Summary and plots
cat("\nDHARMa Diagnostics Summary\n")
plot(dharm_residuals)
testUniformity(dharm_residuals)
testDispersion(dharm_residuals)
testResiduals(dharm_residuals)

##Add DHARMa vs predictor
cat("\n================ DHARMa Residuals vs Predictor (DSuB) ================\n")
plotResiduals(dharm_residuals, form = dsd_dsob$DSoB,
              # main = "DHARMa Residuals vs DSoB",
              xlab = "DSoB",
              ylab = "Scaled residuals")

plotResiduals(dharm_residuals, form = predict(agam_dsob, type = "response"),
              xlab = "Predicted DBH",
              ylab = "Scaled residuals",
              main = NULL)
# title(main = "DHARMa Residuals vs Predicted", line = 2.5, cex.main = 1.2)

##Analytic/standard
resids1 <- residuals(agam_dsob, type = "pearson")
fits1 <- fitted(agam_dsob)

# Shapiro-Wilk test for normality
shapiro.test(resids1)

# Breusch-Pagan test for heteroscedasticity
bp_model <- lm(resids1^2 ~ fits1)
bptest(bp_model)

gam.check(agam_dsob)
k.check(agam_dsob)

######## MODEL 2 BASIC GAM WITH DIFFERENT DATA RANGE SETTING
dsd_dsub$Small <- as.numeric(dsd_dsub$DBH <= 8)
dsd_dsub$Medium <- as.numeric(dsd_dsub$DBH > 8 & dsd_dsub$DBH <= 17)
dsd_dsub$Large <- as.numeric(dsd_dsub$DBH > 16)

# Fit model with separate smooths
gam_DSuB <- gam(DBH ~
                  s(DSuB, by = Small, k = 15) +
                  s(DSuB, by = Medium, k = 15) +
                  s(DSuB, by = Large, k = 15) +
                  factor(Site),
                data = dsd_dsub,
                family = gaussian(link = "identity"))


summary(gam_DSuB)
