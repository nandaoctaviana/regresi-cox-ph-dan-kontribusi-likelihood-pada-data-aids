library(survival)
library(survminer)
library(MASS)
library(ggplot2)
library(dplyr)
library(car)
library(markdown)


data <- read.csv("AIDS_ClinicalTrial_GroupStudy175.csv")

# Pastikan variabel memiliki tipe data yang sesuai
data$treat <- factor(data$treat)   # Jenis pengobatan (0 atau 1)
data$gender <- factor(data$gender) # Gender
data$label <- as.numeric(data$label)  # Event (1 = meninggal, 0 = disensor)
data$age <- as.numeric(data$age)      # Usia
data$wtkg <- as.numeric(data$wtkg)    # Berat badan (kg)
data$hemo <- as.numeric(data$hemo)    # Hemoglobin
data$karnof <- as.numeric(data$karnof)  # Karnofsky score (kondisi fisik)
data$time <- as.numeric(data$time)    # Waktu bertahan hidup (hari)

# Membuat objek survival
surv_object <- Surv(time = data$time, event = data$label)

# Model Cox Proportional Hazards
cox_model <- coxph(surv_object ~ treat + age + wtkg + hemo + karnof, data = data)

# Ringkasan model
summary(cox_model)

# Urutkan koefisien berdasarkan nilai p
sorted_coef <- summary(cox_model)$coefficients[order(summary(cox_model)$coefficients[,5]),]
print(sorted_coef)

# Plot Kaplan-Meier berdasarkan jenis terapi
fit_treat <- survfit(surv_object ~ treat, data = data)

# Plot kurva survival
ggsurvplot(fit_treat,
           data = data,
           pval = TRUE,
           conf.int = TRUE,
           risk.table = TRUE,
           title = "Kurva Kaplan-Meier berdasarkan Jenis Terapi",
           xlab = "Waktu Bertahan Hidup (Hari)",
           ylab = "Probabilitas Bertahan Hidup",
           legend.title = "Terapi",
           legend.labs = c("Tidak Diberi Terapi", "Diberi Terapi"))

# Uji Asumsi Proportional Hazards
ph_test <- cox.zph(cox_model)
print(ph_test)

# Plot untuk melihat pelanggaran asumsi PH
plot(ph_test)

# Stepwise-Model

full_model <- coxph(Surv(time, label) ~ trt + age + wtkg + hemo + homo + drugs + 
                      karnof + oprior + z30 + preanti + race + gender + str2 + strat +
                      symptom + treat + offtrt, data = data)

summary(full_model)

step_model <- stepAIC(full_model, direction = "both")
summary(step_model)

# Asumption Check

ph_test <- cox.zph(step_model)
summary(ph_test)
print(ph_test)
plot(ph_test)

# create new model based on that

new_model <- coxph(Surv(time, label) ~ age + drugs + karnof + z30 + preanti + symptom, data = data)

summary(new_model)

ph_test <- cox.zph(new_model)
print(ph_test)
plot(ph_test)

# multicolinearity test

vif(new_model)

# plot time vs log(H(t))

log_hazard <- predict(new_model, type = 'lp')

plot_data <- data.frame(time = data$time, log_hazard=log_hazard)

plot(plot_data$time, plot_data$log_hazard, 
     main = "Waktu vs Log(Hazard) Function", 
     xlab = "Waktu", 
     ylab = "Log(H(t))", 
     pch = 19, 
     col = "blue", 
     cex = 0.5)
lines(smooth.spline(plot_data$time, plot_data$log_hazard), col = "red")

surv_obj <- Surv(time = data$time, event = data$label)

fit <- survfit(surv_obj ~ symptom, data = data)

ggsurvplot(fit, data = data,
           fun = "cloglog",
           ggtheme = theme_classic(),
           censor = FALSE,
           main = "Kaplan-Meier Plot (Cumulative Log-Log)",
           xlab = "Waktu", ylab = "Log-Hazard",
           lty = 1:2)  # Lty menentukan jenis garis (misalnya garis putus-putus)




# try new ones
full_model2 <- coxph(Surv(time, label)~., data = data)
summary(full_model2)
step_model2 <- stepAIC(full_model2, direction = "both")
summary(step_model2)

ph_test <- cox.zph(step_model2)
print(ph_test)
plot(ph_test)

# create new model based on that again
new_model2 <- coxph(Surv(time, label) ~ age + drugs + karnof + z30 + preanti + strat +
                      symptom + cd820, data = data)
summary(new_model2)

ph_test <- cox.zph(new_model2)
print(ph_test)
plot(ph_test)
