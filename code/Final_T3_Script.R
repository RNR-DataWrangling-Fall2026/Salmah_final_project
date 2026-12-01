#Open packages
library("ggplot2")
library("dplyr")
library("tidyverse")

library("car")
library("lme4")
library("lmerTest")
library("pbkrtest")
library("lubridate")
library("XML")
library("arm")
library("date")
library("chron")
library("performance")
library("effectsize")
library("buildmer")


#Import data
T3_data <- read.csv("D:/2026 Research projects/thyroid hormones/Data/ThyroidHormone data.csv")
View(T3_data)

#As table
T3_data<-tibble::as_tibble(T3_data)


#Reformat time variables (but chron is not working)
T3_data$time<-chron(times = T3_data$Time,format="h:m:s")
T3_data$date1<-chron(dates = T3_data$Date, format="m/d/y")#adding a date 1 column

#Using posix to reformat the time 
#T3_data$time <- as.POSIXct(T3_data$Time, format = "%H:%M:%S")

#reformat date using posix
#T3_data$date1 <- as.Date(T3_data$Date, format = "%m/%d/%y")
#T3_data$JulianDate <- as.numeric(format(T3_data$date1, "%j"))


#Julian date variables - Reformat
T3_data$JulianDate <- as.Date(T3_data$date1)

T3_data$date1 <- as.Date(T3_data$Date, format = "%m/%d/%y")
T3_data$JulianDate <- as.numeric(format(T3_data$date1, "%j"))

#Format for Models
T3_data$sinJulianDate <- sin((T3_data$JulianDate/365.25)*2*pi)
T3_data$cosJulianDate <- cos((T3_data$JulianDate/365.25)*2*pi)


#EXTRACT CREATININE RESIDUALS
T3_data <- T3_data[which(T3_data$Crea.ug.ul > 0.01),]

T3_data$CreaBoxCox <- ((T3_data$Crea.ug.ul)^0.25)/0.25

T3_data$SGsample2 <- (T3_data$SGsample)^2

CREAlm1 <- lm(0 + CreaBoxCox ~ (SGsample-1) + SGsample2, data = T3_data)
summary(CREAlm1)

T3_data$CreaResid<-resid(CREAlm1)

T3_data$CreaResidSt<-(T3_data$CreaResid - mean(T3_data$CreaResid))/sd(T3_data$CreaResid)


#Power transform T3
powerTransform(T3_data$T3SG,family="bcPower")
#Result - -0.1332956


#converTing data to factors
T3_data$id <- as.factor(T3_data$id)

#Transform T3SG to use in code 
#Formulating a variable of transformed t3 values 
T3_data$T3_transformed <- (T3_data$T3SG^-0.1332956) / -0.1332956 #funcion

# standardizing my predictors 
T3_data$Age_z <- as.numeric(scale(T3_data$Age))
T3_data$CreaResidSt_z <- as.numeric(scale(T3_data$CreaResidSt))
T3_data$CpepSG_z <- as.numeric(scale(T3_data$CpepSG))
T3_data$CortisolSG_z <- as.numeric(scale(T3_data$CortisolSG))
T3_data$TempMin_z <- as.numeric(scale(T3_data$TempMin))
T3_data$TempMax_z <- as.numeric(scale(T3_data$TempMax))
T3_data$cosJulianDate_z <- as.numeric(scale(T3_data$cosJulianDate))
T3_data$sinJulianDate_z <- as.numeric(scale(T3_data$sinJulianDate)) #use a  for loop
 

#Standardize time
T3_data$time_z <- (T3_data$time - mean(T3_data$time, na.rm=TRUE))/sd(T3_data$time, na.rm=TRUE)


#Transforming data into factors
T3_data$Sex <- factor(T3_data$Sex)
T3_data$id <- as.factor(T3_data$id)

#how to standardize time???

#Filtering out females 
T3_female2 <- filter(T3_data, Sex == 0)

#standardizing ime for females
T3_female2$time_z <- (T3_female2$time - mean(T3_female2$time, na.rm=TRUE))/sd(T3_female2$time, na.rm=TRUE)


#Selecting models using Buildmer
All_mod1 <- buildmer(T3_transformed ~ cosJulianDate_z + 
                                  sinJulianDate_z + 
                                  Sex*CreaResidSt_z + 
                                  Sex*Age_z + 
                                  Sex*CortisolSG_z +
                                  Sex*CpepSG_z + 
                                  Sex*TempMax_z + 
                                  Sex*TempMin_z + (1|id), data = T3_data)
summary(All_mod1@model)

#All individuals model
All_mod2 <- lmer(T3_transformed ~ cosJulianDate_z + sinJulianDate_z + 
                   CreaResidSt_z + Age_z + CortisolSG_z + TempMax_z + CpepSG_z + 
                   Sex + (1|id), data = T3_data)


summary(All_mod2)
vif(All_mod2)

#Building female only model
#Select models 
Femalebuildmer_lmm1 <- buildmer(T3_transformed~ Age_z*Swelling + 
                                  TempMax_z + 
                                  TempMin_z +
                                  CpepSG_z +
                                  time_z +
                                  CosJulianDate_z +
                                  sinJulianDate_z +
                                  CortisolSG_z +
                                  CreaResidSt_z + (1|id), data = T3_female2)

summary(Femalebuildmer_lmm1@model)


#Now the female model with swelling included
female_lmm1 <- lmer(T3_transformed ~ CreaResidSt_z + CpepSG_z + 
                      Age_z + Swelling + CortisolSG_z + time_z + (1|id) , data = T3_female2)
summary(female_lmm1)
vif(female_lmm1)


#Now the males 
#Use the buildmer
#Males model
#standardize time for male data
T3_male <- filter(T3_data, Sex == 1)
T3_male$time_z <- (T3_male$time - mean(T3_male$time, na.rm=TRUE))/sd(T3_male$time, na.rm=TRUE)


#Select model
Male_model_selection <- buildmer(T3_transformed ~ Age_z + CreaResidSt_z +
                                   CortisolSG_z + 
                                   CpepSG_z +
                                   cosJulianDate_z +
                                   sinJulianDate_z +
                                   time_z +
                                   TempMin_z +
                                   TempMax_z + (1|id), data = T3_male)

summary(Male_model_selection@model)


#Male model
Male_lmm1 <- lmer(T3_transformed ~ cosJulianDate_z + TempMax_z + 
                    time_z + CreaResidSt_z + CortisolSG_z + (1|id), data = T3_male)


summary(Male_lmm1)
vif(Male_lmm1) #these also look good



#restricted female model at the age maximum age 54 
Female_restrict <- filter(T3_female2, Age < 55)
View(Female_restrict)

#remove the no value in the female restrict data set
Female_restrict <- filter(Female_restrict, Swelling != "No Value")

#Model with restricted age. Hthere is no difference in th e two models (Age does not affect the model so much )
female_lmm2 <- lmer(T3_transformed ~ CreaResidSt_z + CpepSG_z + 
                      Age_z + Swelling + CortisolSG_z + time_z + (1|id) , data = Female_restrict)
summary(female_lmm2)

vif(female_lmm2)#female vifs look good


#MODEL WIH TUMESCENCE WITH THE MALE MODEL 
#convert TUMFEM to factor 
T3_data$FullTumAdultFem <- as.factor(T3_data$FullTumAdultFem)

Male_model_withTUM <- buildmer(T3_transformed ~ Age_z + CreaResidSt_z +
                                   CortisolSG_z + 
                                   CpepSG_z +
                                   cosJulianDate_z +
                                   sinJulianDate_z +
                                   time_z +
                                   TempMin_z +
                                   FullTumAdultFem +
                                   TempMax_z + (1|id), data = T3_male)

summary(Male_model_withTUM@model)

#selected variables from above model
Male_lmm2 <- lmer(T3_transformed ~ cosJulianDate_z + TempMax_z + 
    FullTumAdultFem + 
    time_z + 
    CreaResidSt_z + 
    CortisolSG_z + 
    sinJulianDate_z + (1|id), data = T3_male)

summary(Male_lmm2)
vif(Male_lmm2)


 
 #After standardizing the predictors, the results generally remains the same and lmm1f model with the 
#Run a mode with the females only with swelling variables and maybe x Age
#Create a female eonly subset of the data

#How many individuals are in the study
T3_data |> 
  count(id)

#making tables for the models 
install.packages("sjPlot")
library(sjPlot)
tab_model(female_lmm2, 
          show.est = TRUE,
          show.se = TRUE,
          show.ci = TRUE,
          show.p = TRUE,
          show.r2 = TRUE,
          show.icc = TRUE,
          show.re.var = FALSE,
          show.obs = TRUE)

#Tabulating the results from all models
tab_model(All_mod2, female_lmm1, female_lmm2,
          Male_lmm1, Male_lmm2,
          dv.labels = c(
            "All individuals",
            "Female Model 1",
            "Female Model 2",
            "Male Model 1",
            "Male Model 2"), 
          show.re.var = FALSE,
          show.icc = FALSE,
          show.se = TRUE,
          file = "Female_lmm1_table.html")

summary(female_lmm2,
        )
#minimum age
T3_data |> 
  summarise(min_age = min(Age, na.rm = TRUE))















#install.packages("broom.mixed")
#library(broom.mixed)

tidy(Female_lmm1)
