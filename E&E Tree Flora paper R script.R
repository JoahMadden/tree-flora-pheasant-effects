##Base code for analysis of ecological effects of released gamebirds on tree flora at different distances from pens 
##Latest version 31 March 2026

library(lme4)
library(car)
library(lattice)
library(Matrix)
library(emmeans)
library(ggplot2)
library(glmmTMB)
library(DHARMa)
library(knitr)
library(kableExtra)
library(circular)
library(CircStats)

setwd("")


##	Do tree flora indicators of nitrogen levels differ depending on distance from release sites?

master<-read.csv("nitrogen_indicators.csv")

##any_pos_indicator - DV of interest. Sum of all N SENSITIVE lichen and bryophyte counts with any <1 rounded to 1. Count data
##any_neg_indicator - DV of interest. Sum of all N TOLERANT indicator lichen and bryophyte counts with any <1 rounded to 1. Count data

##Trans_Dist - Ordinal Fixed factor of interest A-E with 1 being closest, 5 being "control"
##Cat_Trans_Dist - Categorical Fixed factor of interest A-E with A being closest, E being "control"
##Tree_Spp - Fixed factor factor - ##Tree_Code - Random factor - survey site

##Site - Random factor - survey site ID
##Tree_Code - Random factor - 1 of 5 trees at each transect point - included as a repeated measure at each site

levels(master$Cat_Trans_Dist)
is.factor(master$Cat_Trans_Dist)
master$Cat_Trans_Dist<-factor(master$Cat_Trans_Dist, labels = c("10m", "100m", "250m", "500m", "1000m (Control)"))

##random slopes and intercept model for single DV, excluding effects of tree species
# glmmTMB model allowing accounting for zero-inflation and using negative binomial distribution 

############# Q1 What is the response of N Tolerant indicator species? 

# any_neg_indicator
model1<-glmmTMB(any_neg_indicator~Cat_Trans_Dist + Tree_Spp + (Cat_Trans_Dist|Site), 
                ziformula = ~0,
                family = nbinom2(link = "log"),
                data = master)
# Used to test if including random slope led to an improvement. It did, so these were retained.
##model2<-glmmTMB(any_neg_indicator~Cat_Trans_Dist + Tree_Spp + (1|Site), 
##                ziformula = ~0, 
##                family = nbinom2(link = "log"),
##                data = master)

# test for zero-inflation using DHARMa
simulationOutput <- simulateResiduals(fittedModel = model1)

# testing zero inflation
testZeroInflation(simulationOutput)

# Dispersion test
testDispersion(simulationOutput) 

# Visual inspection of model
# i) KS test ii) Dispersion test iii) Outlier test iv) quantile test
plot(simulationOutput, quantreg = TRUE)

summary(model1)
car::Anova(model1)
coef(model1)
drop1(model1, test = "Chi")

# Get the summary of the model
model_summary <- summary(model1)

# Extract coefficients and their statistics
mod1 <- as.data.frame(model_summary$coefficients$cond)
colnames(mod1) <- c("Estimate", "Std. Error", "z value", "Pr(>|z|)")
mod1

# Create a formatted table
kable((mod1), format = "markdown", digits = 2) %>%
  kable_styling(latex_options = "scale_down")

#### What is the effect of tree species?

# Perform pairwise comparisons: Adjust p-values using the Tukey method
emmeans_result_adjusted <- emmeans(model1, pairwise ~ Tree_Spp, adjust = "tukey")

# Display the adjusted pairwise comparisons
emmeans_result_adjusted$contrasts

# Calculate and display EMMs
emms <- emmeans(model1, ~ Tree_Spp, type = "response")
summary(emms)

# Extract data for plotting
emm_df <- as.data.frame(emms)

####### Figure 1 #######

# Create the plot
tiff("TF_fig1.tiff",units="cm",width=13.2,height=9.5,res=300)

ggplot(emm_df, aes(x = Tree_Spp, y = response)) +
  geom_point(size = 5) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.2) +
  geom_hline(yintercept = 0, color = "black") +  # x-axis at y = 0
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  
  labs(       x = "Tree species",
              y = "Estimated marginal mean % coverage \nof quadrat by N tolerant tree flora") +
  theme_minimal(base_size = 20) +
  theme(
    panel.grid = element_blank(),  
    axis.ticks = element_line(),   
    axis.line = element_line(),     
    axis.title.x = element_text(size = 12),  
    axis.title.y = element_text(size = 12),
    axis.text.x = element_text(size = 10),
    axis.text.y = element_text(size = 10)
  )
dev.off() 


#### What is the effect of distance from the pen?

# EMM for Distance Categories

# Perform pairwise comparisons: Adjust p-values using the Tukey method
emmeans_result_adjusted <- emmeans(model1, pairwise ~ Cat_Trans_Dist, adjust = "tukey")

# Display the adjusted pairwise comparisons
emmeans_result_adjusted$contrasts

# Calculate and display EMMs
emms <- emmeans(model1, ~ Cat_Trans_Dist, type = "response")
summary(emms)

# Extract data for plotting
emm_df <- as.data.frame(emms)

####### Figure 2  ########

# Create the plot
tiff("TF_fig2.tiff",units="cm",width=13.2,height=9.5,res=300)

ggplot(emm_df, aes(x = Cat_Trans_Dist, y = response)) +
  geom_point(size = 5) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.2) +
  geom_hline(yintercept = 0, color = "black") +  # x-axis at y = 0
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  
  labs(       x = "Distance from pen",
              y = "Estimated marginal mean % coverage \nof quadrat by N tolerant tree flora") +
  theme_minimal(base_size = 20) +
  theme(
    panel.grid = element_blank(), 
    axis.ticks = element_line(),   
    axis.line = element_line(),     
    axis.title.x = element_text(size = 12), 
    axis.title.y = element_text(size = 12),
    axis.text.x = element_text(size = 10), 
    axis.text.y = element_text(size = 10)
  )
dev.off()


############# Q2 What is the response of N Sensitive indicator species? #############

# any_pos_indicator
model1<-glmmTMB(any_pos_indicator~Cat_Trans_Dist + Tree_Spp + (Cat_Trans_Dist|Site), 
                ziformula = ~0,
                family = nbinom2(link = "log"),
                data = master)

# test for zero-inflation using DHARMa
simulationOutput <- simulateResiduals(fittedModel = model1)

# testing zero inflation
testZeroInflation(simulationOutput)

# Dispersion test 
testDispersion(simulationOutput)

# Visual inspection of model
# i) KS test ii) Dispersion test iii) Outlier test iv) quantile test
plot(simulationOutput, quantreg = TRUE)

summary(model1)
car::Anova(model1)
coef(model1)
drop1(model1, test = "Chi")

# Get the summary of the model
model_summary <- summary(model1)

# Extract coefficients and their statistics
mod1 <- as.data.frame(model_summary$coefficients$cond)
colnames(mod1) <- c("Estimate", "Std. Error", "z value", "Pr(>|z|)")
mod1

# Create a formatted table
kable((mod1), format = "markdown", digits = 2) %>%
  kable_styling(latex_options = "scale_down")


# EMM for Distance Categories

# Perform pairwise comparisons: Adjust p-values using the Tukey method
emmeans_result_adjusted <- emmeans(model1, pairwise ~ Cat_Trans_Dist, adjust = "tukey")

# Display the adjusted pairwise comparisons
emmeans_result_adjusted$contrasts

# Calculate and display EMMs
emms <- emmeans(model1, ~ Cat_Trans_Dist, type = "response")
summary(emms)

# Extract data for plotting
emm_df <- as.data.frame(emms)


########### Figure 3 ##############

tiff("TF_fig3.tiff",units="cm",width=13.2,height=9.5,res=300)

ggplot(emm_df, aes(x = Cat_Trans_Dist, y = response)) +
  geom_point(size = 5) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.2) +
  geom_hline(yintercept = 0, color = "black") + 
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  
  labs(       x = "Distance from pen",
              y = "Estimated marginal mean % coverage \nof quadrat by N sensitive tree flora") +
  theme_minimal(base_size = 20) +
  theme(
    panel.grid = element_blank(),  
    axis.ticks = element_line(),   
    axis.line = element_line(),     
    axis.title.x = element_text(size = 12),  
    axis.title.y = element_text(size = 12),
    axis.text.x = element_text(size = 10),   
    axis.text.y = element_text(size = 10)
  )
dev.off() 


##########  Analysis of effects of transect orientation and wind direction

master<-read.csv("tf_wind.csv")

### Repeat each stage for N_tol_intercept; N_tol_slope; N_sens_intercept; N_sens_slope 

# Convert orientation to circular object (degrees)
master$orientation_circ <- circular(master$orientation,
                                units = "degrees",
                                template = "geographics",
                                modulo = "2pi")

# Visualise
ggplot(master, aes(x = orientation, y = N_sens_slope)) +
  geom_point() +
  stat_smooth(method = "loess") +
  theme_minimal() +
  labs(x = "Transect Orientation (degrees)",
       y = "Slope")

# Convert to radians for modeling
theta <- master$orientation * pi / 180

# Fit circular regression
model <- lm(N_sens_slope ~ cos(theta) + sin(theta), data = master)

summary(model)


# Estimate Direction of Maximum Slope
b1 <- coef(model)["cos(theta)"]
b2 <- coef(model)["sin(theta)"]

# Estimated peak direction (radians)
peak_rad <- atan2(b2, b1)

# Convert to degrees
peak_deg <- peak_rad * 180 / pi

# Ensure positive angle
if(peak_deg < 0) peak_deg <- peak_deg + 360

peak_deg
#If hypothesis is correct, this should be close to 225°.

#Directly Test Specific Hypothesis. Since 225° and 45° are opposite directions (180° apart), test alignment with 225° explicitly:

# Create predictor measuring alignment with 225°
theta225 <- (master$orientation - 225) * pi / 180

master$alignment225 <- cos(theta225)

model2 <- lm(N_sens_slope ~ alignment225, data = master)

summary(model2)

#Interpretation:
#Positive and significant coefficient → slopes highest near 225°
#Lowest automatically near 45° (opposite direction)
