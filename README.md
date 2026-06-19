# What Shapes the Final Grades: A Bayesian vs Frequentist Analysis

**Master's Degree in Data Science**  
**Sapienza University of Rome**

This repository contains a comprehensive statistical study that compares **Bayesian Inference** with traditional **Frequentist Regression** methods to understand the key factors shaping students' final grades (`G3`).

The analysis is performed using **R**, **JAGS** (via the `R2jags` package), and the **tidyverse** ecosystem.

---

## 🎯 Project Objective
The primary goal is to predict and interpret student performance (the `G3` target variable) using various socioeconomic, demographic, and educational predictors. By contrasting multiple Bayesian models against a standard Ordinary Least Squares (OLS) baseline, the study highlights the flexibility, interpretability, and robustness of the Bayesian framework.

---

## 🛠️ Methodology & Data Preprocessing
To ensure stability and convergence in the Markov Chain Monte Carlo (MCMC) simulations:
- **Standardization:** All continuous predictor variables are centered and scaled (mean $\approx 0$, variance $\approx 1$).
- **Response Scaling:** The final grade (`G3`) is normalized to the $(0, 1)$ interval. 
- **Priors:** The normalization allows the use of uninformative or weakly informative Normal priors $\mathcal{N}(0, 0.001)$ for the regression coefficients across all Bayesian models.

---

## 📈 The Models

### 1. Bayesian Models (Implemented in JAGS)
- **Full Normal Model (`model_full.txt`):** Includes all 32 available covariates to establish a baseline of variable importance.
- **Reduced Normal Model (`model_normal.txt`):** A streamlined model focusing only on the most significant predictors (e.g., `age`, `famrel`, `absences`, `G1`, `G2`).
- **Beta Regression Model (`model_beta.txt`):** Since the target variable is constrained between 0 and 1, a Beta distribution naturally bounds the predictions and accounts for heteroscedasticity without assuming normality of residuals.
- **Hierarchical Model (`model_hierarchical.txt`):** Introduces random intercepts grouped by `school` to account for unobserved institutional-level variance.

### 2. Frequentist Baseline
- **OLS Linear Regression (`lm`):** A standard linear model is fitted using the same reduced covariate set. It serves as a benchmark for comparing parameter estimates and confidence/credible intervals.

---

## 🔍 Diagnostics & Posterior Predictive Checks
For all Bayesian models, the convergence and performance of the MCMC chains are evaluated using:
- **Trace plots and Density plots** (via `ggmcmc`).
- **Effective Sample Size (ESS)** and Monte Carlo Standard Error (MCSE).
- **Posterior Predictive Checks:** Comparing the actual distribution of `G3` against the simulated data drawn from the posterior distribution to validate model fit.

---

## 📁 Repository Structure
- `Code used for Final project.R`: Main R script containing data preprocessing, model execution, and plotting.
- `model_*.txt`: JAGS model specification files.
- `What Shapes the Final Grades_ A Bayesian Analysis.pdf` / `.html`: Detailed final reports documenting the methodology, results, and conclusions.

## 👨‍💻 Author
**Federico Trionfetti**
Data Science Master's Degree (Honor Program) - Sapienza University of Rome
