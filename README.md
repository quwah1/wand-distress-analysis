What predicts psychological distress? A statistical analysis of the WAND dataset

Group project for MAT022 Foundations of Statistics and Data Science (MSc AI and Data Science, Cardiff University, 2026).

The analysis looks at how personality, emotion regulation, sensory processing and anxiety/depression scores relate to general distress, and builds a model to predict it. Everything is in one reproducible R script that produces all the figures and tables used in the report.

The data

The data comes from the Welsh Advanced Neuroimaging Database (WAND), collected at Cardiff University Brain Research Imaging Centre (CUBRIC). WAND contains brain imaging plus questionnaire results from 170 healthy adults aged 18 to 63. This project only uses the questionnaire scores (phenotype/WAND_SUBSCALE_SCORES.tsv, 160 participants, 54 subscales).

We focus on 12 subscales:

Subscale	What it measures
General Distress (ADDI)	Overall psychological distress. This is the outcome we predict.
Anxiety (GAD-7)	Severity of generalised anxiety symptoms
Anxiety (HADS)	Anxiety, from the Hospital Anxiety and Depression Scale
Depression (HADS)	Depression, from the same scale
Negative Emotionality (BFI)	Tendency to feel stress and negative emotions (neuroticism)
Extraversion (BFI)	Sociability and assertiveness
Reappraisal (ERQ)	Reframing situations to change how you feel
Suppression (ERQ)	Holding back emotional expression
Sensory Sensitivity (ASP)	Heightened awareness of sensory input
Visual Discomfort (Low / High Freq)	Discomfort ratings for low and high frequency visual patterns
Mind Wandering (MWQ)	How often attention drifts to unrelated thoughts

The data file is not included in this repository. Download it from the source (see How to run).

What the analysis does
Data checks. Counts values and missing data for each subscale, and looks for duplicate participants.
Exploratory analysis. Histograms, a correlation heatmap, and outlier detection with both the IQR rule and Mahalanobis distance (converted to Hotelling's T-squared).
Distribution fitting. Fits each subscale to uniform, geometric, binomial, exponential, Poisson and normal distributions, then normal mixtures (EM algorithm) and a kernel density estimate. Fits are compared with chi-squared goodness-of-fit tests, AIC and BIC.
Hypothesis testing. Welch two-sample t-tests comparing distress between high and low groups for HADS Depression, HADS Anxiety, GAD-7 and Negative Emotionality.
Regression. Simple linear regressions, a multiple regression, and LASSO with 10-fold cross-validation, plus residual diagnostics.
Clustering. K-means clustering (k chosen with the elbow method), visualised on the first two principal components.
Key findings
The data was complete: 160 participants with no missing values in the 12 subscales.
12 participants were flagged as multivariate outliers by Mahalanobis distance.
Most distress and anxiety scores are right-skewed and are best described by exponential distributions or normal mixtures, while personality scores are closer to normal.
People in the high group for every split had significantly higher distress (all Welch t-tests p < 0.01).
GAD-7 was the strongest single predictor (R² = 0.59). Together, the four predictors explained 69% of the variation in distress (adjusted R² = 0.69), and LASSO kept all four.
K-means found three groups that line up with low, medium and high overall distress (mean ADDI 11.5, 15.9 and 26.8).
How to run
Install R (version 4.x).
Download WAND_SUBSCALE_SCORES.tsv from the phenotype folder of the WAND repository.
Put it in a data/ folder next to the script:
wand_analysis.R
data/WAND_SUBSCALE_SCORES.tsv
Set this folder as your working directory in R and run:
r
source("wand_analysis.R")

Missing packages (ggplot2, corrplot, mixtools, glmnet) install automatically on the first run. A fixed random seed means every run gives the same results.

Outputs
figures/ holds every chart as a PDF. The file name prefix shows the report section it belongs to: eda_ (exploratory analysis), dist_ (distribution fitting), hyp_ (hypothesis tests), reg_ (regression) and cluster_ (clustering).
tables/ holds the results behind each chart as CSV files.
Team

Group 17: Laura Field, Tom Hinchey, Morgaine Paris, Yusuf Baki Sarpkaya and Srivathsa Varre.

My role was code quality and reproducibility: combining the group's analysis code into a single script, fixing errors in it, and producing the figures and tables for the report.

AI assistance (Claude) was used to help combine, debug and extend the code, as declared in the submitted report.

Data source and credit

WAND dataset: McNabb, C. B. et al. (2025). WAND: A multi-modal dataset integrating advanced MRI, MEG, and TMS for multi-scale brain analysis. Scientific Data, 12, 220. https://doi.org/10.1038/s41597-024-04154-7

The dataset is shared under a CC-BY-SA licence. All credit for the data goes to the WAND team at CUBRIC, Cardiff University.
