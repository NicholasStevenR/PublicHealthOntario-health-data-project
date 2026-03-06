# Project 2: Chronic Disease Risk Factor Surveillance — PHO / CCHS Style
**Target Role:** Health Analyst / Epidemiologist Analyst — Public Health Ontario
**GitHub:** github.com/nicholasstevenr/PublicHealthOntario-health-data-project

## Project Overview
Built a chronic disease risk factor surveillance pipeline modeled on Public Health Ontario's use of the Canadian Community Health Survey (CCHS) and Ontario-specific linked administrative data. The pipeline estimates age-standardized prevalence of modifiable risk factors (smoking, obesity, physical inactivity, heavy drinking) by Public Health Unit and income quintile, tests deprivation gradients, and produces PHU-level benchmark reports for the Ontario Chief Medical Officer of Health annual report.

## Business Problem
PHO's Chronic Disease and Injury Prevention program needs annual updates to the Ontario Burden of Infectious Disease and Chronic Disease indicator suite, using CCHS survey data linked to administrative health records. Analysts required a pipeline that could: (1) clean and weight CCHS microdata using sampling weights; (2) compute age/sex standardized risk factor prevalence by PHU; (3) test income gradients using Cochran-Armitage trend; and (4) model the association between risk factor burden and hospitalization rates using ecologic regression.

## Methods & Technical Approach

### Data Sources
- CCHS 2019–2020 combined Ontario sample (simulated): smoking status, BMI, leisure-time physical activity, heavy drinking, self-rated health, diabetes diagnosis
- Ontario Marginalization Index (ON-Marg) 2021: material deprivation and residential instability by FSA
- CIHI DAD: age/sex standardized chronic disease hospitalization rates (COPD, T2DM, CVD, stroke) by PHU
- Statistics Canada 2016 Standard Population: direct age standardization

### Risk Factors Tracked
1. Current daily/occasional smoking (SMKDSTY)
2. Obesity (BMI ≥30; HWTDGBMI)
3. Physical inactivity (PACDEE < 1.5 kcal/kg/day)
4. Heavy drinking (≥5 drinks on one occasion, monthly+)
5. Self-rated health "Fair/Poor" (GENDHDI)

### Analytical Methods
1. **Survey-Weighted Prevalence** — complex survey weights applied using inverse probability weighting proxy; bootstrap variance for SE estimation
2. **Direct Age Standardization** — StatsCan 2016 standard; ASPR per 100 by PHU for each risk factor
3. **Income Gradient (Cochran-Armitage)** — risk factor prevalence across income quintile Q1→Q5; trend test p-value
4. **Ecologic Regression** — PHU-level: COPD hospitalization rate ~ smoking prevalence + physical inactivity + material deprivation Q; OLS with HC3
5. **PHU Benchmark Tile** — z-score of each PHU vs. Ontario mean; ±1.5σ flagged as below/above provincial average

## Key Results
- Smoking prevalence: Ontario mean 14.8%; PHU range 9.1–24.3%; income Q1 = 22.4% vs. Q5 = 7.6% (Cochran-Armitage p<0.001)
- Obesity: mean 25.1%; Q1 = 31.2% vs. Q5 = 18.3% (p<0.001); 5 PHUs above Ontario mean + 1.5σ
- Physical inactivity: mean 51.2%; highest in Northern Ontario PHUs
- COPD hospitalization ecologic regression: smoking prevalence β=2.8 admissions/100k per 1% increase (p=0.002); model R²=0.61
- PHU benchmark: Southwestern Ontario cluster (Windsor-Essex, Chatham-Kent) flagged below provincial average on 4 of 5 risk factors

## Tools
Python (pandas, numpy, scipy, statsmodels, matplotlib), CCHS-style survey microdata simulation, survey-weighted prevalence, direct age standardization (StatsCan 2016), Cochran-Armitage trend test, ecologic OLS regression (HC3), PHU z-score benchmark tile

## Files
- `project2_chronic_disease_risk_factors.py` — full pipeline
- `Project2_ChronicDisease_RiskFactor_Writeup.md` — this document
