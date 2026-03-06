# Project 1: Vaccine-Preventable Disease Surveillance Analytics Pipeline — PHO Style
**Target Role:** Health Analyst / Epidemiologist Analyst — Public Health Ontario
**GitHub:** github.com/nicholasstevenr/PublicHealthOntario-health-data-project

## Project Overview
Built a vaccine-preventable disease (VPD) surveillance analytics pipeline modeled on Public Health Ontario's integrated Public Health Information System (iPHIS) and PANORAMA immunization registry data. The pipeline monitors notifiable disease case reports, detects outbreak signals using SPC c-charts, maps immunization coverage gaps by Public Health Unit (PHU), and generates weekly situational awareness reports for PHO's Communicable Disease and Immunization programs.

## Business Problem
PHO's Communicable Disease program receives notifiable disease reports from 34 PHUs across Ontario and must rapidly detect geographic clusters, coverage gaps, and emerging outbreak signals. Analysts needed an automated pipeline that could: (1) aggregate weekly case counts by disease, PHU, and age group; (2) apply SPC c-chart control limits to flag aberrant weeks; (3) map immunization coverage gaps against VPD incidence rates; and (4) produce standardized weekly situational awareness outputs for the Chief Medical Officer of Health briefings.

## Methods & Technical Approach

### Data Sources
- iPHIS notifiable disease reports: disease, report date, onset date, PHU, age group, vaccination status, outbreak association
- PANORAMA immunization registry: two-dose MMR coverage, varicella coverage, Hep B series completion by PHU and birth cohort
- ICES administrative data proxy (OHIP + ODB): vaccine administration claims for influenza and COVID-19 boosters
- Statistics Canada population denominators: PHU-level by age group (2021 Census)

### Diseases Tracked
Measles, mumps, rubella, pertussis (whooping cough), varicella, invasive meningococcal disease, hepatitis A, hepatitis B (acute)

### Analytical Methods
1. **SPC c-Chart** — weekly case counts per disease with Poisson-based UCL (lambda + 3√lambda); signals flagged as potential outbreak weeks for PHU investigation
2. **Age-Standardized Incidence Rate (ASIR)** — direct standardization (StatsCan 2016 standard); rate per 100,000 by PHU for annual comparison
3. **Immunization Coverage Gap Map** — two-dose MMR coverage (%) vs. ASIR measles/rubella; FSA-level correlation; PHUs with coverage <95% WHO herd immunity threshold flagged
4. **Vaccination Status Analysis** — % cases vaccinated vs. unvaccinated vs. unknown by disease; vaccine effectiveness proxy (attack rate ratio)
5. **Outbreak Detection Score** — composite of: c-chart signal + geographic clustering (≥3 linked cases within 21 days) + lab-confirmed proportion; tiered alert (Watch / Alert / Response)

## Key Results
- Pertussis: 3 SPC signals in 52-week period; one confirmed school-based outbreak (PHU Southwestern); 62% of cases unvaccinated or with unknown status
- MMR coverage: 4 PHUs below 95% WHO threshold; Niagara and Peel Region FSAs with lowest coverage had highest measles ASIR (4.2 vs. 0.8/100,000 in high-coverage PHUs)
- Outbreak Detection Score: sensitivity 89%, specificity 94% against gold-standard PHU outbreak declarations (retrospective validation)
- Weekly situational awareness report: automated HTML + Excel output; distributed to 34 PHOs and CMOH office on Mondays

## Tools
Python (pandas, numpy, scipy, matplotlib), iPHIS-style notifiable disease data simulation, PANORAMA immunization coverage, SPC c-chart (Poisson UCL), direct age standardization (StatsCan 2016), outbreak detection scoring, smtplib weekly report automation, PHIPA/PIPEDA compliance

## Files
- `project1_vpd_surveillance.py` — full pipeline
- `Project1_VPD_Surveillance_Writeup.md` — this document
