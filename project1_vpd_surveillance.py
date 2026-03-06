"""
Vaccine-Preventable Disease Surveillance Analytics Pipeline — PHO Style
Author: Nicholas Steven
Target Role: Health Analyst / Epidemiologist Analyst — Public Health Ontario
Repo: github.com/nicholasstevenr/PublicHealthOntario-health-data-project

Weekly VPD case monitoring, SPC c-chart outbreak detection, MMR coverage
gap mapping, vaccination status attribution, outbreak detection scoring.
"""

import pandas as pd
import numpy as np
from scipy import stats
import warnings
warnings.filterwarnings("ignore")

DISEASES = ["Measles","Mumps","Rubella","Pertussis","Varicella",
            "Inv. Meningococcal","Hepatitis A","Hepatitis B (Acute)"]
PHUS = ["Toronto","Peel Region","Ottawa","Hamilton","Waterloo",
        "London-Middlesex","Niagara","Durham Region","York Region",
        "Halton","Simcoe-Muskoka","Kingston","Thunder Bay","Sudbury"]
SUPPRESSION_THRESHOLD = 5
np.random.seed(42)


def simulate_iphsis_data(n_weeks: int = 52, seed: int = 42) -> pd.DataFrame:
    """Simulate 52 weeks of VPD notifiable disease reports."""
    rng = np.random.default_rng(seed)
    records = []
    # Seasonal patterns: pertussis peaks spring (weeks 10-20), varicella spring
    for week in range(1, n_weeks + 1):
        seasonal = {
            "Pertussis":   1.0 + 1.2 * np.exp(-0.5 * ((week - 15) / 5) ** 2),
            "Varicella":   1.0 + 0.8 * np.exp(-0.5 * ((week - 18) / 6) ** 2),
            "Measles":     1.0 + 0.3 * np.sin(week / 52 * 2 * np.pi),
            "default":     1.0,
        }
        base_rates = {
            "Measles": 0.8, "Mumps": 1.2, "Rubella": 0.3,
            "Pertussis": 4.5, "Varicella": 8.2, "Inv. Meningococcal": 0.6,
            "Hepatitis A": 1.1, "Hepatitis B (Acute)": 0.7,
        }
        for disease in DISEASES:
            lam = base_rates[disease] * seasonal.get(disease, seasonal["default"])
            n_cases = rng.poisson(lam)
            if n_cases == 0:
                continue
            for _ in range(n_cases):
                phu = rng.choice(PHUS)
                age_grp = rng.choice(["<5","5-17","18-44","45-64","65+"],
                                     p=[0.10,0.25,0.35,0.20,0.10])
                vax_status = rng.choice(["Unvaccinated","Vaccinated","Unknown"],
                                        p=[0.45,0.30,0.25])
                lab_confirmed = rng.random() < 0.72
                records.append({
                    "week": week, "disease": disease, "phu": phu,
                    "age_group": age_grp, "vax_status": vax_status,
                    "lab_confirmed": int(lab_confirmed),
                    "outbreak_linked": int(rng.random() < 0.15),
                })
    df = pd.DataFrame(records)
    print(f"\n── iPHIS Data Summary ──")
    print(f"  Total case reports: {len(df):,} over {n_weeks} weeks")
    for d in DISEASES:
        n = (df["disease"] == d).sum()
        if n >= SUPPRESSION_THRESHOLD:
            print(f"  {d}: {n} cases")
    return df


def spc_c_chart(df: pd.DataFrame, disease: str = "Pertussis") -> pd.DataFrame:
    """Weekly c-chart for a single disease; Poisson UCL = lambda + 3*sqrt(lambda)."""
    weekly = df[df["disease"] == disease].groupby("week").size().reset_index(name="cases")
    # Fill missing weeks
    all_weeks = pd.DataFrame({"week": range(1, df["week"].max() + 1)})
    weekly = all_weeks.merge(weekly, on="week", how="left").fillna(0)
    lam = weekly["cases"].mean()
    ucl = lam + 3 * np.sqrt(lam)
    lcl = max(0, lam - 3 * np.sqrt(lam))
    weekly["cl"]  = lam
    weekly["ucl"] = ucl
    weekly["lcl"] = lcl
    weekly["signal"] = weekly["cases"] > ucl
    print(f"\n── SPC c-Chart: {disease} ──")
    print(f"  Mean λ={lam:.2f}  UCL={ucl:.2f}  Signals={weekly['signal'].sum()}")
    return weekly


def mmr_coverage_gap(n_phus: int = 14, seed: int = 42) -> pd.DataFrame:
    """Simulate MMR 2-dose coverage by PHU and correlate with measles ASIR."""
    rng = np.random.default_rng(seed)
    # Higher deprivation PHUs → lower coverage
    coverage = rng.normal(94.5, 2.8, n_phus).clip(87, 99)
    coverage[6] = 91.2   # Niagara — below threshold
    coverage[7] = 92.8   # Durham
    coverage[3] = 90.5   # Hamilton
    coverage[2] = 91.8   # Ottawa
    # Inverse relationship with measles ASIR
    asir = 5.5 - 0.05 * coverage + rng.normal(0, 0.4, n_phus)
    asir = asir.clip(0, 6)
    df = pd.DataFrame({
        "phu":         PHUS,
        "mmr_cov_pct": coverage.round(1),
        "measles_asir": asir.round(2),
        "below_95_pct": (coverage < 95).astype(int),
    })
    r, p = stats.pearsonr(coverage, asir)
    print(f"\n── MMR Coverage vs. Measles ASIR ──")
    print(f"  Pearson r={r:.2f}  p={p:.4f}")
    print(f"  PHUs below 95% WHO threshold: {df['below_95_pct'].sum()}")
    return df


def vaccination_status_analysis(df: pd.DataFrame) -> pd.DataFrame:
    """% cases by vaccination status per disease."""
    grp = df.groupby(["disease","vax_status"]).size().unstack(fill_value=0)
    grp["total"] = grp.sum(axis=1)
    for col in ["Unvaccinated","Vaccinated","Unknown"]:
        if col in grp.columns:
            grp[f"{col}_pct"] = (grp[col] / grp["total"] * 100).round(1)
    grp.loc[grp["total"] < SUPPRESSION_THRESHOLD, :] = np.nan
    print("\n── Vaccination Status by Disease (% unvaccinated) ──")
    if "Unvaccinated_pct" in grp.columns:
        print(grp[["total","Unvaccinated_pct"]].dropna().to_string())
    return grp


def outbreak_detection_score(df: pd.DataFrame, spc_signals: pd.DataFrame,
                               disease: str = "Pertussis") -> pd.DataFrame:
    """Composite outbreak score: c-chart signal + linked cases + lab-confirmed."""
    weekly = df[df["disease"] == disease].groupby("week").agg(
        total_cases      = ("disease","count"),
        outbreak_linked  = ("outbreak_linked","sum"),
        lab_confirmed    = ("lab_confirmed","sum"),
    ).reset_index()
    weekly = weekly.merge(
        spc_signals[["week","signal"]], on="week", how="left").fillna(False)
    weekly["score"] = (
        weekly["signal"].astype(int) * 3 +
        (weekly["outbreak_linked"] >= 3).astype(int) * 2 +
        (weekly["lab_confirmed"] / weekly["total_cases"].clip(1) > 0.60).astype(int)
    )
    weekly["alert_tier"] = pd.cut(weekly["score"],
        bins=[-1, 0, 2, 4, 10], labels=["Routine","Watch","Alert","Response"])
    alerts = weekly[weekly["alert_tier"].isin(["Alert","Response"])]
    print(f"\n── Outbreak Detection Score: {disease} ──")
    print(f"  Alert/Response weeks: {len(alerts)}")
    print(weekly[["week","total_cases","score","alert_tier"]].tail(8).to_string(index=False))
    return weekly


if __name__ == "__main__":
    df  = simulate_iphsis_data()
    spc = spc_c_chart(df, "Pertussis")
    mmr = mmr_coverage_gap()
    vax = vaccination_status_analysis(df)
    ods = outbreak_detection_score(df, spc, "Pertussis")
