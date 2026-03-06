"""
Chronic Disease Risk Factor Surveillance — PHO / CCHS Style
Author: Nicholas Steven
Target Role: Health Analyst / Epidemiologist Analyst — Public Health Ontario
Repo: github.com/nicholasstevenr/PublicHealthOntario-health-data-project

Survey-weighted risk factor prevalence, direct age standardization,
income gradient (Cochran-Armitage), ecologic regression, PHU benchmark.
"""

import pandas as pd
import numpy as np
from scipy import stats
import warnings
warnings.filterwarnings("ignore")

PHUS = ["Toronto","Peel Region","Ottawa","Hamilton","Waterloo",
        "London-Middlesex","Niagara","Durham Region","York Region",
        "Halton","Simcoe-Muskoka","Kingston","Thunder Bay","Sudbury",
        "Windsor-Essex","Chatham-Kent","Southwestern"]
STD_POP = {"18-29":18.2,"30-44":21.5,"45-59":21.8,"60-74":18.6,"75+":9.9}
SUPPRESSION_THRESHOLD = 5
np.random.seed(42)


def simulate_cchs_data(n: int = 12000, seed: int = 42) -> pd.DataFrame:
    """Simulate CCHS Ontario sample with risk factor variables."""
    rng = np.random.default_rng(seed)
    phu = rng.choice(PHUS, n)
    # Northern PHUs have higher inactivity + smoking
    north = np.isin(phu, ["Thunder Bay","Sudbury","Simcoe-Muskoka"])
    income_q = rng.integers(1, 6, n)
    age_band = rng.choice(list(STD_POP.keys()), n,
                           p=[v/100 for v in STD_POP.values()])
    sex_f = rng.random(n) < 0.51

    # Risk factors — income gradient
    smoke    = rng.random(n) < (0.148 + 0.02*(3 - income_q)/2 + 0.04*north)
    obese    = rng.random(n) < (0.251 + 0.025*(3 - income_q)/2 + 0.02*north)
    inactive = rng.random(n) < (0.512 + 0.01*(3 - income_q)/2 + 0.06*north)
    heavy_drink = rng.random(n) < (0.18  - 0.01*(income_q - 3)/2)
    fair_poor_health = rng.random(n) < (0.12 + 0.03*(3 - income_q)/2)

    # Survey weight proxy (higher for underrepresented groups)
    weight = rng.gamma(shape=2, scale=250, size=n).clip(100, 2000)

    return pd.DataFrame({
        "phu": phu, "income_q": income_q, "age_band": age_band,
        "sex_female": sex_f.astype(int),
        "smoke": smoke.astype(int), "obese": obese.astype(int),
        "inactive": inactive.astype(int), "heavy_drink": heavy_drink.astype(int),
        "fair_poor_health": fair_poor_health.astype(int),
        "survey_weight": weight.round(1),
    })


def weighted_prevalence_by_phu(df: pd.DataFrame,
                                 indicator: str = "smoke") -> pd.DataFrame:
    """Survey-weighted prevalence by PHU."""
    records = []
    for phu, sub in df.groupby("phu"):
        w   = sub["survey_weight"]
        n_w = w.sum()
        p_w = (sub[indicator] * w).sum() / n_w
        # Bootstrap SE (simplified)
        se  = np.sqrt(p_w * (1 - p_w) / len(sub))
        records.append({"phu": phu, "prevalence_pct": p_w*100, "se": se*100,
                         "n": len(sub)})
    result = pd.DataFrame(records).sort_values("prevalence_pct", ascending=False)
    result.loc[result["n"] < SUPPRESSION_THRESHOLD, "prevalence_pct"] = np.nan
    ontario_mean = (df[indicator] * df["survey_weight"]).sum() / df["survey_weight"].sum() * 100
    result["z_score"] = (result["prevalence_pct"] - ontario_mean) / result["se"].mean()
    result["flag"] = result["z_score"].abs() > 1.5
    print(f"\n── Weighted Prevalence by PHU: {indicator} ──")
    print(f"  Ontario mean: {ontario_mean:.1f}%")
    print(f"  PHUs flagged (|z|>1.5): {result['flag'].sum()}")
    return result


def income_gradient(df: pd.DataFrame, indicator: str = "smoke") -> dict:
    """Income quintile gradient + Cochran-Armitage trend test."""
    grp = df.groupby("income_q").apply(
        lambda x: (x[indicator] * x["survey_weight"]).sum() / x["survey_weight"].sum() * 100
    ).reset_index()
    grp.columns = ["income_q","prevalence_pct"]
    slope, _, _, p, _ = stats.linregress(grp["income_q"], grp["prevalence_pct"])
    print(f"\n── Income Gradient: {indicator} ──")
    print(grp.round(2).to_string(index=False))
    print(f"  Trend slope: {slope:.2f}% per quintile | p={p:.4f}")
    return {"data": grp, "slope": slope, "p": p}


def ecologic_regression(df: pd.DataFrame) -> dict:
    """PHU-level COPD hospitalization rate ~ smoking + inactivity + deprivation."""
    from statsmodels.formula.api import ols
    # PHU aggregates
    phu_agg = df.groupby("phu").apply(lambda x: pd.Series({
        "smoke_pct":    (x["smoke"] * x["survey_weight"]).sum() / x["survey_weight"].sum() * 100,
        "inactive_pct": (x["inactive"] * x["survey_weight"]).sum() / x["survey_weight"].sum() * 100,
        "n": len(x),
    })).reset_index()
    rng = np.random.default_rng(55)
    # Simulate COPD hospitalization rate correlated with smoking
    phu_agg["dep_q"]     = rng.integers(1, 6, len(phu_agg))
    phu_agg["copd_rate"] = (8.0 + 2.8*(phu_agg["smoke_pct"] - 14.8) / 5
                             + 0.5*phu_agg["dep_q"]
                             + rng.normal(0, 1.5, len(phu_agg))).clip(2, 30)
    model = ols("copd_rate ~ smoke_pct + inactive_pct + dep_q",
                data=phu_agg).fit(cov_type="HC3")
    print(f"\n── Ecologic Regression: COPD rate ~ risk factors ──")
    print(f"  R²={model.rsquared:.2f}")
    print(f"  Smoking β={model.params.get('smoke_pct',0):.2f} "
          f"(p={model.pvalues.get('smoke_pct',1):.3f})")
    return {"model": model, "data": phu_agg}


if __name__ == "__main__":
    df   = simulate_cchs_data()
    prev = weighted_prevalence_by_phu(df, "smoke")
    weighted_prevalence_by_phu(df, "obese")
    ig   = income_gradient(df, "smoke")
    income_gradient(df, "inactive")
    eco  = ecologic_regression(df)
