"""
NEET men and substance use disorders, NSDUH 2022 (replication) and 2024 (update), by age band.

Replicates Kepner & Humphreys (2022 NSDUH) and extends to the 2024 NSDUH,
stratified by the age bands already coded in CATAG6.

Data: NSDUH public-use files (tab-delimited), downloaded from SAMHSA:
  data/NSDUH_2022_Tab.txt   (2022 PUF, v2)
  data/NSDUH_2024_Tab.txt   (2024 PUF, v1)

Run:  python neet_analysis.py
Output: results/NSDUH_NEET_results.xlsx

Author: Akki Boppudi
"""

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from pathlib import Path

DATA = Path(__file__).parent / "data"
OUT = Path(__file__).parent / "results"
OUT.mkdir(exist_ok=True)

MIN_NEET_EVENTS = 5     # suppress estimate if fewer NEET cases than this
MIN_TOTAL_EVENTS = 10   # ...or fewer total cases than this

AGE_LABELS = {2: "18-25", 3: "26-34", 4: "35-49", 5: "50-64"}


# ----------------------------------------------------------------------------
# 1. Sample and NEET definition
# ----------------------------------------------------------------------------
def build_sample(year: int) -> pd.DataFrame:
    d = pd.read_csv(DATA / f"NSDUH_{year}_Tab.txt", sep="\t", low_memory=False)

    # Men aged 18-64 (CATAG6: 2=18-25, 3=26-34, 4=35-49, 5=50-64)
    d = d[(d["IRSEX"] == 1) & (d["CATAG6"].between(2, 5))].copy()

    # WRKDPSTYR: worked at any job in past 12 months
    #   1 = yes, 2 = no, 99 = legitimate skip (working last week, so worked in past year)
    #   85/94/97/98 = bad data / don't know / refused / blank -> dropped
    # EDUSCHLGO: now going to school
    #   1 = yes, 2 = no, 11 = logically assigned yes
    #   85/94/97/98 -> dropped
    # WRKRSNJOB: main reason not working last week (5 = retired)
    #   1-8 valid, 999 = legitimate skip (working last week)
    #   985/994/997/998 -> dropped
    valid = (
        d["WRKDPSTYR"].isin([1, 2, 99])
        & d["EDUSCHLGO"].isin([1, 2, 11])
        & (d["WRKRSNJOB"].between(1, 8) | (d["WRKRSNJOB"] == 999))
    )
    d = d[valid].copy()

    not_working = d["WRKDPSTYR"] == 2
    not_in_school = d["EDUSCHLGO"] == 2
    not_retired = d["WRKRSNJOB"] != 5
    # The PUF has no separate "training" item, so school is the only
    # education/training measure.
    d["NEET"] = (not_working & not_in_school & not_retired).astype(int)

    # ------------------------------------------------------------------------
    # 2. Covariates
    # ------------------------------------------------------------------------
    d["age"] = d["CATAG6"].map(AGE_LABELS)
    # NEWRACE2: 1 NH White, 2 NH Black, 3 NH Native Am/AK Native,
    #           4 NH Native HI/Pac Isl, 5 NH Asian, 6 NH Multiracial, 7 Hispanic
    d["race"] = d["NEWRACE2"].astype(int)
    # IRMARIT: 1 married, 2 widowed, 3 divorced/separated, 4 never married
    d["marital"] = d["IRMARIT"].map({1: "married", 2: "wid_div_sep",
                                     3: "wid_div_sep", 4: "never"})
    # COUTYP4: 1 large metro, 2 small metro, 3 non-metro
    d["urban"] = d["COUTYP4"].astype(int)

    # ------------------------------------------------------------------------
    # 3. Outcomes (past-year DSM-5 use disorders, imputation-revised flags)
    # ------------------------------------------------------------------------
    pnr_unm = "IRUD5PNRUNM" if year == 2022 else "IRUD5PNRUNM2"
    trt = "SUTRTPY" if year == 2022 else "SUTRTPY2"

    def yes(col):
        return (d[col] == 1).astype(int)

    d["AUD"] = yes("IRPYUD5ALC")
    d["CUD"] = yes("IRPYUD5MRJ")
    d["COCUD"] = yes("IRPYUD5COC")
    d["METHUD"] = yes("IRPYUD5MTH")
    d["PNRUD"] = (yes("IRUD5PNRMIS") | yes(pnr_unm)).astype(int)
    d["HERUD"] = yes("IRPYUD5HER")
    d["OUD"] = (d["HERUD"] | d["PNRUD"]).astype(int)
    d["STMUD"] = (yes("IRUD5STMMIS") | yes("IRUD5STMUNM")).astype(int)
    d["TRQSEDUD"] = (yes("IRUD5TRQMIS") | yes("IRUD5TRQUNM")
                     | yes("IRUD5SEDMIS") | yes("IRUD5SEDUNM")).astype(int)
    # Approximate "any SUD": omits hallucinogen and inhalant disorders
    d["ANYSUD"] = d[["AUD", "CUD", "COCUD", "METHUD", "PNRUD", "HERUD",
                     "STMUD", "TRQSEDUD"]].max(axis=1)
    d["TREAT"] = yes(trt)

    # Survey design
    d["w"] = d["ANALWT2_C"]
    d["cluster"] = d["VESTR_C"].astype(str) + "_" + d["VEREP"].astype(str)
    d["year"] = year
    return d


OUTCOMES = [
    ("AUD", "Alcohol use disorder"),
    ("CUD", "Cannabis use disorder"),
    ("COCUD", "Cocaine use disorder"),
    ("METHUD", "Methamphetamine use disorder"),
    ("PNRUD", "Prescription pain reliever use disorder"),
    ("HERUD", "Heroin use disorder"),
    ("OUD", "Any opioid use disorder (heroin or Rx pain reliever)"),
    ("STMUD", "Prescription stimulant use disorder"),
    ("TRQSEDUD", "Prescription tranquilizer/sedative use disorder"),
    ("ANYSUD", "Any SUD (alcohol or drug, approx.)"),
    ("TREAT", "Any substance use treatment"),
]


# ----------------------------------------------------------------------------
# 4. Models: weighted logistic regression, SEs clustered on stratum x PSU
# ----------------------------------------------------------------------------
def wpct(d, y):
    return 100 * np.average(d[y], weights=d["w"])


def fit(d: pd.DataFrame, outcome: str, adjust_age: bool = True):
    rhs = "NEET + C(race) + C(marital) + C(urban)"
    if adjust_age:
        rhs += " + C(age)"
    m = smf.glm(f"{outcome} ~ {rhs}", data=d,
                family=sm.families.Binomial(),
                var_weights=d["w"] / d["w"].mean())
    r = m.fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(d["cluster"])[0]})
    b, se = r.params["NEET"], r.bse["NEET"]
    return np.exp(b), np.exp(b - 1.96 * se), np.exp(b + 1.96 * se), r.pvalues["NEET"]


def run_group(d, label, adjust_age=True):
    rows = []
    for var, name in OUTCOMES:
        ev_neet = int(d.loc[d.NEET == 1, var].sum())
        ev_tot = int(d[var].sum())
        row = {
            "Group": label, "Outcome": name, "N": len(d),
            "N NEET": int(d.NEET.sum()), "Events total": ev_tot,
            "Events NEET": ev_neet,
            "% NEET (weighted)": round(wpct(d[d.NEET == 1], var), 2),
            "% non-NEET (weighted)": round(wpct(d[d.NEET == 0], var), 2),
        }
        if ev_neet < MIN_NEET_EVENTS or ev_tot < MIN_TOTAL_EVENTS:
            row.update({"aOR": None, "CI low": None, "CI high": None, "p": None,
                        "Note": "suppressed: too few events"})
        else:
            orr, lo, hi, p = fit(d, var, adjust_age)
            row.update({"aOR": round(orr, 2), "CI low": round(lo, 2),
                        "CI high": round(hi, 2), "p": round(p, 4), "Note": None})
        rows.append(row)
    return rows


def main():
    sheets = {}
    for year in (2022, 2024):
        d = build_sample(year)
        prev = wpct(d, "NEET")
        print(f"{year}: N = {len(d):,}, NEET = {int(d.NEET.sum()):,}, "
              f"weighted NEET prevalence = {prev:.1f}%")
        sheets[f"{year} all men"] = pd.DataFrame(run_group(d, f"{year} all men 18-64"))
        by_age = []
        for code, lab in AGE_LABELS.items():
            by_age += run_group(d[d.CATAG6 == code], f"{year} age {lab}", adjust_age=False)
        sheets[f"{year} by age"] = pd.DataFrame(by_age)

    with pd.ExcelWriter(OUT / "NSDUH_NEET_results.xlsx") as xw:
        for name, df in sheets.items():
            df.to_excel(xw, sheet_name=name, index=False)
    for name, df in sheets.items():
        df.to_csv(OUT / f"{name.replace(' ', '_')}.csv", index=False)
    print("Wrote", OUT / "NSDUH_NEET_results.xlsx")


if __name__ == "__main__":
    main()
