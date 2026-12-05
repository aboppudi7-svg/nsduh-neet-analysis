# NEET men and substance use disorders: NSDUH 2022 replication and 2024 update by age

Replication of Kepner & Humphreys' 2022 NSDUH analysis of working-age men not in employment, education, or training (NEET), extended to the 2024 NSDUH and stratified by age band.

## Files

- `neet_analysis.py`: the full analysis (sample, NEET definition, outcomes, models)
- `results/NSDUH_NEET_results.xlsx`: all results (2022 and 2024, all men and by age band)
- `results/*.csv`: the same tables as CSVs

## Data

NSDUH public-use files (tab-delimited) from SAMHSA. They are too large for GitHub, so download them and place them in `data/`:

- 2022 PUF (v2): `NSDUH-2022-DS0001-bndl-data-tsv_v2.zip` → `data/NSDUH_2022_Tab.txt`
- 2024 PUF (v1): `NSDUH-2024-DS0001-bndl-data-tsv_v1.zip` → `data/NSDUH_2024_Tab.txt`

https://www.samhsa.gov/data/data-we-collect/nsduh-national-survey-drug-use-and-health/datafiles

Then run:

```
pip install pandas numpy statsmodels openpyxl
python neet_analysis.py
```

## How NEET is operationalized

Sample: men (`IRSEX = 1`) aged 18-64 (`CATAG6` = 2-5).

| Component | Variable | Coding |
|---|---|---|
| Not working in past year | `WRKDPSTYR` | 2 = did not work in past 12 months. 99 (legitimate skip, i.e. working last week) counts as working. |
| Not in school | `EDUSCHLGO` | 2 = not currently in school. 11 (logically assigned yes) counts as in school. |
| Not retired | `WRKRSNJOB` | 5 = retired is excluded from NEET. 999 (legitimate skip) counts as not retired. |

NEET = `WRKDPSTYR == 2` and `EDUSCHLGO == 2` and `WRKRSNJOB != 5`.

Records with missing answers (codes 85/94/97/98 for work and school, 985/994/997/998 for reason not working) are dropped.

The PUF has no separate training question, so school is the only education/training measure.

Sample sizes:

| | 2022 | 2024 |
|---|---|---|
| All male respondents (any age) | 27,047 | 27,102 |
| Men 18-64 | 18,499 | 18,725 |
| Men 18-64, analytic sample | 17,604 | 17,789 |
| NEET | 1,773 | 2,043 |

## Outcomes

Past-year DSM-5 use disorders from the imputation-revised (`IR`) flags:

- Alcohol: `IRPYUD5ALC`. Cannabis: `IRPYUD5MRJ`. Cocaine: `IRPYUD5COC`. Methamphetamine: `IRPYUD5MTH`. Heroin: `IRPYUD5HER`.
- Rx pain reliever: `IRUD5PNRMIS` or `IRUD5PNRUNM` (2024: `IRUD5PNRUNM2`).
- Rx stimulant: `IRUD5STMMIS` or `IRUD5STMUNM`.
- Rx tranquilizer/sedative: any of `IRUD5TRQMIS`, `IRUD5TRQUNM`, `IRUD5SEDMIS`, `IRUD5SEDUNM`.
- Any opioid: heroin or Rx pain reliever.
- Any SUD (approximate): any of the above. It omits hallucinogen and inhalant disorders.
- Any substance use treatment: `SUTRTPY` (2024: `SUTRTPY2`).

## Models

- Weighted logistic regression using `ANALWT2_C`.
- Standard errors clustered on stratum × PSU (`VESTR_C` × `VEREP`). This approximates design-based SEs from R's `survey` package but is not identical.
- Adjusted for age band, race/ethnicity (`NEWRACE2`, 7 groups), marital status (married / widowed-divorced-separated / never married) and urbanicity (`COUTYP4`).
- Age-stratified models drop the age term.
- Estimates are suppressed when there are fewer than 5 NEET cases or 10 cases overall.

## Differences from the published 2022 paper

1. **Sample size.** The paper reports 27,047 men aged 18-64. In the 2022 PUF, 27,047 is the count of all male respondents at every age. There are 18,499 men aged 18-64, and 17,604 after dropping missing work, school and retirement answers. The paper's N may be the total before the age restriction.
2. **Treatment.** `SUTRTPY` uses NSDUH's 2022 definition of treatment: inpatient, outpatient, telehealth, prison/jail, or medication for alcohol or opioid use. It gives 4.6% (non-NEET) vs 14.5% (NEET), much higher than the paper's 1.8% vs 4.6%, so the paper likely used a narrower measure. The closest single PUF items are `SUTRTALCPY` (treatment for alcohol, 1.9% vs 4.2%) and `SUTINPPY` (inpatient, 1.2% vs 5.0%), but neither matches exactly.
3. **Training.** The PUF has no training item, so NEET uses school enrollment only.
