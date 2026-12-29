# Data dictionary

- `data/data.csv`: one row per participant.
- `data/data_discrete.csv`: one row per participant per follow-up interval.

## `data/data.csv`: variables used in analyses

| Variable | Coding / values | Definition |
|---|---|---|
| `NO` | integer | Participant identifier |
| `age` | years | Age at first infusion |
| `sex` | 0 = female, 1 = male | Sex |
| `APOE01` | 0/1 | APOE ε4 carrier |
| `hypertension` | 0 = no, 1 = yes | History of hypertension |
| `diabetes` | 0 = no, 1 = yes | History of diabetes |
| `hyperlipidemia` | 0 = no, 1 = yes | History of hyperlipidemia |
| `smoking` | 0 = no, 1 = yes | Former or current smoking |
| `PVWM` | 0–3 | PV-WMH Fazekas grade |
| `DWM` | 0–3 | D-WMH Fazekas grade |
| `BGPVS` | 0–4 | BG-PVS grade |
| `CSOPVS` | 0–4 | CSO-PVS grade |
| `lacune` | 0/1 | One or more lacunes |
| `CMB_NUM` | integer ≥ 0 | Total CMB count |
| `CMB_lob` | integer ≥ 0 | Lobar CMB count |
| `CMB_deep` | integer ≥ 0 | Deep CMB count |
| `CMB_inf` | integer ≥ 0 | Infratentorial CMB count |
| `CMB_lob_rank` | 0, 1, 2 | Lobar CMB category (0, 1, ≥ 2) |
| `CMB_lob_cut1` | 0/1 | `CMB_lob` ≥ 1 |
| `CMB_lob_cut2` | 0/1 | `CMB_lob` ≥ 2 |
| `SVDscore` | 0–4 | SVD summary score |
| `CAArank` | 0 = none, 1 = possible, 2 = probable | CAA status (Boston criteria v2.0) |
| `probCAA` | 0/1 | Probable CAA; equals `CAArank == 2` |
| `probCAAByCMB` | 0/1 | Probable CAA defined by CMBs alone |
| `CDR_gp` | 0 = MCI, 1 = mild AD, 2 = moderate AD | Clinical stage group |
| `SUVR_V0` | continuous | Baseline SUVR |
| `SUVR_diff` | continuous | `SUVR_V0 - SUVR_V14` |
| `SUVR_diff_percent` | continuous | `SUVR_diff / SUVR_V0 * 100` |
| `ARIA01` | 0 = no, 1 = yes | Any ARIA within 6 months |

## `data/data.csv`: additional variables

| Variable | Coding / values | Definition |
|---|---|---|
| `education` | years | Years of education |
| `MMSE_V0` | score | MMSE at baseline |
| `CDRSB_V0` | score | CDR–Sum of Boxes at baseline |
| `CDR_V0` | 0.5, 1, 2 | CDR global score at baseline |
| `APOE` | 0, 1, 2 | APOE ε4 allele count; `APOE01 = 1` if `APOE > 0` |
| `SUVR_V14` | continuous | Follow-up SUVR |

## `data/data_discrete.csv`

| Variable | Coding / values | Definition |
|---|---|---|
| `NO` | integer | Participant identifier (cluster) |
| `t` | 1, 2, 3 | Follow-up interval |
| `t_start` | 0, 8, 12 (weeks) | Start of interval |
| `t_end` | 8, 12, 26 (weeks) | End of interval |
| `length` | 8, 4, 14 (weeks) | Interval length |
| `event` | 0/1 | ARIA first detected in interval `t` |
| `age` | years | Age at first infusion |
| `male` | 0 = female, 1 = male | Male sex |
| `APOE01` | 0/1 | APOE ε4 carrier |
| `CDR_gp` | 0, 1, 2 | Clinical stage group |
| `CAArank` | 0, 1, 2 | CAA status (Boston criteria v2.0) |
| `CMB_lob_rank` | 0, 1, 2 | Lobar CMB category (0, 1, ≥ 2) |
| `ARIA01` | 0/1 | Ever-ARIA indicator |

Intervals: `t = 1` 0–8 weeks (V5), `t = 2` 8–12 weeks (V7), `t = 3` 12–26 weeks (V14). Current cohort: 89 participants, 237 rows, 27 events.
