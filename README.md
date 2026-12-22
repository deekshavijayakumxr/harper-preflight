# harper-preflight

A deterministic, zero-LLM pre-flight check for study specifications written around
HARPER (HARmonized Protocol Template to Enhance Reproducibility), a protocol
template for real-world evidence studies that evaluate treatment effects.

HARPER is a document template. It does not define a machine-readable format: the
JSON schema used here is this repository's own encoding of a few design choices.
Passing does not certify HARPER compliance or a valid study.

> The fixtures are synthetic. Drug, thresholds and contraindications illustrate the rules and are not clinical guidance.

## Quickstart

```bash
python protocol_preflight.py fixtures/spec_valid.json --cohort fixtures/sample_cohort.csv
pip install pytest && pytest -q
```

To verify cloned rows, pass `--cohort fixtures/sample_cohort_cloned.csv`.

## Example output

Exit code 1 in both cases.

```text
$ python protocol_preflight.py fixtures/spec_immortal_time.json --cohort fixtures/sample_cohort.csv
HARPER pre-flight: septic_shock_hc_001
Cohort: 24 eligible, 6 excluded by compound index
[ERROR] PREFLIGHT-001 cohort.exposure_date: Immortal time bias: 3 eligible patient(s) start exposure 1 to 7 days after index_date without cloning. Fix: clone these patients into both strategies.
    affected_ids: P002, P009, P015
[ERROR] PREFLIGHT-001 follow_up.start_anchor: Immortal time bias: follow-up starts at index_date with a 7-day grace period and no clone-censor-weighting. Fix: use clone-censor-weighting or redefine time zero.
[WARN] PREFLIGHT-003 positivity_strata[egfr_stage=stage_4,age_band=65_plus]: Finite-sample zero (treated=0, control=4) in this sample; not a structural positivity violation.
    affected_ids: P021, P022, P023, P024
FAIL: 2 error(s), 1 warning(s)

$ python protocol_preflight.py fixtures/spec_leakage_and_positivity.json
HARPER pre-flight: septic_shock_hc_001
[ERROR] PREFLIGHT-002 covariates.baseline_lactate.window_end_day: Post-index leakage: baseline confounder window ends on day 2, after index_date (day 0). Fix: end the window on or before day 0.
[ERROR] PREFLIGHT-003 inclusion_criteria.egfr_stage: Structural positivity violation: inclusion criteria admit patients with egfr_stage == 'stage_5', who are contraindicated for hydrocortisone, so P(A=1|X)=0. Fix: exclude them in inclusion_criteria.
FAIL: 2 error(s), 0 warning(s)
```

## Why pre-flight

Some design errors are visible in the protocol itself, yet R or Python code will
run them without complaint and return an estimate. This check sits between
specification and execution. It uses only the Python 3.11+ standard library, with
no network or model calls, so the same input always gives the same output.

## Compound index date

Applies to cohort rows. A patient is eligible only if `dx_date` and `rx2_date` are
both present and `0 <= (rx2_date - dx_date).days <= design.compound_index_window_days`.
For eligible patients `index_date = rx2_date` (day 0). Other rows are listed as
excluded and take no part in cohort checks.

## Rules

**PREFLIGHT-001, immortal time bias (ERROR).** With `grace_period_days > 0` and
`clone_censor_weight` false:
- the specification is flagged if `follow_up.start_anchor == "index_date"`;
- with `--cohort`, eligible patients with
  `index_date < exposure_date <= index_date + grace_period_days` are listed.

With `clone_censor_weight` true, a cohort that has an `arm` column is also
verified. It is an error if an eligible patient lacks exactly one `treatment` and
one `control` row, if a clone is censored before `index_date`, if a control clone
is not censored by the time it starts exposure within the grace period, or if a
treatment clone is censored before its exposure, or (for non-initiators) not
censored by the end of the grace period.

**PREFLIGHT-002, post-index leakage (ERROR).**
- a `baseline_confounder` covariate with `window_end_day > 0` and
  `follow_up.start_day <= window_end_day`;
- `washout.days < exposure.min_washout_days`.

**PREFLIGHT-003, positivity.**
- *Structural (ERROR).* The inclusion criteria constrain a field named in
  `contraindicated_subgroups`, and the eligible values still overlap the
  contraindicated ones, so P(A=1|X)=0 for those patients. Criteria on one field
  are combined with AND. Excluding the subgroup (`!=`) passes.
- *Finite-sample (WARN).* With `--cohort`, an observed `positivity_strata` cell
  with no treated or no control patient. This describes the sample only and never
  fails the run.

## Limits

- Operators are `==`, `!=`, `in`, `not_in`, `<`, `<=`, `>`, `>=` and `between`
  (`[low, high]`, inclusive). Numeric fields are treated as continuous, and units
  are not checked.
- Cohort input is CSV. OMOP CDM tables are not read directly.
- Structural positivity is not raised if no inclusion criterion names the field.
  The schema has no mandatory-treatment rule, so P(A=0|X)=0 is not detected.
- Inclusion criteria are not applied to cohort rows.
- A post-index confounder window is not flagged if `follow_up.start_day` is later
  than the window's end. Review such designs by hand.
- Cloning is verified only for cohorts with an `arm` column. With a flat cohort or
  none, `clone_censor_weight: true` is taken on trust. Weights are never checked.

## Input and exit codes

Cohort columns: `patient_id, dx_date, rx2_date, exposure_date, treated` (0 or 1),
plus every field in `positivity_strata`. Dates are `YYYY-MM-DD`.

A cloned cohort adds `arm` (`treatment` or `control`) and `censor_date` (blank if
never censored), with one row per patient and arm. `treated` stays the observed
value and matches across both rows. See `fixtures/sample_cohort_cloned.csv`.

Exit 0: no errors (warnings allowed). Exit 1: at least one ERROR. Exit 2: the
input could not be read or is invalid (unknown or missing keys, bad dates).