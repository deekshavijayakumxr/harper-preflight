"""Tests for protocol_preflight."""

import json
import subprocess
import sys
from datetime import date
from pathlib import Path
from typing import Any

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import protocol_preflight as pp  # noqa: E402

FIXTURES = ROOT / "fixtures"
COHORT = FIXTURES / "sample_cohort.csv"
EXCLUDED = ("P025", "P026", "P027", "P028", "P029", "P030")
IMMORTAL_IDS = ("P002", "P009", "P015")


def raw_spec(name: str = "spec_valid.json") -> dict[str, Any]:
    data: dict[str, Any] = json.loads((FIXTURES / name).read_text(encoding="utf-8"))
    return data


def run(data: dict[str, Any], with_cohort: bool = False) -> pp.PreflightReport:
    spec = pp.parse_spec(data)
    cohort = pp.load_cohort(COHORT, spec) if with_cohort else None
    return pp.run_preflight(spec, cohort)


def cli(*args: str) -> "subprocess.CompletedProcess[str]":
    return subprocess.run(
        [sys.executable, str(ROOT / "protocol_preflight.py"), *args],
        capture_output=True,
        text=True,
        check=False,
    )


@pytest.mark.parametrize("with_cohort", [False, True])
def test_valid_spec_passes(with_cohort: bool) -> None:
    args = [str(FIXTURES / "spec_valid.json")]
    if with_cohort:
        args += ["--cohort", str(COHORT)]
    assert cli(*args).returncode == 0
    assert run(raw_spec(), with_cohort).error_count == 0


@pytest.mark.parametrize(
    ("rx2", "eligible"),
    [
        (date(2023, 12, 31), False),
        (date(2024, 1, 1), True),
        (date(2024, 3, 31), True),
        (date(2024, 4, 1), False),
        (None, False),
    ],
)
def test_compound_index_boundaries(rx2: date | None, eligible: bool) -> None:
    result = pp.derive_index_date(date(2024, 1, 1), rx2, 90)
    assert result == (rx2 if eligible else None)


def test_compound_index_on_sample_cohort() -> None:
    cohort = pp.load_cohort(COHORT, pp.parse_spec(raw_spec()))
    assert cohort.excluded_ids == EXCLUDED
    assert len(cohort.rows) == 24


def test_immortal_time_affected_ids() -> None:
    report = run(raw_spec("spec_immortal_time.json"), with_cohort=True)
    errors = [f for f in report.findings if f.severity == "ERROR"]
    assert [(f.rule_id, f.field) for f in errors] == [
        ("PREFLIGHT-001", "cohort.exposure_date"),
        ("PREFLIGHT-001", "follow_up.start_anchor"),
    ]
    assert errors[0].affected_ids == IMMORTAL_IDS
    assert report.exit_code == 1


def test_immortal_time_clears_with_cloning() -> None:
    data = raw_spec("spec_immortal_time.json")
    data["design"]["clone_censor_weight"] = True
    report = run(data, with_cohort=True)
    assert all(f.rule_id != "PREFLIGHT-001" for f in report.findings)


def test_post_index_covariate_leakage() -> None:
    data = raw_spec()
    data["covariates"][0]["window_end_day"] = 1
    report = run(data)
    assert [(f.rule_id, f.severity, f.field) for f in report.findings] == [
        ("PREFLIGHT-002", "ERROR", "covariates.baseline_lactate.window_end_day")
    ]


def test_insufficient_washout() -> None:
    data = raw_spec()
    data["washout"]["days"] = 29
    report = run(data)
    assert [(f.rule_id, f.severity, f.field) for f in report.findings] == [
        ("PREFLIGHT-002", "ERROR", "washout.days")
    ]


def test_leakage_and_positivity_fixture() -> None:
    result = cli(str(FIXTURES / "spec_leakage_and_positivity.json"), "--format", "json")
    assert result.returncode == 1
    findings = json.loads(result.stdout)["findings"]
    assert [(f["severity"], f["rule_id"]) for f in findings] == [
        ("ERROR", "PREFLIGHT-002"),
        ("ERROR", "PREFLIGHT-003"),
    ]


@pytest.mark.parametrize(
    ("criteria", "violates"),
    [
        ([("==", "stage_5")], True),
        ([("in", ["stage_4", "stage_5"])], True),
        ([("!=", "stage_1")], True),
        ([("!=", "stage_5")], False),
        ([("==", "stage_3")], False),
        ([("not_in", ["stage_4", "stage_5"])], False),
        ([("in", ["stage_4", "stage_5"]), ("!=", "stage_5")], False),
    ],
)
def test_structural_positivity_semantics(
    criteria: list[tuple[str, Any]], violates: bool
) -> None:
    data = raw_spec()
    data["inclusion_criteria"] = [
        {"field": "egfr_stage", "op": op, "value": value} for op, value in criteria
    ]
    assert run(data).exit_code == int(violates)


@pytest.mark.parametrize(
    ("inclusion", "contraindication", "violates"),
    [
        ((">=", 18), ("<", 30), True),
        ((">=", 30), ("<", 30), False),
        ((">=", 30), ("<=", 30), True),
        ((">", 30), ("<=", 30), False),
        (("between", [15, 29]), ("<", 30), True),
        (("between", [30, 60]), ("between", [60, 90]), True),
        (("between", [30, 59]), ("between", [60, 90]), False),
        (("!=", 45), (">=", 65), True),
        (("==", 70), (">=", 65), True),
    ],
)
def test_numeric_positivity(
    inclusion: tuple[str, Any], contraindication: tuple[str, Any], violates: bool
) -> None:
    data = raw_spec()
    data["inclusion_criteria"] = [
        {"field": "egfr", "op": inclusion[0], "value": inclusion[1]}
    ]
    data["exposure"]["contraindicated_subgroups"] = [
        {"field": "egfr", "op": contraindication[0], "value": contraindication[1]}
    ]
    assert run(data).exit_code == int(violates)


@pytest.mark.parametrize(
    ("op", "value"),
    [(">=", "65"), ("<", float("nan")), ("between", [60, 30]), ("between", [1])],
)
def test_bad_numeric_operand_is_rejected(op: str, value: Any) -> None:
    data = raw_spec()
    data["inclusion_criteria"] = [{"field": "age", "op": op, "value": value}]
    with pytest.raises(pp.InputError):
        pp.parse_spec(data)


def test_finite_sample_zero_is_warning_only() -> None:
    report = run(raw_spec(), with_cohort=True)
    assert len(report.findings) == 1
    finding = report.findings[0]
    assert (finding.rule_id, finding.severity) == ("PREFLIGHT-003", "WARN")
    assert finding.field == "positivity_strata[egfr_stage=stage_4,age_band=65_plus]"
    assert finding.affected_ids == ("P021", "P022", "P023", "P024")
    assert "not a structural positivity violation" in finding.message
    assert report.exit_code == 0


def test_json_output_is_deterministic_and_sorted() -> None:
    data = str(FIXTURES / "spec_immortal_time.json")
    args = (data, "--cohort", str(COHORT), "--format", "json")
    first, second = cli(*args), cli(*args)
    assert first.stdout == second.stdout
    assert first.returncode == 1
    payload = json.loads(first.stdout)
    keys = [(f["severity"], f["rule_id"], f["field"]) for f in payload["findings"]]
    assert keys == sorted(keys)
    assert list(payload) == sorted(payload)


def test_unknown_key_is_input_error(tmp_path: Path) -> None:
    data = raw_spec()
    data["washout"]["dayz"] = 30
    path = tmp_path / "bad.json"
    path.write_text(json.dumps(data), encoding="utf-8")
    result = cli(str(path))
    assert result.returncode == 2
    assert "unknown keys ['dayz']" in result.stderr


def test_malformed_date_is_input_error(tmp_path: Path) -> None:
    path = tmp_path / "bad.csv"
    text = COHORT.read_text(encoding="utf-8")
    path.write_text(text.replace("2024-01-05", "05/01/2024"), encoding="utf-8")
    result = cli(str(FIXTURES / "spec_valid.json"), "--cohort", str(path))
    assert result.returncode == 2
    assert "expected YYYY-MM-DD" in result.stderr