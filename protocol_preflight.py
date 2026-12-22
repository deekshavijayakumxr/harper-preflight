"""Deterministic pre-flight validator for HARPER study specifications."""

import argparse
import csv
import json
import sys
from dataclasses import asdict, dataclass
from datetime import date, timedelta
from pathlib import Path
from typing import Any, Literal

Severity = Literal["ERROR", "WARN"]
Scalar = str | int | float | bool

NUMERIC_OPERATORS: tuple[str, ...] = ("<", "<=", ">", ">=", "between")
OPERATORS: tuple[str, ...] = ("==", "!=", "in", "not_in", *NUMERIC_OPERATORS)
COHORT_COLUMNS: tuple[str, ...] = (
    "patient_id",
    "dx_date",
    "rx2_date",
    "exposure_date",
    "treated",
)
ARMS: tuple[str, ...] = ("control", "treatment")


class InputError(ValueError):
    """Raised when a specification or cohort file cannot be interpreted."""


@dataclass(frozen=True)
class Criterion:
    field: str
    op: str
    value: Scalar | tuple[Scalar, ...]


@dataclass(frozen=True)
class Design:
    clone_censor_weight: bool
    compound_index_window_days: int


@dataclass(frozen=True)
class Exposure:
    name: str
    grace_period_days: int
    min_washout_days: int
    contraindicated_subgroups: tuple[Criterion, ...]


@dataclass(frozen=True)
class FollowUp:
    start_anchor: str
    start_day: int


@dataclass(frozen=True)
class Washout:
    days: int


@dataclass(frozen=True)
class Covariate:
    name: str
    role: str
    window_start_day: int
    window_end_day: int


@dataclass(frozen=True)
class Spec:
    study_id: str
    design: Design
    exposure: Exposure
    follow_up: FollowUp
    washout: Washout
    inclusion_criteria: tuple[Criterion, ...]
    covariates: tuple[Covariate, ...]
    positivity_strata: tuple[str, ...]


@dataclass(frozen=True)
class CohortRow:
    """An eligible patient with a derived compound index date."""

    patient_id: str
    index_date: date
    exposure_date: date | None
    treated: bool
    attributes: dict[str, str]
    clones: tuple[tuple[str, date | None], ...] = ()  # (arm, censor_date)


@dataclass(frozen=True)
class Cohort:
    rows: tuple[CohortRow, ...]
    excluded_ids: tuple[str, ...]
    is_cloned: bool = False


@dataclass(frozen=True)
class Finding:
    rule_id: str
    severity: Severity
    field: str
    message: str
    affected_ids: tuple[str, ...] = ()


@dataclass(frozen=True)
class PreflightReport:
    study_id: str
    findings: tuple[Finding, ...]
    eligible_count: int | None = None
    excluded_ids: tuple[str, ...] = ()

    @property
    def error_count(self) -> int:
        return sum(f.severity == "ERROR" for f in self.findings)

    @property
    def warn_count(self) -> int:
        return sum(f.severity == "WARN" for f in self.findings)

    @property
    def exit_code(self) -> int:
        return 1 if self.error_count else 0

    def to_json(self) -> str:
        payload: dict[str, Any] = {
            "study_id": self.study_id,
            "passed": self.exit_code == 0,
            "error_count": self.error_count,
            "warn_count": self.warn_count,
            "eligible_count": self.eligible_count,
            "excluded_ids": list(self.excluded_ids),
            "findings": [asdict(f) for f in self.findings],
        }
        return json.dumps(payload, indent=2, sort_keys=True)

    def to_text(self) -> str:
        lines = [f"HARPER pre-flight: {self.study_id}"]
        if self.eligible_count is not None:
            lines.append(
                f"Cohort: {self.eligible_count} eligible, "
                f"{len(self.excluded_ids)} excluded by compound index"
            )
        for f in self.findings:
            lines.append(f"[{f.severity}] {f.rule_id} {f.field}: {f.message}")
            if f.affected_ids:
                lines.append(f"    affected_ids: {', '.join(f.affected_ids)}")
        status = "FAIL" if self.exit_code else "PASS"
        lines.append(
            f"{status}: {self.error_count} error(s), {self.warn_count} warning(s)"
        )
        return "\n".join(lines)


# --- Specification parsing -------------------------------------------------


def _object(value: Any, path: str, keys: tuple[str, ...]) -> dict[str, Any]:
    if not isinstance(value, dict):
        raise InputError(f"{path} must be an object")
    missing = sorted(set(keys) - set(value))
    unknown = sorted(set(value) - set(keys))
    if missing or unknown:
        raise InputError(f"{path}: missing keys {missing}, unknown keys {unknown}")
    return value


def _list(value: Any, path: str) -> list[Any]:
    if not isinstance(value, list):
        raise InputError(f"{path} must be an array")
    return value


def _str(value: Any, path: str) -> str:
    if not isinstance(value, str) or not value:
        raise InputError(f"{path} must be a non-empty string")
    return value


def _bool(value: Any, path: str) -> bool:
    if not isinstance(value, bool):
        raise InputError(f"{path} must be true or false")
    return value


def _int(value: Any, path: str) -> int:
    if not isinstance(value, int) or isinstance(value, bool):
        raise InputError(f"{path} must be an integer")
    return value


def _days(value: Any, path: str) -> int:
    number = _int(value, path)
    if number < 0:
        raise InputError(f"{path} must be >= 0")
    return number


def _scalar(value: Any, path: str) -> Scalar:
    if not isinstance(value, (str, int, float, bool)):
        raise InputError(f"{path} must be a string, number or boolean")
    return value


def _is_number(value: object) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool)


def _number(value: Any, path: str) -> float:
    if not _is_number(value) or not -float("inf") < value < float("inf"):
        raise InputError(f"{path} must be a finite number")
    number: float = value
    return number


def _criteria(value: Any, path: str) -> tuple[Criterion, ...]:
    criteria: list[Criterion] = []
    for i, item in enumerate(_list(value, path)):
        where = f"{path}[{i}]"
        raw = _object(item, where, ("field", "op", "value"))
        op = _str(raw["op"], f"{where}.op")
        if op not in OPERATORS:
            raise InputError(f"{where}.op must be one of {list(OPERATORS)}")
        operand: Scalar | tuple[Scalar, ...]
        if op in ("in", "not_in"):
            operand = tuple(
                _scalar(v, f"{where}.value")
                for v in _list(raw["value"], f"{where}.value")
            )
        elif op == "between":
            bounds = tuple(
                _number(v, f"{where}.value")
                for v in _list(raw["value"], f"{where}.value")
            )
            if len(bounds) != 2 or bounds[0] > bounds[1]:
                raise InputError(f"{where}.value must be [low, high]")
            operand = bounds
        elif op in NUMERIC_OPERATORS:
            operand = _number(raw["value"], f"{where}.value")
        else:
            operand = _scalar(raw["value"], f"{where}.value")
        criteria.append(Criterion(_str(raw["field"], f"{where}.field"), op, operand))
    return tuple(criteria)


def parse_spec(data: Any) -> Spec:
    """Validate decoded JSON against the canonical schema."""
    top = _object(
        data,
        "spec",
        (
            "study_id",
            "design",
            "exposure",
            "follow_up",
            "washout",
            "inclusion_criteria",
            "covariates",
            "positivity_strata",
        ),
    )
    design = _object(
        top["design"], "design", ("clone_censor_weight", "compound_index_window_days")
    )
    exposure = _object(
        top["exposure"],
        "exposure",
        ("name", "grace_period_days", "min_washout_days", "contraindicated_subgroups"),
    )
    follow_up = _object(top["follow_up"], "follow_up", ("start_anchor", "start_day"))
    washout = _object(top["washout"], "washout", ("days",))

    covariates: list[Covariate] = []
    for i, item in enumerate(_list(top["covariates"], "covariates")):
        where = f"covariates[{i}]"
        raw = _object(
            item, where, ("name", "role", "window_start_day", "window_end_day")
        )
        covariate = Covariate(
            name=_str(raw["name"], f"{where}.name"),
            role=_str(raw["role"], f"{where}.role"),
            window_start_day=_int(raw["window_start_day"], f"{where}.window_start_day"),
            window_end_day=_int(raw["window_end_day"], f"{where}.window_end_day"),
        )
        if covariate.window_start_day > covariate.window_end_day:
            raise InputError(f"{where}: window_start_day is after window_end_day")
        covariates.append(covariate)

    return Spec(
        study_id=_str(top["study_id"], "study_id"),
        design=Design(
            clone_censor_weight=_bool(
                design["clone_censor_weight"], "design.clone_censor_weight"
            ),
            compound_index_window_days=_days(
                design["compound_index_window_days"],
                "design.compound_index_window_days",
            ),
        ),
        exposure=Exposure(
            name=_str(exposure["name"], "exposure.name"),
            grace_period_days=_days(
                exposure["grace_period_days"], "exposure.grace_period_days"
            ),
            min_washout_days=_days(
                exposure["min_washout_days"], "exposure.min_washout_days"
            ),
            contraindicated_subgroups=_criteria(
                exposure["contraindicated_subgroups"],
                "exposure.contraindicated_subgroups",
            ),
        ),
        follow_up=FollowUp(
            start_anchor=_str(follow_up["start_anchor"], "follow_up.start_anchor"),
            start_day=_int(follow_up["start_day"], "follow_up.start_day"),
        ),
        washout=Washout(days=_days(washout["days"], "washout.days")),
        inclusion_criteria=_criteria(top["inclusion_criteria"], "inclusion_criteria"),
        covariates=tuple(covariates),
        positivity_strata=tuple(
            _str(v, "positivity_strata")
            for v in _list(top["positivity_strata"], "positivity_strata")
        ),
    )


def _unique_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    result: dict[str, Any] = {}
    for key, value in pairs:
        if key in result:
            raise InputError(f"duplicate JSON key: {key}")
        result[key] = value
    return result


def load_spec(path: Path) -> Spec:
    text = path.read_text(encoding="utf-8-sig")
    return parse_spec(json.loads(text, object_pairs_hook=_unique_keys))


# --- Cohort parsing and compound index -------------------------------------


def _parse_date(value: str, where: str) -> date | None:
    text = value.strip()
    if not text:
        return None
    if len(text) == 10 and text[4] == "-" and text[7] == "-":
        try:
            return date.fromisoformat(text)
        except ValueError:
            pass
    raise InputError(f"{where}: expected YYYY-MM-DD, got {text!r}")


def derive_index_date(
    dx_date: date | None, rx2_date: date | None, window_days: int
) -> date | None:
    """Return rx2_date if 0 <= rx2_date - dx_date <= window_days, else None."""
    if dx_date is None or rx2_date is None:
        return None
    if 0 <= (rx2_date - dx_date).days <= window_days:
        return rx2_date
    return None


def load_cohort(path: Path, spec: Spec) -> Cohort:
    """Read a flat cohort, or a cloned one if it has an `arm` column.

    A cloned cohort has one row per patient and arm. It is collapsed to one
    CohortRow per patient, so clones never count twice in positivity strata.
    """
    records: dict[str, list[dict[str, str]]] = {}
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        fields = set(reader.fieldnames or [])
        is_cloned = "arm" in fields
        required = set(COHORT_COLUMNS) | set(spec.positivity_strata)
        if is_cloned:
            required.add("censor_date")
        missing = sorted(required - fields)
        if missing:
            raise InputError(f"cohort is missing columns: {missing}")
        for raw in reader:
            where = f"cohort line {reader.line_num}"
            if None in raw or any(value is None for value in raw.values()):
                raise InputError(f"{where}: wrong number of columns")
            record = {key: value.strip() for key, value in raw.items()}
            patient_id = record["patient_id"]
            if not patient_id or (patient_id in records and not is_cloned):
                raise InputError(f"{where}: patient_id is empty or duplicated")
            if is_cloned and record["arm"] not in ARMS:
                raise InputError(f"{where}: arm must be one of {list(ARMS)}")
            records.setdefault(patient_id, []).append(record)

    rows: list[CohortRow] = []
    excluded: list[str] = []
    shared = sorted(required - {"arm", "censor_date"})
    for patient_id, group in records.items():
        where = f"patient {patient_id}"
        first = group[0]
        differing = [n for n in shared if any(r[n] != first[n] for r in group)]
        if differing:
            raise InputError(f"{where}: clone rows disagree on {differing}")
        index_date = derive_index_date(
            _parse_date(first["dx_date"], where),
            _parse_date(first["rx2_date"], where),
            spec.design.compound_index_window_days,
        )
        if index_date is None:
            excluded.append(patient_id)
            continue
        if first["treated"] not in ("0", "1"):
            raise InputError(f"{where}: treated must be 0 or 1")
        attributes = {name: first[name] for name in spec.positivity_strata}
        if not all(attributes.values()):
            raise InputError(f"{where}: blank positivity stratum value")
        clones = tuple(
            (r["arm"], _parse_date(r["censor_date"], where))
            for r in group
            if is_cloned
        )
        rows.append(
            CohortRow(
                patient_id=patient_id,
                index_date=index_date,
                exposure_date=_parse_date(first["exposure_date"], where),
                treated=first["treated"] == "1",
                attributes=attributes,
                clones=clones,
            )
        )
    return Cohort(tuple(rows), tuple(sorted(excluded)), is_cloned)


# --- Rules -----------------------------------------------------------------


def check_immortal_time(spec: Spec, cohort: Cohort | None) -> list[Finding]:
    """PREFLIGHT-001: grace period without clone-censor-weighting."""
    grace = spec.exposure.grace_period_days
    if grace <= 0 or spec.design.clone_censor_weight:
        return []
    findings: list[Finding] = []
    if spec.follow_up.start_anchor == "index_date":
        findings.append(
            Finding(
                "PREFLIGHT-001",
                "ERROR",
                "follow_up.start_anchor",
                f"Immortal time bias: follow-up starts at index_date with a "
                f"{grace}-day grace period and no clone-censor-weighting. "
                f"Fix: use clone-censor-weighting or redefine time zero.",
            )
        )
    if cohort is not None:
        affected = sorted(
            row.patient_id
            for row in cohort.rows
            if row.exposure_date is not None
            and row.index_date
            < row.exposure_date
            <= row.index_date + timedelta(days=grace)
        )
        if affected:
            findings.append(
                Finding(
                    "PREFLIGHT-001",
                    "ERROR",
                    "cohort.exposure_date",
                    f"Immortal time bias: {len(affected)} eligible patient(s) start "
                    f"exposure 1 to {grace} days after index_date without cloning. "
                    f"Fix: clone these patients into both strategies.",
                    tuple(affected),
                )
            )
    return findings


def check_clones(spec: Spec, cohort: Cohort | None) -> list[Finding]:
    """PREFLIGHT-001: verify that claimed cloning is present in a cloned cohort."""
    if not spec.design.clone_censor_weight or cohort is None or not cohort.is_cloned:
        return []
    grace = timedelta(days=spec.exposure.grace_period_days)
    unpaired: set[str] = set()
    early: set[str] = set()
    treatment: set[str] = set()
    control: set[str] = set()
    for row in cohort.rows:
        if tuple(sorted(arm for arm, _ in row.clones)) != ARMS:
            unpaired.add(row.patient_id)
        deadline = row.index_date + grace
        exposure = row.exposure_date
        initiated = exposure is not None and exposure <= deadline
        for arm, censored in row.clones:
            if censored is not None and censored < row.index_date:
                early.add(row.patient_id)
            elif arm == "treatment":
                if exposure is not None and initiated:
                    if censored is not None and censored < exposure:
                        treatment.add(row.patient_id)
                elif censored is None or censored > deadline:
                    treatment.add(row.patient_id)
            elif exposure is not None and initiated:
                if censored is None or censored > max(exposure, row.index_date):
                    control.add(row.patient_id)

    problems = (
        (
            "cohort.arm",
            unpaired,
            "Cloning claimed but patients lack exactly one row per arm. "
            "Fix: give every eligible patient one treatment and one control row.",
        ),
        (
            "cohort.censor_date.before_index",
            early,
            "A clone is censored before index_date. "
            "Fix: censor on or after day 0.",
        ),
        (
            "cohort.censor_date.control_arm",
            control,
            "A control clone stays uncensored after starting exposure in the grace "
            "period. Fix: censor it on or before exposure_date.",
        ),
        (
            "cohort.censor_date.treatment_arm",
            treatment,
            "A treatment clone is censored wrongly: censor non-initiators by the "
            "end of the grace period, and never censor initiators before "
            "exposure. Fix: recompute censor_date.",
        ),
    )
    return [
        Finding("PREFLIGHT-001", "ERROR", field, message, tuple(sorted(ids)))
        for field, ids, message in problems
        if ids
    ]


def check_leakage(spec: Spec) -> list[Finding]:
    """PREFLIGHT-002: post-index baseline confounders and short washout."""
    findings: list[Finding] = []
    for covariate in spec.covariates:
        if (
            covariate.role == "baseline_confounder"
            and covariate.window_end_day > 0
            and spec.follow_up.start_day <= covariate.window_end_day
        ):
            findings.append(
                Finding(
                    "PREFLIGHT-002",
                    "ERROR",
                    f"covariates.{covariate.name}.window_end_day",
                    f"Post-index leakage: baseline confounder window ends on day "
                    f"{covariate.window_end_day}, after index_date (day 0). "
                    f"Fix: end the window on or before day 0.",
                )
            )
    if spec.washout.days < spec.exposure.min_washout_days:
        findings.append(
            Finding(
                "PREFLIGHT-002",
                "ERROR",
                "washout.days",
                f"Insufficient washout: {spec.washout.days} days is below "
                f"exposure.min_washout_days = {spec.exposure.min_washout_days}. "
                f"Fix: lengthen washout.days.",
            )
        )
    return findings


def _operands(criterion: Criterion) -> tuple[Scalar, ...]:
    value = criterion.value
    return value if isinstance(value, tuple) else (value,)


def _matches(criterion: Criterion, candidate: Scalar) -> bool:
    operands = _operands(criterion)
    if criterion.op in ("==", "in"):
        return candidate in operands
    if criterion.op in ("!=", "not_in"):
        return candidate not in operands
    if not isinstance(candidate, (int, float)) or isinstance(candidate, bool):
        return False
    bounds = [v for v in operands if isinstance(v, (int, float))]
    if criterion.op == "between":
        return bounds[0] <= candidate <= bounds[1]
    if criterion.op == "<":
        return candidate < bounds[0]
    if criterion.op == "<=":
        return candidate <= bounds[0]
    if criterion.op == ">":
        return candidate > bounds[0]
    return candidate >= bounds[0]


def _satisfiable(criteria: list[Criterion]) -> bool:
    """True if some value meets every criterion on one field.

    Truth only changes at the listed operands, so it is enough to test each
    operand, a point between and beyond the numeric ones, and one unlisted value.
    """
    candidates: list[Scalar] = [v for c in criteria for v in _operands(c)]
    numbers = sorted({v for v in candidates if isinstance(v, (int, float))})
    if numbers:
        candidates += [numbers[0] - 1, numbers[-1] + 1]
        candidates += [(low + high) / 2 for low, high in zip(numbers, numbers[1:])]
    candidates.append("\0unlisted")
    return any(all(_matches(c, v) for c in criteria) for v in candidates)


def check_structural_positivity(spec: Spec) -> list[Finding]:
    """PREFLIGHT-003 ERROR: eligibility admits a contraindicated subgroup."""
    findings: list[Finding] = []
    for contraindication in spec.exposure.contraindicated_subgroups:
        rules = [
            c for c in spec.inclusion_criteria if c.field == contraindication.field
        ]
        if not rules:
            continue
        if _satisfiable([*rules, contraindication]):
            findings.append(
                Finding(
                    "PREFLIGHT-003",
                    "ERROR",
                    f"inclusion_criteria.{contraindication.field}",
                    f"Structural positivity violation: inclusion criteria admit "
                    f"patients with {contraindication.field} "
                    f"{contraindication.op} {contraindication.value!r}, who are "
                    f"contraindicated for {spec.exposure.name}, so P(A=1|X)=0. "
                    f"Fix: exclude them in inclusion_criteria.",
                )
            )
    return findings


def check_empty_strata(spec: Spec, cohort: Cohort | None) -> list[Finding]:
    """PREFLIGHT-003 WARN: observed strata with no treated or no control rows."""
    if cohort is None or not spec.positivity_strata:
        return []
    strata: dict[tuple[str, ...], list[CohortRow]] = {}
    for row in cohort.rows:
        key = tuple(row.attributes[name] for name in spec.positivity_strata)
        strata.setdefault(key, []).append(row)
    findings: list[Finding] = []
    for key, rows in sorted(strata.items()):
        treated = sum(row.treated for row in rows)
        control = len(rows) - treated
        if treated and control:
            continue
        label = ",".join(
            f"{name}={value}" for name, value in zip(spec.positivity_strata, key)
        )
        findings.append(
            Finding(
                "PREFLIGHT-003",
                "WARN",
                f"positivity_strata[{label}]",
                f"Finite-sample zero (treated={treated}, control={control}) in this "
                f"sample; not a structural positivity violation.",
                tuple(sorted(row.patient_id for row in rows)),
            )
        )
    return findings


def run_preflight(spec: Spec, cohort: Cohort | None = None) -> PreflightReport:
    findings = [
        *check_immortal_time(spec, cohort),
        *check_clones(spec, cohort),
        *check_leakage(spec),
        *check_structural_positivity(spec),
        *check_empty_strata(spec, cohort),
    ]
    findings.sort(
        key=lambda f: (f.severity, f.rule_id, f.field, f.message, f.affected_ids)
    )
    return PreflightReport(
        study_id=spec.study_id,
        findings=tuple(findings),
        eligible_count=None if cohort is None else len(cohort.rows),
        excluded_ids=() if cohort is None else cohort.excluded_ids,
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="HARPER protocol pre-flight validator")
    parser.add_argument("spec", type=Path, help="study specification (JSON)")
    parser.add_argument("--cohort", type=Path, help="optional cohort sample (CSV)")
    parser.add_argument("--format", choices=("text", "json"), default="text")
    args = parser.parse_args(argv)
    try:
        spec = load_spec(args.spec)
        cohort = None if args.cohort is None else load_cohort(args.cohort, spec)
        report = run_preflight(spec, cohort)
    except (OSError, ValueError, OverflowError, csv.Error) as exc:
        print(f"input error: {exc}", file=sys.stderr)
        return 2
    print(report.to_json() if args.format == "json" else report.to_text())
    return report.exit_code


if __name__ == "__main__":
    sys.exit(main())