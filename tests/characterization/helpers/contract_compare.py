"""Strategies for outputs whose values a sampler chose.

Three stages draw random numbers. RFdiffusion samples a backbone with no seed
set (``modules/rfdiffusion.nf`` passes no ``inference.seed``), ProteinMPNN's
``score_only`` averages over random decoding orders, and Boltz-2 predicts from
``negsteer_num_seeds`` seeds. Every value downstream of those differs between
runs, so the exact strategies in the sibling modules fail on a correct run.

Everything else in the pipeline is a pure function of its inputs. The
strategies here therefore assert what the inputs do fix:

``CSV-SCHEMA`` / ``JSON-SCHEMA``
    The shape of the file matches the committed reference: the same columns
    in the same order with the same kinds, the same keys and types at every
    level, the same identity keys. Values are not compared.
``CSV-EXACT-EXCEPT``
    Exact on every column except the ones named as sampled, which are held to
    the schema only. For a table where one stage's output column is drawn and
    every other column follows from the inputs.
``TEXT-MASKED``
    A text report matches the reference line for line once every number in
    it is masked, so its structure and wording are pinned and its figures are
    not.
``CSV-INVARIANT``
    Every row satisfies a rule the producer guarantees whatever the sampler
    did: a range, an allowed set, a non-null, a uniqueness, a sort order.
``CSV-RECOMPUTED``
    A derived column equals what the pipeline's own function computes from
    the same row. This tests the arithmetic on whatever numbers this run drew.
``PNG-RENDERED``
    A plot decodes, has a figure in it, and is the reference's size.

All of them return :class:`ComparisonResult`, so tests call
``.assert_passed()`` exactly as they do for the exact strategies.
"""
from __future__ import annotations

import math
import re
from collections.abc import Callable, Iterable, Mapping, Sequence
from pathlib import Path

import pandas as pd

from tests.characterization.helpers.result import ComparisonResult

_MAX_DIFFS = 10

_STRATEGY_CSV_SCHEMA = "CSV-SCHEMA"
_STRATEGY_JSON_SCHEMA = "JSON-SCHEMA"
_STRATEGY_CSV_EXACT_EXCEPT = "CSV-EXACT-EXCEPT"
_STRATEGY_TEXT_MASKED = "TEXT-MASKED"
_STRATEGY_INVARIANT = "CSV-INVARIANT"
_STRATEGY_RECOMPUTED = "CSV-RECOMPUTED"
_STRATEGY_PNG_RENDERED = "PNG-RENDERED"

_ROW_COUNT_RULES = ("equal", "any", "nonempty")


# ---------------------------------------------------------------------------
# CSV-SCHEMA
# ---------------------------------------------------------------------------


def compare_csv_schema(
    reference: Path,
    actual: Path,
    *,
    key_columns: Sequence[str] = (),
    row_count: str = "equal",
    text_columns: Iterable[str] = (),
) -> ComparisonResult:
    """Strategy CSV-SCHEMA.

    Passes when, against the reference:

    1. The header is identical, names and order.
    2. Every column has the same kind, numeric or text. A column that is empty
       in either file (every cell null) is compatible with either kind, because
       a stage whose optional input was absent writes an empty column of
       whatever type pandas infers.
    3. The row count obeys ``row_count``: ``"equal"`` (the default),
       ``"nonempty"`` (at least one row), or ``"any"``.
    4. If ``key_columns`` is given, the set of key tuples is identical. Use it
       for the columns that name things, such as ``mpnn_sequence`` or
       ``design``, which the inputs fix even when every value beside them was
       sampled.

    ``text_columns`` names columns to treat as text whatever pandas infers.
    Use it for a column holding a list, such as
    ``steered_mutated_contact_positions``: ``12;45`` reads as text and ``12``
    reads as a number, so its inferred kind depends on how many positions the
    sampler happened to mutate.

    No cell value is compared.
    """
    if row_count not in _ROW_COUNT_RULES:
        raise ValueError(f"row_count must be one of {_ROW_COUNT_RULES}, got {row_count!r}")
    early = _file_check(reference, actual, _STRATEGY_CSV_SCHEMA)
    if early is not None:
        return early
    ref_df = pd.read_csv(reference)
    act_df = pd.read_csv(actual)

    ref_cols = list(ref_df.columns)
    act_cols = list(act_df.columns)
    if ref_cols != act_cols:
        missing = [c for c in ref_cols if c not in act_cols]
        extra = [c for c in act_cols if c not in ref_cols]
        diffs = []
        if missing:
            diffs.append(f"missing from actual: {missing}")
        if extra:
            diffs.append(f"not in reference:    {extra}")
        if not missing and not extra:
            diffs.append(f"reference order: {ref_cols}")
            diffs.append(f"actual order:    {act_cols}")
        return _fail(reference, actual, _STRATEGY_CSV_SCHEMA, "header mismatch", diffs)

    as_text = set(text_columns)
    unknown = as_text - set(ref_cols)
    if unknown:
        raise ValueError(f"text_columns not in the file: {sorted(unknown)}")
    diffs: list[str] = []
    for col in ref_cols:
        if col in as_text:
            continue
        rk = _column_kind(ref_df[col])
        ak = _column_kind(act_df[col])
        if "empty" in (rk, ak):
            continue
        if rk != ak:
            diffs.append(f"column {col!r}: reference is {rk}, actual is {ak}")
    if diffs:
        return _fail(reference, actual, _STRATEGY_CSV_SCHEMA, "column kind mismatch", diffs)

    if row_count == "equal" and len(ref_df) != len(act_df):
        return _fail(
            reference, actual, _STRATEGY_CSV_SCHEMA,
            f"row count mismatch: reference={len(ref_df)} actual={len(act_df)}",
        )
    if row_count == "nonempty" and len(act_df) == 0:
        return _fail(reference, actual, _STRATEGY_CSV_SCHEMA, "actual has no rows")

    if key_columns:
        absent = [c for c in key_columns if c not in ref_cols]
        if absent:
            raise ValueError(f"key_columns not in the file: {absent}")
        ref_keys = _key_set(ref_df, key_columns)
        act_keys = _key_set(act_df, key_columns)
        if ref_keys != act_keys:
            diffs = []
            for k in sorted(ref_keys - act_keys, key=repr)[:_MAX_DIFFS]:
                diffs.append(f"key in reference only: {k!r}")
            for k in sorted(act_keys - ref_keys, key=repr)[: _MAX_DIFFS - len(diffs)]:
                diffs.append(f"key in actual only:    {k!r}")
            return _fail(
                reference, actual, _STRATEGY_CSV_SCHEMA,
                f"key set mismatch on {list(key_columns)}", diffs,
            )

    return _pass(reference, actual, _STRATEGY_CSV_SCHEMA)


def _column_kind(series: pd.Series) -> str:
    if series.isna().all():
        return "empty"
    if pd.api.types.is_bool_dtype(series):
        return "bool"
    if pd.api.types.is_numeric_dtype(series):
        return "numeric"
    return "text"


def _key_set(df: pd.DataFrame, key_columns: Sequence[str]) -> set[tuple]:
    return {tuple(_normal_key(v) for v in row) for row in df[list(key_columns)].itertuples(index=False)}


def _normal_key(value):
    # A key read as 3 in one file and 3.0 in the other names the same thing;
    # pandas picks float as soon as a column has a single null.
    if isinstance(value, float) and not math.isnan(value) and value.is_integer():
        return int(value)
    if isinstance(value, float) and math.isnan(value):
        return None
    return value


# ---------------------------------------------------------------------------
# CSV-EXACT-EXCEPT
# ---------------------------------------------------------------------------


def compare_csv_exact_except(
    reference: Path,
    actual: Path,
    *,
    sampled_columns: Sequence[str],
    abs_tol: float = 1e-6,
    rel_tol: float = 1e-9,
) -> ComparisonResult:
    """Strategy CSV-EXACT-EXCEPT.

    CSV-SCHEMA on the whole file, then CSV-EXACT on every column not named in
    ``sampled_columns``, with the same row order and tolerances as CSV-EXACT.

    ``scored_metadata.csv`` is the case it was written for. ProteinMPNN's
    sequences, the QC columns and the identity columns are reproducible;
    ``design_region_score`` comes from ``score_only``, which averages over
    random decoding orders and moved by about 1% between two runs. Exempting
    that one column keeps every other cell pinned.
    """
    from tests.characterization.helpers.csv_compare import _compare_dataframes

    schema = compare_csv_schema(reference, actual)
    if not schema.passed:
        schema.strategy = _STRATEGY_CSV_EXACT_EXCEPT
        return schema
    ref_df = pd.read_csv(reference)
    absent = [c for c in sampled_columns if c not in ref_df.columns]
    if absent:
        raise ValueError(f"sampled_columns not in the file: {absent}")
    act_df = pd.read_csv(actual)
    keep = [c for c in ref_df.columns if c not in set(sampled_columns)]
    return _compare_dataframes(
        ref_df[keep], act_df[keep],
        reference=reference, actual=actual, strategy=_STRATEGY_CSV_EXACT_EXCEPT,
        abs_tol=abs_tol, rel_tol=rel_tol, string_columns=None,
    )


# ---------------------------------------------------------------------------
# JSON-SCHEMA
# ---------------------------------------------------------------------------


def compare_json_schema(
    reference: Path,
    actual: Path,
    *,
    map_paths: Iterable[str] = (),
) -> ComparisonResult:
    """Strategy JSON-SCHEMA.

    Passes when the two documents have the same shape. Values are not compared.

    **Records** are pinned exactly: an object that is not inside a list or a
    map must have the same keys in both files. That is where a renamed or
    dropped field shows up, such as ``plan.json`` gaining
    ``boltz_constraints_block`` when the engine changed.

    **Collections** are pinned by type only. A list's elements, and a map's
    values, come from the sampler: how many there are is sampled, and so is
    which optional fields each one carries. A candidate in ``passing.json``
    carries ``reversion_verdict`` only if it was reverted. So inside a
    collection, a key present on both sides must have the same type, and a
    key present on one side only is not reported.

    ``map_paths`` names the objects whose keys are data rather than field
    names, such as ``reversion_results.json``, keyed by sampled design IDs.
    Each such object is treated as a collection of its values. Paths use the
    same notation as the differences this reports: ``""`` is the root, a key
    is ``a.b``, a list element is ``a[]``, and the values of a map are
    ``a.{}``. So ``map_paths=("", "{}")`` declares a map of maps.

    Leaf types: integers and floats are one type, ``number``, because a
    sampled value can land on a whole number. Booleans are distinct from
    numbers. ``null`` is compatible with any type, because an optional metric
    that was not computed is written as null, and so is an empty list.
    """
    early = _file_check(reference, actual, _STRATEGY_JSON_SCHEMA)
    if early is not None:
        return early
    import json

    maps = {"" if m == "<root>" else m for m in map_paths}
    ref = _shape(json.loads(Path(reference).read_text()), "", maps)
    act = _shape(json.loads(Path(actual).read_text()), "", maps)
    diffs = _diff_shape(ref, act, "", in_collection=False)
    if diffs:
        return _fail(
            reference, actual, _STRATEGY_JSON_SCHEMA,
            f"{min(len(diffs), _MAX_DIFFS)}{'+' if len(diffs) > _MAX_DIFFS else ''} shape difference(s)",
            diffs[:_MAX_DIFFS],
        )
    return _pass(reference, actual, _STRATEGY_JSON_SCHEMA)


# A shape is one of: "number" | "string" | "bool" | "null"
# | ("object", {key: shape}) | ("list", shape | None) | ("map", shape | None)
# | ("mixed", (repr, ...)). A collection with no elements has shape None.


def _shape(value, path: str, maps: set[str]):
    if isinstance(value, bool):
        return "bool"
    if isinstance(value, (int, float)):
        return "number"
    if isinstance(value, str):
        return "string"
    if value is None:
        return "null"
    if isinstance(value, dict):
        if path in maps:
            child = _join(path, "{}")
            element = None
            for v in value.values():
                element = _merge_shape(element, _shape(v, child, maps))
            return ("map", element)
        return ("object", {k: _shape(v, _join(path, k), maps) for k, v in value.items()})
    if isinstance(value, list):
        child = f"{path}[]"
        element = None
        for item in value:
            element = _merge_shape(element, _shape(item, child, maps))
        return ("list", element)
    return type(value).__name__


def _merge_shape(a, b):
    """Union of two shapes, for the elements of one collection."""
    if a is None:
        return b
    if b is None:
        return a
    if a == "null":
        return b
    if b == "null":
        return a
    if isinstance(a, tuple) and isinstance(b, tuple) and a[0] == b[0] == "object":
        keys = dict(a[1])
        for k, v in b[1].items():
            keys[k] = _merge_shape(keys.get(k), v)
        return ("object", keys)
    if isinstance(a, tuple) and isinstance(b, tuple) and a[0] == b[0] and a[0] in ("list", "map"):
        return (a[0], _merge_shape(a[1], b[1]))
    if a == b:
        return a
    # Two genuinely different element types in one collection. Keep both visible.
    return ("mixed", tuple(sorted({repr(a), repr(b)})))


def _describe(shape) -> str:
    if isinstance(shape, tuple):
        return shape[0]
    return str(shape)


def _diff_shape(ref, act, path: str, *, in_collection: bool) -> list[str]:
    here = path or "<root>"
    # An empty collection or a null on either side carries no shape to contradict.
    if ref is None or act is None or ref == "null" or act == "null":
        return []
    if isinstance(ref, tuple) and isinstance(act, tuple) and ref[0] == act[0] == "object":
        out = []
        rk, ak = ref[1], act[1]
        if not in_collection:
            for k in sorted(set(rk) - set(ak)):
                out.append(f"{_join(path, k)}: missing in actual")
            for k in sorted(set(ak) - set(rk)):
                out.append(f"{_join(path, k)}: unexpected in actual")
        for k in sorted(set(rk) & set(ak)):
            out.extend(_diff_shape(rk[k], ak[k], _join(path, k), in_collection=in_collection))
        return out
    if isinstance(ref, tuple) and isinstance(act, tuple) and ref[0] == act[0] == "list":
        return _diff_shape(ref[1], act[1], f"{path}[]", in_collection=True)
    if isinstance(ref, tuple) and isinstance(act, tuple) and ref[0] == act[0] == "map":
        return _diff_shape(ref[1], act[1], _join(path, "{}"), in_collection=True)
    if ref != act:
        return [f"{here}: reference is {_describe(ref)}, actual is {_describe(act)}"]
    return []


def _join(parent: str, key) -> str:
    return f"{parent}.{key}" if parent else str(key)


# ---------------------------------------------------------------------------
# TEXT-MASKED
# ---------------------------------------------------------------------------

# A number standing on its own: not part of an identifier such as design_42 or
# seq_0, and not a fragment of a longer token. Covers signs, decimals,
# exponents, percentages, and the nan/inf spellings Python and pandas print.
_NUMBER = re.compile(
    r"(?<![A-Za-z0-9_.])"
    r"(?:[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?|[-+]?(?:nan|inf|NaN|Inf))"
    r"(?![A-Za-z0-9_])"
)
_MASK = "<N>"


def mask_numbers(line: str) -> str:
    """Replace every free-standing number in ``line`` with ``<N>``."""
    return _NUMBER.sub(_MASK, line)


def compare_text_masked(
    reference: Path,
    actual: Path,
    *,
    path_normalizer: Callable[[str], str] | None = None,
    line_count: str = "equal",
) -> ComparisonResult:
    """Strategy TEXT-MASKED.

    Both files are read line by line, every free-standing number is replaced
    with ``<N>``, and the results must match. An identifier that contains
    digits, such as ``design_42_seq_0``, is left alone, so which designs a
    report names is still pinned.

    ``line_count="equal"`` (the default) compares line for line.
    ``line_count="any"`` compares the *set* of distinct masked lines instead,
    for reports with one line per sampled item, where how many items there
    were is a value but what each line says is not.

    ``path_normalizer``, if given, is applied to each line before masking.
    """
    if line_count not in ("equal", "any"):
        raise ValueError(f"line_count must be 'equal' or 'any', got {line_count!r}")
    early = _file_check(reference, actual, _STRATEGY_TEXT_MASKED)
    if early is not None:
        return early

    def load(p: Path) -> list[str]:
        lines = Path(p).read_text().splitlines()
        if path_normalizer is not None:
            lines = [path_normalizer(x) for x in lines]
        return [mask_numbers(x).rstrip() for x in lines]

    ref_lines = load(reference)
    act_lines = load(actual)

    if line_count == "any":
        ref_set, act_set = set(ref_lines), set(act_lines)
        if ref_set == act_set:
            return _pass(reference, actual, _STRATEGY_TEXT_MASKED)
        diffs = [f"reference only: {x!r}" for x in sorted(ref_set - act_set)]
        diffs += [f"actual only:    {x!r}" for x in sorted(act_set - ref_set)]
        return _fail(
            reference, actual, _STRATEGY_TEXT_MASKED,
            "distinct masked lines differ", diffs[:_MAX_DIFFS],
        )

    if len(ref_lines) != len(act_lines):
        return _fail(
            reference, actual, _STRATEGY_TEXT_MASKED,
            f"line count mismatch: reference={len(ref_lines)} actual={len(act_lines)}",
        )
    diffs = []
    for i, (r, a) in enumerate(zip(ref_lines, act_lines), start=1):
        if r != a:
            diffs.append(f"line {i}: reference={r!r} actual={a!r}")
            if len(diffs) >= _MAX_DIFFS:
                break
    if diffs:
        return _fail(
            reference, actual, _STRATEGY_TEXT_MASKED,
            f"{len(diffs)}{'+' if len(diffs) >= _MAX_DIFFS else ''} line mismatch(es)", diffs,
        )
    return _pass(reference, actual, _STRATEGY_TEXT_MASKED)


# ---------------------------------------------------------------------------
# CSV-INVARIANT
# ---------------------------------------------------------------------------


def check_csv_invariants(
    actual: Path,
    *,
    ranges: Mapping[str, tuple[float | None, float | None]] | None = None,
    allowed: Mapping[str, Iterable] | None = None,
    not_null: Iterable[str] = (),
    unique: Iterable[str | Sequence[str]] = (),
    sorted_by: Sequence[tuple[str, bool]] | None = None,
    row_count: str = "any",
) -> ComparisonResult:
    """Strategy CSV-INVARIANT.

    Checks rules a producer guarantees whatever values it was given.

    ``ranges``
        ``{column: (low, high)}``, inclusive. Either bound may be ``None``.
        Null cells are skipped; use ``not_null`` to forbid them.
    ``allowed``
        ``{column: values}``. Every non-null cell is one of ``values``.
    ``not_null``
        Columns with no null cell.
    ``unique``
        Columns, or tuples of columns, whose values never repeat.
    ``sorted_by``
        ``[(column, ascending), ...]``. The file is already in this order, as
        a ranked table must be. Ties on an earlier key are broken by the next.
    ``row_count``
        ``"any"`` (the default) or ``"nonempty"``.

    Every rule must name a column the file has; a rule on a missing column is
    a failure, not a skip, because a renamed column would otherwise switch the
    check off without anyone noticing.
    """
    if row_count not in ("any", "nonempty"):
        raise ValueError(f"row_count must be 'any' or 'nonempty', got {row_count!r}")
    if not Path(actual).exists():
        return _fail(actual, actual, _STRATEGY_INVARIANT, f"actual file not found: {actual}")
    df = pd.read_csv(actual)
    diffs: list[str] = []

    if row_count == "nonempty" and len(df) == 0:
        return _fail(actual, actual, _STRATEGY_INVARIANT, "actual has no rows")

    def need(col: str) -> bool:
        if col not in df.columns:
            diffs.append(f"rule names column {col!r}, which the file does not have")
            return False
        return True

    for col, (lo, hi) in (ranges or {}).items():
        if not need(col):
            continue
        values = pd.to_numeric(df[col], errors="coerce")
        bad_type = df[col].notna() & values.isna()
        for i in df.index[bad_type][:3]:
            diffs.append(f"row {i}, column {col!r}: {df.at[i, col]!r} is not a number")
        for i, v in values.items():
            if pd.isna(v):
                continue
            if (lo is not None and v < lo) or (hi is not None and v > hi):
                diffs.append(f"row {i}, column {col!r}: {v!r} outside [{lo}, {hi}]")
                if len(diffs) >= _MAX_DIFFS:
                    break

    for col, values in (allowed or {}).items():
        if not need(col):
            continue
        ok = set(values)
        for i, v in df[col].items():
            if pd.isna(v):
                continue
            if v not in ok:
                diffs.append(f"row {i}, column {col!r}: {v!r} not in {sorted(ok, key=repr)}")
                if len(diffs) >= _MAX_DIFFS:
                    break

    for col in not_null:
        if not need(col):
            continue
        for i in df.index[df[col].isna()][:3]:
            diffs.append(f"row {i}, column {col!r}: null")

    for spec in unique:
        cols = [spec] if isinstance(spec, str) else list(spec)
        if not all(need(c) for c in cols):
            continue
        dup = df.duplicated(subset=cols, keep=False)
        if dup.any():
            shown = df.loc[dup, cols].drop_duplicates().head(3).to_dict("records")
            diffs.append(f"{cols} repeats: {shown}")

    if sorted_by:
        cols = [c for c, _ in sorted_by]
        if all(need(c) for c in cols):
            expected = df.sort_values(
                by=cols, ascending=[a for _, a in sorted_by], kind="mergesort",
                na_position="last",
            )
            if list(expected.index) != list(df.index):
                first = next(
                    i for i, (a, b) in enumerate(zip(df.index, expected.index)) if a != b
                )
                diffs.append(
                    f"not sorted by {list(sorted_by)}: first out of place at row {first}"
                )

    if diffs:
        return _fail(
            actual, actual, _STRATEGY_INVARIANT,
            f"{min(len(diffs), _MAX_DIFFS)}{'+' if len(diffs) > _MAX_DIFFS else ''} violation(s)",
            diffs[:_MAX_DIFFS],
        )
    return _pass(actual, actual, _STRATEGY_INVARIANT)


# ---------------------------------------------------------------------------
# CSV-RECOMPUTED
# ---------------------------------------------------------------------------


def check_csv_recomputed(
    actual: Path,
    *,
    column: str,
    recompute: Callable[[Mapping], object],
    abs_tol: float = 1e-6,
    rel_tol: float = 1e-9,
    where: Callable[[Mapping], bool] | None = None,
) -> ComparisonResult:
    """Strategy CSV-RECOMPUTED.

    For every row, ``recompute(row)`` must equal the value the pipeline wrote
    in ``column``. ``recompute`` should call the same function in ``bin/`` that
    produced the column, so what is tested is the producer's arithmetic on the
    numbers this run actually drew.

    ``row`` is a mapping from column name to cell value, with nulls as
    ``None``. Numbers are compared within ``abs_tol + rel_tol * |expected|``;
    anything else by equality, after both sides are reduced to ``None`` when
    null. ``where``, if given, limits the check to rows it returns true for.
    """
    if not Path(actual).exists():
        return _fail(actual, actual, _STRATEGY_RECOMPUTED, f"actual file not found: {actual}")
    df = pd.read_csv(actual)
    if column not in df.columns:
        return _fail(
            actual, actual, _STRATEGY_RECOMPUTED,
            f"column {column!r} is not in the file",
        )
    diffs: list[str] = []
    checked = 0
    for i, raw in enumerate(df.to_dict("records")):
        row = {k: (None if _is_null(v) else v) for k, v in raw.items()}
        if where is not None and not where(row):
            continue
        checked += 1
        expected = recompute(row)
        got = row[column]
        if not _same_value(expected, got, abs_tol, rel_tol):
            diffs.append(f"row {i}, column {column!r}: wrote {got!r}, recomputed {expected!r}")
            if len(diffs) >= _MAX_DIFFS:
                break
    if diffs:
        return _fail(
            actual, actual, _STRATEGY_RECOMPUTED,
            f"{len(diffs)}{'+' if len(diffs) >= _MAX_DIFFS else ''} row(s) disagree", diffs,
        )
    return _pass(actual, actual, _STRATEGY_RECOMPUTED, message=f"{checked} row(s) recomputed")


def _is_null(v) -> bool:
    try:
        return bool(pd.isna(v))
    except (TypeError, ValueError):
        return False


def _same_value(expected, got, abs_tol: float, rel_tol: float) -> bool:
    expected = None if _is_null(expected) else expected
    got = None if _is_null(got) else got
    if expected is None or got is None:
        return expected is got
    if isinstance(expected, bool) or isinstance(got, bool):
        return bool(expected) == bool(got)
    try:
        e, g = float(expected), float(got)
    except (TypeError, ValueError):
        return str(expected) == str(got)
    if math.isinf(e) or math.isinf(g):
        return e == g
    return abs(e - g) <= abs_tol + rel_tol * abs(e)


# ---------------------------------------------------------------------------
# PNG-RENDERED
# ---------------------------------------------------------------------------


def compare_png_rendered(
    reference: Path,
    actual: Path,
    *,
    size_tolerance_pct: float = 0.0,
) -> ComparisonResult:
    """Strategy PNG-RENDERED.

    For a plot of sampled values, where SSIM against the reference measures
    the sampler rather than the plotting code. Passes when the actual PNG:

    1. exists, is non-empty, and decodes;
    2. has a figure in it, meaning more than one distinct colour, because a
       plot script that failed half way still leaves a blank canvas on disk;
    3. has the reference's pixel dimensions, within ``size_tolerance_pct`` on
       each axis. The default is exact, which holds for a fixed ``figsize``
       and ``dpi``. Raise it for a figure saved with ``bbox_inches="tight"``,
       whose size follows the length of its labels.
    """
    from PIL import Image, UnidentifiedImageError

    from tests.characterization.helpers.png_compare import count_distinct_colours

    early = _file_check(reference, actual, _STRATEGY_PNG_RENDERED)
    if early is not None:
        return early
    if Path(actual).stat().st_size == 0:
        return _fail(reference, actual, _STRATEGY_PNG_RENDERED, "actual file is empty")
    try:
        with Image.open(reference) as r:
            ref_size = r.size
        with Image.open(actual) as a:
            a.verify()
        with Image.open(actual) as a:
            act_size = a.size
    except (UnidentifiedImageError, OSError) as exc:
        return _fail(reference, actual, _STRATEGY_PNG_RENDERED, f"does not decode: {exc}")

    if count_distinct_colours(actual) <= 1:
        return _fail(reference, actual, _STRATEGY_PNG_RENDERED, "blank: a single colour")

    for axis, rv, av in (("width", ref_size[0], act_size[0]), ("height", ref_size[1], act_size[1])):
        pct = abs(rv - av) / rv * 100.0 if rv else 0.0
        if pct > size_tolerance_pct:
            return _fail(
                reference, actual, _STRATEGY_PNG_RENDERED,
                f"{axis} differs by {pct:.1f}% (tolerance {size_tolerance_pct}%)",
                [f"reference size: {ref_size}", f"actual size:    {act_size}"],
            )
    return _pass(reference, actual, _STRATEGY_PNG_RENDERED)


# ---------------------------------------------------------------------------
# shared
# ---------------------------------------------------------------------------


def _file_check(reference: Path, actual: Path, strategy: str) -> ComparisonResult | None:
    if not Path(reference).exists():
        return _fail(reference, actual, strategy, f"reference file not found: {reference}")
    if not Path(actual).exists():
        return _fail(reference, actual, strategy, f"actual file not found: {actual}")
    return None


def _fail(reference, actual, strategy, message, differences=None) -> ComparisonResult:
    return ComparisonResult(
        passed=False, reference=reference, actual=actual, strategy=strategy,
        message=message, differences=list(differences or []),
    )


def _pass(reference, actual, strategy, message: str = "") -> ComparisonResult:
    return ComparisonResult(
        passed=True, reference=reference, actual=actual, strategy=strategy, message=message,
    )
