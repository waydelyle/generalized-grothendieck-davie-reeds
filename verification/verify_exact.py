#!/usr/bin/env python3
"""
Exact zero-float rational verifier for generalized Grothendieck lower bounds K_G(d -> n).

Uses only Python standard library fractions.Fraction and exact integer arithmetic (no floats,
no pi, no external packages). Covers:
  1. Direct exact polynomial verification of K_G(4 -> 2) >= 12125289/10520000 at rho = 4/11.
  2. Dual concavity-bracket and closed-form verification of all 49 rows in data/certificate.json
     with even d, even n, and d <= 100.
  3. Strict raw-byte UTF-8 LF-only decoding, strict JSON/CSV parsing, closed-schema validation
     of data/certificate.json (all 137 rows), data/comparison.csv, .zenodo.json (with ORCID
     ISO 7064 MOD 11-2 checksum), README.md, and paper/proof.md.
"""

from __future__ import annotations

import argparse
import copy
import csv
from fractions import Fraction as F
import hashlib
import io
import json
import math
from math import comb, factorial
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
from typing import Any, Dict, List, Sequence, Tuple


FORBIDDEN_TEXT_CHARS = (
    "\x00",
    "\r",
    "\x0b",
    "\x0c",
    "\x1c",
    "\x1d",
    "\x1e",
    "\x85",
    "\u2028",
    "\u2029",
)
FRAC_STR_RE = re.compile(r"^[1-9][0-9]*/[1-9][0-9]*$", re.ASCII)
DEC_STR_RE = re.compile(r"^(?:0|[1-9][0-9]*)\.[0-9]+$", re.ASCII)
POS_INT_RE = re.compile(r"^[1-9][0-9]*$", re.ASCII)
ORCID_ASCII_RE = re.compile(r"^[0-9]{4}-[0-9]{4}-[0-9]{4}-[0-9]{3}[0-9X]$", re.ASCII)

EXPECTED_ROW_KEYS = frozenset({"d", "n", "rho", "lam", "c", "bound", "claim"})
EXPECTED_CERT_COUNT = 137
EXPECTED_EVEN_COUNT = 49
EXPECTED_CSV_HEADER = [
    "d",
    "n",
    "new_certified",
    "closed_form",
    "best_prior_rigorous",
    "prior_source",
    "prior_numeric",
    "outcome",
]

EXPECTED_ZENODO_KEYS = frozenset(
    {"title", "upload_type", "description", "creators", "license", "keywords"}
)
EXPECTED_CREATOR_KEYS = frozenset({"name", "affiliation", "orcid"})
EXPECTED_ZENODO_TITLE = (
    "Closed-Form Davie-Reeds Lower Bounds for Generalized Grothendieck Constants "
    "K_G(d -> n) and Quaternionic Grothendieck Constant K_G^H >= 1.17839"
)
EXPECTED_ZENODO_DESCRIPTION = (
    "Closed-form Davie-Reeds lower bounds for generalized Grothendieck constants "
    "K_G(d -> n) resolving Jop Briet's 2011 open problem, beating 135/137 prior "
    "rigorous records and establishing K_G^H >= 1.17839 (closing 54.9% of the "
    "remaining Friedland-Lai-Lim gap), with exact zero-float rational and "
    "65-digit interval-arithmetic verifiers."
)
EXPECTED_ZENODO_KEYWORDS = [
    "Grothendieck constant",
    "quaternionic Grothendieck constant",
    "Davie-Reeds bound",
    "Bell inequalities",
    "quantum nonlocality",
]
EXPECTED_CREATOR_NAME = "Lyle, Wayde"
EXPECTED_CREATOR_AFFILIATION = "Independent (Isle of Man)"
EXPECTED_ORCID = "0009-0002-3379-4540"

EXPECTED_CERT_SHA256 = "21153675175c43a5d37448054bba367ed8f11fabcca31ffce63e1b22941637b9"
EXPECTED_CSV_SHA256 = "46665c94de0bb0c729fece26202420baa71227ac42332adc0ce457c958ec02a5"
EXPECTED_README_SHA256 = "0f32a8c2b50fedd26c6b272e1c2c09667b32fd35296188aa8d3bf03fd9ba3395"
EXPECTED_PROOF_SHA256 = "0d3ffdaafd38afcbad6f3175b8e8247ad59eab72de6ca86a7f10e034e2fc4bba"


def _require(condition: bool, message: str) -> None:
    """Always-on runtime invariant guard (never stripped under -O or -OO)."""
    if not condition:
        raise ValueError(message)


def python_flag_args() -> List[str]:
    """Propagate -B and -O/-OO flags to verification subprocesses."""
    flags: List[str] = []
    if sys.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.optimize == 1:
        flags.append("-O")
    elif sys.flags.optimize >= 2:
        flags.append("-OO")
    return flags


def _check_clean_string(text: str, source: str, *, allow_newline: bool) -> None:
    _require(type(text) is str, f"{source}: expected str, got {type(text).__name__}")
    for ch in FORBIDDEN_TEXT_CHARS:
        if ch in text:
            raise ValueError(f"{source}: forbidden control or line-break character {ch!r}")
    if not allow_newline and "\n" in text:
        raise ValueError(f"{source}: unexpected newline in single-line string")
    for idx, ch in enumerate(text):
        code = ord(ch)
        if 0xD800 <= code <= 0xDFFF:
            raise ValueError(f"{source}: unpaired UTF-16 surrogate U+{code:04X} at index {idx}")


def read_utf8_lf_text(path: Path, *, require_trailing_lf: bool = True) -> str:
    """Read a strict UTF-8 LF-only text file without BOM, NUL, or non-LF line breaks."""
    _require(path.is_file(), f"{path}: required file does not exist")
    raw = path.read_bytes()
    _require(not raw.startswith(b"\xef\xbb\xbf"), f"{path}: unexpected UTF-8 BOM")
    try:
        text = raw.decode("utf-8", errors="strict")
    except UnicodeDecodeError as exc:
        raise ValueError(f"{path}: invalid UTF-8 bytes: {exc}") from exc
    _check_clean_string(text, str(path), allow_newline=True)
    _require(len(text) > 0, f"{path}: file must not be empty")
    if require_trailing_lf:
        _require(text.endswith("\n"), f"{path}: missing trailing LF newline")
    return text


def write_utf8_lf_text(path: Path, text: str, *, require_trailing_lf: bool = True) -> None:
    _check_clean_string(text, str(path), allow_newline=True)
    if require_trailing_lf:
        _require(text.endswith("\n"), f"{path}: text must end with LF")
    path.write_bytes(text.encode("utf-8", errors="strict"))


def sha256_file(path: Path) -> str:
    _require(path.is_file(), f"{path}: file does not exist")
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _strict_json_constant(token: str, source: str) -> Any:
    raise ValueError(f"{source}: invalid JSON constant {token!r}")


def _strict_json_float(token: str, source: str) -> float:
    val = float(token)
    _require(math.isfinite(val), f"{source}: non-finite float overflow {token!r}")
    if val == 0.0:
        _require(
            math.copysign(1.0, val) > 0.0,
            f"{source}: negative zero float not allowed: {token!r}",
        )
        mantissa = token.lower().split("e", 1)[0].lstrip("+")
        _require(
            all(ch in "0." for ch in mantissa),
            f"{source}: float underflow to 0.0 not allowed: {token!r}",
        )
    return val


def _strict_json_int(token: str, source: str) -> int:
    _require(token != "-0", f"{source}: negative zero integer not allowed: {token!r}")
    return int(token)


def _strict_json_object_pairs(pairs: List[Tuple[str, Any]], source: str) -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    for key, val in pairs:
        _check_clean_string(key, f"{source} key", allow_newline=False)
        _require(key not in out, f"{source}: duplicate JSON key {key!r}")
        out[key] = val
    return out


def _validate_json_tree(value: Any, source: str) -> None:
    if value is None or type(value) is bool or type(value) is int:
        return
    if type(value) is float:
        _require(math.isfinite(value), f"{source}: non-finite float in JSON tree")
        _require(
            not (value == 0.0 and math.copysign(1.0, value) < 0.0),
            f"{source}: negative zero float in JSON tree",
        )
        return
    if type(value) is str:
        _check_clean_string(value, source, allow_newline=False)
        return
    if type(value) is list:
        for idx, item in enumerate(value):
            _validate_json_tree(item, f"{source}[{idx}]")
        return
    if type(value) is dict:
        for key, item in value.items():
            _check_clean_string(key, f"{source} key", allow_newline=False)
            _validate_json_tree(item, f"{source}.{key}")
        return
    raise ValueError(f"{source}: unsupported JSON value type {type(value).__name__}")


def parse_strict_json_text(
    raw: str, source: str = "<json>", *, require_trailing_lf: bool = True
) -> Any:
    """Parse JSON with strict duplicate-key, number, surrogate, and NUL enforcement."""
    _check_clean_string(raw, source, allow_newline=True)
    if require_trailing_lf:
        _require(raw.endswith("\n"), f"{source}: JSON text must end with LF")
    try:
        parsed = json.loads(
            raw,
            parse_constant=lambda tok: _strict_json_constant(tok, source),
            parse_float=lambda tok: _strict_json_float(tok, source),
            parse_int=lambda tok: _strict_json_int(tok, source),
            object_pairs_hook=lambda pairs: _strict_json_object_pairs(pairs, source),
        )
    except json.JSONDecodeError as exc:
        raise ValueError(f"{source}: invalid JSON syntax: {exc}") from exc
    _validate_json_tree(parsed, source)
    return parsed


def load_strict_json(path: Path, *, require_trailing_lf: bool = True) -> Any:
    raw = read_utf8_lf_text(path, require_trailing_lf=require_trailing_lf)
    return parse_strict_json_text(raw, str(path), require_trailing_lf=require_trailing_lf)


def dump_strict_json(obj: Any, source: str = "<json>") -> str:
    _validate_json_tree(obj, source)
    return json.dumps(obj, indent=2, ensure_ascii=False, allow_nan=False) + "\n"


def validate_orcid(orcid: str, source: str = "orcid") -> None:
    """Validate ORCID syntax and ISO 7064 MOD 11-2 checksum."""
    _require(type(orcid) is str, f"{source}: ORCID must be str")
    _require(ORCID_ASCII_RE.match(orcid) is not None, f"{source}: invalid ORCID format {orcid!r}")
    digits = orcid.replace("-", "")
    total = 0
    for ch in digits[:-1]:
        total = (total + int(ch)) * 2
    remainder = total % 11
    result = (12 - remainder) % 11
    expected_check = "X" if result == 10 else str(result)
    _require(
        digits[-1] == expected_check,
        f"{source}: ORCID ISO 7064 MOD 11-2 checksum mismatch for {orcid!r} "
        f"(expected {expected_check!r}, got {digits[-1]!r})",
    )


def validate_zenodo_json(path: Path) -> Dict[str, Any]:
    """Validate .zenodo.json against closed release schema and creator ORCID."""
    data = load_strict_json(path, require_trailing_lf=True)
    _require(type(data) is dict, f"{path}: top-level JSON must be an object")
    _require(
        set(data.keys()) == EXPECTED_ZENODO_KEYS,
        f"{path}: unexpected top-level keys {sorted(data.keys())}",
    )
    _require(
        data["upload_type"] == "dataset",
        f"{path}: expected upload_type 'dataset', got {data['upload_type']!r}",
    )
    _require(
        data["license"] == "MIT",
        f"{path}: expected license 'MIT', got {data['license']!r}",
    )
    _require(
        data["title"] == EXPECTED_ZENODO_TITLE,
        f"{path}: title mismatch with expected release title",
    )
    _require(
        data["description"] == EXPECTED_ZENODO_DESCRIPTION,
        f"{path}: description mismatch with expected release description",
    )

    creators = data["creators"]
    _require(type(creators) is list and len(creators) == 1, f"{path}: expected exactly 1 creator")
    creator = creators[0]
    _require(type(creator) is dict, f"{path}: creator entry must be an object")
    _require(
        set(creator.keys()) == EXPECTED_CREATOR_KEYS,
        f"{path}: unexpected creator keys {sorted(creator.keys())}",
    )
    _require(
        creator["name"] == EXPECTED_CREATOR_NAME,
        f"{path}: unexpected creator name {creator['name']!r}",
    )
    _require(
        creator["affiliation"] == EXPECTED_CREATOR_AFFILIATION,
        f"{path}: unexpected creator affiliation {creator['affiliation']!r}",
    )
    validate_orcid(creator["orcid"], f"{path}.creators[0].orcid")
    _require(
        creator["orcid"] == EXPECTED_ORCID,
        f"{path}: unexpected ORCID {creator['orcid']!r}",
    )

    keywords = data["keywords"]
    _require(
        type(keywords) is list and len(keywords) == len(EXPECTED_ZENODO_KEYWORDS),
        f"{path}: expected {len(EXPECTED_ZENODO_KEYWORDS)} keywords",
    )
    seen_kw: set[str] = set()
    for idx, kw in enumerate(keywords):
        _require(type(kw) is str and len(kw) > 0 and kw == kw.strip(), f"{path}: invalid keyword[{idx}]")
        _require(kw not in seen_kw, f"{path}: duplicate keyword {kw!r}")
        seen_kw.add(kw)
    _require(
        keywords == EXPECTED_ZENODO_KEYWORDS,
        f"{path}: keywords mismatch with expected release keywords",
    )
    return data


def validate_prose_files(repo_root: Path) -> None:
    """Validate UTF-8 LF formatting and exact release digests of README.md and paper/proof.md."""
    for rel, expected_sha in (
        ("README.md", EXPECTED_README_SHA256),
        ("paper/proof.md", EXPECTED_PROOF_SHA256),
    ):
        p = repo_root / rel
        read_utf8_lf_text(p, require_trailing_lf=True)
        actual = sha256_file(p)
        _require(actual == expected_sha, f"{rel}: SHA-256 mismatch ({actual} != {expected_sha})")


def _parse_pos_fraction(token: Any, source: str) -> F:
    _require(type(token) is str, f"{source}: expected rational string, got {type(token).__name__}")
    _require(FRAC_STR_RE.match(token) is not None, f"{source}: non-canonical positive rational {token!r}")
    val = F(token)
    _require(val > 0, f"{source}: rational must be positive, got {val}")
    return val


def _parse_pos_decimal(token: Any, source: str) -> F:
    _require(type(token) is str, f"{source}: expected decimal string, got {type(token).__name__}")
    _require(DEC_STR_RE.match(token) is not None, f"{source}: non-canonical decimal {token!r}")
    val = F(token)
    _require(val > 0, f"{source}: decimal must be positive, got {val}")
    return val


def validate_certificate_row(row: Any, source: str) -> Dict[str, Any]:
    """Validate closed schema and algebraic consistency of one certificate row."""
    _require(type(row) is dict, f"{source}: row must be a JSON object")
    _require(
        set(row.keys()) == EXPECTED_ROW_KEYS,
        f"{source}: unexpected row keys {sorted(row.keys())}",
    )
    d = row["d"]
    n = row["n"]
    _require(type(n) is int and n >= 2, f"{source}: n must be exact int >= 2, got {n!r}")
    if d != "inf":
        _require(type(d) is int and d > n, f"{source}: d must be 'inf' or exact int > n, got {d!r}")

    rho = _parse_pos_fraction(row["rho"], f"{source}.rho")
    lam = _parse_pos_fraction(row["lam"], f"{source}.lam")
    c = _parse_pos_fraction(row["c"], f"{source}.c")
    bound = _parse_pos_decimal(row["bound"], f"{source}.bound")
    claim = _parse_pos_decimal(row["claim"], f"{source}.claim")

    if d != "inf":
        _require(rho < 1, f"{source}: finite-d rho must be < 1, got {rho}")
    _require(lam < 1, f"{source}: lam must be in (0, 1), got {lam}")
    s0 = (4 * lam) / c
    if d != "inf":
        _require(s0 < 1, f"{source}: threshold 4*lam/c must be < 1 for finite d, got {s0}")
    _require(
        abs(s0 - rho) <= F(1, 50_000_000),
        f"{source}: parameter inconsistency |4*lam/c - rho| = {float(abs(s0 - rho)):.3e} > 2e-8",
    )
    _require(
        bound >= claim,
        f"{source}: recorded bound {row['bound']} < claim {row['claim']}",
    )
    return {
        "d": d,
        "n": n,
        "rho": rho,
        "lam": lam,
        "c": c,
        "bound": bound,
        "claim": claim,
    }


def load_and_validate_certificate_rows(
    cert_path: Path, *, require_full_count: bool = True
) -> List[Dict[str, Any]]:
    """Strictly load and schema-validate data/certificate.json."""
    rows = load_strict_json(cert_path, require_trailing_lf=False)
    _require(type(rows) is list and len(rows) > 0, f"{cert_path}: top-level JSON must be non-empty list")
    if require_full_count:
        _require(
            len(rows) == EXPECTED_CERT_COUNT,
            f"{cert_path}: expected {EXPECTED_CERT_COUNT} rows, got {len(rows)}",
        )
    seen_pairs: set[Tuple[Any, int]] = set()
    for idx, row in enumerate(rows):
        parsed = validate_certificate_row(row, f"{cert_path}[{idx}]")
        pair = (parsed["d"], parsed["n"])
        _require(pair not in seen_pairs, f"{cert_path}[{idx}]: duplicate (d, n) pair {pair}")
        seen_pairs.add(pair)
    return rows


def load_and_validate_comparison_csv(
    csv_path: Path, cert_rows: Sequence[Dict[str, Any]]
) -> List[Dict[str, str]]:
    """Strictly parse data/comparison.csv and bind every row 1-to-1 with certificate.json."""
    raw = read_utf8_lf_text(csv_path, require_trailing_lf=True)
    raw_lines = raw[:-1].split("\n")
    try:
        parsed_rows = list(csv.reader(io.StringIO(raw, newline=""), strict=True))
    except csv.Error as exc:
        raise ValueError(f"{csv_path}: CSV parse error: {exc}") from exc
    _require(
        len(parsed_rows) == len(raw_lines),
        f"{csv_path}: embedded newline or blank line ({len(parsed_rows)} rows vs {len(raw_lines)} lines)",
    )
    _require(len(parsed_rows) >= 2, f"{csv_path}: CSV has no data rows")
    header = parsed_rows[0]
    _require(len(set(header)) == len(header), f"{csv_path}: duplicate CSV header column")
    _require(header == EXPECTED_CSV_HEADER, f"{csv_path}: unexpected CSV header {header}")

    data_rows = parsed_rows[1:]
    _require(
        len(data_rows) == len(cert_rows),
        f"{csv_path}: row count {len(data_rows)} != certificate row count {len(cert_rows)}",
    )
    dict_rows: List[Dict[str, str]] = []
    for idx, (cols, crow) in enumerate(zip(data_rows, cert_rows), start=2):
        _require(
            len(cols) == len(EXPECTED_CSV_HEADER),
            f"{csv_path}:{idx}: expected {len(EXPECTED_CSV_HEADER)} columns, got {len(cols)}",
        )
        rec = dict(zip(EXPECTED_CSV_HEADER, cols))
        _require(
            rec["d"] == str(crow["d"]) and rec["n"] == str(crow["n"]),
            f"{csv_path}:{idx}: (d, n)=({rec['d']}, {rec['n']}) != certificate ({crow['d']}, {crow['n']})",
        )
        _require(
            rec["new_certified"] == crow["claim"],
            f"{csv_path}:{idx}: new_certified {rec['new_certified']!r} != certificate claim {crow['claim']!r}",
        )
        _require(
            rec["closed_form"] == crow["bound"],
            f"{csv_path}:{idx}: closed_form {rec['closed_form']!r} != certificate bound {crow['bound']!r}",
        )
        _parse_pos_decimal(rec["best_prior_rigorous"], f"{csv_path}:{idx}.best_prior_rigorous")
        if rec["prior_numeric"] != "":
            _parse_pos_decimal(rec["prior_numeric"], f"{csv_path}:{idx}.prior_numeric")
        _require(len(rec["prior_source"].strip()) > 0, f"{csv_path}:{idx}: empty prior_source")
        _require(len(rec["outcome"].strip()) > 0, f"{csv_path}:{idx}: empty outcome")
        dict_rows.append(rec)

    actual_csv_sha = sha256_file(csv_path)
    _require(
        actual_csv_sha == EXPECTED_CSV_SHA256,
        f"{csv_path}: SHA-256 mismatch ({actual_csv_sha} != {EXPECTED_CSV_SHA256})",
    )
    return dict_rows


def exact_closed_form_even(d: int, n: int, rho: F) -> Tuple[F, F, F, F]:
    """Exact rational evaluation of beta, gamma, lam, and the Davie-Reeds bound for even d, n."""
    _require(
        type(d) is int and type(n) is int and d % 2 == 0 and n % 2 == 0 and 2 <= n < d,
        f"exact_closed_form_even requires even 2 <= n < d, got d={d!r}, n={n!r}",
    )
    _require(isinstance(rho, F) and F(0) < rho < F(1), f"rho must be Fraction in (0, 1), got {rho!r}")
    p, q = n // 2, (d - n) // 2
    norm = F(factorial(p + q - 1), factorial(p - 1) * factorial(q - 1))
    s = rho * rho

    int_t_low = F(0)
    int_r_high = F(0)
    int_1_high = F(0)
    for j in range(q):
        coeff = F((-1) ** j * comb(q - 1, j))
        m = p - 1 + j
        int_t_low += coeff * (s ** (m + 2)) / F(m + 2)
        int_r_high += coeff * F(2, 2 * m + 3) * (F(1) - rho ** (2 * m + 3))
        int_1_high += coeff * (F(1) - s ** (m + 1)) / F(m + 1)

    beta = norm * (int_t_low / rho + int_r_high)
    gamma = norm * (int_t_low / s + int_1_high)
    lam = F(d, 2 * n) * rho * beta
    _require(F(0) < lam < F(1), f"Computed lam={lam} outside (0, 1)")
    denom = F(d, n) * beta * beta + lam * (F(1) - F(2) * gamma)
    _require(denom > 0, f"Computed non-positive denominator {denom}")
    return beta, gamma, lam, (F(1) - lam) / denom


def dual_G_and_deriv_even(d: int, n: int, lam: F, c: F) -> Tuple[F, F]:
    """Exact rational G(c^2) and G'(c^2) for even d > n >= 2."""
    _require(
        type(d) is int and type(n) is int and d % 2 == 0 and n % 2 == 0 and 2 <= n < d,
        f"dual_G_and_deriv_even requires even 2 <= n < d, got d={d!r}, n={n!r}",
    )
    _require(isinstance(lam, F) and F(0) < lam < F(1), f"Invalid lam={lam!r}")
    _require(isinstance(c, F) and c > 0, f"Invalid c={c!r}")
    p, q = n // 2, (d - n) // 2
    norm = F(factorial(p + q - 1), factorial(p - 1) * factorial(q - 1))
    s0 = min(4 * lam / c, F(1))
    a = c * c

    def moment(k2: int, lo: F, hi: F) -> F:
        tot = F(0)
        for j in range(q):
            e = 2 * (p + j) + k2
            tot += (-1) ** j * comb(q - 1, j) * F(2, e) * (hi ** e - lo ** e)
        return norm * tot

    _require(moment(0, F(0), F(1)) == 1, f"Beta density normalization failed for d={d}, n={n}")
    in2 = moment(2, F(0), s0)
    out1 = moment(1, s0, F(1))
    out0 = moment(0, s0, F(1))
    val = a * in2 / (8 * lam) + c * out1 - 2 * lam * out0 - F(n, 4 * d) * a
    der = in2 / (8 * lam) + out1 / (2 * c) - F(n, 4 * d)
    return val, der


def check_row(row: Dict[str, Any]) -> Tuple[bool, F | None]:
    parsed = validate_certificate_row(row, f"row(d={row.get('d')}, n={row.get('n')})")
    d, n = parsed["d"], parsed["n"]
    rho, lam, c, rec_bound, claim = (
        parsed["rho"],
        parsed["lam"],
        parsed["c"],
        parsed["bound"],
        parsed["claim"],
    )
    c1 = c * (1 - F(1, 10**6))
    c2 = c * (1 + F(1, 10**6))
    v1, g1 = dual_G_and_deriv_even(d, n, lam, c1)
    _, g2 = dual_G_and_deriv_even(d, n, lam, c2)
    if not (g1 >= 0 >= g2):
        return False, None
    denom = lam + v1 + g1 * (c2 * c2 - c1 * c1)
    if denom <= 0:
        return False, None
    bound = (1 - lam) / denom
    # Also verify exact closed-form consistency with rho, lam, and recorded 8-decimal bound
    _, _, lam_cf, bound_cf = exact_closed_form_even(d, n, rho)
    if abs(lam_cf - lam) > F(1, 10**8):
        return False, bound
    if abs(bound_cf - rec_bound) > F(2, 10**8) or abs(bound - rec_bound) > F(2, 10**8):
        return False, bound
    return bound >= claim, bound


def verify_repository_exact(
    repo_root: Path,
    cert_path: Path | None = None,
    *,
    verbose: bool = True,
    check_repo_extras: bool = True,
) -> Dict[str, Any]:
    """Run exact rational showcase, 49 even-row proofs, and repo metadata/CSV/prose checks."""
    # 1. Explicit closed-form rational showcase: K_G(4 -> 2) at rho = 4/11
    _, _, _, bound42 = exact_closed_form_even(4, 2, F(4, 11))
    expected_42 = F(12125289, 10520000)
    _require(bound42 == expected_42, f"Showcase mismatch: {bound42} != {expected_42}")
    if verbose:
        print(
            f"Exact showcase K_G(4 -> 2) at rho=4/11: "
            f"{bound42.numerator}/{bound42.denominator} = "
            f"{bound42.numerator * 10**9 // bound42.denominator / 10**9:.9f} PASS"
        )

    cpath = cert_path if cert_path is not None else (repo_root / "data" / "certificate.json")
    all_rows = load_and_validate_certificate_rows(cpath, require_full_count=True)

    rows = [
        r for r in all_rows
        if r["d"] != "inf" and r["d"] <= 100 and r["d"] % 2 == 0 and r["n"] % 2 == 0
    ]
    _require(len(rows) == EXPECTED_EVEN_COUNT, f"Expected {EXPECTED_EVEN_COUNT} even rows, got {len(rows)}")

    bad = 0
    for r in rows:
        ok, bound = check_row(r)
        bad += int(not ok)
        if verbose:
            b_str = (
                "None"
                if bound is None
                else f"{bound.numerator * 10**9 // bound.denominator / 10**9:.9f}"
            )
            print(
                f"d={r['d']:>3} n={r['n']:>2}  exact rational bound {b_str} >= {r['claim']}  "
                f"{'PASS' if ok else 'REJECT'}"
            )
    _require(bad == 0, f"{bad} even-dimension rows failed exact rational verification")

    actual_cert_sha = sha256_file(cpath)
    _require(
        actual_cert_sha == EXPECTED_CERT_SHA256,
        f"{cpath}: certificate SHA-256 mismatch ({actual_cert_sha} != {EXPECTED_CERT_SHA256})",
    )

    csv_rows: List[Dict[str, str]] = []
    zenodo: Dict[str, Any] = {}
    if check_repo_extras:
        csv_rows = load_and_validate_comparison_csv(repo_root / "data" / "comparison.csv", all_rows)
        zenodo = validate_zenodo_json(repo_root / ".zenodo.json")
        validate_prose_files(repo_root)
        if verbose:
            print(
                f"[PASS] Repo metadata/CSV/prose checks OK "
                f"(137 CSV rows, ORCID {zenodo['creators'][0]['orcid']})"
            )

    if verbose:
        print(f"{len(rows)} even-dimension rows verified: ALL PASS")

    return {
        "cert_rows": all_rows,
        "even_count": len(rows),
        "csv_rows": csv_rows,
        "zenodo": zenodo,
    }


def _expect_raises(label: str, fn: Any) -> None:
    try:
        fn()
    except ValueError:
        return
    raise ValueError(f"Selftest failed: {label} unexpectedly succeeded")


def run_selftest(repo_root: Path, cert_path: Path | None = None) -> int:
    """Pre-validate shipped baseline cleanly, then verify hostile mutations fail."""
    print("[SELFTEST] Pre-validating clean shipped baseline...")
    baseline = verify_repository_exact(
        repo_root, cert_path=cert_path, verbose=True, check_repo_extras=True
    )
    cert_rows: List[Dict[str, Any]] = baseline["cert_rows"]

    with tempfile.TemporaryDirectory(prefix="groth_exact_st_") as tmp_str:
        tmp = Path(tmp_str)
        even0 = copy.deepcopy(
            next(r for r in cert_rows if r["d"] == 4 and r["n"] == 2)
        )

        # 1. Mathematical negative controls
        bad_claim = copy.deepcopy(even0)
        bad_claim["claim"] = "1.15260"
        _expect_raises("claim > recorded bound", lambda: check_row(bad_claim))

        bad_both = copy.deepcopy(even0)
        bad_both["bound"] = "1.15260000"
        bad_both["claim"] = "1.15260"
        ok, _ = check_row(bad_both)
        _require(not ok, "Selftest failed: inflated claim+bound unexpectedly passed")

        bad_lam = copy.deepcopy(even0)
        bad_lam["lam"] = "1/2"
        _expect_raises("inconsistent lam", lambda: check_row(bad_lam))

        bad_bound = copy.deepcopy(even0)
        bad_bound["bound"] = "1.15259999"
        ok_b, _ = check_row(bad_bound)
        _require(not ok_b, "Selftest failed: altered bound unexpectedly passed")

        # 2. Strict JSON controls
        _expect_raises("JSON NaN", lambda: parse_strict_json_text('{"a": NaN}\n'))
        _expect_raises("JSON Infinity", lambda: parse_strict_json_text('{"a": Infinity}\n'))
        _expect_raises("JSON overflow", lambda: parse_strict_json_text('{"a": 1e999}\n'))
        _expect_raises("JSON underflow", lambda: parse_strict_json_text('{"a": 1e-400}\n'))
        _expect_raises("JSON -0.0", lambda: parse_strict_json_text('{"a": -0.0}\n'))
        _expect_raises("JSON -0", lambda: parse_strict_json_text('{"a": -0}\n'))
        _expect_raises("JSON dup key", lambda: parse_strict_json_text('{"a": 1, "a": 2}\n'))
        _expect_raises("JSON surrogate", lambda: parse_strict_json_text('{"a": "\\uD800"}\n'))
        _expect_raises("JSON NUL", lambda: parse_strict_json_text('{"a": "\\u0000"}\n'))

        # 3. .zenodo.json controls
        z_base = load_strict_json(repo_root / ".zenodo.json")
        z_bad_orcid = copy.deepcopy(z_base)
        z_bad_orcid["creators"][0]["orcid"] = "0009-0002-3379-4541"
        p_zo = tmp / "z_orcid.json"
        write_utf8_lf_text(p_zo, dump_strict_json(z_bad_orcid))
        _expect_raises("Zenodo bad ORCID", lambda: validate_zenodo_json(p_zo))

        z_bad_title = copy.deepcopy(z_base)
        z_bad_title["title"] = z_bad_title["title"].replace("1.17839", "1.178390", 1)
        p_zt = tmp / "z_title.json"
        write_utf8_lf_text(p_zt, dump_strict_json(z_bad_title))
        _expect_raises("Zenodo altered title", lambda: validate_zenodo_json(p_zt))

        # 4. CSV controls
        csv_raw = read_utf8_lf_text(repo_root / "data" / "comparison.csv")
        p_csv_crlf = tmp / "cmp_crlf.csv"
        p_csv_crlf.write_bytes(csv_raw.replace("\n", "\r\n").encode("utf-8"))
        _expect_raises(
            "CSV CRLF",
            lambda: load_and_validate_comparison_csv(p_csv_crlf, cert_rows),
        )

        p_csv_mut = tmp / "cmp_mut.csv"
        write_utf8_lf_text(p_csv_mut, csv_raw.replace("1.15249", "1.15248", 1))
        _expect_raises(
            "CSV claim mismatch",
            lambda: load_and_validate_comparison_csv(p_csv_mut, cert_rows),
        )

        # 5. Subprocess -B and -O/-OO flag propagation
        cmd = [sys.executable, *python_flag_args(), "-c", "import sys; print(sys.flags.optimize)"]
        proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
        _require(proc.returncode == 0 and proc.stdout.strip() == str(sys.flags.optimize), "Flag propagation failed")

    print("[PASS] ALL VERIFY_EXACT SELFTESTS PASSED.")
    return 0


def _looks_like_repo_root(root: Path) -> bool:
    return (
        (root / "verification").is_dir()
        or (root / ".zenodo.json").is_file()
        or (root / "SHA256SUMS").is_file()
        or (root / "data" / "comparison.csv").is_file()
        or (root / "README.md").is_file()
    )


def resolve_cli_paths(
    script_file: Path,
    repo_root_arg: Path | None,
    cert_path_arg: Path | None,
) -> Tuple[Path, Path, bool]:
    """Resolve (repo_root, cert_path, check_repo_extras) honoring symlinks and case aliases."""
    default_root = script_file.resolve().parent.parent
    if repo_root_arg is not None:
        repo_root = Path(os.path.abspath(repo_root_arg))
        cpath = (
            Path(os.path.abspath(cert_path_arg))
            if cert_path_arg is not None
            else (repo_root / "data" / "certificate.json")
        )
        return repo_root, cpath, True

    if cert_path_arg is not None:
        logical = Path(os.path.abspath(cert_path_arg))
        resolved = cert_path_arg.resolve()
        # Check logical location first (preserves caller repo for outward symlinks & linked data/),
        # then resolved target (catches inward external symlinks pointing into a repo).
        for cand in (logical, resolved):
            if (
                cand.name.lower() == "certificate.json"
                and cand.parent.name.lower() == "data"
                and _looks_like_repo_root(cand.parent.parent)
            ):
                return cand.parent.parent, cand, True
            # Also catch case-only or samefile aliases inside a repository's data/ directory
            cand_root = cand.parent.parent
            canonical_cert = cand_root / "data" / "certificate.json"
            if (
                _looks_like_repo_root(cand_root)
                and canonical_cert.exists()
                and cand.exists()
                and os.path.samefile(cand, canonical_cert)
            ):
                return cand_root, cand, True
        return default_root, resolved, False

    return default_root, default_root / "data" / "certificate.json", True


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Exact zero-float rational verifier for K_G(d -> n)."
    )
    parser.add_argument(
        "cert_path",
        nargs="?",
        type=Path,
        default=None,
        help="Optional path to certificate.json (defaults to <repo-root>/data/certificate.json).",
    )
    parser.add_argument(
        "--repo-root",
        type=Path,
        default=None,
        help="Path to repository root (defaults to parent of verification/).",
    )
    parser.add_argument(
        "--selftest",
        action="store_true",
        help="Pre-validate shipped artifacts cleanly, then run negative-control selftests.",
    )
    args = parser.parse_args(argv)

    repo_root, cpath, check_extras = resolve_cli_paths(
        Path(__file__), args.repo_root, args.cert_path
    )
    if args.selftest:
        return run_selftest(repo_root, cert_path=cpath)
    verify_repository_exact(repo_root, cpath, verbose=True, check_repo_extras=check_extras)
    return 0


if __name__ == "__main__":
    sys.exit(main())
