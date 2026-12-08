"""Generic runner: all test data lives in tests/cases/*.json.
Run from the project root:  python3 -m pytest -v
Subset:                     python3 -m pytest -k variant"""

import json
import config
import re
from pathlib import Path

import pytest

from pipeline import user_inputs as ui

CASES_DIR = Path(__file__).parent / "cases"

VALIDATORS = {
    "variant": ui.validate_variant,
    "n": ui.validate_n,
    "gene": ui.validate_gene,
    "disease": lambda raw: ui.validate_text_field(raw, "Disease name"),
}

PLACEHOLDERS = {
    "MAX_N": config.MAX_N,
    "WARN_N": config.WARN_N,
}

def fill(value):
    """Replace {NAME} or {NAME+k}/{NAME-k} placeholders in strings, recursively
    through lists and dicts. A string that is exactly one placeholder becomes an
    int (where applicable) but strings with other text stay strings."""
    if isinstance(value, str):
        def sub(match):
            name, sign, k = match.group(1), match.group(2), match.group(3)
            base = PLACEHOLDERS[name]
            if sign:
                base = base + int(k) if sign == "+" else base - int(k)
            return str(base)
        return re.sub(r"\{([A-Z_]+)(?:([+-])(\d+))?\}", sub, value)
    if isinstance(value, list):
        return [fill(v) for v in value]
    if isinstance(value, dict):
        return {k: fill(v) for k, v in value.items()}
    return value

def load_cases(filename):
    with open(CASES_DIR / filename, encoding="utf-8") as f:
        return fill(json.load(f))

def resolve(text):
    """'MSG_INDEL' -> the module's message constant; anything else is used
    as a literal substring."""
    return getattr(ui, text) if text.startswith("MSG_") else text

def test_n_boundaries():
    assert ui.validate_n(f" {config.MAX_N} ") == config.MAX_N
    with pytest.raises(ValueError):
        ui.validate_n(str(config.MAX_N + 1))

# Validators
VALIDATOR_CASES = load_cases("validator_cases.json")


@pytest.mark.parametrize(
    "case", VALIDATOR_CASES,
    ids=[f"{c['validator']}:{c['input']!r}" for c in VALIDATOR_CASES])
def test_validator(case):
    fn = VALIDATORS[case["validator"]]
    if "error" in case:
        with pytest.raises(ValueError) as exc:
            fn(case["input"])
        assert resolve(case["error"]) in str(exc.value)
    else:
        assert fn(case["input"]) == case["expect"]


# Command-line layer
CLI_CASES = load_cases("cli_cases.json")


@pytest.mark.parametrize("case", CLI_CASES, ids=[c["id"] for c in CLI_CASES])
def test_cli(case, monkeypatch, capsys):
    stdin = case.get("stdin")      # absent = a prompt would be a failure

    def fake_input(prompt=""):
        if stdin is None:
            raise AssertionError("unexpected confirmation prompt")
        if stdin == "EOF":
            raise EOFError
        return stdin

    monkeypatch.setattr("builtins.input", fake_input)

    expected_exit = case.get("exit", 0)
    if expected_exit == 0:
        result = ui.get_user_inputs(case["argv"])
        for key, value in case.get("result", {}).items():
            assert result[key] == value
    else:
        with pytest.raises(SystemExit) as exc:
            ui.get_user_inputs(case["argv"])
        code = exc.value.code
        if isinstance(code, str):          # sys.exit("message") means status 1
            code = 1
        assert code == expected_exit

    captured = capsys.readouterr()
    for s in case.get("stdout_contains", []):
        assert s in captured.out
    for s in case.get("stdout_excludes", []):
        assert s not in captured.out
    for s in case.get("stderr_contains", []):
        assert resolve(s) in captured.err