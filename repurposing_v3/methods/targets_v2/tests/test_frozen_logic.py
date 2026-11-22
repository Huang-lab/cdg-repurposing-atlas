"""The first-program logic must be byte-identical, and its own self-tests must pass (vocabulary, action normalisation, direction matrix, scoring)."""
import ast
import hashlib
import importlib.util
import pathlib
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
CODE = ROOT / "code"
FIRST_PROGRAM_PROTOCOL_AST_SHA256 = "dc9d259998e9e33e7079af6d99be730bc25d80cf51a3898226d4c125ef8a5ec5"   # targets/results/protocol_frozen.sha256 of the first program


def sha256(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def ast_sha(p):
    t = ast.parse(pathlib.Path(p).read_text())
    for node in ast.walk(t):
        if isinstance(node, (ast.Module, ast.FunctionDef, ast.ClassDef, ast.AsyncFunctionDef)) and node.body and \
                isinstance(node.body[0], ast.Expr) and isinstance(getattr(node.body[0], "value", None), ast.Constant) and \
                isinstance(node.body[0].value.value, str):
            node.body = node.body[1:] or [ast.Pass()]
    return hashlib.sha256(ast.dump(t).encode()).hexdigest()


def test_frozen_files_match_the_recorded_copy_hashes():
    lines = [l.split() for l in (ROOT / "FROZEN_FIRST_PROGRAM_CODE.sha256").read_text().splitlines() if l.strip()]
    assert len(lines) == 14
    for digest, name in lines:
        assert sha256(CODE / name) == digest, f"{name} changed after the copy"


def test_frozen_files_equal_the_first_program_originals_when_available():
    orig = ROOT.parent.parent / "targets" / "code"
    if not orig.exists():
        pytest.skip("first-program folder not present")
    for line in (ROOT / "FROZEN_FIRST_PROGRAM_CODE.sha256").read_text().splitlines():
        digest, name = line.split()
        assert sha256(orig / name) == digest


@pytest.mark.skipif(sys.version_info[:2] != (3, 13), reason="ast.dump output is only stable within one Python minor version; the pin is 3.13")
def test_protocol_ast_hash_equals_the_first_program_freeze():
    assert ast_sha(CODE / "protocol.py") == FIRST_PROGRAM_PROTOCOL_AST_SHA256


def test_first_program_selftests_pass():
    import u_boot  # noqa: F401  (paths, shared folder)
    spec = importlib.util.spec_from_file_location("first_program_selftests", CODE / "tests.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    assert mod.run() == "all tests passed"
