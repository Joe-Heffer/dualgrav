"""Automated checks of repository conventions, Lean sync, docs and research rules.

These tests need no network access and run quickly inside pytest. They guard
against silent drift (such as an unimported Lean file, a missing doc page, a
modified archive script, or a broken script CLI) and do not check physics.
"""

import ast
import hashlib
import json
import re
import subprocess
import sys
import tomllib
from pathlib import Path

import pytest

from dualgrav.sample import LONGITUDE_RANGE

ROOT = Path(__file__).resolve().parents[1]
PROVENANCE_KEYS = {
    "created_utc",
    "git_commit",
    "git_uncommitted_changes",
    "random_seed",
    "parameters",
    "versions",
}
ARCHIVE_SHA256 = {
    "README.md": "c18d4d482c273e408ef5887e834c9d48fee153899d542609b92acdc6d44198e7",
    "dual-species-diagnostic-checks.py": (
        "3eb8e2a319505caac7a6d78ce30a32d23e31e35d4862feb7abdff9f618f3ba56"
    ),
    "dual-species-toy-simulation.py": (
        "3a901768d559e07530ebfcab2b8cce2d4b06b9d1f612a651690e87f08ce21454"
    ),
}


def _strip_lean_comments_and_strings(text: str) -> str:
    """Remove Lean line comments, nested block comments and string literals."""
    out: list[str] = []
    i, n = 0, len(text)
    block_depth = 0
    while i < n:
        if block_depth > 0:
            if text.startswith("/-", i):
                block_depth += 1
                i += 2
            elif text.startswith("-/", i):
                block_depth -= 1
                i += 2
            else:
                i += 1
        elif text.startswith("--", i):
            end = text.find("\n", i)
            i = n if end == -1 else end + 1
            out.append("\n")
        elif text.startswith("/-", i):
            block_depth = 1
            i += 2
        elif text[i] == '"':
            i += 1
            while i < n and text[i] != '"':
                i += 2 if text[i] == "\\" else 1
            i += 1
        else:
            out.append(text[i])
            i += 1
    return "".join(out)


def test_lean_root_imports_every_module():
    """Every module under lean/Dualgrav/ must be imported in lean/Dualgrav.lean.

    This ensures axiom-audit in Lean CI covers every proof file.
    """
    root_text = (ROOT / "lean" / "Dualgrav.lean").read_text(encoding="utf-8")
    imported = set(
        re.findall(
            r"^\s*(?:public\s+)?import\s+(Dualgrav\.\w+)", root_text, re.MULTILINE
        )
    )
    modules = {
        f"Dualgrav.{path.stem}" for path in (ROOT / "lean" / "Dualgrav").glob("*.lean")
    }
    assert modules, "expected Lean modules under lean/Dualgrav/"
    assert modules == imported, (
        f"Lean import mismatch: missing={sorted(modules - imported)}, "
        f"extra={sorted(imported - modules)}"
    )


def test_lean_files_have_no_sorry_or_custom_axioms():
    """No Lean file may contain sorry, admit, native_decide or axiom declarations."""
    forbidden = re.compile(r"\b(?:sorry|admit|native_decide|axiom)\b")
    hits = []
    for path in sorted((ROOT / "lean" / "Dualgrav").glob("*.lean")):
        cleaned = _strip_lean_comments_and_strings(path.read_text(encoding="utf-8"))
        hits.extend(
            f"{path.relative_to(ROOT)}: {match.group(0)}"
            for match in forbidden.finditer(cleaned)
        )
    assert hits == []


def test_lean_readme_theorems_exist():
    """Every theorem cited in lean/README.md exists in its Lean module."""
    readme = (ROOT / "lean" / "README.md").read_text(encoding="utf-8")
    modules = {
        path.stem: path.read_text(encoding="utf-8")
        for path in (ROOT / "lean" / "Dualgrav").glob("*.lean")
    }
    missing = []
    for module_name, decl_name in re.findall(r"`Dualgrav\.(\w+)\.(\w+)`", readme):
        source = modules.get(module_name, "")
        if not re.search(
            rf"\b(?:theorem|lemma|def)\s+{re.escape(decl_name)}\b", source
        ):
            missing.append(f"Dualgrav.{module_name}.{decl_name}")
    assert missing == []


def test_every_doc_page_is_in_mkdocs_nav():
    """Every Markdown page under docs/ appears in mkdocs.yml nav, and exists."""
    nav = (ROOT / "mkdocs.yml").read_text(encoding="utf-8")
    listed = set(re.findall(r":\s+([A-Za-z0-9_./-]+\.md)\b", nav))
    actual = {
        path.relative_to(ROOT / "docs").as_posix()
        for path in (ROOT / "docs").rglob("*.md")
    }
    missing_nav = sorted(actual - listed)
    extra_nav = sorted(listed - actual)
    assert not missing_nav, f"pages missing from mkdocs.yml: {missing_nav}"
    assert not extra_nav, f"missing files in mkdocs.yml: {extra_nav}"


def test_every_package_module_is_in_code_reference():
    """Every module in src/dualgrav/ appears in docs/code/reference.md."""
    reference = (ROOT / "docs" / "code" / "reference.md").read_text(encoding="utf-8")
    documented = set(re.findall(r"^:::\s+dualgrav\.(\w+)", reference, re.MULTILINE))
    actual = {
        path.stem
        for path in (ROOT / "src" / "dualgrav").glob("*.py")
        if path.stem != "__init__"
    }
    assert actual == documented, (
        f"code reference mismatch: missing={sorted(actual - documented)}, "
        f"extra={sorted(documented - actual)}"
    )


def test_claims_referenced_files_exist():
    """Backticked repository paths in docs/methods/claims.md exist on disk."""
    text = (ROOT / "docs" / "methods" / "claims.md").read_text(encoding="utf-8")
    missing = []
    for token in re.findall(r"`([^`]+)`", text):
        if token.startswith(("tests/", "lean/", "src/", "scripts/", "docs/")):
            path = token
        elif re.fullmatch(r"test_\w+\.py", token):
            path = f"tests/{token}"
        elif token.endswith(".py") and "/" not in token:
            path = f"src/dualgrav/{token}"
        else:
            continue
        if not (ROOT / path).exists():
            missing.append(path)
    assert missing == []


def test_every_symbolic_test_has_a_contrasting_assertion():
    """Every test in tests/test_symbolic.py must also check a false version."""
    source = (ROOT / "tests" / "test_symbolic.py").read_text(encoding="utf-8")
    tree = ast.parse(source)
    single = [
        node.name
        for node in tree.body
        if isinstance(node, ast.FunctionDef)
        and node.name.startswith("test_")
        and sum(isinstance(child, ast.Assert) for child in ast.walk(node)) < 2
    ]
    assert single == [], f"symbolic tests without a contrasting assertion: {single}"


def test_archive_is_unmodified():
    """Files in archive/ must remain untouched."""
    archive_dir = ROOT / "archive"
    actual = {
        path.name: hashlib.sha256(path.read_bytes()).hexdigest()
        for path in sorted(archive_dir.iterdir())
        if path.is_file()
    }
    assert actual == ARCHIVE_SHA256


def test_development_slice_is_fixed_at_60_to_120():
    """The development slice stays fixed at Galactic longitude 60° to 120°."""
    assert LONGITUDE_RANGE == (60.0, 120.0)
    fetcher = (ROOT / "scripts" / "fetch_development_slice.py").read_text(
        encoding="utf-8"
    )
    assert "from dualgrav.sample import LONGITUDE_RANGE" in fetcher


def test_no_data_or_results_committed_in_git():
    """Only README.md files may be tracked in data/ and results/."""
    if not (ROOT / ".git").exists():
        pytest.skip("not a git checkout")
    result = subprocess.run(
        ["git", "ls-files", "data", "results"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=True,
    )
    tracked = set(result.stdout.splitlines())
    assert tracked == {"data/README.md", "results/README.md"}


def test_committed_image_metadata_has_provenance():
    """Every JSON record under docs/images/ includes the provenance keys."""
    records = sorted((ROOT / "docs" / "images").glob("*.json"))
    assert records, "expected provenance records under docs/images/"
    for path in records:
        data = json.loads(path.read_text(encoding="utf-8"))
        missing_keys = sorted(PROVENANCE_KEYS - data.keys())
        assert not missing_keys, (
            f"{path.relative_to(ROOT)} missing keys: {missing_keys}"
        )


def test_scripts_documented_in_agents_exist():
    """Every scripts/*.py referenced in AGENTS.md exists on disk."""
    agents = (ROOT / "AGENTS.md").read_text(encoding="utf-8")
    referenced = set(re.findall(r"\bscripts/[\w-]+\.py\b", agents))
    assert referenced
    missing = sorted(rel for rel in referenced if not (ROOT / rel).exists())
    assert missing == []


def test_scripts_compile_and_cli_help_works():
    """Every script parses cleanly, and argparse CLIs answer --help with code 0."""
    scripts = sorted((ROOT / "scripts").glob("*.py"))
    assert scripts
    for script in scripts:
        source = script.read_text(encoding="utf-8")
        ast.parse(source, filename=str(script))
        if "argparse" in source:
            run = subprocess.run(
                [sys.executable, str(script), "--help"],
                cwd=ROOT,
                capture_output=True,
                text=True,
                check=False,
            )
            assert run.returncode == 0, (
                f"{script.name} --help failed ({run.returncode}): {run.stderr}"
            )


# Each silenced warning or skipped test, by file. Adding one needs a change
# here, so that it shows up in review. Say why next to the suppression itself.
ALLOWED_SUPPRESSIONS: dict[str, int] = {
    "tests/test_repo_checks.py": 1,
    "tests/test_selfgravity.py": 1,
}
SUPPRESSION = re.compile(
    r"#\s*(?:noqa|ruff:\s*noqa|type:\s*ignore"
    r"|mypy:\s*(?:ignore-errors|disable-error-code)"
    r"|pragma:\s*no\s+cover|fmt:\s*(?:off|skip))"
    r"|pytest\.(?:mark\.)?(?:skip|skipif|xfail|importorskip|filterwarnings)\b"
    r"|warnings\.filterwarnings\(\s*[\"']ignore[\"']"
    r"|unittest\.(?:skip|skipIf|skipUnless|expectedFailure)\b"
)


def test_no_new_suppressions_or_skipped_tests():
    """Checks are not silenced to make them pass."""
    found = {}
    for folder in ("src", "scripts", "tests", "docs_hooks", ".claude"):
        for path in sorted((ROOT / folder).rglob("*.py")):
            count = len(SUPPRESSION.findall(path.read_text(encoding="utf-8")))
            if count:
                found[path.relative_to(ROOT).as_posix()] = count
    assert found == ALLOWED_SUPPRESSIONS


def test_runtime_dependencies_are_the_agreed_four():
    """A new runtime dependency needs agreement first. See AGENTS.md."""
    project = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    names = {
        re.split(r"[<>=!~\[ ]", item)[0] for item in project["project"]["dependencies"]
    }
    assert names == {"gaiadr3-zeropoint", "matplotlib", "numpy", "scipy"}


def test_deptry_known_first_party_matches_scripts():
    """Every script module name is listed in [tool.deptry].known_first_party."""
    project = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    listed = set(project["tool"]["deptry"]["known_first_party"])
    expected = {"dualgrav"} | {path.stem for path in (ROOT / "scripts").glob("*.py")}
    assert listed == expected, (
        f"deptry mismatch: missing={sorted(expected - listed)}, "
        f"extra={sorted(listed - expected)}"
    )


def test_agents_md_lists_every_package_module():
    """Every module in src/dualgrav/ is listed in AGENTS.md, and all listed exist."""
    agents = (ROOT / "AGENTS.md").read_text(encoding="utf-8")
    listed = set(re.findall(r"\bsrc/dualgrav/(\w+\.py)\b", agents))
    actual = {
        path.name
        for path in (ROOT / "src" / "dualgrav").glob("*.py")
        if path.name != "__init__.py"
    }
    assert listed == actual, (
        f"AGENTS.md module mismatch: missing={sorted(actual - listed)}, "
        f"extra={sorted(listed - actual)}"
    )


NON_EXPERIMENT_SCRIPTS = {"check.py", "update_references.py", "verify_references.py"}


def _imported_names(tree: ast.AST, module: str) -> set[str]:
    names = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.module == module:
            names.update(alias.name for alias in node.names)
    return names


def test_experiment_scripts_use_provenance():
    """Experiment scripts record provenance directly or via first_pass_jeans.write."""
    first_pass = ast.parse(
        (ROOT / "scripts" / "first_pass_jeans.py").read_text(encoding="utf-8")
    )
    assert "run_metadata" in _imported_names(first_pass, "dualgrav.provenance")
    missing = []
    for script in sorted((ROOT / "scripts").glob("*.py")):
        if script.name in NON_EXPERIMENT_SCRIPTS:
            continue
        tree = ast.parse(script.read_text(encoding="utf-8"), filename=str(script))
        uses_direct = "run_metadata" in _imported_names(tree, "dualgrav.provenance")
        uses_writer = "write" in _imported_names(tree, "first_pass_jeans")
        if not (uses_direct or uses_writer):
            missing.append(script.name)
    assert missing == [], f"scripts missing run_metadata provenance: {missing}"


def _decorator_is_deterministic_settings(decorator: ast.expr) -> bool:
    if isinstance(decorator, ast.Name) and decorator.id == "fixed_inputs":
        return True
    if not isinstance(decorator, ast.Call):
        return False
    func = decorator.func
    is_settings = (isinstance(func, ast.Name) and func.id == "settings") or (
        isinstance(func, ast.Attribute) and func.attr == "settings"
    )
    if not is_settings:
        return False
    return any(
        kw.arg == "derandomize"
        and isinstance(kw.value, ast.Constant)
        and kw.value.value is True
        for kw in decorator.keywords
    )


def _decorator_is_given(decorator: ast.expr) -> bool:
    if not isinstance(decorator, ast.Call):
        return False
    func = decorator.func
    return (isinstance(func, ast.Name) and func.id == "given") or (
        isinstance(func, ast.Attribute) and func.attr == "given"
    )


def test_hypothesis_tests_are_deterministic():
    """Every Hypothesis @given test must use fixed_inputs or derandomize=True."""
    nondeterministic = []
    for path in sorted((ROOT / "tests").glob("test_*.py")):
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        for node in ast.walk(tree):
            if not isinstance(node, ast.FunctionDef):
                continue
            has_given = any(_decorator_is_given(d) for d in node.decorator_list)
            has_fixed = any(
                _decorator_is_deterministic_settings(d) for d in node.decorator_list
            )
            if has_given and not has_fixed:
                nondeterministic.append(f"{path.relative_to(ROOT)}:{node.name}")
    assert nondeterministic == [], (
        f"Hypothesis tests without derandomize=True: {nondeterministic}"
    )


def _generated_figure_names() -> set[str]:
    """Read generated output names from docs_hooks/figures.py."""
    source = (ROOT / "docs_hooks" / "figures.py").read_text(encoding="utf-8")
    tree = ast.parse(source, filename="docs_hooks/figures.py")
    outputs_node: ast.Dict | None = None
    for stmt in tree.body:
        if (
            isinstance(stmt, ast.Assign)
            and any(isinstance(t, ast.Name) and t.id == "OUTPUTS" for t in stmt.targets)
            and isinstance(stmt.value, ast.Dict)
        ):
            outputs_node = stmt.value
            break
    assert outputs_node is not None, "OUTPUTS dict not found in docs_hooks/figures.py"
    names: set[str] = set()
    for value in outputs_node.values:
        if not isinstance(value, (ast.Tuple, ast.List)):
            continue
        for elt in value.elts:
            if isinstance(elt, ast.Constant) and isinstance(elt.value, str):
                names.add(elt.value)
    return names


def test_internal_markdown_links_exist():
    """Every relative non-image Markdown link resolves to a file or figure."""
    md_files = [
        ROOT / name
        for name in ("README.md", "CONTRIBUTING.md", "AGENTS.md", "lean/README.md")
    ] + sorted((ROOT / "docs").rglob("*.md"))
    link_pattern = re.compile(r"(?<!!)\[[^\]]*\]\(([^)\s]+)\)")
    generated_figures = {
        (ROOT / "docs" / "figures" / name).resolve()
        for name in _generated_figure_names()
    }
    broken = []
    for md_file in md_files:
        text = re.sub(
            r"```.*?```", "", md_file.read_text(encoding="utf-8"), flags=re.DOTALL
        )
        for match in link_pattern.finditer(text):
            target = match.group(1)
            if target.startswith(("http://", "https://", "mailto:", "#")):
                continue
            path_part = target.split("#", 1)[0]
            if not path_part:
                continue
            resolved = (md_file.parent / path_part).resolve()
            if not resolved.exists() and resolved not in generated_figures:
                broken.append(f"{md_file.relative_to(ROOT)} -> {target}")
    assert broken == [], f"broken internal Markdown links: {broken}"


def test_no_roadmap_file():
    """Planned work lives in GitHub issues, not a roadmap file. See AGENTS.md."""
    candidates = [
        path.relative_to(ROOT).as_posix()
        for path in (*ROOT.iterdir(), *(ROOT / "docs").rglob("*"))
        if path.is_file() and "roadmap" in path.name.lower()
    ]
    assert candidates == [], f"roadmap files are not allowed: {candidates}"
