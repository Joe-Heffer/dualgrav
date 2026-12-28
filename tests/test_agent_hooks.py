"""Checks that the coding agent's hooks refuse and allow what they should."""

import importlib.util
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def _load_guard():
    spec = importlib.util.spec_from_file_location(
        "guard", ROOT / ".claude" / "hooks" / "guard.py"
    )
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


guard = _load_guard()


@pytest.mark.parametrize(
    ("path", "decision"),
    [
        ("archive/README.md", "deny"),
        (str(ROOT / "archive" / "README.md"), "deny"),
        ("src/../uv.lock", "deny"),
        ("docs/study/stages.md", "ask"),
        ("docs/project/question.md", "ask"),
        ("tests/test_reference_values.py", "ask"),
        (".claude/settings.json", "ask"),
        (".pre-commit-config.yaml", "ask"),
        (".github/workflows/ci.yml", "ask"),
        ("docs/methods/sample.md", None),
        ("src/dualgrav/units.py", None),
        ("/elsewhere/archive/x", None),
    ],
)
def test_edit_rules(path, decision):
    verdict = guard.check_path(path, ROOT)
    assert (verdict[0] if verdict else None) == decision


@pytest.mark.parametrize(
    ("command", "denied"),
    [
        ("git commit --no-verify -m x", True),
        ("git commit -n -m x", True),
        ("git commit -nm x", True),
        ("SKIP=mypy git commit -m x", True),
        ("git -c core.hooksPath=/dev/null commit -m x", True),
        ("git merge --no-verify topic", True),
        ("git push -f origin topic", True),
        ("git push --force-with-lease origin topic", True),
        ("git push -fu origin topic", True),
        ("git push origin main", True),
        ("git push origin refs/heads/main", True),
        ("git push origin HEAD:refs/heads/main", True),
        ("git push --delete origin main", True),
        ("git push origin +topic", True),
        ("git worktree remove --force old", False),
        ("git push origin HEAD:main", True),
        ("cd x && git push --force", True),
        ("git push -u origin claude/topic", False),
        ("git fetch origin main", False),
        ('git commit -m "Never use --no-verify"', False),
        ('git commit -m "push to main"', False),
        ("git log -n 5", False),
        ('echo "git push -f"', False),
        ("rm -f notes.txt", False),
    ],
)
def test_shell_rules(command, denied):
    assert (guard.check_command(command) is not None) == denied


def test_hook_commands_point_at_files_that_exist():
    settings = json.loads((ROOT / ".claude" / "settings.json").read_text("utf-8"))
    commands = [
        hook["command"]
        for groups in settings["hooks"].values()
        for group in groups
        for hook in group["hooks"]
    ]
    named = [c.split("/.claude/")[1] for c in commands if "/.claude/" in c]
    assert len(named) == 3
    assert all((ROOT / ".claude" / name).is_file() for name in named)
