"""Claude Code PreToolUse hook: enforce the rules in AGENTS.md before a tool runs.

"deny" refuses the call. "ask" puts it to the user, who may have asked for it.
This catches mistakes. It is not a security boundary, because a shell command
can write a file in ways that it does not recognise.
"""

import json
import os
import re
import shlex
import sys
from pathlib import Path

DENY = {
    "archive/": "archive/ holds the original scripts, which never change.",
    "uv.lock": "Do not edit uv.lock by hand. Use `uv add` or `uv lock`.",
}
ASK = {
    "docs/project/question.md": "This defines the research. Propose changes to it.",
    "docs/project/theory.md": "This defines the research. Propose changes to it.",
    "docs/study/": "This defines the research. Propose changes to it.",
    "tests/test_reference_values.py": (
        "Reference values are not changed to make a test pass."
    ),
    ".claude/": "This changes the checks on the agent itself.",
    ".pre-commit-config.yaml": "This changes CI or git hook checks.",
    ".github/workflows/": "This changes CI or git hook checks.",
}
SKIP_HOOKS = "Do not skip git hooks. Fix what they report."
PUSH = "Do not push to main or force-push. Open a pull request."
_GIT_GLOBAL_VALUE_FLAGS = {"-C", "-c", "--git-dir", "--work-tree", "--namespace"}
_COMMIT_VALUE_FLAGS = {"-m", "-F", "-C", "-c", "--message", "--file", "--author"}
_PUSH_VALUE_FLAGS = {"-o", "--push-option", "--repo", "--receive-pack", "--exec"}
_MAIN_OR_FORCE_REFSPEC = re.compile(r"\+\S+|(\S*:)?(refs/heads/)?main")


def _matches(path: str, rule: str) -> bool:
    return path.startswith(rule) if rule.endswith("/") else path == rule


def check_path(path: str, root: Path) -> tuple[str, str] | None:
    """Return the decision and reason for editing a file, or None to allow it."""
    resolved = (root / path).resolve()
    if not resolved.is_relative_to(root.resolve()):
        return None
    relative = resolved.relative_to(root.resolve()).as_posix()
    for decision, rules in (("deny", DENY), ("ask", ASK)):
        for rule, reason in rules.items():
            if _matches(relative, rule):
                return decision, reason
    return None


def _split_segments(command: str) -> list[list[str]]:
    """Split a shell command on control operators into token lists."""
    try:
        lexer = shlex.shlex(command, posix=True, punctuation_chars=";&|\n")
        lexer.whitespace = " \t\r"
        lexer.whitespace_split = True
        tokens = list(lexer)
    except ValueError:
        return [
            part.split()
            for part in re.split(r"&&|\|\||[;|\n]", command)
            if part.strip()
        ]
    segments: list[list[str]] = []
    current: list[str] = []
    for token in tokens:
        if set(token) <= set(";&|\n"):
            if current:
                segments.append(current)
                current = []
        else:
            current.append(token)
    if current:
        segments.append(current)
    return segments


def _strip_env_prefix(tokens: list[str]) -> tuple[dict[str, str], list[str]]:
    """Extract leading VAR=val assignments (and optional `env`) from a segment."""
    env_vars: dict[str, str] = {}
    i = 0
    if i < len(tokens) and tokens[i] == "env":
        i += 1
    while i < len(tokens) and re.match(r"^[A-Za-z_][A-Za-z0-9_]*=", tokens[i]):
        key, value = tokens[i].split("=", 1)
        env_vars[key] = value
        i += 1
    return env_vars, tokens[i:]


def _parse_git_invocation(args: list[str]) -> tuple[str | None, list[str], bool]:
    """Return (subcommand, subcommand_args, overrides_hooks_path)."""
    i = 0
    hooks_override = False
    while i < len(args):
        word = args[i]
        if word == "-c" and i + 1 < len(args):
            if args[i + 1].lower().startswith("core.hookspath="):
                hooks_override = True
            i += 2
        elif word.startswith("-c") and len(word) > 2:
            if word[2:].lower().startswith("core.hookspath="):
                hooks_override = True
            i += 1
        elif word in _GIT_GLOBAL_VALUE_FLAGS and i + 1 < len(args):
            i += 2
        elif word.startswith("-"):
            i += 1
        else:
            return word, args[i + 1 :], hooks_override
    return None, [], hooks_override


def _is_short_flag(word: str, letter: str) -> bool:
    return word.startswith("-") and not word.startswith("--") and letter in word[1:]


def _check_commit(args: list[str]) -> tuple[str, str] | None:
    skip_next = False
    for word in args:
        if skip_next:
            skip_next = False
            continue
        if word == "--":
            break
        if word in _COMMIT_VALUE_FLAGS:
            skip_next = True
            continue
        if word == "--no-verify" or _is_short_flag(word, "n"):
            return "deny", SKIP_HOOKS
    return None


def _check_push(args: list[str]) -> tuple[str, str] | None:
    skip_next = False
    options_ended = False
    for word in args:
        if skip_next:
            skip_next = False
            continue
        if not options_ended and word == "--":
            options_ended = True
            continue
        if not options_ended and word in _PUSH_VALUE_FLAGS:
            skip_next = True
            continue
        if not options_ended:
            if word == "--no-verify":
                return "deny", SKIP_HOOKS
            if (
                word
                in {
                    "-f",
                    "--force",
                    "--force-with-lease",
                    "--force-if-includes",
                }
                or word.startswith("--force-with-lease=")
                or _is_short_flag(word, "f")
            ):
                return "deny", PUSH
            if word.startswith("-"):
                continue
        if _MAIN_OR_FORCE_REFSPEC.fullmatch(word):
            return "deny", PUSH
    return None


def _check_segment(words: list[str]) -> tuple[str, str] | None:
    env_vars, rest = _strip_env_prefix(words)
    if not rest or rest[0] != "git":
        return None
    subcommand, sub_args, hooks_override = _parse_git_invocation(rest[1:])
    if (
        hooks_override
        or (subcommand in {"commit", "push"} and "SKIP" in env_vars)
        or (subcommand == "merge" and "--no-verify" in sub_args)
    ):
        return "deny", SKIP_HOOKS
    if subcommand == "commit":
        return _check_commit(sub_args)
    if subcommand == "push":
        return _check_push(sub_args)
    return None


def check_command(command: str) -> tuple[str, str] | None:
    """Return the decision and reason for a shell command, or None to allow it."""
    for segment in _split_segments(command):
        verdict = _check_segment(segment)
        if verdict is not None:
            return verdict
    return None


def main() -> None:
    """Read the hook event from stdin and print a decision."""
    event = json.load(sys.stdin)
    root = Path(os.environ.get("CLAUDE_PROJECT_DIR", event.get("cwd", ".")))
    tool_input = event.get("tool_input", {})
    if event.get("tool_name") == "Bash":
        verdict = check_command(tool_input.get("command", ""))
    else:
        path = tool_input.get("file_path") or tool_input.get("notebook_path")
        verdict = check_path(path, root) if path else None
    if verdict:
        decision, reason = verdict
        output = {
            "hookEventName": "PreToolUse",
            "permissionDecision": decision,
            "permissionDecisionReason": reason,
        }
        print(json.dumps({"hookSpecificOutput": output}))


if __name__ == "__main__":
    main()
