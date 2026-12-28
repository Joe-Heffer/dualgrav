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
}
SKIP_HOOKS = "Do not skip git hooks. Fix what they report."
PUSH = "Do not push to main or force-push. Open a pull request."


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


def check_command(command: str) -> tuple[str, str] | None:
    """Return the decision and reason for a shell command, or None to allow it."""
    try:
        lexer = shlex.shlex(command, posix=True, punctuation_chars=True)
        lexer.whitespace_split = True
        words = list(lexer)
    except ValueError:
        words = command.split()
    if "git" not in words:
        return None
    if "--no-verify" in words:
        return "deny", SKIP_HOOKS
    if "push" in words:
        after = words[words.index("push") + 1 :]
        refspec = r"\+\S+|(\S*:)?main"
        if {"-f", "--force"} & set(after) or any(
            re.fullmatch(refspec, w) for w in after
        ):
            return "deny", PUSH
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
