#!/usr/bin/env python3
"""Check a commit message against the format in AGENTS.md.

Usage: commit-msg-conventional.py <commit-message-file>

Subject: `type(scope): subject`, type from AGENTS.md, scope free-form,
lower-case first word, no trailing period. Merge and Revert subjects pass, as
do the markers of commits to be squashed or dropped before merging: fixup!,
squash!, amend!, WIP, DROP/drop, Draft:. The CI job
(scripts/ci/check-merge-request-commits.sh) rejects the markers outside draft
merge requests. The body of an amend! commit replaces its target's message, so
it is checked as a message itself.

A new type goes into TYPES below and into "Commit messages" in AGENTS.md.
"""

import re
import sys
from pathlib import Path

TYPES = (
    "feat",
    "fix",
    "refactor",
    "perf",
    "test",
    "docs",
    "build",
    "ci",
    "style",
    "chore",
)
SUBJECT = re.compile(
    rf"^(?P<type>{'|'.join(TYPES)})\((?P<scope>[^()\s][^()]*)\)!?: (?P<text>\S.*)$"
)
PASS = re.compile(r"^(Merge |Revert )")
# Keep in sync with $markers in scripts/ci/check-merge-request-commits.sh.
MARKER = re.compile(r"^(fixup! |squash! |WIP\b|DROP\b|drop(!|:|$)|[Dd]raft:)")
AMEND = "amend! "


def message_lines(text: str) -> list[str]:
    lines = []
    for line in text.splitlines():
        if line.startswith("# ------------------------ >8"):
            break
        if not line.startswith("#"):
            lines.append(line)
    return lines


def check(text: str) -> list[str]:
    return check_lines(message_lines(text))


def check_lines(lines: list[str]) -> list[str]:
    while lines and not lines[0].strip():
        lines.pop(0)
    if not lines:
        return []  # git aborts empty messages itself
    subject = lines[0]
    errors = []
    if any(line.startswith("(cherry picked from commit") for line in lines):
        errors.append("remove the '(cherry picked from commit …)' line")
    if PASS.match(subject) or MARKER.match(subject):
        return errors
    if subject.startswith(AMEND):
        return [f"amend! body: {e}" for e in check_lines(lines[1:])]
    m = SUBJECT.match(subject)
    if not m:
        errors.append(
            "subject must read 'type(scope): subject', e.g. 'fix(THM): ...'\n"
            f"    type: one of {', '.join(TYPES)}\n"
            "    scope: free-form; usual ones listed in AGENTS.md\n"
            "    new type: add it to TYPES in scripts/hooks/"
            "commit-msg-conventional.py and to AGENTS.md\n"
            "    temporary commits: start with fixup!, squash!, WIP, DROP or"
            " Draft:"
        )
        return errors
    text = m["text"]
    if text[0].isupper() and not text.split()[0].isupper():
        errors.append("start the subject with a lower-case word")
    if text.endswith("."):
        errors.append("drop the trailing period")
    return errors


def main() -> int:
    text = Path(sys.argv[1]).read_text(encoding="utf-8")
    errors = check(text)
    if errors:
        subject = next((line for line in message_lines(text) if line.strip()), "")
        print(f"Commit message '{subject}':")
        for e in errors:
            print(f"  - {e}")
        print("See 'Commit messages' in AGENTS.md.")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
