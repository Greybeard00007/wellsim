---
description: Stop safely, commit and push work in progress, update docs/HANDOFF.md, and report "Safe to switch"
---

Run the handoff procedure now: the owner is about to switch to another tool.

1. Read the **Handoff rule** section of `AGENTS.md` at the repo root. It is the only definition of this procedure. If your copy has no such section, read it with `git show origin/main:AGENTS.md`.
2. Follow its numbered steps in order, for every worktree you changed in this session.
3. Take facts for `docs/HANDOFF.md` from `git status`, `git log`, `git worktree list` and `gh pr list`, not from memory.
4. Reply "Safe to switch" with the 3-line summary only when everything is committed and pushed. Otherwise say exactly what is not.

Extra notes from the owner, if any: $ARGUMENTS
