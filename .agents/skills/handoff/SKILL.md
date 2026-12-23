---
name: handoff
description: >-
  Hands the current work over to another tool. Use when the user types "handoff" or "/handoff", or
  says they are switching to Claude Code: stops safely, commits and pushes work in progress, updates
  docs/HANDOFF.md, and reports "Safe to switch".
---

# Handoff

Run the handoff procedure now: the owner is about to switch to another tool.

1. Read the **Handoff rule** section of `AGENTS.md` at the repo root. It is the only definition of this procedure. If your copy has no such section, read it with `git show origin/main:AGENTS.md`.
2. Follow its numbered steps in order, for every worktree you changed in this session.
3. Take facts for `docs/HANDOFF.md` from `git status`, `git log`, `git worktree list` and `gh pr list`, not from memory.
4. Reply "Safe to switch" with the 3-line summary only when everything is committed and pushed. Otherwise say exactly what is not.
