# AGENTS.md — WellSim Agent Rulebook

This is the single source of truth for **all** AI coding agents (Antigravity, Claude Code, etc.) working on WellSim. See `CLAUDE.md` for physics architecture, validation gates, and provenance conventions.

---

## 1. Session Protocol

### On Session Start (MANDATORY)
1. Read **`AGENTS.md`** (this file), **`docs/HANDOFF.md`**, and **`CLAUDE.md`** first.
2. Check **`git status`** and **`git log -n 5 --oneline`**.

### Handoff rule (MANDATORY)
The owner switches between Claude Code and Antigravity (`agy`) at any time. `docs/HANDOFF.md` must always be good enough for the other tool to continue with no other context.

**Keep it current.** After every completed step, commit, PR, or deploy, update `docs/HANDOFF.md` before starting the next step. Never let it go stale.

**When the owner types `handoff` or `/handoff`:**
1. Stop the current task at a safe point. Finish or undo any half-written file. Do not start new work.
2. List anything still running that you started (evals, renders, servers). Do not stop other sessions' processes.
3. Commit the work in progress to its own branch (`wip:` if unfinished, saying what is broken or untested) and push it. Never commit to `main`, never merge, and never add secrets, `.env`, or another session's changes.
4. Update `docs/HANDOFF.md`, then commit and push it.
5. Check `git status` is clean and the branch matches its remote. If anything could not be committed or pushed, say so instead of "Safe to switch".
6. Reply **"Safe to switch"** with a 3-line summary: what is done, what is in progress and where, and the next step.

**`docs/HANDOFF.md` always contains** (strictly under 80 lines; replace old text, do not append a log):
- When it was updated, by which tool, and which worktree to open next.
- Current goal.
- What is done.
- What is in progress: branch, worktree path, last commit.
- Exact next steps in order, with copy-paste commands, each labelled **Captain PowerShell** (the owner's PC) or **SSH'd into mastermind** (the server).
- Open decisions waiting on the owner.
- What must not be touched: running processes, other sessions' branches and worktrees.
- Work that exists only on one machine (files git ignores).

Never put secrets in it: name the setting and the file it is in, never the value. Separate what you checked from what you were told.

**Several worktrees:** update the copy in the worktree you are working in. The copy with the newest "Updated" line is the current one.

`/handoff` is defined for Claude Code in `.claude/commands/handoff.md` and for Antigravity in `.agents/skills/handoff/SKILL.md`. Both only point here: change the procedure here, not there.
