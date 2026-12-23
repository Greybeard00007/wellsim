# Handoff — WellSim (Kirk Keel)

- **Updated:** 2026-12-23 by Antigravity
- **Open next:** `C:\Users\kirkk\Documents\projects\well_control_suite_rebrand`

## Current Goal
Update the WellSim browser page title and sidebar branding to "WellSim — Blowout & Dynamic Kill — Kirk Keel", and add the shared handoff protocol.

## Done
- Created worktree `well_control_suite_rebrand` on branch `rebrand/kirk-keel` from `github/main` (`76ce092`).
- Updated `streamlit_app.py` (`page_title="WellSim — Blowout & Dynamic Kill — Kirk Keel"`, sidebar subtitle) and `wellsim/ui/assets/logo.svg` (`WellSim` / `Kirk Keel`).
- Added `AGENTS.md`, `CLAUDE.md` pointer, `.claude/commands/handoff.md`, `.agents/skills/handoff/SKILL.md`, and this `docs/HANDOFF.md`.
- Verified `py_compile` on `streamlit_app.py` and UI smoke test (`test_ui_smoke.py`).

## In Progress
- **Branch:** `rebrand/kirk-keel` (pushed to `github` remote only — `origin` was not pushed so mastermind was not touched).
- **Worktree:** `C:\Users\kirkk\Documents\projects\well_control_suite_rebrand`
- **Status:** PR open against `Greybeard00007/wellsim` `main` (not merged, not deployed).

## Next Steps
1. **Captain PowerShell** — Review and merge the PR on GitHub, update the GitHub repo homepage URL, and sync `main` to mastermind (which triggers the post-receive hook to rebuild `wellsim_simulator` on port 8081):
   ```powershell
   gh repo edit Greybeard00007/wellsim --homepage "https://wellsim.kirkkeel.com"
   git -C C:\Users\kirkk\Documents\projects\well_control_suite fetch github
   git -C C:\Users\kirkk\Documents\projects\well_control_suite checkout main
   git -C C:\Users\kirkk\Documents\projects\well_control_suite pull github main
   git -C C:\Users\kirkk\Documents\projects\well_control_suite push origin main
   ```

## Open Decisions
- Portfolio consolidation plan with `Wells_Suite`.

## Do Not Touch
- `origin` remote pushes to mastermind (`100.94.72.122:git/well_control_suite.git`, which runs a post-receive Docker rebuild hook); do not push feature branches to `origin`.
