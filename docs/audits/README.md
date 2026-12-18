# Verification log

## Stage 0B · Workspace consolidation

[0B.4 layout follow-up](stage-0b4-layout.md) · [0B.4 regression and reproducibility review](stage-0b4.md) · [0B.3 environment restoration and replay](stage-0b3.md) · [0B.2 verified workspace promotion](stage-0b2.md) · [0B.1 inventory](stage-0b1.md) · [Numerical products](stage-0b1-products.md) · [Installed versions](stage-0b1-environments.md). Earlier entries describe the state at the date of each audit.

## Stage 0A · 2026-12-17

**Starting point.** The existing [DFXMproj2layer repository](https://github.com/marcelchlupsa/DFXMproj2layer) was clean on main at 4f1dd082840e5a73119317810b4774724e581c28. Its single published commit matched origin/main. Remote inspection found main and no tags. The checkout had no untracked or ignored products. The surrounding analysis workspace contains private products and is separate from this checkout.

**Operations.** Created the lightweight local tag baseline-pre-consolidation and branch dev at that commit, then switched to dev. The owner subsequently limited publication to local work. The literature and exclusion commit is 2ec980e. The documentation commit containing this audit completes the batch. No push, merge, history rewrite or post-consolidation tag. Verify the actual tip with `git log --oneline --decorate -3`.

**Change inventory.** Updated .gitignore, README.md, SETUP.md and the introductions to roadmap.md and decisions.md. Added AGENTS.md, [roadmap](../ROADMAP.md), [handoff](../HANDOFF.md), [decision register](../DECISIONS.md), [glossary](../GLOSSARY.md), [interchange draft](../DATA_MODEL.md), [PolyProc2 notes](../INTEROPERABILITY.md), [bibliography](../LITERATURE.md), [report index](../reports/README.md) and this audit. Original scientific reports, pictures, scripts, configurations and experimental products stay in place.

### Checks and boundaries

- Checked 238 pre-existing relative Markdown references and 325 in the final tree, including case and heading fragments. No unresolved local references. External URLs are citations, outside the local link count.
- Compared all 13 local paper filenames and DOI strings with the corresponding bibliography entries. The two online-only articles are distinguished there. The private papers remain in the enclosing workspace. No papers or extracted text were staged.
- Tested 29 ignored path examples with Git, including all supplied names under docs/literature, Markdown, Python and PNG files there, private data formats, local environments, settings and credentials. Confirmed docs/LITERATURE.md is eligible for tracking. Empty ignored directories do not travel with a clone.
- Reviewed tracked exceptions. The existing public strain report and portable VS Code tasks remain. The text screen for local paths and credential markers matched the public ESRF URL only. This is a limited check. Review staged paths as well as ignore rules because Git continues tracking previously committed files.
- Compared all 15 paths against the baseline. Only Markdown and .gitignore changed. Preserved original CRLF documents and checked whitespace with Git's cr-at-eol option. No historical results were regenerated. Documentation review cannot validate numerical reproducibility, MATLAB round trips or calibrated projection geometry.

**Next review.** The [0B proposal](../ROADMAP.md#0b--workspace-consolidation) starts with a dependency and reproduction inventory. Keep working-directory assumptions, cache readers and report links visible. Agree on reference fixtures and tolerances before extracting shared code. Verify each migration and seek explicit approval before creating baseline-post-consolidation.
