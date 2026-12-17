# DFXMproj2layer working agreement

## Start and stop

Read [handoff](docs/HANDOFF.md), [roadmap](docs/ROADMAP.md), [decisions](docs/DECISIONS.md) and the relevant [contract](docs/DATA_MODEL.md). Inspect the actual Git branch, HEAD, remotes, tags, status, ignored outputs and untracked work. Respect stricter workspace rules. A roadmap item is a proposal until the owner releases it. Stop at each agreed review point.

## Technical references are mandatory

Before scientific work read the relevant entries in [LITERATURE](docs/LITERATURE.md) and consult available authorized full texts. Check method sections and software versions before making claims about peak selection, optics or corrections. Use current Darfix documentation and the installed source for behavior. Record inaccessible evidence and unresolved questions. Local papers belong in ignored `docs/literature/` and must stay private.

## Access and execution

- Keep writes, temp files, downloads, logs, caches, environments and configuration in the authorized workspace. Resolve paths and reject escapes through links. Read outside it only for specific locations the owner identifies for this prompt, only as necessary and read-only. A citation or historical path is not authorization. Ask before any expansion of scope. Do not modify PolyProc2.
- Use the separate project-local Darfix/Orange and DARLING interpreters in [setup](SETUP.md). Always use explicit paths. Never use bare python, py, pip, uv or global fallback. Check the interpreter and package versions first. Keep tools and caches project-local. No profile, registry or PATH edits.
- Obtain explicit permission for external access beyond the named scope, installs, destructive changes, modifications to existing scientific products and publication. Preserve user edits, data, caches and historical reports. No clean, reset, force push, overwrite or implicit migrations. Create new versioned outputs.
- Save display images as project PNGs and link them without embedding. Keep out private identifiers, credentials, local configurations, raw and numerical data, and PDFs without explicit clearance. Review actual staged content and tracked exceptions even with ignore rules.

## Scientific controls

Preserve raw coordinates, sampling, calibration, masks, source IDs and uncertainty. Keep direct observation, selection, reconstruction and physical interpretation distinguishable. Never silently change signs, units, reference states, thresholds or conventions. Record assumptions and owner decisions before changes. Preserve secondary, ambiguous and unlinked observations. Single-reflection evidence limits orientation, depth and energy claims.

Version schema changes, document migrations and retain old evidence. Record inputs, code and software identities, parameters, parent digests, validation and limitations for each derived product. Recheck dependencies before reuse. A repeated filename or an intact historical hash alone cannot establish current validity. Maintain [PolyProc2 compatibility](docs/INTEROPERABILITY.md).

## Git and handoff

Use dev for reviewed increments. Preserve main and the original baseline-pre-consolidation checkpoint. Announce exact tag and branch operations first. Require owner authorization for commits, tags, pushes and merges. Permission to commit does not imply permission to publish. Stage named files only. Reserve baseline-post-consolidation for verified and approved Stage 0B. Do not move tags.

Update [the active plan](docs/ROADMAP.md) and [root log](roadmap.md) at scope changes, milestones and stops. Append dated decisions with rationale and supersession links. Keep the [handoff](docs/HANDOFF.md) concise, covering completed work, files, evidence, checks, limitations and next review. Put substantial verification in [audits](docs/audits/README.md) and link [reports](docs/reports/README.md). End every task with an operation summary including starting and ending Git state, modifications, checks, publication status and open issues. On read-only tasks report deferred updates instead of writing.
