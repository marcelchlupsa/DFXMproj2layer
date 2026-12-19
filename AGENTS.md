# DFXMproj2layer working agreement

## Start and stop

Read [handoff](docs/HANDOFF.md), [roadmap](docs/ROADMAP.md), [decisions](docs/DECISIONS.md) and the relevant [contract](docs/DATA_MODEL.md). Inspect the actual Git branch, HEAD, remotes, tags, status, ignored outputs and untracked work. Respect stricter workspace rules. A roadmap item is a proposal until the owner releases it. Stop at each agreed review point.

## Model selection

When designing a task, suggest a model and reasoning level suited to its work. These are recommendations, not automatic delegation or a release of the task. The owner may choose another model.

- Astra High for scientific investigation, mathematical formulation, assumptions and implementation specifications. Reserve Extra High for difficult unresolved scientific questions.
- Sol High for implementing an agreed scientific specification. Use Sol Medium for routine tests, debugging and plots.
- Astra with High reasoning for scientific correctness review when warranted.
- Terra or Luna with Low or Medium reasoning for documentation, housekeeping and Git checkpoints.

## Efficient use of context and computation

Match effort to the requested deliverable. A task may cover several levels in one pass. Avoid extra approval points.

- **Explore** with a minimal implementation, essential numerical checks and a single diagnostic figure when useful.
- **Validate** with targeted regression tests and the sensitivity checks or scientific review needed to support the claim.
- **Finalize** with the requested figures, reproducible commands, appropriate suite checks and one documentation update at the checkpoint. Publish only with authorization.

Skip unsolicited analyses and visualizations. Reuse checked intermediate products for plotting. Keep detailed diagnostics in local logs and return short summaries. Reuse interpreter and dependency checks during the same session while the environment is unchanged. Recheck on a change of interpreter, dependency or evidence of drift.

For previously reviewed sources, revisit only the sections relevant to the current claim. Refresh evidence when the question, source or software changes. Consolidate documentation at milestones, scope changes and stops. Keep the handoff sufficient to start a fresh conversation without importing the entire discussion.

## Technical references are mandatory

Before scientific work read the relevant entries in [LITERATURE](docs/LITERATURE.md) and consult available authorized full texts. Check method sections and software versions before making claims about peak selection, optics or corrections. Use current Darfix documentation and the installed source for behavior. Record inaccessible evidence and unresolved questions. Local papers belong in ignored `docs/literature/` and must stay private.

When citing a paper, link directly to its PDF in `docs/literature/` if available. Give PDF page numbers in the accompanying text and omit page fragments from the link. If the PDF is missing, cite the paper using a verified DOI link and ask the owner to add the PDF to `docs/literature/`. If no DOI can be verified, say so and identify the paper by title and authors.

## Access and execution

- After promotion, use only the DFXMproj2layer Git root as the writable workspace. The former darfix workspace is temporary recovery storage. Never develop or publish from it. Access recovery files only within the owner's current authorization. Require Stage 0B.4 verification, a unique-file audit and separate deletion approval before removing the recovery copy.
- For analysis use `.\.venv-darling\Scripts\python.exe` and for Darfix use `.\.venv-darfix\Scripts\python.exe` relative to this checkout. If unavailable, stop dependent work and report it. Rebuilding is a separate Stage 0B.3 operation. Keep caches, scratch files and configuration inside this root. Do not use the recovery environments for active work.

- Keep writes, temp files, downloads, logs, caches, environments and configuration in the authorized workspace. Resolve paths and reject escapes through links. Read outside it only for specific locations the owner identifies for this prompt, only as necessary and read-only. A citation or historical path is not authorization. Ask before any expansion of scope. Do not modify PolyProc2.
- Use the separate project-local Darfix/Orange and DARLING interpreters in [setup](SETUP.md). Always use explicit paths. Never use bare python, py, pip, uv or global fallback. Check the interpreter and package versions first. Keep tools and caches project-local. No profile, registry or PATH edits.
- Obtain explicit permission for external access beyond the named scope, installs, destructive changes, modifications to existing scientific products and publication. Preserve user edits, data, caches and historical reports. No clean, reset, force push, overwrite or implicit migrations. Create new versioned outputs.
- Save display images as project PNGs and link them without embedding. Keep out private identifiers, credentials, local configurations, raw and numerical data, and PDFs without explicit clearance. Review actual staged content and tracked exceptions even with ignore rules.

## Scope and audits

Automatic tool approval only permits execution. The owner's release defines the work. Within scope, inspect files, callers and Git state and run relevant non-destructive checks without repeated permission requests. Check for side effects first. A dependency listed in a script does not grant access to its source or data.

For the initial consolidation inventory and any read-only audit, inspect statically. Disable optional Git index writes. Skip imports, test discovery, startup hooks, downloads, formatting and builds that could create files or modify state. Report findings and deferred documentation edits in chat. Resume writing only in an authorized editing phase.

- Trace actual imports, command lines, VS Code tasks, working directories and cache producers and consumers. Record exact paths, call sites, evidence and confidence. Flag dynamic calls that static analysis cannot resolve.
- Distinguish suspected duplicates from demonstrated equivalents and unknown usage from confirmed disuse. Version numbers and timestamps alone cannot identify the preferred implementation. Preserve experimental variants and beamline scripts.
- Separate a confirmed code defect from its possible effects on historical results. A warning or a suspicious name alone cannot establish a numerical error.

## Compatibility and regression

Before editing, identify callers and establish expected behavior. Change one dependency group at a time. Preserve imports, function signatures, CLI defaults, relative paths, return structures, cache schemas and report links unless the owner approves a migration. Avoid unrelated cleanup or new dependencies. Do not patch installed libraries.

Use small synthetic fixtures when authorized. Keep outputs in fresh workspace locations. Never use experimental originals as writable fixtures. Record interpreter and package versions, test inputs, expected values, tolerances, actual differences and skipped checks. A missing private input leaves that test unverified.

Check numerical agreement and scientific meaning separately. For example, identical array shapes can conceal a reversed motor axis. Verify units, axis order, bin means versus sums, angular sampling, masks, peak IDs and intensity accounting as relevant. Propose changes to normalization, interpolation, ranking or thresholds separately from refactoring and document their consequences before adoption.

## Long-running numerical computations

- Perform bulk numerical computations using local Python, MATLAB and appropriate numerical libraries.
- Avoid transferring large numerical arrays into the model context unless scientifically necessary.
- Save detailed execution logs locally and return concise diagnostic summaries.
- Avoid excessive polling of long-running processes. Use appropriately long wait intervals where supported.
- While waiting for computations, undertake only necessary, independent tasks within the approved scope.
- Do not initiate additional analyses merely to occupy waiting time.
- Avoid repeating expensive computations when existing numerical products are valid and reproducible.

## Scientific controls

Preserve raw coordinates, sampling, calibration, masks, source IDs and uncertainty. Keep direct observation, selection, reconstruction and physical interpretation distinguishable. Never silently change signs, units, reference states, thresholds or conventions. Record assumptions and owner decisions before changes. Preserve secondary, ambiguous and unlinked observations. Single-reflection evidence limits orientation, depth and energy claims.

Version schema changes, document migrations and retain old evidence. Record inputs, code and software identities, parameters, parent digests, validation and limitations for each derived product. Recheck dependencies before reuse. A repeated filename or an intact historical hash alone cannot establish current validity. Maintain [PolyProc2 compatibility](docs/INTEROPERABILITY.md).

## Git and handoff

Treat this agreement as standing guidance and the handoff as a dated snapshot. Verify branch, HEAD and working tree before and after work. Identify pre-existing edits and distinguish local commits, remote-tracking refs and independently confirmed publication.

Develop on main. Use ordinary commits for reviewed increments. Introduce another branch only when explicitly needed and approved. Announce exact branch and tag operations first. Require owner authorization for commits, branch changes, tags, pushes and merges. Permission to commit does not imply permission to publish. Stage named files only, inspect the staged diff and inventory before publication and check for private files already tracked. Keep baseline-pre-consolidation at 4f1dd08. Reserve baseline-post-consolidation until Stage 0B.4 is verified and reviewed. Do not move tags.

Update [the active plan](docs/ROADMAP.md) and [root log](roadmap.md) at scope changes, milestones and stops. Append dated decisions with rationale and supersession links. Keep the [handoff](docs/HANDOFF.md) concise, covering completed work, files, evidence, checks, limitations and next review. Put substantial verification in [audits](docs/audits/README.md) and link [reports](docs/reports/README.md). End every task with an operation summary including starting and ending Git state, modifications, checks, publication status and open issues. On read-only tasks report deferred updates instead of writing.

For substantive work, including partial or unsuccessful attempts, refresh the handoff when writes are authorized. Replace stale status and link detailed evidence. In the summary give the objective, outcome, exact changed paths, tests and discrepancies, scientific and environment changes, and next action. Disclose failed commands, consequential retries, elevated operations, downloads and unexpected side effects. Separate performed work from proposals.
