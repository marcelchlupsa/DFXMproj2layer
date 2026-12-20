# DFXMproj2layer working agreement

## Scope and startup

Read the [handoff](docs/HANDOFF.md), verify the active workspace, branch, HEAD and working tree, and identify existing edits. Consult the relevant [roadmap](docs/ROADMAP.md), [decisions](docs/DECISIONS.md), [data contract](docs/DATA_MODEL.md) and [development guide](docs/DEVELOPMENT.md) as needed. The owner defines the scope and review points. A roadmap proposal requires release before execution. Automatic tool approval does not expand scientific scope. Sandbox restrictions remain in force.

## Access and permissions

Within an authorized development task, reading project-local source, documentation, literature, numerical products and scientific inputs is permitted, as are relevant edits, local environment execution, synthetic fixtures, regression tests, independent verification, fresh versioned products, logs and figures, and Git inspection. Do not repeatedly request permission for these operations.

Read external research data only at explicitly authorized locations, including existing standing authorizations, and only as necessary. A historical path or citation alone is not authorization. Additional external access, historical darfix access, PolyProc2 modifications, dependency installation or changes, destructive operations, replacement of scientific products, adoption of scientific conventions or production defaults, commits, publication, tags and branch changes require explicit authorization. Commit authorization alone does not authorize publication.

Protect experimental originals, raw data, private products, user edits, historical evidence and existing caches. The owner intends to retain the historical darfix workspace. Do not access it without authorization or develop from it. Deletion requires a unique-file audit and separate approval. Keep writes, caches, temporary files and configuration within the authorized project root. Resolve paths and reject escapes through links.

## Execution and evidence

Use explicit project-local interpreters, `.\.venv-darling\Scripts\python.exe` for analysis and `.\.venv-darfix\Scripts\python.exe` for Darfix. If unavailable, stop dependent work. Follow [setup](SETUP.md). Verify interpreter and package versions when relevant, reusing checks within an unchanged session. Keep scientific computations local, retain detailed logs locally and return concise diagnostics. Avoid repeated expensive computations, excessive polling and unnecessary figures. Check product provenance before reuse.

Use targeted checks during exploration and appropriate regression coverage at scientific checkpoints. Record inputs, versions, parameters, expected values, tolerances, differences, skipped checks and limitations. Check scientific meaning separately from numerical agreement. Preserve interfaces and cache schemas unless a migration is approved. Never use experimental originals as writable fixtures.

Preserve coordinates, calibration, sampling, masks, units, axis order, source identities and uncertainty. Distinguish observations, selections, reconstructions and interpretations. Retain secondary, ambiguous and unlinked observations. Document changes to signs, reference states, thresholds and conventions. Single-reflection evidence limits orientation, depth and energy claims. Version derived schemas and retain old evidence. Maintain [PolyProc2 compatibility](docs/INTEROPERABILITY.md).

Consult relevant [literature](docs/LITERATURE.md) and authorized full texts before scientific claims. Check method sections and installed software behavior where applicable. Link local PDFs and state PDF page numbers. If missing, cite a verified DOI and ask the owner to add the PDF. Keep PDFs private.

## Git and handoff

Develop on main unless a branch change is authorized. Announce branch and tag operations. Preserve baseline-pre-consolidation at 4f1dd08 and do not move tags. For publication, inspect remotes, tags, ignored outputs, named staged files and tracked private exceptions as relevant. Keep private identifiers, credentials, local configurations, raw and numerical data and PDFs out of publication without clearance.

At meaningful milestones and stops, update the handoff and relevant roadmap, log, reports and dated decisions. Preserve historical conclusions and mark supersession. Summarize changes, verification, Git state, publication status and open issues. Use [development guidance](docs/DEVELOPMENT.md) for model choices and review procedures.
