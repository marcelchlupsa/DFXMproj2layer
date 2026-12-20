# Development workflow

The [working agreement](../AGENTS.md) governs authorization and protection. Choose effort to match the task.

- **Explore** with a small implementation and targeted checks.
- **Validate** with the sensitivity analysis, independent checks and scientific review needed for the claim.
- **Finalize** with requested figures, reproducible commands, suitable regression coverage and a consolidated checkpoint.

Avoid full-suite runs for unrelated small changes. Reuse verified numerical products and environment checks within the session. Execute bulk numerical work locally, keep detailed logs there, and avoid transferring large arrays into model context. While computations run, do only necessary independent work in scope. Avoid unnecessary figures, repeated computations and frequent polling.

When designing a task, recommend Astra High for scientific formulation and review, with Extra High for difficult unresolved questions. Recommend Sol High for implementing an agreed scientific specification and Sol Medium for routine tests, debugging and plots. Terra or Luna Low or Medium suits documentation, housekeeping and Git checkpoints. These recommendations do not delegate work or release a task.

Before changing code, identify relevant callers and expected behavior. Preserve imports, signatures, defaults, paths, return structures and schemas unless migration is authorized. Check numerical values and physical meaning, including angular axes, units, masks and intensity accounting. Record provenance, tolerances and unavailable inputs. Consult [data model](DATA_MODEL.md), [interoperability](INTEROPERABILITY.md), [literature](LITERATURE.md), [reports](reports/README.md) and [audits](audits/README.md) as relevant.

For publication, stage named files, inspect the actual staged diff and tracked exceptions, and distinguish local Git state from independently verified remote publication. Do not move existing tags. Keep displayed images as project PNGs and link them without embedding. Preserve private literature, scientific inputs and numerical products outside published content unless explicitly cleared.
