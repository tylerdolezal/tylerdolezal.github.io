# simsForge integration candidate: MACE CPU validation

This archive uses the exact generated CPU MLIP job specifications and runtime
modules from the integration candidate, not the previous standalone native
probe. The trusted checkpoint is included once (SHA-256
2c21ddd6f6c7206f5578470ed913748cb998e99942ee47377b392d48499f20e5).
The geometries are reconstructed from the audited previous validation archive,
with explicit mass declarations and ID/type mapping. Independent minimizations
use ASE FIRE and native LAMMPS CG; their endpoint energies are reported, not
required to be identical. Single-point checks use identical input geometries.

```bash
cd simsForge-MACE-Integration-Validation
bash submit.sh --dry-run
bash submit.sh
```

Use the existing $HOME/software/lammps-python-env.sh. No additional user
environment file is needed. The master schedules one preparation job, a
35-task array (default four concurrent tasks), and an afterany aggregator.
Each task runs both ASE and native LAMMPS sequentially for the same case.
The model is converted once per run and reused. Dedicated per-run outputs
allow a new submission without overwriting an earlier result.

Overrides (optional) are in .env or exported before submission. Default
partition mit_normal; SF_SLURM_ACCOUNT and SF_MAX_CONCURRENT are optional.
Every SLURM job explicitly sources the existing shared activation.

Includes 24 single-point geometries (initial and archived relaxed), seven
independent fixed-cell relaxations, and four 80-attempt tests of canonical,
SGC, fixed-site GC and hybrid SGC/GC, using Ni-Cr and Ni-Cr-B fixtures.
MC runs enable extra rollback audits for validation only. The chemical
potentials are diagnostic values, not calibrated physical reservoirs.

Return runs/<run-id>/summary.json and logging/ (or the complete run directory
excluding repeated runtime source files and model binaries). A failed or
missing case must be investigated; a passing short trace is not a long-run
equilibrium validation. No production merge or deployment is performed by
the archive.
