# ASE/MLIP development milestones v0.16.0–v0.16.3

Isolated branch, based on production commit 396cc05f46f836a560738486f05794239591d5ae.
These are backend roadmap milestones, not a downgrade of the site's existing
simsForge version (0.21.6 in the native package metadata).

## Enabled on this branch

- Registry and versioned descriptor: legacy LAMMPS combinations, explicit
  method capabilities and launch/runtime validation. Legacy inputs remain valid.
- Common MC stage driver and atomic-state interface. The LAMMPS adapter retains
  native type mutation, persistent instance, shared RNG and MPI calls. No change
  to the statistical mechanics. ASE MC is **not** enabled.
- Experimental ASE selection in Custom Build. The ASE exporter is separate from
  the native Job Builder for now and does not modify its compiled protocol.
  Generates energy/forces/stress or fixed-cell BFGS/FIRE minimization jobs.
  One Python driver per job; CPU threads or one requested CUDA GPU; local,
  Slurm or PBS template. Activate an appropriate installed environment first.
- Explicit atomic type mapping, IDs, origin, PBC and fixed atom masks. First
  ASE milestone only supports orthogonal atomic LAMMPS data in metal units
  and fixed/periodic boundaries (no moving/shrink-wrap boundaries). Static
  output uses wrapped source coordinates relative to the original lower box
  bounds, not a LAMMPS restart with image counters.
- EMT (diagnostic), native trusted-file MACE, and installed CHGNet pretrained
  model. CHGNet currently limited to fully periodic cells. No automatic
  model downloads or environment installs in exported jobs. The MACE model
  checksum and effective model head and precision are recorded; CHGNet records
  its named model and effective weight fingerprint. Never load untrusted PyTorch
  checkpoints.
- ASE outputs: final extended XYZ, atom-ID keyed forces CSV, summary JSON and
  optimizer log if applicable. Nonconvergence returns nonzero.

## Validation commands

From research/defectlab:

    node tests/backend-registry.cjs
    node tests/native-compiler-regression.cjs
    node tests/ase-export.cjs
    python -m unittest -v mc.test_backend_contract
    python -m unittest discover -s tests -p 'test_*.py' -v

Optional MACE test: set SIMSFORGE_MACE_TEST_MODEL to an explicitly trusted native
MACE model that supports Ni. Do not download or load unknown checkpoints.
Validated on CPU with ASE 3.30.0, torch 2.5.1+cpu, MACE 0.3.13 (MACE-MP small),
CHGNet package 0.4.2 (model 0.3.0), and LAMMPS 2025.7.22. Five representative
legacy compiler fixtures matched the production base byte-for-byte. A 100-attempt
canonical stage and a 100-attempt SGC stage produced identical native histories
before/after. Native one-rank tests ran with the local MPICH/UCX environment;
multi-rank execution and HPC submission still need integration validation.

Baseline MC suite already contains six failing tests (four failures, two errors):
test_bulk_mapping_and_blocks, test_target_or_sampling_is_invalid,
test_isolated_process_failures_and_results,
test_unsupported_md_and_duplicate_seeds_are_rejected,
test_canonical_kernel_preserves_host_counts_with_occupied_gc_site,
test_eight_active_species_sample_ideal_multinomial_and_preserve_spectator.
The same tests failed before and after the adapter refactor. They were not
suppressed or changed. Browser launch unavailable in local test environment;
JavaScript syntax and package export tested, but browser UI needs hands-on check.

## Native MACE next validation

The normal LAMMPS compiler does not enable MACE yet. Original MACE and unified
ML-IAP require different converted model formats and specialized builds. See
https://mace-docs.readthedocs.io/en/latest/guide/lammps.html and
https://mace-docs.readthedocs.io/en/latest/guide/lammps_mliap.html.

Use scripts/mace_lammps_probe.py --help for a standalone, one-driver real-structure
run-zero deck. Optionally compare the identical ASE MACE single-point outputs
with a converted model from the same checkpoint/head. Set explicit energy and
force tolerances. This helper is developer-only and not in normal ZIP exports.
The local LAMMPS build lacked the native MACE pair style and no CUDA GPU was
available; neither specialized native interface nor GPU path is certified.

## Remaining gates before any production merge

- Resolve the pre-existing MC suite failures and test multi-rank LAMMPS MC on HPC.
- Review browser UI and real scheduler submission on target clusters.
- Cross-check identical MACE checkpoint on ASE and both native interfaces before
  enabling native MACE export.
- Validate ASE MC state mutation/rollback (including insert/delete, stable IDs,
  velocities and site tracking), ASE MD/MC-MD, NEB, energy comparisons, ensembles,
  runtime resource policies, and Analyze Results integration separately.
- PFP/Matlantis is deferred. No live deployment.
