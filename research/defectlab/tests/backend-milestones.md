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

## Integration candidate on current main (2027-01-01)

The earlier milestone above is historical. The integration branch uses current
production baseline 084b1216c040a1c71e5a1935fe739e6cf1ebaa2f. The production
Monte Carlo driver now uses the common atomic-state interface; ASE implements
the frozen-coordinate mutation, insertion, deletion and rollback contract.
The production LAMMPS compiler remains byte-for-byte compatible for the five
regression fixtures. The corrected stale test fixtures use valid production
structure headers, metadata and expectations; no failures are suppressed.

- Simulation Designer, Energy Comparison and Job Builder now share a CPU
  static MLIP package route. MACE has an explicit ASE or native LAMMPS
  selection. EMT and CHGNet remain ASE. Available methods are energy and
  fixed-cell minimization; unsupported methods and replica policies fail closed.
- Preflight sources the existing shared environment, verifies model checksums,
  geometry, model heads and actual force/energy evaluation. Native MACE locates
  lib and lib64, checks the matching Python wrapper and actual mapped shared
  library, and converts a trusted checkpoint to LibTorch without forcing a
  head on legacy checkpoints. CUDA-linked Torch and MKL discovery are included
  even for CPU-only simulations. Build diagnosis and explicit opt-in build are
  packaged; a fully clean-user managed environment bootstrap is still open.
- User's archived native MACE validation used the same trusted model and
  showed close ASE/LAMMPS parity; it does not validate this new exporter or
  preflight on MIT. The checkpoint is not committed to this repository.
- Real local ASE MACE 0.3.17 and CHGNet 0.4.2 bulk single-point/relaxation
  tests passed on CPU (Torch 2.5.1+cpu). The exact MACE checkpoint SHA-256 was
  2c21ddd6f6c7206f5578470ed913748cb998e99942ee47377b392d48499f20e5.
- 61 Python MC tests passed, including real ASE EMT canonical, semi-grand
  and grand canonical state tests; 14 non-browser production JS suites,
  registry, native compiler regressions, ASE export and inherited MLIP
  package tests passed. Actual Chromium verified Designer draft restore,
  Job Builder export, Energy Comparison handoff, and project settings.
  A generated EMT comparison ran preflight and converged on CPU.

Release gates still open: real MIT scheduler execution of the exact new
exported native MACE package; clean-user bootstrap; production ASE and native
MACE MC routing and long-run statistics; MD including NVT/NPT/stress-strain,
NEB and coupled MC/MD; potential-distributed array jobs; full result analyzer
handoff and cross-platform regression. Do not advertise general ASE production
execution or merge this incomplete integration as a finished release.
The workspace browser suite transferred a 4000-atom configuration into the
Designer, then timed out locating the existing Structures navigation button.
That suite has not passed on this candidate; investigate against the latest
production baseline before release.

## Follow-on validation (2027-01-01)

The integration branch now routes static canonical, SGC, fixed-site GC and
hybrid MC through the same compiled scientific plan and MC driver for ASE
and native MACE. Native MACE MC is an integration-candidate feature, requiring
actual MIT execution before release. MLIP outputs use standard compact MC
history, summaries, explicit final atom mappings and runtime provenance.
A short actual-mutation preflight runs the same kernel in a temporary folder.
No MC-specific acceptance rules were added to either calculator adapter.

Nine exported standalone 10-attempt jobs completed using real EMT,
MACE 0.3.17 with the validated checkpoint, and CHGNet 0.4.2, covering canonical,
SGC and fixed-site GC. The new MACE GC 80-attempt validation with per-rejection
auditing also completed. These are smoke tests, not statistical convergence.
Two independent EMT comparison cases executed concurrently and aggregated
successfully. The local scheduler-array workers were invoked directly;
no real SLURM queue was accessed. The browser Designer, Job Builder and Energy
Comparison handoff passed again.

A single shared activation is sourced before any private managed Python
bootstrap. The preflight may install missing Python dependencies in an
isolated reusable overlay, never in the user's site or base environment.
The production receipt binds Python/calculator runtime identity. Native
build remains opt-in, probes actual Torch C++ compile/link and MKL/CUDA
requirements, and does not substitute an incompatible Torch distribution.
Fresh-user network installation and native build are not certified locally.

The developer-only generator in tests/generate-mace-integration.py and its
.cjs companion produce a standalone 35-pair MIT suite using the previous
validation archive (not committed). The suite exercises the actual generated
adapter/code, CPU model conversion, runtime preflight, static energy/forces/
stress, fixed-cell relaxation and seeded Ni-Cr-B MC histories. No model files
are stored in the repository. The suite must be executed on MIT before
claiming native MC or new native package certification.

Still gated: MD and NPT, loading, NEB, serial/coupled protocols, multi-replica
MLIP MC, SGC/GC calibration and potential-distributed execution. Static
Energy Comparison supports concurrent *configurations* in SLURM, not
different potentials in a single submission. Static results are displayed
in Analyze Results, and MC reuses existing history import. Workspaces remain
a separate validation gate. Main remains unchanged.
The exact 80-attempt Ni-B GC and Ni-Cr-B hybrid SGC/GC ASE MACE tests both
completed: GC had 61 accepted / 19 rejected trials and 20 energy rollback
audits; hybrid had 10 accepted / 70 rejected trials and 71 energy audits.
Both reported zero maximum rollback energy error at recorded precision.
The final fingerprint-aware EMT comparison array also completed and
aggregated successfully.
Chromium additionally imported an actual emitted EMT static summary into the
Analyze Results static view. The MIT suite ZIP passed CRC, structure/model
identity and shell-syntax checks; a mock sbatch test confirmed preparation
afterok, the 35-task array and afterany aggregation, including safe failure
when case results are missing. No real scheduler was used.
Final Chromium workspace rerun passed, including imported workspace restore,
CrystalLab, SlabLab, PolyLab and DisloLab project inheritance and transfer.
This supersedes the earlier timed-out workspace test result.

## MIT 35-pair result and workflow validation round (2027-01-01)

Returned archive: all 35 pairs and 70 individual exit codes passed. Verified
source and converted SHA-256, same heads, ID/type/frozen/PBC metadata, 24
shared-geometry energy/force/stress pairs, and identical 320 MC decisions and
final coordinates/types. Maximum absolute E difference 3.64e-11 eV,
force component 2.13e-14 eV/Å, stress component 4.11e-9 eV/Å³. All seven
independent minimization pairs converged at 0.07 eV/Å; the GB endpoints
differed 0.497 eV and 0.116 Å RMS, hence the targeted tighter relaxation.
This is a short deterministic integration result, not statistical sampling
validation. User's previous native preflight needed manually pinned MPI and
lib64 paths. No release to main.

Harden native preparation and production: capture absolute launcher before
loading CUDA/MKL tools, avoid loading Intel SDK merely for runtime headers,
discover matching lib/lib64 and Open MPI libdir, fail on unresolved or mixed
libraries, fingerprint launcher/native library/wrapper/dependencies, check
the actual mapped MPI and LAMMPS libraries when initializing. Native builds
pin the matching compiler wrappers before loading SDKs. This path currently
certifies Open MPI only. Runtime receipt checks and mock missing/mismatched
MPI cases passed locally; actual MIT job verification pending.

Developer-only workflow candidate uses ASE's common numerical orchestration
for both engines with native LAMMPS ML-MACE as the force/energy/virial
evaluator on LAMMPS-selected jobs (not ASE MACE). Static legacy compiler/UI
gating unchanged. Exact package code supports common NVE, NHC-NVT,
isotropic MTK-NPT, constrained Langevin NVT, homogeneous tensile strain,
serial minimization/dynamics, coupled fixed-count canonical/SGC MC and
NEB/CI-NEB. MC velocities are reinitialized after composition mutation.
NEB uses common serial shared calculator, relaxed endpoints, same IDs.
The generator consumes the passed archive, creates 13 paired CPU MACE
groups and two ASE-only CHGNet groups with one stored trusted checkpoint,
atomic JSON results, shared model conversion, a dry-run master submit and
an afterany aggregator. No checkpoint or actual simulation data committed.

Existing static routes remain unchanged and these new methods are explicitly
validation-only pending real MIT runs. No clean-user bootstrap or native
rebuild is requested in this round. GC-MD, mechanical grip/shear loading,
general UI routing, long-run statistical equivalence and clean-user
certification remain unvalidated. Main and workspace redesign on hold by
user direction.
