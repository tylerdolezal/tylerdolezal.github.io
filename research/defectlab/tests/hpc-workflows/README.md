# simsForge CPU MACE workflow validation (MIT)
This suite is a development gate, not a production release or a clean-user
installation test. It uses the same trusted legacy float64 checkpoint from the
35-pair successful integration run. It does not alter your shared environment.
Run from the extracted directory:

    bash submit.sh --dry-run
    bash submit.sh

One preparation job checks actual native MPI linkage, model conversion and the
two CPU calculators. An afterok array runs 13 paired MACE cases and two
ASE-only CHGNet controls (28 simulations). Each worker independently activates
the single environment and checks each workflow with a one-step probe.
An afterany aggregate writes runs/<id>/summary.json, even if a case failed.
Return the directory (or ZIP the run folder and log files). No edits, exports
or module loads should be needed if the previous installation works.
If preflight fails, return the preparation log rather than patching it.

Matrix: two tighter grain boundary relaxations (start from each preceding
optimizer endpoint), NVE, NVT, isotropic NPT, mixed-boundary slab and frozen
screw dislocation thermal motion, tensile strain-controlled NVT, serial
minimization→NPT→NVT, canonical/SGC NVT→MC→NVT, vacancy NEB/CI-NEB, plus
CHGNet NVT/NPT and CI-NEB. These run a shared ASE-integrator/optimizer
orchestration with either an ASE calculator or *native* LAMMPS ML-MACE
energy/force/virial evaluator. This is not a comparison of different MD
integrator implementations. Coupled stages deliberately reset velocities
after MC, and preserve the atomic state. Static GC/SGC calibration,
GC-MD, explicit gripping/shear and general live UI routing are not enabled.
Tensile validation is homogeneous engineering strain, lateral dimensions fixed.
The short MD jobs establish finite, consistent execution and state continuity;
they are not equilibration, transport, or ensemble-distribution studies.
NEB endpoints are relaxed, images use a minimum-image straight interpolation,
and convergence must be checked before interpreting barriers.
No GPU. One rank and one thread per simulation, 4 concurrent groups by default.
Set SF_MAX_CONCURRENT, SF_SLURM_PARTITION (default mit_normal) or
SF_SLURM_ACCOUNT before submission. All case results are compact CSV/JSON and
final coordinates; no trajectory dumps. The same original checkpoint and
single converted model are shared across all cases in a run.
