# simsForge 1.0: project-centered architecture

**Design principle:** Make simple simulations effortless, complex simulations possible, and scientifically inconsistent simulations difficult.

**UX principle:** Ask only what matters, when it matters, and never ask twice.

**Scientific principle:** Freedom during design. Rigor during execution. Reproducibility by design, not by obligation.

## Baseline audit: 2026-12-28

Main inspected at `1ed9a1cf9c82bf65fcba2a62c87919a2b4ca6fa7`. Existing work should be retained:

| Current component | Existing responsibility | Migration decision |
|---|---|---|
| `projects/projects.js`, `project-stage.js` | v1 stage plans, manual review, prerequisite gates and context URLs | Preserve v1 projects; adapt the context interface to workspace drafts. Do not migrate destructively. |
| `project-store.js` | IndexedDB singleton/stage-scoped configurations, designer drafts, compiled inputs, potential files and packages | Keep stage storage as the execution adapter. Add explicit isolated workspace draft slots. Do not treat a mutable draft as an immutable structure. |
| `workflow.js` | navigation, form drafts, handoff, stale flags | Retain existing behavior; empty workspace sessions must not inherit unrelated prior stage settings. |
| CrystalLab / PolyLab / SlabLab / DisloLab | generation, geometry, initial atomic chemistry, metadata, site catalogs | Keep generation engines. Surface chemical domain without forcing initial populations or lattice choices. |
| Simulation Designer | protocol, species mapping, potential validation, MC / MD / NEB, numerical settings | Preserve existing compiler and runtime contracts. Later provide protocol templates, explicit initialization, and method-specific chemistry. |
| Energy Comparison / Potential Comparison | isolated comparison drafts and case/model metadata | Reuse adapters, not duplicate engines. Potential comparison planning is still gated. |
| Job Builder / compiler / package / MC | condition/replica construction and execution, runtime checks, retention | Do not change physics or HPC execution while validations run. Gate workspace production until provenance is bound to compiled inputs. |
| Analyze / Knowledge Library | result schemas, SGC calibrations, isotherms and reusable knowledge | Later register result assets with provenance and compatibility checks. Do not make thermodynamic knowledge universally transferable. |

## Scientific object boundaries

| Entity | Owns | Does not own |
|---|---|---|
| Project | name, objective, chemical domain, potential-family and method preferences | Initial population, temperature or ensemble constraints |
| Chemistry preset | nominal composition, later ordering and sublattice rules | An atomic arrangement, a calibrated chemical potential |
| Structure | immutable atomic coordinate payload, actual populations, geometry/metadata, candidate catalog, SHA-256, lineage | Unique potential or future simulation moves |
| Potential model | exact model identity, family, version, parameterization files/checksums, engine and compatibility | Proof of scientific accuracy |
| Investigation | objective, references, logical workflow, dependencies | Individual realized results |
| Condition | immutable realization of protocol parameters, initialization policy, chemistry targets, potential and structure references | Random replica behavior |
| Replica | seed, realized initial configuration, runtime manifest, execution/condition identity | Assumed statistical independence just because seeds differ |
| Result | raw outputs, observables, extraction version, run identifiers and checksums | Automatic scientific acceptance |
| Knowledge asset | reference/calibration data, validity domain, reference conventions | Cross-potential or cross-temperature reuse without explicit compatibility |

Three definitions are distinct: available species (project domain), physically present species (structure), and allowed evolving species (protocol). SGC changes species populations at fixed total atom number; GC changes particle number. Canonical compositional sampling preserves numbers. A composition target in SGC is not a canonical constraint and needs potential-specific thermodynamic calibration. No silent equiatomic initialization. An absent interstitial species can participate in a later GC or deterministic occupation study only when explicitly mapped to the relevant potential and allowed sites.

### Identity, inheritance and immutable provenance

- Project preferences are defaults, not constraints on every investigation. A potential need only support all the species that a particular calculation will use.
- Project chemistry changes are explicit; they cannot invalidate already pinned structure or preset records.
- Each saved atomic file is a new snapshot with an independent ID, even when bytes match a previous snapshot. The optional parent reference is provenance, not a mutable pointer. File and metadata/site catalog checksums are separate.
- Once a draft is seeded or transferred, assigning a different structure requires a new investigation in this preview. Later, investigation revisions can preserve previous scientific states.
- A structure can be reused by different investigations and potentials. Actual model-file SHA-256, species mapping, initialization policy, compiled workflow, conditions, seeds, runtime and results must be pinned before production.
- Dependency graph and execution validity must be separate from order of planning. Design can be incomplete; packaging must reject invalid/incomplete execution.
- Never use an acceptance status, a green badge or preference assignment as evidence of physics validation.
- Scientific resources are matched by exact model parameterization, ensemble/reference convention, phase/structure context, temperature and other relevant thermodynamic conditions. Do not infer compatibility from filenames alone.

## First vertical slice (this change)

A dedicated workspace UI and schema `simsforge.workspace.v1` are introduced on a non-live development branch. Legacy project data remains in the v1 key. Workspace records are kept in a separate small metadata registry; immutable structure files and associated metadata/catalogs are in a separate IndexedDB asset store. Existing Labs and Simulation Designer use scope tokens of the form `workspace:<project>:<investigation or construction session>`. Legacy tokens and standalone/guided workflows are unchanged.

- One-time questionnaire, all 118 elements, multi-select potential families and method preferences; objective optional. Chemistry and methods can be deferred.
- Separate lists of chemistry presets (at% values sum to 100), declared potential identities, saved structures, and investigation drafts.
- Structure-first: construction session opens existing Lab; transfer to Designer, return to workspace, explicitly save transferred configuration.
- Investigation-first: create a draft without a structure; open Lab or select existing structure; seed a fresh isolated Designer draft from a checksum-verified structure snapshot.
- Import supported LAMMPS orthogonal atomic data with optional matching metadata. This is deliberately the same narrow format the existing designer accepts. Calculate actual composition from atom records; zero-population available species do not become atoms.
- Local project bundle includes saved structures, their associated metadata and candidate catalogs, presets and references. It excludes transient construction sessions, active Lab/Designer drafts, potential binaries, compiled packages and results. Import verifies all hashes, rejects conflicts, and never overwrites a project.
- Potential versions and support are declarations, not certified models; method/preset references are not automatically applied by the existing Designer. Chemical-domain suggestions use a cue, not a filter. Designer still owns numerical inputs.
- Execution packaging from workspace is explicitly gated. Standalone simulations and existing stage planner continue separately.

## Integration roadmap

1. **Validate this foundation**: exercise real Lab transfers for FCC, bicrystal, surface, dislocations; test multiple projects and recovery, portable assets, storage limits, browser layout and legacy regression. Build an explicit workspace migration/import path for v1 project metadata and assets after user review.
2. **Project-aware configuration and protocols**: attach chemistry presets to Lab generation with explicit initial composition versus target composition; specify actual species roles, candidate-site catalogs, local chemical decoration inputs, and actual potential file/model registry. Version draft state. Bind exact model identity and chemical domain to simulation steps and execution manifests.
3. **Scientific investigation runner**: reusable protocols, dependencies, condition matrix and replicas, deterministic configuration generation (single-site scan, progressive occupation, local decoration, constrained enumeration), reference energies, scheduling. Distinguish independent configurations from sequential relaxation-dependent chains.
4. **Execution and discovery**: project-bound package manifests, runtime, results ingestion, derived structure capture, model-aware calibrations and reference energy compatibility. Verify that scientific dependencies and provenance survive export, HPC execution and result import.
5. **Release gates**: finish canonical, SGC and GC validation, ASE and LAMMPS backend checks, NEB and DisloLab stress/wave diagnosis. End-to-end Ni-Cr-B research project tests. Keep live site and unrelated development branches stable until release.

## Testing

From repository root, run:
```sh
node research/defectlab/dev/tests/workspace-model.cjs
node research/defectlab/dev/tests/workspace-context.cjs
node research/defectlab/dev/tests/workspace-storage.cjs
```
The storage test uses an in-memory IndexedDB transaction double, not a real browser. For browser integration, install Playwright and its Chromium in a test environment, serve the repository root on localhost (e.g. `python3 -m http.server 8765`), then run:
```sh
node research/defectlab/dev/tests/workspace-browser.cjs
```
Set `CHROMIUM_PATH` if using a system executable; `SIMFORGE_TEST_URL` can point to another local defectlab root. The browser scenario creates a Ni-Cr-B project, registers a model and preset, opens CrystalLab, captures a real structure, opens a new investigation with the saved configuration, checks the isolated draft, exports/imports/reopens and captures desktop/mobile screenshots. The executor used for this initial change has Playwright but no usable Chromium binary; do not classify this scenario as passing until it runs successfully.

## Open questions before production

- Browser quota and durable backing storage for large projects; portable JSON is deliberately limited to 128 MiB and individual structure payloads to 64 MiB.
- Atomic workspace persistence and portable draft revision archive beyond the preview's small localStorage metadata + IndexedDB structure asset design; orphan recovery and multi-tab edit leases.
- Exact metadata schema for potential versions and files, reusable initialization policies, analyses and resource compatibility. Model identities alone are not sufficient.
- Solution to user study dependencies and branching without a rigid linear wizard.
- Full build-from-project chemistry prepopulation, NEB path bundles, energy comparison project hooks, results lineage and Computational Methodology Report.

## Phase 2: chemistry inheritance preview

- Project chemical domain lists possible species; it does not populate atomic sites. Fresh Lab sessions suggest the first listed element with a known lattice prototype. Existing drafts take precedence. Presets are applied only on explicit request to substitutional sites, and do not add interstitials or set a reservoir.
- All four Lab inputs use the project domain at transfer. The Designer includes the whole domain in potential discovery while retaining exact atom-type mappings. Project potential coverage is a declared compatibility check, not proof of potential file coverage or runtime suitability.
- The Designer can explicitly declare an unpopulated element in a simple orthogonal atomic data file. Declaration appends a new type and mass, without changing coordinates, IDs, counts, site catalog, or MC permissions. Immutable original files are preserved; pinned structures accept only an exact replay of the recorded declaration chain. Files with additional sections are intentionally rejected by this action.
- SGC UI documents the existing prescribed/probe, knowledge-guided and calibration initialization semantics. No runtime acceptance, sampling, thermodynamics, or compiler algorithms changed. Workspace execution packaging remains disabled.
- Deterministic adsorption/void scans, local-neighbor decoration, reusable protocol templates, potential file identity, and production provenance binding remain subsequent work.
