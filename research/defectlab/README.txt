simsForge integrated website handoff

See WEBSITE-UPDATE.md for deployment and the current feature checklist. The entries below are historical release notes, not the capabilities of this integrated copy.

SimsForge platform v0.13.0 (DefectLab BCC release)
Based on stable v0.12.5.1; the experimental CrystalLab custom import is not included.
BCC: {110}, {112}, {123} representative planes sharing [111]; screw-only dislocation initialization with isotropic Volterra field; ideal unrelaxed point defects, BCC octahedral/tetrahedral sites, spatial chemistry, B2 regions, and slip-plane-aware shear grips. Actual glide and core structure depend on the potential and relaxation.
Regression checks: numeric atom counts, screw vectors, site family counts, B2 sublattices, grip counts, LAMMPS record counts; JavaScript syntax and simulated DOM integration. Browser and atomistic relaxation validation outstanding.

SimsForge platform v0.12.5.1 consolidated release
Includes DefectLab v0.12.5.1 and existing CrystalLab, Simulation Designer and Job Builder. Custom import and triclinic integration (v0.13.2) are not included.

SimsForge v0.10.1 / Simulation Designer v0.8.0 / Job Builder v0.2.3
Serve the directory using python3 -m http.server 8000.
NIST links are generated from selected chemistry. Upload original parameter files; no catalog or backend.
Simulation Designer: choose a graphical data tool, configure timing, and drag onto a stage or use Attach. Click an attached tool to edit; remove with ×. Older protocols retain their existing log, trajectory and structure settings. New stages default to thermodynamic logging every 100 steps/iterations. Periodic checkpoints are MD-only. Post-processing writes final.data, final_atoms.lammpstrj and final_summary.csv.
The Job Builder bundles a README.md describing units, output files, and launch instructions. Recompile older stored designs to generate the updated input templates.
Preliminary validation only; verify against NIST and LAMMPS.

Platform v0.9.9: homepage split; standard FCC bulk and (111)/(100)/(110) slabs; frozen IDs transferred via metadata. Keep metadata with data for constraints. Mechanical loading remains unimplemented.

Platform v0.9.10: Defect Geometry supports opt-in automatic shear grip preparation for inserted edge/screw dislocations. Grip membership is based on reference (111) layers and preserved by atom ID. The provisional cutoff heuristic and adjustable geometric x clearance are screening rules, not proof of convergence. No frozen end caps; f f p required. A default 15 nm x clearance is adjustable and the initial core moves inward when needed. The generated geometry and metadata must stay together. The compiler includes mechanical_groups.in but does not constrain or load the grips in this release. The future loading stage will use these groups. EXTXYZ grip property: 0 mobile, 1 lower, 2 upper. Pristine reference exports omit mechanical metadata.

Platform v0.10.0: grip-driven stress (addforce, nominal reference area) and strain rate (move linear, reference centroid separation). Mobile NVT; force-driven grips NVE, prescribed grips not double integrated. Fixed free box padded before each loading stage; global virial stress uses box volume including padding, not specimen volume. Stress loading can still lose atoms at fixed boundaries. Strain grips stop at stage end. No live LAMMPS validation.

Platform v0.10.1: SimsForge branding, CrystalLab and DefectLab entry points, shared simulation infrastructure. Existing paths, storage keys, metadata and simulation templates retained for compatibility.

v0.11.0 CrystalLab: automatic generation, periodic-table random alloy selection,
composition sliders, equiatomic/normalization, deterministic random seed,
chemical colors, zoom and adjustable marker size. Orthogonal HCP cell has four
atoms (two primitive cells). Ordered prototypes: L12, L10, D022, B2, D03, L21,
D019. D022 axial ratio refers to c/(2a). D03/L21 use twice the BCC parent a;
D019 uses doubled basal repeats. B19 deferred (orthorhombic transformation).
FCC random slabs retain 100/110/111; other structures use cell-normal slabs.
Custom import, partial order, arbitrary surfaces and triclinic support deferred.
Prototype geometry is a starting configuration, not a stability prediction.

Version 0.11.1: random alloy composition modes, live total, versioned CrystalLab scripts. Ordered prototypes unchanged.


SimsForge v0.12.0 consolidated release
CrystalLab v0.11.5 with v0.11.4 surface geometry; DefectLab v0.12.0 host crystal patch. Shared reference data: standard/elements.js. Existing Simulation Designer and Job Builder retained. Serve the directory via HTTP(S). Browser and live LAMMPS regression testing remain outstanding.

 v0.12.3: Modular single-defect card, unified ordered/chemistry object list, boundary panel. Existing overlap restrictions and Ni-based ordered prototypes retained.

DefectLab v0.14.0 HCP preview
Basal and prismatic <a> edge/screw configurations; editable a and c/a.
Orthogonal HCP reference axes X=[2 -1 -1 0], Y=[0 1 -1 0], Z=[0 0 0 1].
Metadata includes four-index orientation and c/a. Initial isotropic Volterra fields only.
HCP vacancy, substitution and substitutional chemistry supported; interstitials,
dumbbells and ordered regions deferred. Prismatic atomic layers are unequally
spaced; grip membership uses actual reference layers, nominal thickness uses
mean layer spacing. No live LAMMPS or OVITO validation yet.

DisloLab v0.14.1
Rebrands the dislocation builder; existing builder URL and IndexedDB key retained.
Defect assembly exposes edge and screw only. Point defect engine retained internally.
BCC edge and screw supported on {110}, {112}, {123}; edge x=[111], y=plane normal, z=x cross y (primitive integer direction). Screw geometry unchanged.
DiffusionLab homepage entry is planned, not functional.
Embedded Chromium tests generated all 12 FCC/BCC/HCP slip/character configurations with automatic grips and JSON metadata. Project store stubbed; no live LAMMPS or OVITO validation. Volterra fields remain unrelaxed isotropic approximations.

SimsForge v0.14.2 - Simulation Designer configuration interface
- Compact summary for active configurations; manual import on direct entry with no project.
- Collapsible review, species mapping and boundary conditions; opens when metadata or species labels require attention.
- Explicit replacement/clear confirmation; validated manual import persists configuration. Current in-session protocol/potential files remain available for review, but saved compiled inputs are invalidated on replacement.
- Full protocol/potential persistence still occurs on compile, as previously.
- JavaScript syntax and targeted state tests passed; full browser tests unavailable in this environment.

DisloLab v0.14.3: nonperiodic simulation-cell buffer
Independent X/Y buffers (nm per face), default 1 nm each, expand the exported box
beyond the nominal material repeat cell and displaced atom envelope. Periodic axes
are unchanged; zero buffer retains a small geometric containment margin.
Buffer is recorded in metadata (angstroms); exportBounds matches both LAMMPS
and EXTXYZ. The preview shows the exported box. Atom coordinates, nominal
loading area and grip grouping are unchanged. Existing loading-stage change_box
padding remains separate; a finite buffer cannot guarantee no atom loss in MD.
Node tests passed for 24 FCC/BCC/HCP slip/character/sign configurations, both
pristine and dislocated exports, mixed PBC, and input validation. No live browser
or LAMMPS execution validation in this environment.

SimsForge v0.14.9: guided stress loading and minimum shrink-wrap boundaries
- New nonperiodic X/Y defaults: m; Z remains p or fixed f when nonperiodic. Automatic shear grips require m m p.
- DisloLab X/Y buffer defaults: 2.5 angstrom per face; existing user-entered values are preserved.
- Stress loading sets grip y velocities and forces to zero during the stage; unfixes the guide at stage end. X/Z dynamics are unchanged. Strain control retains prescribed grip motion.
- No automatic box remapping or added stage padding; m boundaries may expand.
- Legacy mechanical designs with f f p are migrated on restore; recompile all old jobs before packaging (compiled schema 3).
- Restored unchanged missing compiler templates and packager from previous local v0.14.6.1 copy.
- User validated guided stress loading at 800 MPa with m m p; updated build requires runtime validation.

0.15.1 - periodic glide direction (development release)
- New dislocations default to p m p. Uncheck x periodicity for intentional m m p free-surface studies. No x buffer when periodic.
- Periodic seed uses a singly periodic isotropic displacement field; edge geometry removes one Burgers-vector repeat on one side of the slip plane to accommodate the winding. Screw winding is a lattice translation along z. Coordinates are wrapped and minimum distances include periodic x and z.
- This is an unrelaxed initial field, not a traction-free elastic solution. Relaxation, DXA, seam inspection, residual stress and dimension convergence are required. Ordered material intersecting the branch cut can acquire an APB; keep the initial core in matrix and inspect chemistry. Spatial interstitials with periodic edge geometry are not supported.
- Both shear modes accept p m p or m m p. Stress grip y guide retained. Older nonperiodic dislocation data cannot simply be switched to periodic x in the compiler.
- Tested FCC Ni geometry for both Burgers signs and both characters using minimum-image distances; no live LAMMPS or browser integration test performed.

v0.15.1: DisloLab conditional X/Y/Z buffers (zero defaults), periodic-x clearance controls hidden, dynamic grip diagram, optional estimated cutoff with four-layer provisional default. Existing saved draft values are preserved. No change to periodic dislocation construction or loading templates. Syntax and grip recommendation checks performed; browser and LAMMPS execution not tested.

v0.15.4 (DisloLab schematic / worker release)
- Live geometric preview, no atomic point rendering. Generate remains available; downloads and Continue also generate on demand. Worker caches the validated model until structural inputs change. Exact atomic generation and file serialization run in the worker.
- Preview dimensions and atom count are estimates until validation. Color regions are schematic; multi-species occupancy is not a literal atomic map. The 2 million atom limit remains.
- Restored mechanical.js, cubic.js and hcp.js from v0.15.1 because the supplied v0.15.3 archive referenced but omitted them. No changes to compiler, loading templates, Simulation Designer or Job Builder.
- Node worker smoke tests passed for FCC periodic edge, pristine, alloy, ordered slab and gradient. Browser end-to-end verification was blocked by the local browser policy; validate on a staging site before deployment.

v0.15.4.1 (precipitate morphology)
- Platelet z thickness is adjustable, centered at material z midpoint, bounded by the crystallographically rounded material dimensions (excluding vacuum buffers).
- Spheroid: equatorial radius in xy, polar radius along simulation z; x start defines leftmost extent, y and z centered, x end automatic. Equal radii yield a sphere. Existing conservative nonoverlapping x interval policy retained.
- Shared morphology.js validates geometry and assigns lattice sites in the worker and supplies geometry for the schematic. Selection is on reference lattice coordinates before defect displacement, as before. Chemical ordering and mechanical compiler unchanged.
- Old drafts retain existing fields and default platelet depth to the full material thickness at restoration. No periodic wrapping of precipitates beyond the material bounds.
- Geometry unit tests and JavaScript syntax checks performed; browser integration and LAMMPS execution not tested.

v0.15.4.2 (ellipsoid consolidation)
Slab and Ellipsoid are the selectable ordered morphologies. Three semi-axes in nm and rotation about simulation z; center remains at material mid-y and mid-z, with x start anchoring the rotated bounding box. Slider limits use rounded material dimensions; oversized XY axes shrink proportionally on rotation or cell changes. Old rectangular platelets migrate to rounded ellipsoids (not identical atom membership). Existing spheroids migrate to equal XY semi-axes. Geometry tests and JS syntax checks performed; interactive browser and full worker export regression not performed.


v0.15.4.3 (ellipsoid controls)
- Group a, b, c sliders; start x slider with calculated end for ellipsoids.
- Sphere button uses current a radius, limited by remaining x, y and z material extents.
- Migrate positional ordered-region draft fields from prior releases.
- No atomic generation or simulation compiler changes.

 v0.15.5.0: Langevin dynamics with NVE integration, initial/final temperatures, damping, seed and zero random force. Frozen caps excluded from both fixes. Restored missing unchanged templates from v0.15.0.
