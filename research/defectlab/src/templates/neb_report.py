"""Summarize the native LAMMPS two-phase NEB log and final replicas."""
import csv
import json
import math
import re


def run_report(root, plan, results=None):
    results = root / 'results' if results is None else results
    n = plan['image_count']
    logfile = (results / 'initialize.log').read_text(encoding='utf-8', errors='replace')
    climbing = None
    sections = [[], []]
    table = False
    for line in logfile.splitlines():
        line = line.strip()
        m = re.fullmatch(r'Climbing replica\s*=\s*(\d+)', line)
        if m:
            climbing = int(m[1])
            table = False
        elif 'MaxReplicaForce' in line and line.startswith('Step'):
            table = True
        elif table:
            fields = line.split()
            if len(fields) != 9 + n * 2 or not fields[0].isdigit():
                continue
            try:
                row = [float(v) for v in fields]
            except ValueError:
                continue
            sections[int(climbing is not None)].append(row)
    if climbing is None or not all(sections):
        raise ValueError('Both the standard and the climbing-image NEB log tables are required.')
    phase1, phase2 = (rows[-1] for rows in sections)
    if not all(map(math.isfinite, phase1 + phase2)):
        raise ValueError('The replica log contains a non-finite force, energy, or reaction coordinate.')
    tol = plan['force_tolerance_eV_A']
    end_tol = plan['endpoint_tolerance_eV_A']
    warnings = []
    if phase1[1] > tol:
        warnings.append('The initial band did not meet the requested force tolerance.')
    if phase2[1] > tol:
        warnings.append('The climbing-image band did not meet the requested force tolerance.')
    rid, energy = phase2[9::2], phase2[10::2]
    if abs(rid[0]) > 1e-7 or abs(rid[-1] - 1) > 1e-7 or any(b <= a for a, b in zip(rid, rid[1:])):
        warnings.append('The final reaction coordinate has repeated or invalid images.')
    if not 1 < climbing < n:
        warnings.append('An interior climbing image was not found.')
    elif phase2[6] <= 0 or phase2[7] <= 0 or max(energy) - energy[climbing-1] > 1e-5:
        warnings.append('The climbing image is not the highest point above both endpoints.')
    same_distance = lambda a, b: math.sqrt(sum(
        (x - y - round((x - y) / (hi - lo)) * (hi - lo) if periodic else x - y)**2
        for x, y, lo, hi, periodic in zip(a, b, plan['bounds']['lo'], plan['bounds']['hi'], plan['pbc'])
    ))
    initial_relaxed, endpoint_forces = [], []
    final = []
    for i in range(1, n+1):
        image = results / f'neb_image_{i}.data'
        data = image.read_text(encoding='utf-8')
        if not re.search(rf'^\s*{plan["atom_count"]}\s+atoms\s*$', data, re.M):
            raise ValueError(f'Image {i} has the wrong atom count.')
        if i not in (1, n):
            continue
        atoms = re.split(r'^Atoms[^\n]*\n', data, maxsplit=1, flags=re.M)
        for line in atoms[1].splitlines():
            cols = line.split()
            if cols and cols[0].isdigit() and int(cols[0]) == plan['probe']['id']:
                final.append(tuple(map(float, cols[2:5])))
                break
            if cols and not cols[0].isdigit():
                break
        dump = (results / f'endpoint_{i}.dump').read_text(encoding='utf-8').split('ITEM: ATOMS id type x y z fx fy fz\n', 1)
        rows = [line.split() for line in dump[1].splitlines() if line.strip()]
        if len(rows) != plan['atom_count']:
            raise ValueError(f'Endpoint {i} has the wrong atom count.')
        endpoint_forces.append(math.sqrt(sum(float(v)**2 for row in rows for v in row[5:8])))
        probe_row = next(row for row in rows if int(row[0]) == plan['probe']['id'])
        initial_relaxed.append(tuple(map(float, probe_row[2:5])))
    if len(final) != 2 or not all(math.isfinite(v) for point in final + initial_relaxed for v in point):
        raise ValueError('The final endpoint probe positions are missing or invalid.')
    if any(not math.isfinite(f) or f > end_tol * (1+1e-7) for f in endpoint_forces):
        warnings.append('At least one endpoint did not meet its preliminary relaxation tolerance.')
    initial_sep = same_distance(*initial_relaxed)
    final_sep = same_distance(*final)
    drift = [same_distance(a, b) for a, b in zip(plan['seed_endpoints_A'], final)]
    if min(initial_sep, final_sep) < 0.2:
        warnings.append('The endpoint probes relaxed into the same site.')
    if max(drift) >= 0.5 * plan['seed_hop_distance_A']:
        warnings.append('An endpoint probe moved by at least half the original hop distance; check site identity.')
    with (results / 'neb_profile.csv').open('w', newline='', encoding='utf-8') as file:
        writer = csv.writer(file)
        writer.writerow(['image', 'normalized_reaction_coordinate', 'energy_eV',
                         'energy_above_start_eV', 'climbing_image'])
        for i, (reaction, en) in enumerate(zip(rid, energy), 1):
            writer.writerow([i, reaction, en, format(en-energy[0], '.10g'), int(i == climbing)])
    report = {**plan, 'converged': not warnings, 'warnings': warnings,
              'standard_end_iteration': int(phase1[0]), 'climbing_end_iteration': int(phase2[0]),
              'standard_max_replica_force_eV_A': phase1[1], 'climbing_max_replica_force_eV_A': phase2[1],
              'climbing_image': climbing, 'endpoint_preliminary_force_norms_eV_A': endpoint_forces,
              'endpoint_probe_displacement_A': drift, 'final_endpoint_probe_separation_A': final_sep,
              'forward_barrier_eV': None if warnings else phase2[6],
              'reverse_barrier_eV': None if warnings else phase2[7]}
    (results / 'neb_summary.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    return report
