"""Run the compiled DefectLab simulation from its package root."""
import csv
import math
import json
import os
from pathlib import Path
import re
import subprocess
import shlex
import shutil
import sys


BATCH_SCHEMA = 'simsforge.neb-batch.v1'


def launch(root, job, env, rel, extra='', input_file='sims_file/main.in'):
    if job.get('execution_interface') == 'python':
        n = int(job.get('nodes', 1)) * int(job.get('mpi_processes_per_node', 1))
        prefix = shlex.split(job['mc_mpi_launcher'].replace('{ranks}', str(n))) if job.get('environment') == 'hpc' or n > 1 else []
        flags = ['-partition', f'{n}x1'] if (root/'sims_file/neb_plan.json').is_file() else []
        flags += shlex.split(extra)
        command = prefix + [sys.executable, str(root/'_execute_impl.py'), '--lammps-worker', str(n), input_file, rel+'/initialize.log', *flags]
        print(shlex.join(command), flush=True)
        with (root / rel / 'execution.log').open('w', encoding='utf-8') as transcript:
            return subprocess.call(command, cwd=root, env=env, stdout=transcript, stderr=subprocess.STDOUT)
    command = job['launch_command'] + f' -log {rel}/initialize.log' + extra
    print(command, flush=True)
    with (root / rel / 'execution.log').open('w', encoding='utf-8') as transcript:
        return subprocess.call(command, shell=True, cwd=root, env=env,
                               stdout=transcript, stderr=subprocess.STDOUT)


def batch(root, job, env, manifest):
    """Run one independent replica job at a time using the same MPI ranks."""
    from neb_report import run_report

    paths = manifest['paths']
    if not 2 <= len(paths) <= 80 or len({p['id'] for p in paths}) != len(paths):
        raise ValueError('Invalid NEB batch selection.')
    rows = []
    for i, p in enumerate(paths, 1):
        pid = p['id']
        slot = f'{i:03}'
        directory = f'neb-paths/{slot}-{pid}'
        plan = p['plan']
        if (not re.fullmatch(r'[A-Za-z0-9_-]{1,64}', pid)
                or p['directory'] != directory or p['slot'] != slot
                or plan['schema'] != 'simsforge.neb.v1' or plan['path_id'] != pid
                or plan['image_count'] != manifest['image_count']):
            raise ValueError('Invalid NEB batch path or common settings.')
        rows.append(dict(id=pid, label=p['label'], directory=directory,
                         status='pending', returnCode=None,
                         family=plan.get('family'), region=plan.get('region')))
    doc = dict(schema='simsforge.neb-batch-results.v1',
               imageCount=manifest['image_count'], paths=rows)
    dest = root / 'results' / 'neb-batch.json'

    def record():
        tmp = dest.with_suffix('.tmp')
        tmp.write_text(json.dumps(doc, indent=2, allow_nan=False)+'\n', encoding='utf-8')
        tmp.replace(dest)

    record()
    accepted = 0
    for index, (p, row) in enumerate(zip(paths, rows), 1):
        print(f"NEB path {index}/{len(paths)}: {row['label']}", flush=True)
        rel = 'results/' + row['directory']
        out = root / rel
        row['status'] = 'running'
        record()
        try:
            out.mkdir(parents=True)
            code = launch(root, job, env, rel,
                          f" -pscreen none -var sfnebslot {p['slot']} -var sfnebout {rel}")
            row['returnCode'] = code
            if code:
                raise ValueError(f'LAMMPS exited with status {code}; see execution.log.')
            report = run_report(root, p['plan'], results=out)
            row['status'] = 'completed'
            accepted += bool(report['converged'])
        except (OSError, ValueError, IndexError, KeyError, StopIteration) as err:
            row['status'] = 'failed'
            row['error'] = str(err).replace(str(root) + os.sep, '')
            print(f"NEB path {row['id']}: {row['error']}", file=sys.stderr, flush=True)
        record()
    print(f'{accepted}/{len(paths)} paths passed validation. Open the results folder in Analyze Results.')
    return 0 if accepted == len(paths) else 2


def energy_comparison(root, job, env, manifest, selected=None, aggregate=False):
    cases = manifest['cases']
    if not 2 <= len(cases) <= 80 or manifest['reference'] != 'C001':
        raise ValueError('Invalid energy comparison selection.')
    settings = manifest['settings']
    command = job['launch_command']
    suffix = ' -in sims_file/main.in'
    if job.get('execution_interface') != 'python' and not command.endswith(suffix):
        raise ValueError('Unexpected native LAMMPS command.')
    rows = []
    for i, case in enumerate(cases, 1):
        cid = f'C{i:03}'
        if case['id'] != cid:
            raise ValueError('Invalid comparison case ID.')
        rows.append(dict(id=cid, label=case['label'], counts=case['counts'],
                         atom_count=case['atom_count'], status='pending',
                         boundary=case.get('boundary', manifest['boundary']), relax=case.get('relax', settings['relax']),
                         geometry=case.get('geometry'), parent=case.get('parent'), frozen_atom_count=case.get('frozen_atom_count', 0)))
    dest = root / 'results' / 'energy-comparison.json'
    metadata = json.loads((root / 'results' / 'metadata.json').read_text())
    doc = dict(schema='simsforge.energy-comparison-results.v1',
               reference='C001', settings=settings, boundary=manifest['boundary'],
               energy_model=metadata.get('energy_model'), exportId=metadata.get('exportId'),
               projectStage=metadata.get('projectStage'), relationships=manifest.get('relationships', []), cases=rows)

    def record():
        ref = rows[0]
        for row in rows:
            row['delta_energy_eV'] = (row['energy_eV'] - ref['energy_eV']
                                      if ref['status'] == row['status'] == 'converged' else None)
        tmp = dest.with_suffix('.tmp')
        tmp.write_text(json.dumps(doc, indent=2, allow_nan=False)+'\n', encoding='utf-8')
        tmp.replace(dest)

    if selected is not None and not 1 <= selected <= len(rows):
        raise ValueError('Invalid array case index.')
    if aggregate:
        for row in rows:
            path = root / 'results' / 'comparisons' / row['id'] / 'case-status.json'
            try:
                saved = json.loads(path.read_text())
                if saved['id'] != row['id'] or saved['status'] not in ('converged','nonconverged','failed'):
                    raise ValueError('Invalid case status')
                row.update(saved)
            except (OSError, ValueError, KeyError):
                row.update(status='failed', error='Missing or invalid task result; inspect scheduler logs.')
    elif selected is None:
        record()
    for row in ([] if aggregate else rows if selected is None else [rows[selected-1]]):
        cid = row['id']
        rel = 'results/comparisons/' + cid
        out = root / rel
        row['status'] = 'running'
        if selected is None:
            record()
        print('Energy comparison: '+cid+' '+row['label'], flush=True)
        try:
            out.mkdir(parents=True)
            # Preserve the exact pre-minimization input for local adsorption-site analysis.
            shutil.copyfile(root / 'configuration' / 'comparison' / (cid + '.data'), out / 'initial.data')
            case_input = 'sims_file/comparison_'+cid+'.in'
            case_job = job if job.get('execution_interface') == 'python' else dict(job, launch_command=command[:-len(suffix)]+' -in '+case_input)
            code = launch(root, case_job, env, rel, input_file=case_input)
            row['returnCode'] = code
            if code:
                raise ValueError(f'LAMMPS exited with status {code}; inspect execution.log.')
            with (out/'energy.csv').open(newline='', encoding='utf-8') as f:
                measurements = list(csv.DictReader(f))
            if len(measurements) != 1 or not (out/'final.data').is_file():
                raise ValueError('Missing or incomplete minimization outputs.')
            values = {k: float(measurements[0][k]) for k in
                      ('energy_eV','atoms','force_norm_eV_A','max_force_eV_A','pressure_bar','volume_A3')}
            if not all(math.isfinite(x) for x in values.values()) or values['atoms'] != row['atom_count'] or values['volume_A3'] <= 0 or min(values['force_norm_eV_A'], values['max_force_eV_A']) < 0:
                raise ValueError('Invalid energy, forces, volume or atom count.')
            row.update(values)
            dims = [measurements[0].get(k) for k in ('lx_A','ly_A','lz_A')]
            if all(x is not None for x in dims):
                dims = [float(x) for x in dims]
                if not all(math.isfinite(x) and x > 0 for x in dims):
                    raise ValueError('Invalid final box dimensions.')
                row['final_box_lengths_A'] = dims
            if row.get('geometry') == 'molecule' and row['atom_count'] == 2:
                coords = []
                in_atoms = False
                for line in (out/'final.data').read_text().splitlines()[1:]:
                    text = line.split('#', 1)[0].strip()
                    if not text:
                        continue
                    if text == 'Atoms':
                        in_atoms = True
                        continue
                    if in_atoms:
                        if text[0].isalpha():
                            break
                        cols = text.split()
                        coords.append([float(x) for x in cols[2:5]])
                        if len(coords) == 2:
                            break
                if len(coords) == 2 and all(len(p) == 3 for p in coords):
                    distance = math.dist(*coords)
                    if math.isfinite(distance):
                        row['final_bond_length_A'] = distance

            log = (out/'initialize.log').read_text(errors='replace')
            stop = re.findall(r'Stopping criterion\s*=\s*([^\r\n]+)', log)
            row['stopping_criterion'] = stop[-1].strip() if stop else 'not reported'
            force_ok = values['force_norm_eV_A'] <= settings['ftol']
            pressure_ok = row['relax'] != 'iso' or abs(values['pressure_bar']) <= settings['ptol']
            row['status'] = 'converged' if force_ok and pressure_ok and bool(stop) else 'nonconverged'
        except (OSError, ValueError, KeyError, TypeError) as e:
            row['status'] = 'failed'
            row['error'] = str(e).replace(str(root)+os.sep, '')
            print(cid+': '+row['error'], file=sys.stderr, flush=True)
        if selected is not None:
            out.mkdir(parents=True, exist_ok=True)
            tmp = out / 'case-status.tmp'
            tmp.write_text(json.dumps(row, allow_nan=False))
            tmp.replace(out / 'case-status.json')
            return 0 if row['status'] == 'converged' else 2
        record()
    if aggregate:
        record()
    with (root/'results'/'energy-comparison.csv').open('w', newline='', encoding='utf-8') as f:
        fields = ['id','label','status','atom_count','energy_eV','delta_energy_eV','force_norm_eV_A','max_force_eV_A','pressure_bar','volume_A3','stopping_criterion']
        writer = csv.DictWriter(f,fieldnames=fields,extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)
    count = sum(r['status']=='converged' for r in rows)
    print(f'{count}/{len(rows)} relaxations passed tolerances. Import results/ in Data Analyzer.')
    return 0 if count == len(rows) else 2


def lammps_worker(args):
    n, input_file, log_file, *flags = args
    n = int(n)
    comm = None
    if n > 1 or '-partition' in flags:
        from mpi4py import MPI
        comm = MPI.COMM_WORLD
        if comm.size != n:
            raise RuntimeError('MPI rank count differs from requested allocation.')
    from lammps import lammps
    lmp = None
    try:
        lmp = lammps(cmdargs=['-log', log_file, *flags], **({'comm': comm} if comm is not None else {}))
        lmp.file(input_file)
        lmp.close()
        lmp = None
    except BaseException:
        import traceback
        traceback.print_exc()
        if comm is not None:
            comm.Abort(1)
        raise
    return 0

def main():
    if sys.argv[1:2] == ['--lammps-worker']:
        return lammps_worker(sys.argv[2:])
    root = Path(__file__).resolve().parent
    job = json.loads((root / 'config.json').read_text(encoding='utf-8'))['job']
    results = root / 'results'
    plan_file = root / 'sims_file' / 'neb_plan.json'
    neb = plan_file.is_file()
    comparison = root / 'configuration' / 'energy-comparison.json'
    args = sys.argv[1:]
    selected = None
    aggregate = False
    if args:
        if comparison.is_file() and args == ['--aggregate']:
            aggregate = True
        elif comparison.is_file() and len(args) == 2 and args[0] == '--case':
            selected = int(args[1])
        else:
            raise ValueError('Unknown execution arguments.')
    if selected is None and not aggregate and (neb or comparison.is_file()) and results.exists() and any(p.name not in {'metadata.json','runtime.json','project-stage.json'} for p in results.iterdir()):
        print('Archive or empty results/ before rerunning this comparison or NEB batch.', file=sys.stderr)
        return 2
    results.mkdir(exist_ok=True)
    manifest = root / 'configuration' / 'simsforge-project.json'
    if manifest.is_file():
        (results / manifest.name).write_bytes(manifest.read_bytes())
    env = os.environ.copy()
    env['OMP_NUM_THREADS'] = str(job['threads_per_process'])
    if comparison.is_file():
        return energy_comparison(root, job, env, json.loads(comparison.read_text(encoding='utf-8')), selected, aggregate)
    plan = json.loads(plan_file.read_text(encoding='utf-8')) if neb else None
    if plan and plan.get('schema') == BATCH_SCHEMA:
        return batch(root, job, env, plan)
    code = launch(root, job, env, 'results', ' -pscreen none' if neb else '')
    if code or not neb:
        if code and neb:
            print('LAMMPS failed; see results/execution.log and the replica logs.', file=sys.stderr)
        return code
    from neb_report import run_report
    try:
        report = run_report(root, plan)
    except (OSError, ValueError, IndexError, KeyError, StopIteration) as err:
        print(f'NEB report incomplete: {err}. See results/execution.log.', file=sys.stderr)
        return 2
    print('See results/neb_summary.json and results/neb_profile.csv.')
    return 0 if report['converged'] else 2


if __name__ == '__main__':
    sys.exit(main())
