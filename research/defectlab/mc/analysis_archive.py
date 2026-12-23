"""Build a non-destructive ZIP64 analysis bundle of a completed results tree."""
import argparse
import json
import os
from pathlib import Path
import zipfile


def pack(results, output, no_snapshots=False, no_restarts=False):
    results, output = Path(results).resolve(), Path(output).resolve()
    if not results.is_dir():
        raise ValueError('Results folder not found')
    if results == output or results in output.parents:
        raise ValueError('Archive must be outside results/')
    if output.exists():
        raise FileExistsError(output)
    temp = output.with_name(output.name+'.tmp')
    if temp.exists():
        raise FileExistsError(temp)
    omitted, included = [], 0
    try:
        with zipfile.ZipFile(temp, 'x', compression=zipfile.ZIP_DEFLATED,
                             compresslevel=3, allowZip64=True) as archive:
            for file in sorted(results.rglob('*')):
                if file.is_symlink() or not file.is_file():
                    continue
                rel = file.relative_to(results)
                name = file.name
                if rel==Path('analysis-archive.json'):
                    reason='prior archive manifest replaced in new archive'
                elif name=='execution.log' or (name.startswith('mc_engine_') and name.endswith(('.log','.log.gz'))):
                    reason='redundant MC diagnostic transcript; source retained'
                elif no_snapshots and name.startswith('snapshot_') and name.endswith('.dump'):
                    reason='periodic MC snapshot excluded by request'
                elif no_restarts and name.endswith('.restart'):
                    reason='restart excluded by request'
                else:
                    archive.write(file, str(Path('results')/rel),
                                  compress_type=zipfile.ZIP_STORED if name.endswith('.gz') else zipfile.ZIP_DEFLATED)
                    included += 1
                    continue
                omitted.append({'path':str(rel),'bytes':file.stat().st_size,'reason':reason})
            archive.writestr('results/analysis-archive.json',json.dumps({
                'schema':'simsforge.analysis-archive.v1','files':included,'omitted':omitted,
                'note':'Source results remain unchanged. Extract the ZIP before importing results into Analyze Results.'
            },indent=2)+'\n')
        os.replace(temp,output)
    except BaseException:
        temp.unlink(missing_ok=True)
        raise
    return included, len(omitted)


def cli():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results',default='results',type=Path)
    p.add_argument('--output',default='analysis.zip',type=Path)
    p.add_argument('--no-snapshots',action='store_true',help='Exclude periodic MC snapshots; do not use when analyzing structural evolution.')
    p.add_argument('--no-restarts',action='store_true',help='Exclude binary restart files; final structures remain included.')
    args=p.parse_args()
    included, omitted=pack(args.results,args.output,args.no_snapshots,args.no_restarts)
    print(f'{args.output}: {included} files included, {omitted} omitted. Original results unchanged.')
    return 0


if __name__=='__main__':
    raise SystemExit(cli())
