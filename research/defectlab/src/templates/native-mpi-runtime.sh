#!/bin/bash
# Native CPU MACE runtime certification, currently Open MPI (the MIT-tested
# stack). Do not infer compatibility from "mpirun" being present on PATH.
sf_native_mpi_runtime() {
    local phase="$1" prefix="$2" launcher="$MACE_MPI_LAUNCHER"
    local ompi_info="$(dirname "$launcher")/ompi_info" lib mpi_dir ldinfo version
    [[ -x "$ompi_info" ]] || { echo "No matching ompi_info beside $launcher; native MACE currently certifies Open MPI only." >&2; return 2; }
    mpi_dir=$("$ompi_info" --path libdir --parsable | awk -F: '$1=="path" && $2=="libdir" {sub(/^path:libdir:/,""); print; exit}') || return 2
    [[ -d "$mpi_dir" ]] || { echo 'Could not identify launcher MPI library directory.' >&2; return 2; }
    export LD_LIBRARY_PATH="$mpi_dir:$LD_LIBRARY_PATH"
    version=$("$launcher" --version 2>&1) || return 2
    [[ "$version" == *"Open MPI"* ]] || { echo "Unsupported MPI launcher: $version" >&2; return 2; }
    ldinfo=$(ldd "$MACE_EXPECTED_LIBRARY") || return 2
    if grep -q 'not found' <<< "$ldinfo"; then
        echo 'Unresolved native MACE runtime libraries:' >&2
        grep 'not found' <<< "$ldinfo" >&2
        return 2
    fi
    lib=$(awk '$1 ~ /^libmpi\.so(\.|$)/ && $2=="=>" {print $3; exit}' <<< "$ldinfo")
    [[ -n "$lib" && -r "$lib" && -r "$mpi_dir/$(basename "$lib")" && "$(realpath "$lib")" == "$(realpath "$mpi_dir/$(basename "$lib")")" ]] || {
        echo "MPI mismatch: native lib links $lib, launcher uses $mpi_dir" >&2; return 2;
    }
    local dep
    while IFS= read -r dep; do
        [[ -r "$mpi_dir/$(basename "$dep")" && "$(realpath "$dep")" == "$(realpath "$mpi_dir/$(basename "$dep")")" ]] || {
            echo "Open MPI support library resolves outside launcher library directory: $dep" >&2; return 2;
        }
    done < <(awk '$1 ~ /^libopen-(rte|pal)\.so/ && $2=="=>" {print $3}' <<< "$ldinfo")
    # Cross-check the actual CLI when installed, including the liblammps
    # selected by the dynamic linker. No execution on the login node.
    if [[ -x "$prefix/bin/lmp" ]]; then
        local cliinfo clilib
        cliinfo=$(ldd "$prefix/bin/lmp") || return 2
        clilib=$(awk '$1 ~ /^liblammps.*\.so(\.|$)/ && $2=="=>" {print $3; exit}' <<< "$cliinfo")
        [[ -n "$clilib" && -r "$clilib" && "$(realpath "$clilib")" == "$MACE_EXPECTED_LIBRARY" ]] &&
          ! grep -q 'not found' <<< "$cliinfo" || { echo 'Native lmp resolves a different or incomplete library.' >&2; return 2; }
    fi
    export MACE_EXPECTED_MPI_LIB="$(realpath "$lib")"
    # Plain atomic receipt; production must use the same library, launcher,
    # dynamically resolved dependencies and wrapper/source identity.
    python3 - "$phase" "$version" "$ldinfo" <<'PY'
import hashlib, json, os, pathlib, sys, tempfile
p=pathlib.Path('.simsforge-native-runtime.json')
def identify(path):
    p=pathlib.Path(path).resolve()
    h=hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(2**20),b''):h.update(block)
    return {'path':str(p),'sha256':h.hexdigest()}
d={k:os.environ[k] for k in ('MACE_EXPECTED_PYROOT','MACE_LAMMPS_SOURCE_COMMIT')}
for k in ('MACE_EXPECTED_LIBRARY','MACE_EXPECTED_MPI_LIB','MACE_MPI_LAUNCHER'):
    d[k]=identify(os.environ[k])
# Strip randomized virtual addresses. Resolve all reported shared libraries.
d['dependencies']=sorted({str(pathlib.Path(line.split('=>',1)[1].strip().split()[0]).resolve())
                          for line in sys.argv[3].splitlines() if '=>' in line})
d['mpi_version']=sys.argv[2]
wrapper=pathlib.Path(d['MACE_EXPECTED_PYROOT'])/'lammps'
d['wrapper_files']={name:identify(wrapper/name) for name in ('__init__.py','core.py','numpy_wrapper.py') if (wrapper/name).is_file()}
if p.exists():
    if json.loads(p.read_text())!=d:raise SystemExit('Native runtime changed after preparation; rerun preflight in a fresh export.')
elif sys.argv[1]!='prepare':
    raise SystemExit('Native runtime preparation receipt missing.')
else:
    with tempfile.NamedTemporaryFile('w',dir=p.parent,delete=False) as f:
        json.dump(d,f,indent=2,sort_keys=True);f.write('\n');f.flush();os.fsync(f.fileno());tmp=f.name
    os.replace(tmp,p)
print('simsForge: certified native MPI launcher',d['MACE_MPI_LAUNCHER']['path'])
PY
}
