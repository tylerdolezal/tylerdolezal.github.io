#!/bin/bash
# Reuse the user's shared activation. If the requested calculator is missing,
# provision a private, reusable overlay, never mutate site or user packages.
# Called only after shared activation and site module setup.
sf_mlip_python_probe() {
    python3 - "$1" <<'PY'
import sys
from importlib import metadata
import numpy, ase
if sys.argv[1] != 'emt':
    import torch
    package = 'mace-torch' if sys.argv[1]=='mace' else 'chgnet'
    metadata.version(package)
print('Python:', sys.version.split()[0], 'ASE:', ase.__version__, 'NumPy:', numpy.__version__)
if sys.argv[1] != 'emt':
    print('Torch:', torch.__version__, 'calculator:', metadata.version(package))
PY
}
sf_mlip_python_fingerprint() {
    python3 - "$1" <<'PYFP'
import hashlib,json,sys
from importlib import metadata
import numpy,ase
d=dict(python=sys.executable,version=sys.version,numpy=numpy.__version__,ase=ase.__version__)
if sys.argv[1]!='emt':
    import torch
    d.update(torch=torch.__version__,torch_path=torch.__file__,cuda=torch.version.cuda,
             calculator=metadata.version('mace-torch' if sys.argv[1]=='mace' else 'chgnet'))
print(hashlib.sha256(json.dumps(d,sort_keys=True).encode()).hexdigest())
PYFP
}
sf_mlip_python_record() {
    local fingerprint
    fingerprint=$(sf_mlip_python_fingerprint "$1") || return 2
    printf '%s\n' "$fingerprint" > .simsforge-python-fingerprint.tmp &&
        mv .simsforge-python-fingerprint.tmp .simsforge-python-fingerprint
}
sf_mlip_python() {
    local engine="$1" potential="$2" phase="$3"
    local receipt=.simsforge-python-runtime base key managed env lock overlay fingerprint
    # A receipt is plain data, not executable shell. Production cannot install.
    if [[ -r "$receipt" ]]; then
        IFS= read -r overlay < "$receipt"
        if [[ "$overlay" != shared ]]; then
            [[ "$overlay" == "$HOME/.simsforge/runtime/mlip-python/"* && -x "$overlay/bin/python3" ]] || {
                echo 'Invalid or missing managed Python runtime. Archive this job and rerun preflight.' >&2; return 2;
            }
            export PATH="$overlay/bin:$PATH"
        fi
        sf_mlip_python_probe "$potential" || { echo 'Previously selected Python runtime no longer passes; rerun preflight in a fresh job.' >&2; return 2; }
        fingerprint=$(sf_mlip_python_fingerprint "$potential") || return 2
        [[ -r .simsforge-python-fingerprint && "$fingerprint" == "$(cat .simsforge-python-fingerprint)" ]] || {
            echo 'Python runtime identity changed after preparation. Start a fresh export or archive the receipt and rerun preflight.' >&2; return 2;
        }
        return 0
    fi
    if [[ "$phase" != prepare ]]; then
        echo 'No successful Python runtime preparation receipt. Run bash preflight.sh first.' >&2; return 2
    fi
    if sf_mlip_python_probe "$potential"; then
        sf_mlip_python_record "$potential" || return 2
        printf 'shared\n' > "$receipt.tmp" && mv "$receipt.tmp" "$receipt"
        return 0
    fi
    [[ "${SIMSFORGE_BOOTSTRAP:-1}" == 1 ]] || { echo 'Requested Python dependencies are absent; managed bootstrap disabled.' >&2; return 2; }
    # Native ML-MACE must link against the exact Torch whose C++ ABI produced
    # its library. Do not replace Torch to repair a native runtime.
    if [[ "$engine" == lammps ]] && ! python3 -c 'import torch; assert torch.compiled_with_cxx11_abi()'; then
        echo 'Native MACE requires an ABI-compatible site Torch. Use the build-mace.sh toolchain diagnostic; no unrelated Torch wheel was installed.' >&2
        return 2
    fi
    base=$(python3 -c 'import sys; print(sys.executable)') || return 2
    key=$(python3 - "$potential" <<'PY'
import hashlib, platform, sys
from importlib.metadata import version, PackageNotFoundError
try: torch=version('torch')
except PackageNotFoundError: torch='absent'
print(hashlib.sha256(repr((sys.executable,sys.version,platform.platform(),sys.argv[1],torch,'mlip-overlay-v1')).encode()).hexdigest()[:20])
PY
) || return 2
    managed="$HOME/.simsforge/runtime/mlip-python"
    env="$managed/$key"
    lock="$env.lock"
    mkdir -p "$managed" logging || return 2
    if [[ ! -f "$env/.simsforge-ready" ]]; then
        # Serialize creation across concurrently submitted preparation jobs.
        local waited=0 owns_lock=0
        while true; do
            if mkdir "$lock" 2>/dev/null; then owns_lock=1; break; fi
            [[ -f "$env/.simsforge-ready" ]] && break
            (( waited+=2 )); [[ "$waited" -le 600 ]] || { echo "Runtime lock timed out: $lock. Inspect the other preparation job." >&2; return 2; }
            sleep 2
        done
        if [[ "$owns_lock" == 1 && ! -f "$env/.simsforge-ready" ]]; then
            (
                trap 'rmdir "$lock" 2>/dev/null || true' EXIT
                [[ ! -e "$env" ]] || { echo "Incomplete existing runtime $env; inspect and move it aside before retrying." >&2; exit 2; }
                "$base" -m venv --system-site-packages "$env" || exit 2
                export PATH="$env/bin:$PATH"
                # Pin calculator releases tested on CPU. Reuse site Torch
                # where possible, especially on newer Python installations.
                if [[ "$potential" != emt ]] && ! python3 -c 'import torch'; then
                    [[ "$engine" != lammps ]] || exit 2
                    python3 -m pip install --index-url https://download.pytorch.org/whl/cpu 'torch==2.5.1' || exit 2
                fi
                local requirements=('ase==3.30.0' 'numpy<3')
                case "$potential" in mace) requirements+=('mace-torch==0.3.17');; chgnet) requirements+=('chgnet==0.4.2');; esac
                if [[ "$engine" == lammps ]]; then
                    local torch_version
                    torch_version=$(python3 -c 'import torch; print(torch.__version__)') || exit 2
                    requirements+=("torch==$torch_version")
                fi
                python3 -m pip install "${requirements[@]}" || exit 2
                sf_mlip_python_probe "$potential" || exit 2
                touch "$env/.simsforge-ready"
            ) > logging/python-bootstrap.log 2>&1 || { echo 'Managed Python setup failed; see logging/python-bootstrap.log. No base packages were changed.' >&2; return 2; }
        elif [[ "$owns_lock" == 1 ]]; then
            rmdir "$lock"
        fi
    fi
    export PATH="$env/bin:$PATH"
    sf_mlip_python_probe "$potential" || return 2
    sf_mlip_python_record "$potential" || return 2
    printf '%s\n' "$env" > "$receipt.tmp" && mv "$receipt.tmp" "$receipt"
    echo "simsForge: reusable Python runtime $env"
}
