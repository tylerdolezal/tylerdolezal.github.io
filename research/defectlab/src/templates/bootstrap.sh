#!/bin/bash
# Sourced by preparation jobs. Functions only; no installations or module purges.
sf_init_modules() {
    if type module >/dev/null 2>&1; then return 0; fi
    local init
    for init in /etc/profile.d/modules.sh /etc/profile.d/lmod.sh /usr/share/lmod/lmod/init/bash /usr/share/Modules/init/bash /usr/share/modules/init/bash; do
        if [[ -r "$init" ]]; then
            source "$init" || true
            if type module >/dev/null 2>&1; then return 0; fi
        fi
    done
    return 1
}

sf_module_names() {
    # Only accept simple module identifiers from the site's module inventory.
    local family="$1" pattern
    case "$family" in
        python) pattern='^(python[0-9]*|miniforge[0-9]*|mambaforge|miniconda[0-9]*|anaconda[0-9]*)(/|$)' ;;
        compiler) pattern='^(gcc|gnu|intel|oneapi|intel-oneapi-compilers)(/|$)' ;;
        mpi) pattern='^(openmpi|open-mpi|mpich|intel-mpi|impi|mvapich2)(/|$)' ;;
        lammps) pattern='^lammps(/|$)' ;;
        cmake) pattern='^cmake(/|$)' ;;
        git) pattern='^git(/|$)' ;;
        *) return 2 ;;
    esac
    sf_init_modules || return 0
    (module -t avail 2>&1 || true) | awk -v pattern="$pattern" '
        {
            sub(/^[ \t]+/, ""); sub(/[ \t]+$/, "");
            sub(/[ \t]*\([A-Za-z,]+\)$/, "");
            if ($0 ~ /^[A-Za-z0-9][A-Za-z0-9_.+\/-]*$/ &&
                tolower($0) ~ pattern && !seen[$0]++) print $0
        }'
}

sf_python_ready() {
    command -v python3 >/dev/null 2>&1 &&
        python3 -c 'import sys; sys.exit(0 if sys.version_info >= (3,8) else 1)' >/dev/null 2>&1
}

sf_bootstrap_python() {
    sf_python_ready && return 0
    local name
    sf_init_modules || true
    if [[ -r "$HOME/.simsforge/simsForge.env" ]] &&
       (source "$HOME/.simsforge/simsForge.env" && sf_python_ready) >/dev/null 2>&1; then
        source "$HOME/.simsforge/simsForge.env"
        export SF_BOOTSTRAP_SAVED=1
        echo 'simsForge: bootstrapped Python from the saved runtime'
        return 0
    fi
    while IFS= read -r name; do
        [[ -n "$name" ]] || continue
        # Test in a subshell first, so failed attempts do not alter the preparation environment.
        if (module load "$name" && sf_python_ready) >/dev/null 2>&1; then
            module load "$name"
            export SF_BOOTSTRAP_MODULES="$name"
            echo "simsForge: bootstrapped Python using $name"
            return 0
        fi
    done < <(sf_module_names python)
    # Some sites expose Python only after a compiler family is selected.
    local compiler
    while IFS= read -r compiler; do
        [[ -n "$compiler" ]] || continue
        while IFS= read -r name; do
            [[ -n "$name" ]] || continue
            if (module load "$compiler" && module load "$name" && sf_python_ready) >/dev/null 2>&1; then
                module load "$compiler"
                module load "$name"
                export SF_BOOTSTRAP_MODULES="$compiler $name"
                echo "simsForge: bootstrapped Python using $compiler and $name"
                return 0
            fi
        done < <(module load "$compiler" >/dev/null 2>&1 && sf_module_names python)
    done < <(sf_module_names compiler | head -n 3)
    echo 'simsForge: Python 3.8+ was not found in PATH or the visible Python modules. Load a compatible Python module in Advanced Runtime Settings, or contact your HPC administrator.' >&2
    return 2
}
