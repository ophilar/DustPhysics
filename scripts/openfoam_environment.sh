# Source only from the project root in a Bash script.
# OpenFOAM's interactive startup includes optional commands that return
# nonzero under errexit. Its startup is not designed for strict shell mode.
load_openfoam() {
    local root=$PWD
    [[ -f "$root/vendor/OpenFOAM-dev/etc/bashrc" ]] || {
        echo 'Initialize the OpenFOAM submodule first.' >&2
        return 1
    }
    local module expected
    for module in vendor/OpenFOAM-dev vendor/ThirdParty-dev; do
        expected=$(git rev-parse "HEAD:$module") || return 1
        [[ "$(git -C "$module" rev-parse HEAD)" == "$expected" ]] &&
            git -C "$module" diff --quiet HEAD -- || {
                echo "Unreviewed upstream checkout: $module" >&2
                return 1
            }
    done
    # The function has no positional arguments; do not pass script parameters
    # to the upstream startup's parameter evaluator.
    set +e
    source "$root/vendor/OpenFOAM-dev/etc/bashrc" SCOTCH_TYPE=system ZOLTAN_TYPE=none ParaView_TYPE=none
    local startup_status=$?
    set -e
    printf 'OpenFOAM startup status: %s\n' "$startup_status"
    # Some upstream optional shell-completion steps are not available in
    # noninteractive Bash. Verify the actual required environment explicitly.
    [[ -n "${WM_PROJECT_DIR:-}" && -n "${WM_THIRD_PARTY_DIR:-}" &&
       -n "${FOAM_APPBIN:-}" && -n "${FOAM_LIBBIN:-}" ]] || {
        echo 'Incomplete OpenFOAM environment' >&2
        return 1
    }
    [[ "$(realpath "$WM_PROJECT_DIR")" == "$root/vendor/OpenFOAM-dev" &&
       "$(realpath "$WM_THIRD_PARTY_DIR")" == "$root/vendor/ThirdParty-dev" ]] || {
        echo 'Unexpected OpenFOAM checkout' >&2
        return 1
    }
    [[ "$(command -v wmake)" == "$root/vendor/OpenFOAM-dev/"* ]] || {
        echo 'OpenFOAM wmake is unavailable' >&2
        return 1
    }
}

check_openfoam_binaries() {
    local name
    for name in blockMesh createZones foamRun foamToVTK foamDictionary; do
        [[ -x "$FOAM_APPBIN/$name" && "$(command -v "$name")" == "$FOAM_APPBIN/$name" ]] || {
            echo "Required upstream binary missing or shadowed: $FOAM_APPBIN/$name" >&2
            return 1
        }
    done
}
