#!/usr/bin/env bash
set -e

repos_dir="$HOME/repos"
envs_dir="$HOME/envs"

mkdir -p "$repos_dir"
cd "$repos_dir"

case "${SHELL##*/}" in
    zsh) rc_file="$HOME/.zshrc" ;;
    bash) rc_file="$HOME/.bashrc" ;;
    *) rc_file="$HOME/.profile" ;;
esac

# Host prerequisites for Spack and the native build toolchain.
sudo apt-get update
sudo apt-get -y install \
    build-essential gfortran git python3 ca-certificates lsb-release \
    file patch tar gzip bzip2 unzip xz-utils zstd

# Prefer Spack on PATH, then SPACK_ROOT, then a checkout under ~/repos.
if command -v spack >/dev/null; then
    spack_root=$(spack location -r)
elif [[ -n ${SPACK_ROOT:-} ]]; then
    spack_root=$SPACK_ROOT
else
    spack_root="$repos_dir/spack"
    if [[ ! -d $spack_root ]]; then
        git clone --branch releases/latest --depth 1 https://github.com/spack/spack.git "$spack_root"
    fi
fi

setup="$spack_root/share/spack/setup-env.sh"
source "$setup" || exit 1

# Initialize Spack in future shells when its setup script is present.
printf -v spack_line '[ -r %q ] && . %q' "$setup" "$setup"
grep -qxF "$spack_line" "$rc_file" 2>/dev/null ||
    printf '\n# Spack\n%s\n' "$spack_line" >> "$rc_file"

# Keep the build dependencies in a dedicated Spack environment.
fluned_env_name=fluned-spack
fluned_env="$envs_dir/$fluned_env_name"
if [[ ! -f "$fluned_env/spack.yaml" ]]; then
    mkdir -p "$envs_dir"
    spack env create -d "$fluned_env"
fi
# Register the directory so it can be activated by name from any working directory.
if registered_env=$(spack location -e "$fluned_env_name" 2>/dev/null); then
    if [[ ! "$registered_env" -ef "$fluned_env" ]]; then
        echo "Spack environment '$fluned_env_name' already points to '$registered_env'." >&2
        exit 1
    fi
else
    spack env track --name "$fluned_env_name" "$fluned_env"
fi

# Install the packages before activation so their runtime settings are available.
spack -e "$fluned_env_name" add openfoam-org@12 py-pip python@3.13
spack -e "$fluned_env_name" install
spack env activate "$fluned_env_name"
if [[ ${WM_PROJECT_VERSION:-} != 12 ]] || ! command -v wmake >/dev/null; then
    echo "Activating $fluned_env_name did not provide OpenFOAM 12 and wmake." >&2
    exit 1
fi

if [[ ! -d FLUNED-repository ]]; then
    git clone --branch main --single-branch https://github.com/marco-de-pietri/FLUNED-repository.git
fi
cd FLUNED-repository

# Install FLUNED with the active Spack environment's Python.
python3.13 -m pip install -e .

# compile the FLUNED solver
cd FLUNED-solver
wmake

# deactivate the environemtn
spack env deactivate
echo "Installation and compilation completed successfully."
