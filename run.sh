#!/bin/bash
set -euo pipefail

plugin_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
febio_dir=${FEBIO_DIR:-/home/eschwarz/FEBio}
febio_build_dir=${FEBIO_BUILD_DIR:-"$febio_dir/build"}
input=${1:-"$plugin_dir/thoracic_aorta_aneurysm_fsg.feb"}
if (( $# > 0 )); then shift; fi

exec "${FEBIO_BIN:-"$febio_build_dir/bin/febio4"}" -i "$input" -nosplash -import "$plugin_dir/FEFSG.o" "$@"
