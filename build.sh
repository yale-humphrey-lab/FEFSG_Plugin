#!/bin/bash
set -euo pipefail

plugin_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
febio_dir=${FEBIO_DIR:-/home/eschwarz/FEBio}
febio_build_dir=${FEBIO_BUILD_DIR:-"$febio_dir/build"}

"${CXX:-g++}" -std=c++17 -fPIC -shared -I"$febio_dir" \
    "$plugin_dir/FEFSG.cpp" "$plugin_dir/FEFSGPressure.cpp" \
    "$plugin_dir/FEFSGAugment.cpp" "$plugin_dir/FEFSGHistory.cpp" "$plugin_dir/dllmain.cpp" \
    -L"$febio_build_dir/lib" -lfebiomech -lfecore -o "${1:-$plugin_dir/FEFSG.o}"
