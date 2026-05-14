#!/bin/sh
set -eu
cd "$(dirname "$0")"
runtime="${XDG_DATA_HOME:-$HOME/.local/share}/dft-publication-studio/runtime"
python3 -m venv "$runtime"
"$runtime/bin/python" -m pip install .
exec "$runtime/bin/dft-studio"
