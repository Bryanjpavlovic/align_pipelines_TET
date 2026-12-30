#!/bin/bash
# Compatibility entry point: deploy the shared, sample-independent runtime.
set -euo pipefail
SETUP_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
exec bash "$SETUP_DIR/install_phasing_runtime.sh" "$@"
