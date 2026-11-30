#!/bin/sh
set -eu
python -m scripts.check_deployment
exec "$@"
