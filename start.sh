#!/usr/bin/env bash
# Serve the site at http://127.0.0.1:${PORT:-8080}/
cd "$(dirname "$0")/site" && exec python3 -m http.server "${PORT:-8080}" --bind 0.0.0.0
