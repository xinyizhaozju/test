#!/usr/bin/env bash
# Install deps (first run) and start the Vite dev server at http://127.0.0.1:5173/
cd "$(dirname "$0")/web"
[ -d node_modules ] || npm install
exec npm run dev -- --port "${PORT:-5173}"
