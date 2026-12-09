#!/usr/bin/env bash
# Rebuild files/Ethan_Rogers_CV.pdf from the CV page.
# Start the local site first (docker compose up), then run: scripts/build_cv_pdf.sh
set -euo pipefail
cd "$(dirname "$0")/.."

CHROME="${CHROME:-/Applications/Google Chrome.app/Contents/MacOS/Google Chrome}"
URL="${1:-http://localhost:4000/cv/}"

"$CHROME" --headless --disable-gpu --no-pdf-header-footer \
  --virtual-time-budget=5000 \
  --print-to-pdf="files/Ethan_Rogers_CV.pdf" "$URL"

echo "Wrote files/Ethan_Rogers_CV.pdf"
