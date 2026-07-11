#!/usr/bin/env bash
# Запуск sum.py на 5 примерах.
set -euo pipefail

SCRIPT="$(dirname "$0")/../sum.py"

echo "Примеры запуска sum.py:"
echo "  2 + 3            = $(python3 "$SCRIPT" --first 2 --second 3)"
echo "  10 + (-4)        = $(python3 "$SCRIPT" -f 10 -s -4)"
echo "  0.5 + 0.25       = $(python3 "$SCRIPT" --first 0.5 --second 0.25)"
echo "  -7 + (-8)        = $(python3 "$SCRIPT" -f -7 -s -8)"
echo "  1000000 + 1      = $(python3 "$SCRIPT" --first 1000000 --second 1)"
