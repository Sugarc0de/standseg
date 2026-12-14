#!/bin/sh
# Every reviewer analysis that needs the segmentation, in order; log per step.
set -e
cd "$(dirname "$0")"
py() { PYTHONIOENCODING=utf-8 python -u sensitivity.py "$@"; }
py cache
py check
py masks
py run t1_attr
py fri
py overlay
py run abs_30 abs_70 rel_30 rel_70
py metrics
echo ALL DONE
