#!/bin/bash
# Checks that every HiPerGator module the pipeline uses loads and runs (a few seconds).
#   bash 00_check_modules.sh
# No installation needed: syri, plotsr, minimap2 and samtools are modules.
# numpy is not a module of its own: it comes inside the python module (and inside the
# syri / plotsr modules, which carry their own Python).
set -eo pipefail
source "$(dirname "$0")/synteny.config"

ok=1
check() {  # check "<modules>" "<test command>"
    if ( use_modules $1 >/dev/null 2>&1 && eval "$2" >/dev/null 2>&1 ); then
        printf "OK    %-22s %s\n" "$1" "$( (use_modules $1 >/dev/null 2>&1; eval "$2" 2>&1) | head -1)"
    else
        printf "FAIL  %-22s (%s)\n" "$1" "$2"; ok=0
    fi
}
check "$MOD_ALIGN"    "minimap2 --version"
check "$MOD_ALIGN"    "samtools --version"
check "$MOD_SYRI"     "syri --version"
check "$MOD_PLOTSR"   "plotsr --version"
check "$MOD_PYTHON"   "python3 -c 'import numpy, matplotlib; print(\"numpy\", numpy.__version__, \"matplotlib\", matplotlib.__version__)'"
[[ $ok == 1 ]] && echo "all modules fine" || echo "fix the FAIL lines: check the names with 'module spider <tool>'"
