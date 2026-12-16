#!/bin/sh
# Usage: run_matlab.sh <golden_dir> <out_dir> [timeout_seconds]
# Same invocation as covarepr tools/matlab/run.sh, but self-contained (nothing is written into ../covarepr).
set -e
golden=$1; out=$2
here=$(cd "$(dirname "$0")" && pwd)
COVAREP_DIR=$(cd "${COVAREP_DIR:-$here/../../../../../covarep}" && pwd)
matlab=${MATLAB:-/Volumes/Fredrik_Nylen_0705853304/Applications/MATLAB_R2025b.app/bin/matlab}
[ -x "$matlab" ] || { echo "run_matlab.sh: MATLAB not found at $matlab" >&2; exit 127; }
cd "$COVAREP_DIR"
exec perl -e 'alarm shift; exec @ARGV; die "cannot start $ARGV[0]: $!\n"' "${3:-1500}" "$matlab" -nodesktop -nojvm \
  -batch "cd('$COVAREP_DIR'); run('startup.m'); stale = strsplit(path, pathsep); stale = stale(startsWith(stale, fullfile('$COVAREP_DIR', 'rpkg'))); if ~isempty(stale), rmpath(stale{:}); end; addpath('$here'); generate('$golden', '$out')" < /dev/null
