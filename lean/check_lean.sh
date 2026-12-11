#!/bin/sh
set -e
if [ -n "$LEAN_TOOLCHAIN_BIN" ]; then
    PATH="$LEAN_TOOLCHAIN_BIN:$PATH"
    export PATH
fi
set -u
cd "$(dirname "$0")"
check_dir=$(mktemp -d)
trap 'rm -rf "$check_dir"' EXIT
export LEAN_PATH="$check_dir"
lean -o "$check_dir/LocalBlocks.olean" LocalBlocks.lean
leanexport LocalBlocks -- ResidualBlock.gram3 ResidualBlock.pivots3 ResidualBlock.gram10 ResidualBlock.pivots10 > "$check_dir/local.ndjson"
python3 - "$check_dir" <<'PY'
import json
from pathlib import Path
import sys
d = Path(sys.argv[1])
names = {}
theorems = set()
with (d/'local.ndjson').open() as records:
    for line in records:
        obj = json.loads(line)
        if 'in' in obj and 'str' in obj:
            node = obj['str']
            names[obj['in']] = names.get(node['pre'], '') + '.' + node['str']
        if 'thm' in obj:
            theorems.add(names.get(obj['thm']['name'], ''))
expected = {'.ResidualBlock.'+name for name in ('gram3','pivots3','gram10','pivots10')}
if not expected.issubset(theorems):
    raise ValueError('missing exported certificate theorem')
config = {'export_file_path':str(d/'local.ndjson'),
          'permitted_axioms':['propext','Classical.choice','Quot.sound'],
          'unpermitted_axiom_hard_error':True,'nat_extension':True,'string_extension':True,
          'pp_to_stdout':True,'print_success_message':True,'num_threads':2}
(d/'nanoda.json').write_text(json.dumps(config))
PY
nanoda_bin "$check_dir/nanoda.json"
