#!/bin/zsh
# usage: ./run.sh script.py args...   (python -I does not see this folder, so the path is added here; builds pairs.dylib for prog_b if missing)
cd "$(dirname "$0")" || exit 1
[ -f pairs.dylib ] && [ pairs.dylib -nt pairs.c ] || clang -O3 -mcpu=native -shared -o pairs.dylib pairs.c
exec python3 -B -I -c "import sys,runpy;sys.path.insert(0,'.');sys.argv=sys.argv[1:];runpy.run_path(sys.argv[0],run_name='__main__')" "$@"
