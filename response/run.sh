P=python3
export OMP_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2
for f in free thmC virial ising; do [ -f $f.py ] && { echo "== $f $(date +%H:%M:%S)"; $P -I $f.py > $f.log 2>&1; echo "exit $?"; }; done
