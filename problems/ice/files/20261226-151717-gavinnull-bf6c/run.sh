#!/bin/bash
# Rebuild and rerun everything in this attachment, on Linux with g++, wget, git, Python 3 and numpy-free Python.
# Run in an empty directory W that also contains this attachment's files, water.py and mbpol.py from
# problems/ice/tools, and a folder xyz/ with the 12 files mb-pol-n*.xyz from problems/ice/files/ice-baseline.
# MBX is free for education, research and non-profit use under its own license; it is not included here.
# The library is compiled file by file from the source list in MBX/src/Makefile.am, because autotools were
# not available; this needs -fopenmp (the code uses OpenMP variables) and -DHAVE_FFTWD=1 (set by configure).
set -e
W=$PWD
[ -d MBX ] || { git clone -q https://github.com/paesanilab/MBX; (cd MBX && git checkout -q 0e01b75); }
if [ ! -f fftw-inst/lib/libfftw3.a ]; then
  wget -q http://www.fftw.org/fftw-3.3.10.tar.gz -O fftw.tgz && tar xzf fftw.tgz
  (cd fftw-3.3.10 && ./configure --prefix=$W/fftw-inst --disable-fortran --with-pic CFLAGS="-O2 -fPIC" > /dev/null && make -j8 > /dev/null && make install > /dev/null)
fi
echo '#define MBX_VERSION "0e01b75"' > MBX/src/mbx_version.h
python3 - > srcs.txt <<'EOF'
import re
t = open('MBX/src/Makefile.am').read().replace('\\\n', ' ')
v = {m.group(1): m.group(2) for m in re.finditer(r'^(\w+)\s*=\s*(.*)$', t, re.M)}
expand = lambda s: re.sub(r'\$\((\w+)\)', lambda m: expand(v.get(m.group(1), '')), s)
for s in expand(v['libmbx_la_SOURCES']).split(): print('O2', s)
for s in v['liba1b2c4_la_SOURCES'].split(): print('O0', s)   # compiled without optimisation, as in Makefile.am
EOF
mkdir -p obj
FLAGS="-std=c++11 -fopenmp -DHAVE_FFTWD=1 -fPIC -I$W/MBX/src -I$W/fftw-inst/include"
while read lvl s; do
  o=obj/$(echo $s | tr '/' '_' | sed 's/\.cpp$/.o/')
  [ -f $o ] || echo "g++ $FLAGS -$lvl -c MBX/src/$s -o $o"
done < srcs.txt | xargs -P 8 -I{} sh -c "{}"
ls obj/*.o > objs.txt
ar rcs libmbx.a $(cat objs.txt)
g++ -shared -fopenmp -o libmbx.so $(cat objs.txt) fftw-inst/lib/libfftw3.a
for p in decomp dipoles; do
  g++ -O2 $FLAGS $p.cpp libmbx.a fftw-inst/lib/libfftw3.a -o $p
done
export OMP_NUM_THREADS=1 MBX_LIB=$W/libmbx.so
mkdir -p out dip
(echo 3; echo monomer; sed -n 3,5p xyz/mb-pol-n90.xyz) > monomer.xyz
./dipoles monomer.xyz mbx.json > dip/monomer.txt
for f in xyz/*.xyz; do
  b=$(basename $f .xyz)
  ./decomp $f mbx.json 7.0 > out/$b.txt      # 13-80 s each, single-threaded
  ./dipoles $f mbx.json > dip/$b.txt
done
python3 table.py out > table.txt
python3 dipstats.py water.py xyz dip > dipstats.txt
FILES=$(for n in 90 123 150 175 200 293; do echo xyz/mb-pol-n$n.xyz xyz/mb-pol-n$n-ice.xyz; done)
python3 hbonds.py water.py $FILES > hbonds.txt
python3 mbpol.py check $FILES > check.txt
