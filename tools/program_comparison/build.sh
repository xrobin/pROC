#!/bin/sh
# Builds the programs that tools/program_comparison.md compares with pROC,
# from their sources in the pROC-references repository, into a folder outside
# the package:
#   tools/program_comparison/build.sh ../pROC-references /tmp/programs
# Needs gfortran, a JDK, unzip, dpkg-deb and git-lfs, on Linux x86-64 (the
# ROC-kit library is compiled).
set -e
ref=$(cd "$1" && pwd)
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$2/bin" "$2/src" "$2/jar" "$2/gf" "$2/java"
out=$(cd "$2" && pwd)

# Fortran programs. Edits for gfortran, none in the numerics:
# - SECOND, a subroutine of CORROC2 and CLABROC, is an intrinsic: renamed;
# - ITYP of UERTST holds characters: CHARACTER*4 instead of REAL;
# - the backslash of a list of Hollerith constants is written once;
# - CLABROC opens '~/data.dat' and 'CLABROC.OUT': it reads the standard
#   input and writes the standard output instead;
# - delong.for prints REAL counts with an integer format.
# Without -fno-automatic -finit-local-zero, LABROC4 stops with "DOES NOT
# CONVERGE" on some data and its estimates move in the fourth decimal on
# others.
for f in rocfit.f indroc.f corroc2.f labroc4.f clabroc.for delong.for partarea.for designroc.for; do
  p=${f%.*}
  tr -d '\r' < "$ref/code/$f" | sed \
    -e 's/CALL SECOND/CALL SECON2/' \
    -e 's/SUBROUTINE SECOND/SUBROUTINE SECON2/' \
    -e 's/DIMENSION          ITYP(5,4),IBIT(4)/DIMENSION          IBIT(4)/' \
    -e 's/^      REAL ITYP *$/      CHARACTER*4 ITYP(5,4)/' \
    -e 's/1H\\\\,1H\]/1H\\, 1H]/' \
    -e '/OPEN(UNIT=[56],FILE=/d' \
    -e 's/10(I3))$/12(F4.0))/' > "$out/src/$p.f"
  # DESIGNROC has lines longer than 72 columns
  if [ "$p" = designroc ]; then flag=-ffixed-line-length-none; else flag=-fbackslash; fi
  gfortran -std=legacy $flag -fno-automatic -finit-local-zero -w -o "$out/bin/$p" "$out/src/$p.f"
done

# ROC-kit: the compiled library of roc.jar, which needs the Fortran runtime of
# GCC 6, called through its Java class RocNative by the programs in java/
(cd "$ref" && git lfs pull --include="code/roc.jar,code/libgfortran3_6.4.0-17ubuntu1_amd64.deb")
unzip -q -o "$ref/code/roc.jar" -d "$out/jar"
dpkg-deb -x "$ref/code/libgfortran3_6.4.0-17ubuntu1_amd64.deb" "$out/gf"
javac -cp "$out/jar" -d "$out/java" "$here"/java/*.java
echo "Built in $out"
