#!/bin/sh
set -eu
ROOT=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
VENDOR="$ROOT/vendor"
LIBS="$ROOT/baseline-dependencies"
mkdir -p "$LIBS"
rsync -a --exclude='.git' --exclude='*.o' --exclude='*.a' "$VENDOR/MultiCellDS" "$VENDOR/libCellShape" "$LIBS/"
make -C "$LIBS/MultiCellDS/v1.0/v1.0.0/libMCDS/xsde" -j4
make -C "$LIBS/MultiCellDS/v1.0/v1.0.0" objects -j4 COMPILE_CFLAGS='-O3 -std=c++11'
make -C "$LIBS/libCellShape" -j4
cd "$ROOT/src"
qmake adhesions_102026.pro "TST_LIB_DIR=$LIBS"
make -j4
