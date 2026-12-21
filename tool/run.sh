#!/bin/sh
set -e
SCRIPT_DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
case "$1" in /*) REF="$1" ;; *) REF="$PWD/$1" ;; esac
case "$2" in /*) MAN="$2" ;; *) MAN="$PWD/$2" ;; esac
case "$3" in /*) OUT="$3" ;; *) OUT="$PWD/$3" ;; esac
cd "$SCRIPT_DIR"
if [ ! -x ./mapper_bin ]; then
  ./build.sh
fi
exec ./mapper_bin "$REF" "$MAN" "$OUT" "${4:-4}"
