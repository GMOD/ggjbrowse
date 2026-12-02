#!/bin/sh
# inst/extdata/volvox-translocation.bam: jbrowse-components'
# test_data/volvox/volvox-translocation.bam, built by its
# generate_translocation_bam.mjs: six split reads leaving ctgA at 20,000 and
# entering ctgB at 3,000, mate pairs across the same join, and a few decoys.
# Usage: scripts/extdata-volvox-translocation.sh [path to jbrowse-components];
# needs only cp.
set -eu
jbrowse=${1:-$HOME/src/jbrowse-components}
out=$(cd "$(dirname "$0")" && pwd)/../inst/extdata
cp "$jbrowse/test_data/volvox/volvox-translocation.bam" \
  "$jbrowse/test_data/volvox/volvox-translocation.bam.bai" "$out/"
