#!/bin/sh
# inst/extdata/volvox-tandem-dup.bam: two long reads across a tandem
# duplication of ctgA:2,001-3,000, each split into a primary and a
# supplementary on the forward strand whose reference spans overlap there,
# naming each other in their SA tags. The read bases are volvox.fa's, so the
# reads match the reference and samtools calmd gives each its MD tag.
# Usage: scripts/extdata-volvox-tandem-dup.sh; needs samtools and awk.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
fa=$here/../inst/extdata/volvox.fa
out=$here/../inst/extdata/volvox-tandem-dup.bam
tmp=$(mktemp -d)

ref() {
  samtools faidx "$fa" "ctgA:$1-$2" | awk 'NR > 1' | tr -d '\n'
}

# name, then the primary's reference start and end, then the supplementary's
# (1-based, inclusive): the read runs through the first span, then the second
split_read() {
  name=$1; ps=$2; pe=$3; ss=$4; se=$5
  first=$((pe - ps + 1)); second=$((se - ss + 1))
  seq=$(ref "$ps" "$pe")$(ref "$ss" "$se")
  printf '%s\t0\tctgA\t%s\t60\t%sM%sS\t*\t0\t0\t%s\t*\tSA:Z:ctgA,%s,+,%sS%sM,60,0;\n' \
    "$name" "$ps" "$first" "$second" "$seq" "$ss" "$first" "$second"
  printf '%s\t2048\tctgA\t%s\t60\t%sH%sM\t*\t0\t0\t%s\t*\tSA:Z:ctgA,%s,+,%sM%sS,60,0;\n' \
    "$name" "$ss" "$first" "$second" "$(ref "$ss" "$se")" "$ps" "$first" "$second"
}

{
  printf '@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:ctgA\tLN:50001\n'
  split_read tandem-dup-1 1001 3000 2001 4000
  split_read tandem-dup-2 1401 3000 2001 3600
} > "$tmp/reads.sam"
samtools sort -O bam --no-PG "$tmp/reads.sam" |
  samtools calmd -b --no-PG - "$fa" > "$out" 2> /dev/null
samtools index "$out"
rm -r "$tmp"
