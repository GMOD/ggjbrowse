#!/bin/sh
# inst/extdata's human structural variant clips. Each keeps the reads over its
# windows, cut to each window plus 250 bp either side by
# scripts/trim-window.awk and given MD tags, so no reference is needed;
# scripts/trim-sa.awk then points the SA tags at the cut records, so a split
# read's pieces still chain, across windows too:
#   colo829_tumor_der3.bam      COLO829 melanoma nanopore reads over the der(3)
#                               chain: its two chr3 breakpoints and the chr12
#                               and chr10 pieces the reads pass through between
#                               them, chr3:25,357,600-25,361,000,
#                               chr12:72,272,600-72,273,800 and
#                               chr10:58,716,900-58,718,200
#   hg00151_chr1_inversion.bam  HG00151 nanopore reads over a 1.2 kb chr1
#                               inversion, chr1:197,786,900-197,789,700
#   hg008t_cuzd1_deletion.bam   HG008-T PacBio HiFi reads over a 1.8 kb somatic
#                               deletion in CUZD1, chr10:122,831,700-122,840,800
# Usage: scripts/extdata-sv.sh; needs samtools and awk.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
out=$here/../inst/extdata
fasta=https://jbrowse.org/genomes/GRCh38/fasta/hg38.prefix.fa.gz
tmp=$(mktemp -d)
cd "$tmp"

# clip NAME SOURCE SAMPLE CONTIG:START-END ...
clip() {
  name=$1; src=$2; sample=$3; shift 3
  parts=""
  for window in "$@"; do
    contig=${window%%:*}; span=${window#*:}; start=${span%-*}; end=${span#*-}
    [ -s "$contig.fa" ] || {
      samtools faidx "$fasta" "${contig#chr}" | sed "1s/.*/>$contig/" > "$contig.fa"
      samtools faidx "$contig.fa"
    }
    samtools view -h -T "$contig.fa" $sample "$src" "$window" |
      awk -v ws=$((start - 250)) -v we=$((end + 250)) -f "$here/trim-window.awk" |
      samtools sort -O bam - |
      samtools calmd - "$contig.fa" > "$name.$contig.sam" 2> /dev/null
    parts="$parts $name.$contig.sam"
  done
  samtools merge --no-PG -f -o "$name.bam" $parts
  samtools view --no-PG -h "$name.bam" > "$name.sam"
  awk -f "$here/trim-sa.awk" "$name.sam" > "$name.sa.sam"
  samtools view --no-PG -b -o "$out/$name.bam" "$name.sa.sam"
  samtools index "$out/$name.bam"
}

ont=https://ont-open-data.s3.amazonaws.com/colo829_2024.03
clip colo829_tumor_der3 "$ont/wf_somatic_variation/sup/COLO829_tumor.ht.cram" \
  "-s 1.5" chr3:25357600-25361000 chr12:72272600-72273800 \
  chr10:58716900-58718200
clip hg00151_chr1_inversion \
  https://jbrowse.org/demos/ont/HG00151-ONT-hg38.chr1_inversion.bam \
  "-s 1.7" chr1:197786900-197789700
clip hg008t_cuzd1_deletion \
  https://jbrowse.org/demos/cgiab/HG008-T_chr10_CUZD1_deletion.bam \
  "" chr10:122831700-122840800

cd "$out"
rm -r "$tmp"
