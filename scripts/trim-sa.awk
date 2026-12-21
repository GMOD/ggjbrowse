# Points each SA entry that names a record of the clip at that record as
# trim-window.awk left it: its position, CIGAR (each end's clips as one soft
# clip, as SA entries write them), MAPQ and NM. Left untrimmed, the entry and
# the record describe one piece of the read two ways, so the engine chains the
# read to a copy of itself and draws a duplication-type junction to the clip's
# edge. An entry names a record of the same read on its reference and strand
# whose reference span, read span and read length fit the entry's; one that
# fits two records stops the build. Entries for pieces outside the clip stay.
# Run it after samtools calmd, which sets the NM it copies.
# Usage: awk -f trim-sa.awk clip.sam > fixed.sam
BEGIN { FS = OFS = "\t" }

# Sets c_ref (reference bases), c_aln (read bases aligned), c_lead and
# c_trail (each end's hard and soft clips together) and c_body (the CIGAR
# between the clips) from a CIGAR.
function walk(cig,    L, o, seen) {
  c_ref = c_aln = c_lead = c_trail = 0; seen = 0; c_body = ""
  while (match(cig, /^[0-9]+[MIDNSHP=X]/)) {
    L = substr(cig, 1, RLENGTH - 1) + 0
    o = substr(cig, RLENGTH, 1)
    cig = substr(cig, RLENGTH + 1)
    if (o == "S" || o == "H") { if (seen) c_trail += L; else c_lead += L }
    else {
      seen = 1
      c_body = c_body L o
      if (o != "I" && o != "P") c_ref += L
      if (o != "D" && o != "N" && o != "P") c_aln += L
    }
  }
}

/^@/ { print; next }

{
  n++
  line[n] = $0
  if ($6 == "*" || int($2 / 256) % 2) next
  rev = int($2 / 16) % 2
  walk($6)
  idx[$1, ++cnt[$1]] = n
  r_chr[n] = $3; r_pos[n] = $4 + 0; r_end[n] = $4 + c_ref - 1
  r_st[n] = rev ? "-" : "+"
  r_qs[n] = rev ? c_trail : c_lead; r_qe[n] = r_qs[n] + c_aln
  r_tot[n] = c_lead + c_aln + c_trail
  r_cig[n] = (c_lead ? c_lead "S" : "") c_body (c_trail ? c_trail "S" : "")
  r_mq[n] = $5; r_nm[n] = ""
  for (j = 12; j <= NF; j++) if ($j ~ /^NM:i:/) r_nm[n] = substr($j, 6)
}

END {
  for (i = 1; i <= n; i++) {
    nf = split(line[i], f, "\t")
    for (j = 12; j <= nf; j++) if (f[j] ~ /^SA:Z:/) {
      ne = split(substr(f[j], 6), e, ";")
      sa = ""
      for (x = 1; x <= ne; x++) if (e[x] != "") {
        split(e[x], g, ",")
        walk(g[4])
        qs = (g[3] == "-") ? c_trail : c_lead
        hit = 0; hits = 0
        for (k = 1; k <= cnt[f[1]]; k++) {
          m = idx[f[1], k]
          if (m != i && r_chr[m] == g[1] && r_st[m] == g[3] &&
              r_pos[m] >= g[2] + 0 && r_end[m] <= g[2] + c_ref - 1 &&
              r_qs[m] >= qs && r_qe[m] <= qs + c_aln &&
              r_tot[m] == c_lead + c_aln + c_trail) { hit = m; hits++ }
        }
        if (hits > 1) {
          print f[1] ": SA entry " e[x] " fits " hits " records" > "/dev/stderr"
          bad = 1
        }
        if (hits == 1)
          e[x] = g[1] "," r_pos[hit] "," g[3] "," r_cig[hit] "," r_mq[hit] "," \
            (r_nm[hit] == "" ? g[6] : r_nm[hit])
        sa = sa e[x] ";"
      }
      f[j] = "SA:Z:" sa
    }
    out = f[1]
    for (j = 2; j <= nf; j++) out = out "\t" f[j]
    print out
  }
  if (bad) exit 1
}
