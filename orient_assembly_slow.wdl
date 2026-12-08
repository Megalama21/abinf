version 1.0

workflow OrientAssemblySlow {
  input {
    File assembly_fasta
    File reference_fasta = "gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta"
  }

  # minimap2 builds the hg38 index in memory (a few GB per GB of reference) + a bounded amount per thread
  Int mem_gb = ceil(size(reference_fasta, "GB") * 3) + 8

  call OrientSequences { input: fasta = assembly_fasta, reference = reference_fasta, mem_gb = mem_gb, cpu = 4 }

  output {
    File oriented_fasta = OrientSequences.oriented_fasta
    File orientation_report = OrientSequences.report
  }
}

task OrientSequences {
  input {
    File fasta
    File reference
    Int mem_gb
    Int cpu = 4
  }
  Int disk_gb = ceil(size(fasta, "GB") * 5 + size(reference, "GB") * 2) + 20

  command <<<
    set -euo pipefail

    # Split the input into one file per record (works for .fa and .fa.gz)
    mkdir split
    zcat -f ~{fasta} | awk 'BEGIN{n=0; f=""}
         /^>/ { if (f != "") close(f); n++; f = sprintf("split/seq_%08d.fa", n) }
         { print > f }'

    # Cut every sequence into ~5 Mb chunks and stream them to minimap2. minimap2 needs ~10 bytes
    # per base of the *query* contig per thread, so mapping whole chromosomes (250 Mb) with several
    # threads runs out of memory; 5 Mb chunks keep memory flat whatever the contig length.
    # Chaining only (no base-level alignment): fast, and enough to get the strand.
    zcat -f ~{fasta} | awk -v L=5000000 '
      /^>/ { sub(/^>/, ""); split($0, a, /[ \t]/); name = a[1]; c = 0; count = 0; next }
      { line = $0; gsub(/\r/, "", line)
        while (length(line) > 0) {
          if (count == 0 || count >= L) { printf ">%s@@chunk@@%d\n", name, c++; count = 0 }
          take = L - count
          if (take >= length(line)) { print line; count += length(line); line = "" }
          else { print substr(line, 1, take); count += take; line = substr(line, take + 1) }
        } }' \
      | minimap2 -x asm5 -t ~{cpu} --secondary=no -K 200M ~{reference} - > aln.paf

    # Matching bases per original sequence and strand (PAF col 5 = strand, col 10 = matches)
    awk -F'\t' '{ q = $1; sub(/@@chunk@@[0-9]+$/, "", q)
                  if ($5 == "+") p[q] += $10; else m[q] += $10; s[q] = 1 }
                END { for (q in s) printf "%s\t%d\t%d\n", q, p[q]+0, m[q]+0 }' \
        aln.paf > scores.tsv

    printf 'sequence\tlength\tplus_matches\tminus_matches\taction\n' > orientation_report.tsv
    : > oriented.fasta
    for f in split/seq_*.fa; do
      name=$(head -n 1 "$f" | sed 's/^>//; s/[[:space:]].*$//')
      len=$({ grep -v '^>' "$f" || true; } | tr -d '\n\r' | wc -c)
      set -- $(awk -F'\t' -v n="$name" 'BEGIN{p=0;m=0} $1==n {p=$2; m=$3} END{print p, m}' scores.tsv)
      plus=$1; minus=$2
      if [ "$minus" -gt "$plus" ]; then
        action="reverse_complemented"
        head -n 1 "$f" >> oriented.fasta
        # reverse complement in 1 Mb pieces (reverse piece order, reverse + complement each piece)
        { grep -v '^>' "$f" || true; } | tr -d '\n\r' | { fold -w 1000000; echo; } | tac | rev \
          | tr 'ACGTRYKMBDHVacgtrykmbdhv' 'TGCAYRMKVHDBtgcayrmkvhdb' \
          | tr -d '\n' | fold -w 60 >> oriented.fasta
        echo >> oriented.fasta
      else
        if [ "$plus" -eq 0 ] && [ "$minus" -eq 0 ]; then action="unaligned_kept"; else action="kept"; fi
        cat "$f" >> oriented.fasta
      fi
      printf '%s\t%s\t%s\t%s\t%s\n' "$name" "$len" "$plus" "$minus" "$action" >> orientation_report.tsv
    done
  >>>
  output {
    File oriented_fasta = "oriented.fasta"
    File report = "orientation_report.tsv"
  }
  runtime {
    docker: "staphb/minimap2:2.28"
    cpu: cpu
    memory: "~{mem_gb} GB"
    disks: "local-disk ~{disk_gb} HDD"
    preemptible: 1
  }
}
