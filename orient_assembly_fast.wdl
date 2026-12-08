version 1.0

workflow OrientAssemblyFast {
  input {
    File assembly_fasta
    File reference_fasta = "gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta"
  }
  Int max_shards = 24

  call BuildIndex { input: reference_fasta = reference_fasta }
  call SplitFasta { input: fasta = assembly_fasta, max_shards = max_shards }

  # each shard loads the whole index (~ its file size) plus a bounded amount per thread
  Int shard_mem_gb = ceil(size(BuildIndex.reference_mmi, "GB") * 1.5) + 8

  scatter (shard in SplitFasta.shards) {
    call OrientSequences { input: fasta = shard, reference = BuildIndex.reference_mmi, mem_gb = shard_mem_gb, cpu = 2 }
  }

  call Gather { input: fastas = OrientSequences.oriented_fasta, reports = OrientSequences.report }

  output {
    File oriented_fasta = Gather.oriented_fasta
    File orientation_report = Gather.report
  }
}

task BuildIndex {
  input {
    File reference_fasta
  }
  Int mem_gb = ceil(size(reference_fasta, "GB") * 3) + 8
  Int disk_gb = ceil(size(reference_fasta, "GB") * 3) + 20
  command <<<
    set -euo pipefail
    minimap2 -x asm5 -t 4 -d reference.mmi ~{reference_fasta}
  >>>
  output { File reference_mmi = "reference.mmi" }
  runtime {
    docker: "staphb/minimap2:2.28"
    cpu: 4
    memory: "~{mem_gb} GB"
    disks: "local-disk ~{disk_gb} HDD"
    preemptible: 1
  }
}

task SplitFasta {
  input {
    File fasta
    Int max_shards
  }
  Int disk_gb = ceil(size(fasta, "GB") * 4) + 10
  command <<<
    set -euo pipefail
    mkdir shards
    n=$(zcat -f ~{fasta} | grep -c '^>')
    block=$(( (n + ~{max_shards} - 1) / ~{max_shards} ))
    zcat -f ~{fasta} | awk -v k="$block" 'BEGIN{n=0; f=""}
         /^>/ { if ((n % k) == 0) { if (f != "") close(f); f = sprintf("shards/shard_%06d.fa", n/k + 1) } n++ }
         { print > f }'
  >>>
  output { Array[File] shards = glob("shards/shard_*.fa") }   # glob is sorted: order preserved
  runtime {
    docker: "staphb/minimap2:2.28"
    cpu: 1
    memory: "2 GB"
    disks: "local-disk ~{disk_gb} HDD"
    preemptible: 1
  }
}

task Gather {
  input {
    Array[File] fastas
    Array[File] reports
  }
  Int disk_gb = ceil(size(fastas, "GB") * 2) + 10
  command <<<
    set -euo pipefail
    cat ~{sep=' ' fastas} > oriented.fasta
    awk 'FNR == 1 && NR != 1 { next } { print }' ~{sep=' ' reports} > orientation_report.tsv
  >>>
  output {
    File oriented_fasta = "oriented.fasta"
    File report = "orientation_report.tsv"
  }
  runtime {
    docker: "staphb/minimap2:2.28"
    cpu: 1
    memory: "2 GB"
    disks: "local-disk ~{disk_gb} HDD"
    preemptible: 1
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
