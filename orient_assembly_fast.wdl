version 1.0

# OrientAssemblyFast
# Same result as OrientAssemblySlow, but the assembly FASTA is split and each
# piece (default: 1 sequence) is oriented in PARALLEL by a scattered task.

workflow OrientAssemblyFast {
  input {
    File assembly_fasta
    File reference_fasta = "gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta"
    String minimap2_preset = "asm5"
    Int seqs_per_shard = 1            # sequences handled by each parallel task
    String docker = "staphb/minimap2:2.28"
    Int cpu = 4
    Int mem_gb = 16
  }

  call BuildIndex { input: reference_fasta = reference_fasta, preset = minimap2_preset,
                           docker = docker, cpu = cpu, mem_gb = mem_gb }

  call SplitFasta { input: fasta = assembly_fasta, seqs_per_shard = seqs_per_shard, docker = docker }

  scatter (shard in SplitFasta.shards) {
    call OrientSequences { input: fasta = shard, reference_mmi = BuildIndex.reference_mmi,
                                  preset = minimap2_preset, docker = docker, cpu = cpu, mem_gb = mem_gb }
  }

  call Gather { input: fastas = OrientSequences.oriented_fasta, reports = OrientSequences.report,
                       docker = docker }

  output {
    File oriented_fasta = Gather.oriented_fasta
    File orientation_report = Gather.report
  }
}

task SplitFasta {
  input {
    File fasta
    Int seqs_per_shard
    String docker
  }
  Int disk_gb = ceil(size(fasta, "GB") * 3) + 10
  command <<<
    set -euo pipefail
    mkdir shards
    awk -v k=~{seqs_per_shard} 'BEGIN{n=0; f=""}
         /^>/ { if ((n % k) == 0) { if (f != "") close(f); f = sprintf("shards/shard_%06d.fa", n/k + 1) } n++ }
         { print > f }' ~{fasta}
  >>>
  output { Array[File] shards = glob("shards/shard_*.fa") }   # glob is sorted -> order preserved
  runtime { docker: docker  cpu: 1  memory: "2 GB"  disks: "local-disk ~{disk_gb} HDD"  preemptible: 1 }
}

task Gather {
  input {
    Array[File] fastas
    Array[File] reports
    String docker
  }
  command <<<
    set -euo pipefail
    cat ~{sep=' ' fastas} > oriented.fasta
    awk 'FNR == 1 && NR != 1 { next } { print }' ~{sep=' ' reports} > orientation_report.tsv
  >>>
  output { File oriented_fasta = "oriented.fasta"  File report = "orientation_report.tsv" }
  runtime { docker: docker  cpu: 1  memory: "2 GB"  disks: "local-disk 50 HDD"  preemptible: 1 }
}

# ---------------------------------------------------------------------------
# Shared tasks (identical in both workflows)
# ---------------------------------------------------------------------------

# Build the minimap2 index of the reference ONCE, so it is not rebuilt
# for every sequence / shard.
task BuildIndex {
  input {
    File reference_fasta
    String preset
    String docker
    Int cpu = 4
    Int mem_gb = 16
  }
  Int disk_gb = ceil(size(reference_fasta, "GB") * 4) + 20

  command <<<
    set -euo pipefail
    minimap2 -x ~{preset} -t ~{cpu} -d reference.mmi ~{reference_fasta}
  >>>
  output { File reference_mmi = "reference.mmi" }
  runtime {
    docker: docker
    cpu: cpu
    memory: "~{mem_gb} GB"
    disks: "local-disk ~{disk_gb} HDD"
    preemptible: 1
  }
}

# Orient every sequence of the input FASTA against the reference.
#  1. one minimap2 run (assembly -> reference index)
#  2. per sequence: sum matching bases on the + strand and on the - strand
#  3. if the - strand has more matches, reverse complement the sequence
# Sequences without any alignment are left untouched ("unaligned_kept").
# Output order == input order.
task OrientSequences {
  input {
    File fasta
    File reference_mmi
    String preset
    String docker
    Int cpu = 4
    Int mem_gb = 16
  }
  Int disk_gb = ceil(size(fasta, "GB") * 4 + size(reference_mmi, "GB")) + 20

  command <<<
    set -euo pipefail

    # --- 0. split the input into one file per record (single pass) -------
    mkdir split
    awk 'BEGIN{n=0; f=""}
         /^>/ { if (f != "") close(f); n++; f = sprintf("split/seq_%08d.fa", n) }
         { print > f }' ~{fasta}

    # --- 1. align everything in one go -----------------------------------
    minimap2 -x ~{preset} -t ~{cpu} --secondary=no \
        ~{reference_mmi} ~{fasta} > aln.paf 2> minimap2.log

    # --- 2. matching bases per query and strand (PAF col 5 = strand, 10 = matches)
    awk -F'\t' '{ if ($5 == "+") p[$1] += $10; else m[$1] += $10; s[$1] = 1 }
                END { for (q in s) printf "%s\t%d\t%d\n", q, p[q]+0, m[q]+0 }' \
        aln.paf > scores.tsv

    # --- 3. apply the decision, record by record, in input order ---------
    printf 'sequence\tlength\tplus_matches\tminus_matches\taction\n' > orientation_report.tsv
    : > oriented.fasta

    for f in split/seq_*.fa; do
      name=$(head -n 1 "$f" | sed 's/^>//; s/[[:space:]].*$//')
      len=$({ grep -v '^>' "$f" || true; } | tr -d '\n\r' | wc -c)
      read -r plus minus < <(awk -F'\t' -v n="$name" \
            'BEGIN{p=0;m=0} $1==n {p=$2; m=$3} END{print p, m}' scores.tsv)

      if [ "$minus" -gt "$plus" ]; then
        action="reverse_complemented"
        head -n 1 "$f" >> oriented.fasta
        { grep -v '^>' "$f" || true; } | tr -d '\n\r' | rev \
          | tr 'ACGTRYKMBDHVacgtrykmbdhv' 'TGCAYRMKVHDBtgcayrmkvhdb' \
          | fold -w 60 >> oriented.fasta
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
    docker: docker
    cpu: cpu
    memory: "~{mem_gb} GB"
    disks: "local-disk ~{disk_gb} HDD"
    preemptible: 1
  }
}
