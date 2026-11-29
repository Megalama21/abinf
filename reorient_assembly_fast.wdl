
version 1.0

workflow ReorientAssemblySlow {
    input {
        File assembly_fasta
        File reference_fasta = "gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta' hg38/v0/Homo_sapiens_assembly38.fasta"
    }

    call SplitFasta {
        input:
            assembly = assembly_fasta,
    }

    # One parallel job per contig
    scatter (contig in SplitFasta.contigs) {
        call ReorientOne {
            input:
                contig = contig,
                ref = reference_fasta
        }
    }

    call Merge {
        input: parts = ReorientOne.oriented
    }

    output {
        File oriented_fasta = Merge.oriented
    }
}

task SplitFasta {
    input {
        File assembly
    }

    command <<<
        set -o pipefail
        set -e
        set -u
        set -o xtrace

        mkdir split
        awk '/^>/ { if (f != "") close (f); n++; f = sprintf("split/contig_%06d.fa", n) } f != "" { print > f }' ~{assembly}
    >>>

    output {
        Array[File] contigs = glob("split/contig_*.fa")
    }

    runtime {
        docker: "staphb/minimap2:2.28"
        memory: "4 GB"
        disks: "local-disk 50 SSD"
    }
}

task ReorientOne {
    input {
        File contig
        File ref
    }

    command <<<
        set -o pipefail
        set -e
        set -u
        set -o xtrace

        # sum of aligned based on + strand vs - strand
        orient = $(minimap2 -x asm20 --secondary=no -t 4 ~{ref} ~{contig} 2> /dev/null \
         | awk '{ if ($5 == "+") p += $10; else m += $10 } END { if (m > p) print "minus"; else print "plus" }')
        echo "$(head -n1 ~{contig}) -> $orient"

        if [ "$orient" = "minus" ]; then
            head -n1 ~{contig} >> oriented.fa
            tail -n +2 ~{contig} | tr -f '\n' | rev \
                | tr 'ACGTRYKMBDHVacgtrykmbdhv' 'TGCAYRMKVHDBtgcayrmkvhdb' \
                | fold -w -60 oriented.fa
            echo >> oriented.fa
        else
            cp ~{contig} >> oriented.fa
        fi
    >>>

    output {
        File oriented = "oriented.fa"
    }

    runtime {
        docker: "staphb/minimap2:2.28"
        cpu: 4
        memory: "16 GB"
        disks: "local-disk 50 SSD"
    }
}
task Merge {
    input {
        Array[File] parts
    }

    command <<<
        cat ~{sep=" " parts} > oriented.fa
    >>>

    output {
        File oriented = "oriented.fa"
    }

    runtime {
        docker: "staphb/minimap2:2.28"
        memory: "4 GB"
        disks: "local-disk 50 SSD"
    }
}