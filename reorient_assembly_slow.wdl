version 1.0

workflow ReorientAssemblySlow {
    input {
        File assembly_fasta
        File reference_fasta = "gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta' hg38/v0/Homo_sapiens_assembly38.fasta"
    }

    call Reorient {
        input:
            assembly = assembly_fasta,
            ref = reference_fasta
    }

    output {
        File oriented_fasta = Reorient.oriented
    }
}

task Reorient {
    input {
        File assembly
        File ref
    }

    command <<<
        set -o pipefail
        set -e
        set -u
        set -o xtrace

        # index reference once
        minimap2 -x asm20 -t 8 -d ref.mmi ~{ref}

        mkdir split
        awk '/^>/ { if (f != "") close (f); n++; f = sprintf("split/contig_%06d.fa", n) } f != "" { print > f }' ~{assembly}

        : > oriented.fa
        for f in split/*.fa; do
            # sum of aligned based on + strand vs - strand
            orient = $(minimap2 -x asm20 --secondary=no -t 8 ref.mmi "$f" 2> /dev/null \
             | awk '{ if ($5 == "+") p += $10; else m += $10 } END { if (m > p) print "minus"; else print "plus" }')
            echo "$(head -n1 "$f") -> $orient"

            if [ "$orient" = "minus" ]; then
                head -n1 "$f" >> oriented.fa
                tail -n +2 "$f" | tr -f '\n' | rev \
                | tr 'ACGTRYKMBDHVacgtrykmbdhv' 'TGCAYRMKVHDBtgcayrmkvhdb' \
                | fold -w -60 oriented.fa
                echo >> oriented.fa
            else
                cat "$f" >> oriented.fa
            fi
        done
    >>>

    output {
        File oriented = "oriented.fa"
    }

    runtime {
        docker: "staphb/minimap2:2.28"
        cpu: 8
        memory: "32 GB"
        disks: "local-disk 100 SSD"
    }
}