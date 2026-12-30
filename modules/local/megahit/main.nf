/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    MEGAHIT Assembly Module
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Metagenome assembly using MEGAHIT
    
    Supports both per-sample assembly and co-assembly modes:
    - Per-sample: Assembles reads from individual samples
    - Co-assembly: Assembles pooled reads from multiple samples
    
    Input:
        tuple val(meta), path(reads)
    
    Output:
        contigs_and_reads: tuple val(meta), path(reads), path(contigs)
        contigs_only: tuple val(meta), path(contigs)
        versions: path(versions.yml)
----------------------------------------------------------------------------------------
*/

process MEGAHIT {
    tag "${meta.id}"
    label 'process_high'

    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/megahit:1.2.9--h43eeafb_4' :
        'quay.io/biocontainers/megahit:1.2.9--h43eeafb_4' }"

    input:
    // reads1/, reads2/, ...: a co-assembly pools samples whose files can have the
    // same name (--quality_control false; roadmap Phase 41a, RX5)
    tuple val(meta), path(reads, stageAs: 'reads?/*')

    output:
    tuple val(meta), path(reads), path("${meta.id}_contigs.fa"), emit: contigs_and_reads
    tuple val(meta), path("${meta.id}_contigs.fa")            , emit: contigs_only
    path "versions.yml"                                       , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = meta.id
    def args = task.ext.args ?: ''
    
    // Input validation
    if (!meta || !meta.id) {
        error "MEGAHIT: meta.id is required"
    }
    if (!reads || reads.size() == 0) {
        error "MEGAHIT: No read files provided for sample ${meta.id}"
    }
    
    // MEGAHIT runs through bin/megahit_run.sh: -m from the task memory (MEGAHIT
    // otherwise sizes its graph build to the host's RAM, and the container
    // kills it at the task limit), and out of memory exits 137 so the task is
    // retried with more memory
    def mem_bytes = task.memory ? task.memory.toBytes() : '-'

    // A co-assembly's meta says so (its id is 'coassembly', or its group's label)
    def is_coassembly = meta.coassembly as boolean
    
    if (is_coassembly) {
        // Co-assembly mode: reads are already collected, need to separate R1/R2/singletons
        """
        set -euo pipefail
        
        # Separate reads by type for co-assembly
        R1_files=()
        R2_files=()
        Singleton_files=()
        
        # Role from the file name's last R1/R2/singleton token (bin/read_role.sh),
        # so a sample id such as S_1.2 cannot pull its R2 file into R1
        # (it fails on a name without a role, so no file drops out unnoticed)
        for read_file in ${reads}; do
            role=\$(read_role.sh "\$read_file") || exit 1
            case "\$role" in
                R1) R1_files+=("\$read_file") ;;
                R2) R2_files+=("\$read_file") ;;
                S)  Singleton_files+=("\$read_file") ;;
            esac
        done
        
        # Build comma-separated lists
        R1_list=\$(IFS=,; echo "\${R1_files[*]}")
        R2_list=\$(IFS=,; echo "\${R2_files[*]}")
        Singleton_list=\$(IFS=,; echo "\${Singleton_files[*]}")
        
        # Validate that we have R1 and R2 files
        if [ \${#R1_files[@]} -eq 0 ] || [ \${#R2_files[@]} -eq 0 ]; then
            echo "ERROR: Could not identify R1 and R2 files for co-assembly" >&2
            echo "Files provided: ${reads}" >&2
            exit 1
        fi
        
        # Run MEGAHIT with appropriate arguments
        if [ -n "\$Singleton_list" ]; then
            megahit_run.sh ${mem_bytes} \\
                -1 \$R1_list \\
                -2 \$R2_list \\
                --read \$Singleton_list \\
                -t ${task.cpus} \\
                ${args} \\
                -o ${prefix}_assembly
        else
            megahit_run.sh ${mem_bytes} \\
                -1 \$R1_list \\
                -2 \$R2_list \\
                -t ${task.cpus} \\
                ${args} \\
                -o ${prefix}_assembly
        fi
        
        # Move final contigs
        mv ${prefix}_assembly/final.contigs.fa ${prefix}_contigs.fa
        
        # CLEANUP: remove MEGAHIT's large intermediate files from the task
        # directory to free disk space (only ${prefix}_contigs.fa is an output;
        # nothing else in ${prefix}_assembly/ is kept or published)
        rm -rf ${prefix}_assembly/intermediate_contigs/ 2>/dev/null || true
        rm -rf ${prefix}_assembly/kmer_k*/ 2>/dev/null || true
        rm -f ${prefix}_assembly/*.tmp 2>/dev/null || true
        rm -f ${prefix}_assembly/checkpoints.txt 2>/dev/null || true
        
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            megahit: \$(megahit --version 2>&1 | sed 's/MEGAHIT v//')
        END_VERSIONS
        """
    } else {
        // Per-sample assembly mode
        """
        set -euo pipefail
        
        R1=${reads[0]}
        R2=${reads[1]}
        
        # Validate input files exist
        if [ ! -f "\$R1" ] || [ ! -f "\$R2" ]; then
            echo "ERROR: Required read files not found" >&2
            echo "R1: \$R1" >&2
            echo "R2: \$R2" >&2
            exit 1
        fi
        
        # Check for singleton reads
        if [ ${reads.size()} -gt 2 ]; then
            SINGLETON=${reads[2]}
            megahit_run.sh ${mem_bytes} \\
                -1 \$R1 \\
                -2 \$R2 \\
                --read \$SINGLETON \\
                -t ${task.cpus} \\
                ${args} \\
                -o ${prefix}_assembly
        else
            megahit_run.sh ${mem_bytes} \\
                -1 \$R1 \\
                -2 \$R2 \\
                -t ${task.cpus} \\
                ${args} \\
                -o ${prefix}_assembly
        fi
        
        # Move final contigs
        mv ${prefix}_assembly/final.contigs.fa ${prefix}_contigs.fa
        
        # CLEANUP: remove MEGAHIT's large intermediate files from the task
        # directory to free disk space (only ${prefix}_contigs.fa is an output;
        # nothing else in ${prefix}_assembly/ is kept or published)
        rm -rf ${prefix}_assembly/intermediate_contigs/ 2>/dev/null || true
        rm -rf ${prefix}_assembly/kmer_k*/ 2>/dev/null || true
        rm -f ${prefix}_assembly/*.tmp 2>/dev/null || true
        rm -f ${prefix}_assembly/checkpoints.txt 2>/dev/null || true
        
        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            megahit: \$(megahit --version 2>&1 | sed 's/MEGAHIT v//')
        END_VERSIONS
        """
    }

    stub:
    prefix = meta.id
    """
    # Create a minimal test contig file
    cat > ${prefix}_contigs.fa << 'EOF'
    >contig_1 length=1234
    ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT
    >contig_2 length=5678
    TGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCA
    EOF

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        megahit: 1.2.9
    END_VERSIONS
    """
}
