/*
 * =============================================================================
 * ProteinMPNN module
 * =============================================================================
 * Fixed position generation, sequence design, correction, QC, design-region
 * scoring, sequence clustering, top-N selection, and diagnostic plots.
 *
 * All Python logic lives in bin/ scripts.  Scripts are called via
 * singularity exec so that all pipeline dependencies are available.
 *
 * Container notes (Singularity 3.8 + .img format on NBI HPC):
 *   - --bind $PWD:$PWD is REQUIRED to make work dir writable
 *   - MPLCONFIGDIR=/tmp for matplotlib cache (always writable)
 */


process MPNN_FIXED_POSITIONS {
    tag "${design_pdb.baseName}"
    label 'cpu'

    input:
    path design_pdb
    val  receptor_seq
    val  effector_seq
    val  contigs
    val  receptor_start_pdb
    path correct_script

    output:
    tuple path(design_pdb), path("fixed_positions_*.jsonl"), emit: pdb_and_jsonl

    script:
    """
    singularity exec --bind \${PWD}:\${PWD} ${params.rfdiff_container} \\
        python ${correct_script} \\
            --mode gen_fixed_positions \\
            --pdb_file ${design_pdb} \\
            --output_dir . \\
            --receptor_seq "${receptor_seq}" \\
            --effector_seq "${effector_seq}" \\
            --contigs "${contigs}" \\
            --receptor_chain "${params.receptor_chain}" \\
            --receptor_start_pdb ${receptor_start_pdb} \\
            --num_designs 1 \\
            --num_seqs ${params.num_seqs}
    """

    // ProteinMPNN's fixed-positions JSONL shape, keyed by PDB stem then
    // chain.  Nothing parses it under -stub-run, but it is also an input
    // to MPNN_DESIGN_REGION_SCORE, so the file has to be a real JSONL
    // line rather than empty.
    stub:
    """
    printf '{"${design_pdb.baseName}": {"A": [1, 2, 7, 8, 9, 10], "B": []}}\\n' \\
        > fixed_positions_${design_pdb.baseName}.jsonl
    """
}


/*
 * PROTEINMPNN
 * -----------
 * Run ProteinMPNN sequence design.  --save_score 1 saves per-position
 * log-probabilities to scores/*.npz for design-region scoring downstream.
 */
process PROTEINMPNN {
    tag "${pdb.baseName}"
    label 'cpu'

    publishDir "${params.outdir}/mpnn/${pdb.baseName}", mode: 'copy'

    input:
    tuple path(pdb), path(jsonl)
    val   num_seqs
    val   sampling_temp
    val   rm_aa

    output:
    tuple path(pdb), path(jsonl), path("${pdb.baseName}_mpnn/"), emit: pdb_jsonl_mpnn
    path "${pdb.baseName}_mpnn/", emit: mpnn_results

    script:
    def pdb_stem = pdb.baseName
    """
    singularity exec \\
        --bind \${PWD}:\${PWD} \\
        ${params.rfdiff_container} \\
        python /opt/ProteinMPNN/protein_mpnn_run.py \\
            --pdb_path ${pdb} \\
            --out_folder ./${pdb_stem}_mpnn \\
            --num_seq_per_target ${num_seqs} \\
            --sampling_temp ${sampling_temp} \\
            --omit_AAs "${rm_aa}" \\
            --fixed_positions_jsonl ${jsonl} \\
            --save_score 1 \\
            --seed 42
    """

    // The real layout is <stem>_mpnn/{seqs,scores}/.  SEQUENCE_CORRECTION's
    // script copies $d/seqs/*.fa, so that subdirectory and extension are
    // load-bearing even though the stub further downstream never reads
    // the sequences themselves.  --save_score 1 writes scores/*.npz,
    // which MPNN_DESIGN_REGION_SCORE reads, so a placeholder goes there
    // too.
    stub:
    def pdb_stem = pdb.baseName
    """
    mkdir -p ${pdb_stem}_mpnn/seqs ${pdb_stem}_mpnn/scores

    {
        printf '>${pdb_stem}, score=1.0000, global_score=1.0000\\n'
        printf 'GLKQKIVIKVAMEGNNC\\n'
        for s in \$(seq 1 ${num_seqs}); do
            printf '>T=${sampling_temp}, sample=%s, score=1.0000, global_score=1.0000\\n' "\$s"
            printf 'GLKQKIVIKVAMEGNNC\\n'
        done
    } > ${pdb_stem}_mpnn/seqs/${pdb_stem}.fa

    : > ${pdb_stem}_mpnn/scores/${pdb_stem}.npz
    """
}


process SEQUENCE_CORRECTION {
    tag "seq_correction"
    label 'cpu'

    publishDir "${params.outdir}/sequences", mode: 'copy',
        pattern: '{af2_fastas/**,sequence_metadata.csv,mpnn_corrected.fasta}'

    input:
    path mpnn_dirs
    val  receptor_seq
    val  effector_seq
    val  contigs
    val  num_designs
    val  num_seqs
    val  receptor_start_pdb
    path correct_script

    output:
    path "af2_fastas/",              emit: af2_fastas
    path "sequence_metadata.csv",    emit: metadata_csv
    path "mpnn_corrected.fasta",     emit: corrected_fasta

    script:
    """
    mkdir -p mpnn_combined
    for d in ${mpnn_dirs}; do
        if [ -d "\$d" ]; then
            design_name=\$(basename "\$d" | sed 's/_mpnn\$//')
            mkdir -p "mpnn_combined/\${design_name}/seqs"
            if [ -d "\$d/seqs" ]; then
                cp "\$d/seqs/"*.fa "mpnn_combined/\${design_name}/seqs/" 2>/dev/null || true
            fi
        fi
    done

    singularity exec --bind \${PWD}:\${PWD} ${params.rfdiff_container} \\
        python ${correct_script} \\
            --mode correct \\
            --mpnn_dir mpnn_combined \\
            --output_dir . \\
            --receptor_seq "${receptor_seq}" \\
            --effector_seq "${effector_seq}" \\
            --contigs "${contigs}" \\
            --receptor_chain "${params.receptor_chain}" \\
            --receptor_start_pdb ${receptor_start_pdb} \\
            --num_designs ${num_designs} \\
            --num_seqs ${num_seqs}
    """

    // The FASTA names are the load-bearing part.  main.nf's step 4a
    // matches /^(design_\\d+)_seq_\\d+\$/ on them and silently drops
    // anything else, so a stub that invented a naming scheme would walk
    // the whole DAG with zero negative-steering tasks and still report
    // success.  The names come from the staged MPNN directories, which
    // trace back to the RFDiffusion design stems.
    //
    // Each FASTA carries a >receptor and an >effector record because
    // that is what NEGSTEER_RUN_ONE splits on.
    //
    // seq indices start at 0, matching
    // pipeline_correct_sequences.py's `design_{m}_seq_{n}`.
    stub:
    """
    REC="${receptor_seq}"
    EFF="${effector_seq}"

    mkdir -p af2_fastas
    : > mpnn_corrected.fasta

    printf 'design,seq,mpnn_score,native_residues,designed_residues,num_changes,design_region_length_observed,design_region_spec,corrected_receptor,receptor_total_length\\n' \\
        > sequence_metadata.csv

    for d in ${mpnn_dirs}; do
        [ -d "\$d" ] || continue
        stem=\$(basename "\$d" | sed 's/_mpnn\$//')
        idx=\$(printf '%s' "\$stem" | sed 's/^design_//')
        for n in \$(seq 0 \$(( ${num_seqs} - 1 ))); do
            name="\${stem}_seq_\${n}"
            {
                printf '>receptor\\n%s\\n' "\$REC"
                printf '>effector\\n%s\\n' "\$EFF"
            } > "af2_fastas/\${name}.fasta"

            printf '>%s\\n%s\\n' "\$name" "\$REC" >> mpnn_corrected.fasta

            printf '%s,%s,1.0,AAAA,CCCC,4,4,10-20,%s,%s\\n' \\
                "\$idx" "\$n" "\$REC" "\${#REC}" >> sequence_metadata.csv
        done
    done
    """
}


process SEQUENCE_QC {
    tag "seq_qc"
    label 'cpu'

    publishDir "${params.outdir}/sequences", mode: 'copy', pattern: 'qc_*'

    input:
    path af2_fastas_dir
    path metadata_csv
    val  receptor_seq
    val  max_poly_x
    val  min_pct_identity
    val  max_pct_identity
    path qc_script

    output:
    path "qc_fastas/",           emit: qc_fastas
    path "qc_metadata.csv",      emit: qc_metadata
    path "qc_report.txt",        emit: qc_report

    script:
    """
    singularity exec --bind \${PWD}:\${PWD} ${params.rfdiff_container} \\
        python ${qc_script} \\
            --af2-fastas-dir ${af2_fastas_dir} \\
            --metadata-csv ${metadata_csv} \\
            --receptor-seq "${receptor_seq}" \\
            --max-poly-x ${max_poly_x} \\
            --min-pct-identity ${min_pct_identity} \\
            --max-pct-identity ${max_pct_identity} \\
            --output-dir .
    """

    // Pass everything through.  qc_fastas/ is what main.nf lists to build
    // the per-sequence fan-out when mpnn_top_n is zero, so the names have
    // to survive the copy unchanged.
    stub:
    """
    mkdir -p qc_fastas
    cp ${af2_fastas_dir}/*.fasta qc_fastas/
    cp ${metadata_csv} qc_metadata.csv
    printf 'stub QC: %s sequence(s) in, %s out, 0 dropped\\n' \\
        "\$(ls -1 ${af2_fastas_dir} | wc -l | tr -d ' ')" \\
        "\$(ls -1 qc_fastas | wc -l | tr -d ' ')" > qc_report.txt
    """
}


/*
 * MPNN_DESIGN_REGION_SCORE
 * ------------------------
 * Run ProteinMPNN's model directly to score each designed sequence,
 * extracting per-position log-probabilities and computing the mean
 * over only the free (designable) positions.
 *
 * Requires: design PDBs, MPNN FASTAs (with designed sequences),
 * and fixed_positions JSONLs.
 */
process MPNN_DESIGN_REGION_SCORE {
    tag "design_region_score"
    label 'cpu'

    publishDir "${params.outdir}/sequences", mode: 'copy',
        pattern: 'scored_metadata.csv'

    input:
    path qc_metadata
    path design_pdbs
    path mpnn_dirs
    path fixed_jsonls
    path score_script

    output:
    path "scored_metadata.csv", emit: scored_metadata

    script:
    """
    # Collect design PDBs into a single directory
    mkdir -p pdb_collected
    for f in ${design_pdbs}; do
        if [ -f "\$f" ]; then
            ln -s "\$(readlink -f \$f)" "pdb_collected/\$(basename \$f)"
        fi
    done

    # Collect MPNN output dirs (contain seqs/ subdirs with FASTAs)
    mkdir -p mpnn_collected
    for d in ${mpnn_dirs}; do
        if [ -d "\$d" ]; then
            ln -s "\$(readlink -f \$d)" "mpnn_collected/\$(basename \$d)"
        fi
    done

    # Collect fixed position JSONLs
    mkdir -p fixed_collected
    for j in ${fixed_jsonls}; do
        if [ -f "\$j" ]; then
            ln -s "\$(readlink -f \$j)" "fixed_collected/\$(basename \$j)"
        fi
    done

    singularity exec --bind \${PWD}:\${PWD} ${params.rfdiff_container} \\
        python ${score_script} \\
            --metadata-csv ${qc_metadata} \\
            --pdb-dir pdb_collected \\
            --mpnn-fasta-dir mpnn_collected \\
            --fixed-positions-dir fixed_collected \\
            --output-csv scored_metadata.csv
    """

    // The real script appends one column to the QC metadata.  Doing the
    // same here keeps the row count tied to the upstream fan-out, so a
    // sequence lost earlier shows up as a missing row rather than as a
    // fixed-size table that looks right whatever happened.
    stub:
    """
    head -1 ${qc_metadata} | sed 's/\$/,design_region_score/' > scored_metadata.csv
    tail -n +2 ${qc_metadata} | sed 's/\$/,1.5/' >> scored_metadata.csv
    """
}


/*
 * MPNN_CLUSTER
 * ------------
 * Cluster design-region sequences at multiple identity thresholds
 * using MMseqs2.  Outputs cluster counts for diversity plotting.
 */
process MPNN_CLUSTER {
    tag "mmseqs_cluster"
    label 'cpu'

    publishDir "${params.outdir}/sequences", mode: 'copy',
        pattern: 'mpnn_cluster_counts.csv'

    input:
    path metadata
    path cluster_script

    output:
    path "mpnn_cluster_counts.csv", emit: cluster_counts

    script:
    """
    singularity exec --bind \${PWD}:\${PWD} ${params.rfdiff_container} \\
        python ${cluster_script} \\
            --metadata-csv ${metadata} \\
            --output-csv mpnn_cluster_counts.csv
    """

    // One row per identity threshold, the shape MPNN_PLOTS's diversity
    // panel reads.
    stub:
    """
    {
        printf 'identity_threshold,n_clusters,n_sequences\\n'
        printf '0.5,1,1\\n0.7,1,1\\n0.9,1,1\\n'
    } > mpnn_cluster_counts.csv
    """
}


/*
 * MPNN_PLOTS
 * ----------
 * Diagnostic plots:
 *   1. Per-design global MPNN score boxplots (ranked by median)
 *   2. Per-design design-region MPNN score boxplots (same rank order)
 *   3. Sequence diversity: MMseqs2 clusters vs identity threshold
 *   4. AA composition: per-design heatmap + ranked boxplot (design region)
 */
process MPNN_PLOTS {
    tag "mpnn_plots"
    label 'cpu'

    publishDir "${params.outdir}/plots", mode: 'copy'

    input:
    path metadata
    path cluster_csv
    val  receptor_seq
    val  contigs
    path plots_script

    output:
    path "mpnn_*.png", emit: plots

    script:
    """
    singularity exec \\
        --bind \${PWD}:\${PWD} \\
        --env MPLCONFIGDIR=/tmp \\
        ${params.rfdiff_container} \\
        python ${plots_script} \\
            --metadata ${metadata} \\
            --cluster-csv ${cluster_csv} \\
            --receptor-seq "${receptor_seq}" \\
            --contigs "${contigs}"
    """

    // One file per plot the real script renders.
    stub:
    """
    for p in global_score design_region_score diversity aa_composition; do
        : > mpnn_\${p}.png
    done
    """
}


process MPNN_SELECT_TOP {
    tag "select_top_${top_n}"
    label 'cpu'

    publishDir "${params.outdir}/sequences", mode: 'copy', pattern: 'top_*'

    input:
    path qc_fastas_dir
    path qc_metadata
    val  top_n
    path select_script

    output:
    path "top_fastas/",          emit: top_fastas
    path "top_metadata.csv",     emit: top_metadata
    path "selection_report.txt", emit: report

    script:
    """
    singularity exec --bind \${PWD}:\${PWD} ${params.rfdiff_container} \\
        python ${select_script} \\
            --qc-fastas-dir ${qc_fastas_dir} \\
            --qc-metadata ${qc_metadata} \\
            --top-n ${top_n} \\
            --output-dir .
    """

    // Honour top_n rather than copying everything.  When top_n is below
    // the cohort size this is the one stage that shrinks the fan-out, so
    // a stub that ignored it would hide a selection step that silently
    // dropped every sequence.
    stub:
    """
    mkdir -p top_fastas
    ls -1 ${qc_fastas_dir}/*.fasta | sort | head -${top_n} | while read -r f; do
        cp "\$f" top_fastas/
    done

    head -1 ${qc_metadata} > top_metadata.csv
    tail -n +2 ${qc_metadata} | head -${top_n} >> top_metadata.csv

    printf 'stub selection: kept %s of %s sequence(s) at top_n=${top_n}\\n' \\
        "\$(ls -1 top_fastas | wc -l | tr -d ' ')" \\
        "\$(ls -1 ${qc_fastas_dir}/*.fasta | wc -l | tr -d ' ')" \\
        > selection_report.txt
    """
}
