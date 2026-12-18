/*
 * =============================================================================
 * RFD4-Proteina module
 * =============================================================================
 * Backbone and sequence co-design, replacing RFDiffusion and ProteinMPNN.
 *
 * All Python logic lives in bin/ scripts, called through singularity exec so
 * the container's dependencies are the ones that run.
 *
 * Container notes (Singularity 3.8 + .img format on NBI HPC), carried over
 * from modules/rfdiffusion.nf because they are properties of the site, not of
 * the image:
 *   - --writable-tmpfs does NOT work (Permission denied)
 *   - --no-home breaks CWD access under /hpc-home
 *   - --env HOME is blocked by admin policy
 *   - --bind $PWD:$PWD is REQUIRED to make the work dir writable
 *
 * RFD4-specific notes:
 *   - The model bundle is baked into the image at /opt/rfd4/cache/huggingface
 *     with HF_HUB_OFFLINE=1, so no weights path, no HF token, no cache bind,
 *     and no network on the compute node.
 *   - `~metrics` is a Hydra GROUP DELETION that removes ALL scoring and writes
 *     no per_example_metrics.csv at all.  It is not "inline metrics only".
 *     The override that drops only the refolder is
 *     `~metrics/refolding_oracles`, which is what this module passes, because
 *     the refolding metrics need an AlphaFold3 or OpenFold3 environment that
 *     this image does not carry and this branch does not want.
 */


/*
 * RFD4_PREP
 * ---------
 * Convert the input complex to CIF and write the condition spec.
 *
 * RFD4 refuses a PDB outright
 * (condition_spec._validate_structure_file_suffix), so this is mandatory
 * rather than a convenience.  bin/rfd4_prep.py measures each chain's residue
 * extent on the CIF it wrote rather than on the PDB it read, because the
 * contig is built from those numbers and a silent shift would hold the wrong
 * residues.
 *
 * CPU only.  It parses one structure and writes two small files.
 */
process RFD4_PREP {
    tag "${params.project_name}"
    label 'cpu'

    publishDir "${params.outdir}/rfd4", mode: 'copy',
        pattern: '{prepared.cif,spec.json}'

    input:
    path pdb_file
    val  contigs
    val  hotspot
    val  design_chain
    // Staged as a path input so Nextflow content-hashes the scripts into the
    // task's cache key, the same reason modules/rfdiffusion.nf stages its own.
    path prep_script
    path spec_script
    path contig_script

    output:
    path "prepared.cif", emit: cif
    path "spec.json",    emit: spec

    script:
    // Empty string, not null: see params.design_chain in main.nf.  Groovy
    // treats "" as falsy, so an unset chain simply omits the flag and
    // bin/rfd4_spec.py picks the chain carrying de novo segments.
    def chain_arg = design_chain ? "--design-chain ${design_chain}" : ""
    """
    singularity exec --bind \${PWD}:\${PWD} ${params.rfd4_container} \\
        python ${prep_script} \\
            --input-pdb ${pdb_file} \\
            --contigs "${contigs}" \\
            --hotspot "${hotspot}" \\
            ${chain_arg} \\
            --out-cif prepared.cif \\
            --out-spec spec.json \\
            --name design
    """

    // The spec's `input` field is a bare filename, so the two files travel
    // together into the next task directory without an absolute path baked
    // in.  The stub keeps that property.
    stub:
    """
    printf 'data_stub\\n#\\n' > prepared.cif
    cat > spec.json <<'JSON'
    {"design": {"input": "prepared.cif",
      "contig": "A1-10, 5, A20-30, /0, B1-40",
      "conditions": {"C_CRD": {"true": [{"select": "sel('A')"}]},
                     "C_SEQ": {"true": [{"select": "sel('A')"}]}}}}
    JSON
    """
}


/*
 * RFD4_GENERATE
 * -------------
 * Co-design backbones and sequences from the condition spec.
 *
 * One attempt yields one backbone and one sequence together, so
 * `num_replicates` is this pipeline's `num_designs`.  Sequence variants per
 * backbone come later, from a separate inverse-folding pass, which is how the
 * design_N_seq_M fan-out survives the engine swap.
 *
 * metrics_tags gates which inline metrics run:
 *   design                     clash, bond length, sequence adherence, SSE,
 *                              amino-acid composition
 *   cms                        contact_molecular_surface, the column top-N
 *                              selection ranks on
 *   3d_coordinate_conditioning design_motif_allatom_rmsd, which aligns on
 *                              sa_mask('SA_CRDSRC') against the
 *                              annotation_coords-with-insertion_1_atom ground
 *                              truth, so motif RMSD comes out of the model
 *                              with no oracle and no separate filter stage
 */
process RFD4_GENERATE {
    tag "${params.project_name}"
    label 'gpu'

    publishDir "${params.outdir}/rfd4", mode: 'copy',
        pattern: '{inference_samples/**,inference_metrics/**}'

    input:
    path spec
    path cif
    val  num_designs
    val  batch_size
    val  metrics_tags
    val  recycle_strategy

    output:
    path "inference_samples/**/*.cif",            emit: designs
    // Named, not globbed. A real run writes aggregated_metrics.csv beside
    // per_example_metrics.csv, and a glob emit puts BOTH filenames into
    // ${metrics_csv} wherever it is interpolated as one value.
    path "inference_metrics/per_example_metrics.csv", emit: metrics, optional: true
    path "inference_metrics/*.csv",               emit: all_metrics, optional: true
    path "inference_samples/**/*_generated.cif",  emit: generated, optional: true

    script:
    def ckpt_args = params.rfd4_hf_revision
        ? "hf_ckpt_path=${params.rfd4_hf_path} hf_ckpt_revision=${params.rfd4_hf_revision}"
        : ""
    def recycle_arg = recycle_strategy ? "recycle_strategy=${recycle_strategy}" : ""
    """
    # rfd4-generate resolves a relative `input:` against the spec's own
    # directory, so both files sit here together.
    singularity exec --nv \\
        --bind \${PWD}:\${PWD} \\
        ${params.rfd4_container} \\
        rfd4-generate \\
            inputs=${spec} \\
            ${ckpt_args} \\
            num_replicates=${num_designs} \\
            batch_size=${batch_size} \\
            metrics_tags='${metrics_tags}' \\
            ${recycle_arg} \\
            compile_lengths=null \\
            out_dir=. \\
            '~metrics/refolding_oracles'
    """

    // Honour num_designs rather than writing a fixed count, for the same
    // reason modules/rfdiffusion.nf does: the design stems set the keys for
    // the downstream fan-out, and a stub writing one design would leave that
    // untested.  The real CIFs carry the SA_SRC per-atom provenance the
    // mapping layer reads; a stub cannot, and nothing under -stub-run parses
    // them.
    stub:
    """
    mkdir -p inference_metrics
    # Both files, because a real run writes aggregated_metrics.csv beside
    # per_example_metrics.csv. A stub narrower than the run it stands in for
    # cannot catch a consumer that breaks on the second file.
    printf 'task,n\\n' > inference_metrics/aggregated_metrics.csv
    printf 'example_id,designed_structure_path,seed\\n' \\
        > inference_metrics/per_example_metrics.csv

    # One directory per example id, named for it, holding
    # <example_id>_generated.cif -- the layout a real run writes.
    for i in \$(seq 0 \$(( ${num_designs} - 1 ))); do
        mkdir -p "inference_samples/design_\${i}"
        printf 'data_design_\${i}\\n#\\n' \\
            > "inference_samples/design_\${i}/design_\${i}_generated.cif"
        printf 'design_%s,inference_samples/design_%s/design_%s_generated.cif,%s\\n' \\
            "\${i}" "\${i}" "\${i}" "\${i}" >> inference_metrics/per_example_metrics.csv
    done
    """
}


/*
 * RFD4_FILTER
 * -----------
 * Read the generated CIFs and write what the rest of the pipeline already
 * consumes.
 *
 * The mapping it writes is exact rather than inferred.  Every generated CIF
 * carries SA_SRC, RFD4's per-atom provenance, so which residues are de novo
 * is read off rather than derived by dividing a total length across the
 * contig's gaps.  docs/known_defects.md defect 7 measures what that division
 * cost: 62 of 64 designs mis-mapped on crystal_auto5A_contig.
 *
 * Runs in the Boltz2 image rather than the RFD4 one, because this needs
 * gemmi to read the CIF tables and containers/README.md records gemmi there.
 *
 * Chain ids: RFD4 keeps the input chain id for any chain holding a preserved
 * segment, so the designed and effector chains come out under
 * params.receptor_chain and params.effector_chain.  The split PDBs are
 * rewritten to A and B, which is what every post-design consumer assumes.
 */
process RFD4_FILTER {
    tag "${params.project_name}"
    label 'cpu'

    publishDir "${params.outdir}/rfd4", mode: 'copy',
        pattern: '{rfd4_metrics.json,filter_summary.json,passing_designs.txt}'
    publishDir "${params.outdir}/rfd4", mode: 'copy', pattern: 'split/*.pdb'
    publishDir "${params.outdir}/sequences", mode: 'copy',
        pattern: 'fastas/*.fasta'

    input:
    path design_cifs
    val  design_chain
    val  effector_chain
    val  contact_cutoff
    val  min_design_region_contact_frac
    path filter_script

    output:
    path "rfd4_metrics.json",   emit: metrics
    path "filter_summary.json", emit: filter_summary
    path "passing_designs.txt", emit: passing_list
    path "split/*.pdb",         emit: split_pdbs
    path "fastas/*.fasta",      emit: fastas

    script:
    """
    mkdir -p designs
    for f in ${design_cifs}; do cp "\$f" designs/; done

    singularity exec --bind \${PWD}:\${PWD} ${params.boltz2_container} \\
        python ${filter_script} \\
            --design-dir designs \\
            --design-chain ${design_chain} \\
            --effector-chain ${effector_chain} \\
            --contact-cutoff ${contact_cutoff} \\
            --min-design-region-contact-frac ${min_design_region_contact_frac} \\
            --out-metrics rfd4_metrics.json \\
            --out-summary filter_summary.json \\
            --split-dir split \\
            --fasta-dir fastas \\
            --passing-list passing_designs.txt
    """

    // One entry per staged CIF rather than a fixed single design.  The
    // design stems are the keys for the three-way join in main.nf step 4d,
    // so a stub that wrote one design would leave that fan-out untested and
    // a broken join would reach the cluster looking fine here.
    stub:
    """
    mkdir -p split fastas

    stems=""
    for f in ${design_cifs}; do
        b=\$(basename "\$f" .cif)
        stems="\${stems} \${b%_generated}"
    done

    entries=""
    n=0
    for s in \${stems}; do
        [ -n "\${entries}" ] && entries="\${entries},"
        entries="\${entries}{\\"design\\": \\"\${s}\\", \\"mapping_source\\": \\"sa_src\\", \\"n_contact_pairs\\": 2, \\"frac_contacts_in_design\\": 1.0, \\"receptor_contact_residues\\": [2], \\"effector_contact_residues\\": [1], \\"contact_pairs\\": [[2,1]], \\"per_design_design_residues\\": [2], \\"receptor_position_order\\": [1,2,3], \\"passes_filter\\": true}"
        n=\$(( n + 1 ))
        printf 'ATOM      1  CA  GLY A   1       0.000   0.000   0.000  1.00  0.00           C\\nEND\\n' \\
            > split/\${s}.pdb
        printf '>receptor\\nGAK\\n>effector\\nV\\n' > fastas/\${s}_seq_0.fasta
        echo "\${s}" >> passing_designs.txt
    done

    printf '{"designs": [%s]}\\n' "\${entries}" > rfd4_metrics.json
    printf '{"n_total": %s, "n_passing": %s, "n_filtered": 0, "filtered_designs": []}\\n' \\
        "\${n}" "\${n}" > filter_summary.json
    """
}


/*
 * RFD4_INVERSE_FOLD
 * -----------------
 * Resample sequences on one already-generated backbone.
 *
 * This is where the design_N_seq_M fan-out comes from now.  RFD4_GENERATE
 * co-designs one sequence per backbone, which rfd4_filter writes as seq_0;
 * this adds num_seqs - 1 more, numbered from 1, so the naming fourteen files
 * parse and every per-sequence tiering rule keys on is unchanged.
 *
 * generation=inverse_folding holds the backbone completely fixed -- RFD4's
 * own how-to calls it "no backbone noise at all, just resampled sequence and
 * side chains" -- so there is no new geometry, and the filter runs in its
 * sequence-only mode with no metrics entry and no split PDB.
 *
 * Skipped entirely when num_seqs is 1, in which case every design carries
 * only its co-designed sequence.
 */
process RFD4_INVERSE_FOLD {
    tag "${design_cif.baseName}"
    label 'gpu'

    publishDir "${params.outdir}/sequences", mode: 'copy',
        pattern: 'fastas/*.fasta'

    input:
    tuple val(design_name), path(design_cif)
    val  n_extra
    val  design_chain
    val  effector_chain
    path filter_script

    output:
    path "fastas/*.fasta", emit: fastas

    script:
    """
    singularity exec --nv \\
        --bind \${PWD}:\${PWD} \\
        ${params.rfd4_container} \\
        rfd4-generate \\
            inputs=${design_cif} \\
            generation=inverse_folding \\
            num_replicates=${n_extra} \\
            compile_lengths=null \\
            out_dir=./ifold \\
            '~metrics'

    # A read loop rather than find -exec. Groovy rejects the
    # backslash-semicolon form inside a triple-quoted script block, and the
    # `+` form requires {} as its final argument, so `cp {} dir/ +` is
    # invalid find syntax and fails with "missing argument to `-exec'".
    # This needs neither.
    mkdir -p ifold_cifs
    find ifold -name '*.cif' | while read -r f; do cp "\$f" ifold_cifs/; done

    singularity exec --bind \${PWD}:\${PWD} ${params.boltz2_container} \\
        python ${filter_script} \\
            --design-dir ifold_cifs \\
            --design-chain ${design_chain} \\
            --effector-chain ${effector_chain} \\
            --fasta-only \\
            --design-name ${design_name} \\
            --seq-start 1 \\
            --fasta-dir fastas
    """

    stub:
    """
    mkdir -p fastas
    for i in \$(seq 1 ${n_extra}); do
        printf '>receptor\\nGAK\\n>effector\\nV\\n' \\
            > fastas/${design_name}_seq_\${i}.fasta
    done
    """
}


/*
 * RFD4_SELECT
 * -----------
 * Quality-check the designed sequences and keep the best N, before the
 * GPU half of the pipeline runs on them.
 *
 * Ranks on contact_molecular_surface.contact_ms, the interface packing
 * area RFD4's own inline metrics compute, where HIGHER IS BETTER.  The
 * ProteinMPNN selection this replaces sorted ascending, because an MPNN
 * score is a negative log-likelihood; sorting this the same way would pick
 * the worst designs while producing an output of exactly the right shape.
 *
 * Runs in the Boltz2 image, like RFD4_FILTER, because it reads the FASTAs
 * and a CSV and needs nothing else.
 */
process RFD4_SELECT {
    tag "${params.project_name}"
    label 'cpu'

    publishDir "${params.outdir}/sequences", mode: 'copy',
        pattern: '{selection_report.txt,sequence_metadata.csv}'
    publishDir "${params.outdir}/sequences", mode: 'copy',
        pattern: 'selected/*.fasta'

    input:
    path fastas
    path metrics_csv
    val  top_n
    val  max_poly_x
    path select_script

    output:
    path "selected/*.fasta",        emit: selected, optional: true
    path "selection_report.txt",    emit: report
    path "sequence_metadata.csv",   emit: metadata

    script:
    """
    mkdir -p fasta_in
    for f in ${fastas}; do cp "\$f" fasta_in/; done

    # Resolved by name from whatever was staged rather than interpolated,
    # so more than one staged CSV cannot become two words in one flag.
    if [ -f per_example_metrics.csv ]; then
        METRICS_ARG="--metrics-csv per_example_metrics.csv"
    else
        METRICS_ARG=""
        echo "NOTE: no per_example_metrics.csv staged; ranking falls back to name order"
    fi

    singularity exec --bind \${PWD}:\${PWD} ${params.boltz2_container} \\
        python ${select_script} \\
            --fasta-dir fasta_in \\
            \${METRICS_ARG} \\
            --out-dir selected \\
            --out-report selection_report.txt \\
            --out-metadata sequence_metadata.csv \\
            --max-poly-x ${max_poly_x} \\
            --top-n ${top_n}
    """

    // Honours top_n, so the per-sequence fan-out downstream is the width a
    // real run would produce. Passing everything through would make the
    // stub disagree with the run it stands in for, which is the one thing
    // the stub assertions exist to check. Selection is by name, since no
    // metrics CSV exists under -stub-run to rank on.
    stub:
    """
    mkdir -p selected
    n=0
    for f in \$(ls ${fastas} | sort); do
        if [ "${top_n}" -gt 0 ] && [ "\$n" -ge "${top_n}" ]; then break; fi
        cp "\$f" selected/
        n=\$(( n + 1 ))
    done
    printf 'sequence,design,seq,receptor_length,contact_ms,qc_passed,qc_failures,selected\\n' \\
        > sequence_metadata.csv
    for f in selected/*.fasta; do
        n=\$(basename "\$f" .fasta)
        printf '%s,%s,0,10,500.0,1,,1\\n' "\$n" "\${n%_seq_*}" \\
            >> sequence_metadata.csv
    done
    printf 'stub selection\\n' > selection_report.txt
    """
}
