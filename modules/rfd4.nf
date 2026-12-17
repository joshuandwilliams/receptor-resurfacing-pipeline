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
            --name ${params.project_name}
    """

    // The spec's `input` field is a bare filename, so the two files travel
    // together into the next task directory without an absolute path baked
    // in.  The stub keeps that property.
    stub:
    """
    printf 'data_stub\\n#\\n' > prepared.cif
    cat > spec.json <<'JSON'
    {"${params.project_name}": {"input": "prepared.cif",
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
    path "inference_metrics/*.csv",               emit: metrics, optional: true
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
    mkdir -p inference_samples/${params.project_name} inference_metrics

    for i in \$(seq 0 \$(( ${num_designs} - 1 ))); do
        printf 'data_design_\${i}\\n#\\n' \\
            > inference_samples/${params.project_name}/design_\${i}_generated.cif
    done

    printf 'example_id,designed_structure_path,seed\\n' \\
        > inference_metrics/per_example_metrics.csv
    for i in \$(seq 0 \$(( ${num_designs} - 1 ))); do
        printf 'design_%s,inference_samples/${params.project_name}/design_%s_generated.cif,%s\\n' \\
            "\${i}" "\${i}" "\${i}" >> inference_metrics/per_example_metrics.csv
    done
    """
}
