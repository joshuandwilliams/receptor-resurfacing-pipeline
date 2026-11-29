/*
 * =============================================================================
 * RFDiffusion module
 * =============================================================================
 * Runs backbone generation, filters designs by interface quality, and
 * produces diagnostic plots.
 *
 * All Python logic lives in bin/ scripts. Scripts are called via
 * singularity exec so that all pipeline dependencies (including matplotlib)
 * are available consistently across all processes.
 *
 * Container notes (Singularity 3.8 + .img format on NBI HPC):
 *   - --writable-tmpfs does NOT work (Permission denied)
 *   - --no-home breaks CWD access under /hpc-home
 *   - --env HOME is blocked by admin policy
 *   - --bind $PWD:$PWD is REQUIRED to make work dir writable
 *   - --bind local:/container/path works for specific writable paths
 *   - MPLCONFIGDIR=/tmp for matplotlib cache (always writable)
 */


/*
 * RFDIFFUSION
 * -----------
 * Generate backbone designs using RFDiffusion.
 *
 * The user contig string is preprocessed by rfdiffusion_contigs.py to
 * convert user-friendly notation (e.g. bare chain letters, single-residue
 * shorthands) into the format expected by RFDiffusion's native parser.
 */
process RFDIFFUSION {
    tag "${params.project_name}"
    label 'gpu'

    publishDir "${params.outdir}/rfdiffusion", mode: 'copy'

    input:
    path pdb_file
    val  contigs
    val  hotspot
    val  num_designs
    val  iterations
    val  checkpoint
    val  add_potential
    val  guide_scale
    val  guide_decay
    val  interface_weight
    val  rog_weight
    val  rog_min_dist
    // Stage bin scripts as path inputs so Nextflow content-hashes them
    // for the task-cache key.  Without this, edits to bin/*.py do not
    // invalidate the cache (see comment on AF3_PARSE_OUTPUT in
    // modules/negsteer_af3_nomsa.nf).
    path contigs_script

    output:
    path "design_*.pdb",  emit: design_pdbs
    // RFdiffusion writes <prefix>.trb beside each design, holding the exact
    // input-to-output residue correspondence (con_ref_pdb_idx /
    // con_hal_pdb_idx) and the realised contig (sampled_mask).  Without it
    // RFDIFFUSION_FILTER has to divide the total de novo length across the
    // gaps and guess, which is wrong whenever two or more segments carry a
    // length range.  docs/known_defects.md defect 7 measures the cost.
    //
    // optional: true because a run with no contig_map writes no mappings, and
    // the filter falls back to the guess rather than failing.
    path "design_*.trb",  emit: design_trbs,  optional: true
    path "traj/",         emit: trajectories, optional: true

    script:
    def raw_contigs = contigs.replaceAll("'", "")
    def hotspot_arg = hotspot ? "\"ppi.hotspot_res=[${hotspot}]\"" : ""
    def ckpt_arg    = checkpoint ? "inference.ckpt_override_path=/opt/RFdiffusion/models/${checkpoint}" : ""
    def potential_arg = ""
    if (add_potential) {
        def pot_list = []
        if ((interface_weight as Double) > 0) pot_list << "type:interface_ncontacts,weight:${interface_weight}"
        if ((rog_weight as Double) > 0)       pot_list << "type:monomer_ROG,weight:${rog_weight},min_dist:${rog_min_dist}"
        if (pot_list) {
            def pot_str = pot_list.collect { "'${it}'" }.join(",")
            potential_arg = "\"potentials.guiding_potentials=[${pot_str}]\" potentials.guide_scale=${guide_scale} potentials.guide_decay=${guide_decay}"
        }
    }
    """
    cp ${pdb_file} input.pdb
    mkdir -p traj

    # ─── Preprocess contigs ───────────────────────────────────────────────
    singularity exec --bind \${PWD}:\${PWD} ${params.rfdiff_container} \\
        python ${contigs_script} \\
            --contigs "${raw_contigs}" \\
            --pdb input.pdb \\
            --output processed_contigs.txt

    PROCESSED_CONTIGS=\$(cat processed_contigs.txt)

    echo "Raw contigs:       ${raw_contigs}"
    echo "Processed contigs: \${PROCESSED_CONTIGS}"

    # ─── Schedules cache ──────────────────────────────────────────────────
    mkdir -p schedules_cache
    singularity exec --bind \${PWD}:\${PWD} ${params.rfdiff_container} \\
        bash -c "cp /opt/RFdiffusion/schedules/*.pkl \${PWD}/schedules_cache/ 2>/dev/null; true"

    # ─── Run RFDiffusion ──────────────────────────────────────────────────
    singularity exec --nv \\
        --bind \${PWD}:\${PWD} \\
        --bind \${PWD}/schedules_cache:/opt/RFdiffusion/schedules \\
        ${params.rfdiff_container} \\
        python /opt/RFdiffusion/run_inference.py \\
            inference.output_prefix="./design" \\
            inference.input_pdb="input.pdb" \\
            inference.num_designs=${num_designs} \\
            "contigmap.contigs=[\${PROCESSED_CONTIGS}]" \\
            ${hotspot_arg} \\
            ${ckpt_arg} \\
            ${potential_arg} \\
            diffuser.T=${iterations}
    """

    // Honour num_designs rather than writing a fixed count.  The design
    // stems set the keys for the three-way join in main.nf step 4d, so a
    // stub that wrote one design would leave that fan-out untested.
    //
    // Each design carries both chains because every post-RFDiffusion
    // consumer assumes A = receptor and B = effector, which
    // rfdiffusion_filter.py:write_split_pdb hardcodes.
    stub:
    """
    mkdir -p traj

    for i in \$(seq 0 \$(( ${num_designs} - 1 ))); do
        printf 'ATOM      1  CA  GLY A   1       0.000   0.000   0.000  1.00  0.00           C\\n' \\
            > design_\${i}.pdb
        printf 'ATOM      2  CA  GLY B   1       5.000   0.000   0.000  1.00  0.00           C\\nEND\\n' \\
            >> design_\${i}.pdb
        # RFdiffusion writes a pickled .trb.  Nothing unpickles it under
        # -stub-run, and the filter only needs the file to be present to
        # take its trb branch rather than the contig guess.
        : > design_\${i}.trb
        : > traj/design_\${i}_traj.pdb
    done
    """
}


/*
 * RFDIFFUSION_FILTER
 * ──────────────────
 * Analyse each RFDiffusion design and filter by the fraction of
 * effector (hotspot) contacts that land inside the design region
 * vs outside it.
 *
 * Also computes design-region RMSD and per-residue contact maps for
 * downstream diagnostic plots.
 *
 * Designs that fail the filter are still included in the metrics JSON
 * (for plotting) but are excluded from passing_designs.txt and from the
 * filtered PDB output channel.
 */
process RFDIFFUSION_FILTER {
    tag "rfdiff_filter"
    label 'cpu'

    publishDir "${params.outdir}/rfdiffusion", mode: 'copy',
        pattern: '{rfdiffusion_metrics.json,filter_summary.json,passing_designs.txt}'
    publishDir "${params.outdir}/rfdiffusion", mode: 'copy',
        pattern: 'split/*.pdb'
    publishDir "${params.outdir}/rfdiffusion", mode: 'copy',
        pattern: 'passing/*.pdb'

    input:
    path design_pdbs
    // Staged into the same task directory as design_pdbs, which is where
    // --trb-dir defaults to looking.  An empty channel stages nothing and the
    // filter falls back to the contig guess per design.
    path design_trbs
    path input_pdb
    val  contigs
    val  hotspot
    val  receptor_chain
    val  effector_chain
    val  rfdiff_contact_cutoff
    val  min_design_region_contact_frac
    path filter_script

    output:
    path "rfdiffusion_metrics.json",   emit: metrics
    path "filter_summary.json",        emit: filter_summary
    path "passing_designs.txt",        emit: passing_list
    path "passing/*.pdb",              emit: passing_pdbs, optional: true
    path "split/*.pdb",                emit: split_pdbs,   optional: true

    script:
    def hotspot_arg = hotspot ? "--hotspot \"${hotspot}\"" : ""
    """
    singularity exec --bind \${PWD}:\${PWD} ${params.rfdiff_container} \\
        python ${filter_script} \\
            --input-pdb ${input_pdb} \\
            --design-dir . \\
            --contigs "${contigs}" \\
            ${hotspot_arg} \\
            --receptor-chain ${receptor_chain} \\
            --effector-chain ${effector_chain} \\
            --rfdiff-contact-cutoff ${rfdiff_contact_cutoff} \\
            --min-design-region-contact-frac ${min_design_region_contact_frac} \\
            --trb-dir .

    # ─── Copy passing designs to a subdirectory for the output channel ────
    mkdir -p passing
    if [ -s passing_designs.txt ]; then
        while IFS= read -r pdb; do
            cp "\${pdb}" passing/
        done < passing_designs.txt
    else
        echo "WARNING: No designs passed the filter"
    fi
    """

    // rfdiffusion_metrics.json is the one stub output a real consumer
    // reads rather than treating as opaque.  derive_design_region.py
    // intersects per_design_design_residues with
    // receptor_position_order and raises when either is absent or
    // empty, and derive_true_interface.py does the same with
    // receptor_contact_residues, so all three are present per design
    // and the contact residues sit inside the design region exactly as
    // they do on a real resurfacing design.
    //
    // split/ and passing/ reuse the design stems because every stage
    // from ROSETTA_SC to the three-way join in main.nf step 4d keys on
    // them.  A stub that renamed them would pass here and strand the
    // join on a real run.
    stub:
    """
    mkdir -p passing split
    : > passing_designs.txt

    {
        printf '{"designs": ['
        sep=""
        for pdb in ${design_pdbs}; do
            stem=\$(basename "\$pdb" .pdb)
            printf '%s{"design": "%s", "passes_filter": true,' "\$sep" "\$stem"
            printf ' "receptor_position_order": [1,2,3,4,5,6,7,8,9,10],'
            printf ' "per_design_design_residues": [3,4,5,6],'
            printf ' "receptor_contact_residues": [4,5],'
            printf ' "effector_contact_residues": [1,2],'
            printf ' "n_contact_pairs": 2, "frac_contacts_in_design": 1.0,'
            printf ' "motif_rmsd": 0.0, "contact_pairs": [[4,1],[5,2]]}'
            sep=","

            cp "\$pdb" "passing/\$stem.pdb"
            cp "\$pdb" "split/\$stem.pdb"
            printf '%s\\n' "\$pdb" >> passing_designs.txt
        done
        printf '], "fixed_residues": [], "hotspot_residues": [],'
        printf ' "rfdiff_contact_cutoff": ${rfdiff_contact_cutoff},'
        printf ' "min_design_region_contact_frac": ${min_design_region_contact_frac},'
        printf ' "min_hotspot_frac": ${min_design_region_contact_frac}}\\n'
    } > rfdiffusion_metrics.json

    N=\$(wc -l < passing_designs.txt | tr -d ' ')
    printf '{"n_designs": %s, "n_passing": %s, "n_failing": 0}\\n' "\$N" "\$N" \\
        > filter_summary.json
    """
}


/*
 * RFDIFFUSION_PLOTS
 * ─────────────────
 * Three diagnostic plots from the RFDiffusion filter analysis:
 *   1. Design-region RMSD vs interface contacts (scatter, pass/fail coloured)
 *   2. Receptor contact position heatmap (2D, sorted by interface position)
 *   3. Fraction of contacts inside design region (bar chart with threshold)
 */
process RFDIFFUSION_PLOTS {
    tag "rfdiff_plots"
    label 'cpu'

    publishDir "${params.outdir}/plots", mode: 'copy'

    input:
    path metrics
    path plots_script

    output:
    path "rfdiff_*.png", emit: plots

    script:
    """
    singularity exec \\
        --bind \${PWD}:\${PWD} \\
        --env MPLCONFIGDIR=/tmp \\
        ${params.rfdiff_container} \\
        python ${plots_script} \\
            --metrics ${metrics}
    """

    // One file per plot the real script renders, so a plot dropped from
    // the script shows up here as a missing name.
    stub:
    """
    for p in rmsd_vs_contacts contact_heatmap frac_contacts_in_design; do
        : > rfdiff_\${p}.png
    done
    """
}
