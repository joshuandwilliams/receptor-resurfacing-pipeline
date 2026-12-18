/*
 * Preprocessing module
 *
 * Contig resolution against the input PDB, plus a dummy-mapping helper
 * for the BUILD_CONTIGS step.  Used in the PDB-only input flow (single
 * complex via --pdb_file, or two separate PDBs via --receptor_input +
 * --effector_input).
 *
 * EXTRACT_SEQUENCES lived here until the RFD4-Proteina swap. It gave the
 * native receptor and effector sequences to the MPNN stages, which needed
 * them to map MPNN output back onto the whole receptor. RFD4 writes the
 * complete complex sequence into every generated CIF, so nothing reads
 * them any more.
 */


/*
 * RESOLVE_CONTIGS
 * ---------------
 * Resolve a raw user contig string to PDB-resolved coordinates.  Used by
 * Branch B (pre-docked complex PDB), where the input PDB is the same one
 * the contig spec refers to and no docking-driven coordinate remapping
 * is needed.
 *
 * Branch A handles its own resolution + remapping inside BUILD_CONTIGS
 * because the pose solver can renumber residues; Branch B is simpler
 * and just needs the bare contig_utils.resolve_contigs() pass.
 *
 * Wraps bin/resolve_contigs.py, which already exposes this exact
 * functionality as a CLI.
 *
 * Output: a single-line text file containing the resolved contig string,
 * consumed downstream as a value channel via .map { it.text.trim() }.
 */
process RESOLVE_CONTIGS {
    tag "resolve_contigs"
    label 'cpu'

    publishDir "${params.outdir}/preprocessing", mode: 'copy'

    input:
    path pdb_file
    val  raw_contigs
    path contigs_script

    output:
    path "processed_contigs.txt", emit: resolved_contigs

    script:
    """
    singularity exec --bind \${PWD}:\${PWD} ${params.boltz2_container} \\
        python ${contigs_script} \\
            --contigs "${raw_contigs}" \\
            --pdb ${pdb_file} \\
            --output processed_contigs.txt
    """

    // Echo the raw string back.  Resolution rewrites bare chain letters
    // into explicit residue ranges, which the stub cannot do without the
    // PDB, but the raw string is already a valid contig spec and the
    // downstream consumers read this file as an opaque value channel.
    stub:
    """
    printf '%s\\n' "${raw_contigs}" > processed_contigs.txt
    """
}


/*
 * WRITE_DUMMY_MAPPING
 * -------------------
 * Creates an empty JSON mapping file ({}) so BUILD_CONTIGS gets a real
 * file even when no residue remapping is needed.  load_mapping() in the
 * Python side treats files with <=2 bytes or empty JSON as "no mapping".
 */
process WRITE_DUMMY_MAPPING {
    tag "dummy_${label}"
    label 'cpu'

    input:
    val label

    output:
    path "${label}_trim_mapping.json", emit: mapping

    script:
    """
    printf '{}' > ${label}_trim_mapping.json
    """

    // Identical to the real script.  This process needs no container, so
    // the stub exists only so -stub-run covers every process rather than
    // silently falling back to a real script for one of them.
    stub:
    """
    printf '{}' > ${label}_trim_mapping.json
    """
}
