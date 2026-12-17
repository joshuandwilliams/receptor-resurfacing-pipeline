#!/usr/bin/env nextflow

/*
 * =============================================================================
 * test_rfd4.nf — Isolated test for the RFD4-Proteina module
 * =============================================================================
 * Runs RFD4_PREP → RFD4_GENERATE in isolation against the same pre-docked
 * complex and the same contig the RFDiffusion harness uses, so the two
 * engines are exercised on identical input.
 *
 * The contig is written in this repository's RFdiffusion form and translated
 * by bin/rfd4_spec.py.  That translation was checked against RFD4-Proteina
 * v0.0.3's own apply_contig and _apply_conditions on this very fixture:
 *
 *   A1-32/10-20/A46-72/6-6 C   ->   A1-32, 10-20, A46-72, 6, /0, C32-113
 *
 * PATHS. projectDir is this directory, not the repository root, so
 * nextflow.config's "${projectDir}/containers/..." resolves here.  The
 * containers and bin symlinks beside this file are what make that work, the
 * same arrangement every other tests/<module>/ harness uses.
 *
 * Usage:
 *   sbatch tests/rfd4/run_test_rfd4.slurm.sh
 *
 * =============================================================================
 */

nextflow.enable.dsl = 2

// ---------------------------------------------------------------------------
// Parameter defaults — override via params.yml or --param on the command line
// ---------------------------------------------------------------------------

params.pdb_file     = "${projectDir}/data/pikp1_avrpikf_complex.pdb"
params.contigs      = "A1-32/10-20/A46-72/6-6 C"
params.hotspot      = ""      // blank exercises the no-C_HOT path, which is
                              // what every campaign in this repo has used
// Empty picks the chain carrying de novo segments.  Empty rather than null:
// Channel.value(null) never emits, so RFD4_PREP would wait forever on a
// channel that cannot bind.
params.design_chain = ""

// Four designs keeps the GPU step short while still producing more than one,
// so the per-design output layout is exercised rather than a single-file
// special case.
params.num_designs            = 4
params.rfd4_batch_size        = 2
params.rfd4_hf_path           = "nvidia/RFD4-Proteina"
params.rfd4_hf_revision       = "a06e2509c7033b010fc43614e9fd840303588502"
params.rfd4_metrics_tags      = "[design,cms,3d_coordinate_conditioning]"
params.rfd4_recycle_strategy  = "medium/front_loaded"

// Chain ids as the contig names them. RFD4 keeps the input chain id for
// any chain holding a preserved segment, so these are also the output ids.
params.receptor_chain = "A"
params.effector_chain = "C"
params.rfdiff_contact_cutoff = 8.0
params.min_design_region_contact_frac = 0.0   // 0.0 = keep every design

params.project_name = "test_rfd4"
params.outdir       = "${projectDir}/results"

// Infrastructure — params.rfd4_container is inherited from nextflow.config
// (single source of truth across the main pipeline and per-module tests).

// ---------------------------------------------------------------------------
// Includes
// ---------------------------------------------------------------------------

include { RFD4_PREP     } from '../../modules/rfd4'
include { RFD4_GENERATE } from '../../modules/rfd4'
include { RFD4_FILTER   } from '../../modules/rfd4'

// ---------------------------------------------------------------------------
// Workflow
// ---------------------------------------------------------------------------

workflow {

    pdb_ch = Channel.fromPath(params.pdb_file, checkIfExists: true)

    RFD4_PREP(
        pdb_ch,
        Channel.value(params.contigs),
        Channel.value(params.hotspot),
        Channel.value(params.design_chain),
        Channel.value(file("${projectDir}/bin/rfd4_prep.py", checkIfExists: true)),
        Channel.value(file("${projectDir}/bin/rfd4_spec.py", checkIfExists: true)),
        Channel.value(file("${projectDir}/bin/contig_spec.py", checkIfExists: true))
    )

    RFD4_GENERATE(
        RFD4_PREP.out.spec,
        RFD4_PREP.out.cif,
        params.num_designs,
        params.rfd4_batch_size,
        params.rfd4_metrics_tags,
        params.rfd4_recycle_strategy
    )

    RFD4_FILTER(
        RFD4_GENERATE.out.designs.collect(),
        params.receptor_chain,
        params.effector_chain,
        params.rfdiff_contact_cutoff,
        params.min_design_region_contact_frac,
        Channel.value(file("${projectDir}/bin/rfd4_filter.py", checkIfExists: true))
    )
}

// ---------------------------------------------------------------------------
// On completion
// ---------------------------------------------------------------------------

workflow.onComplete {
    log.info """
    =============================================================
    RFD4-Proteina Test Complete
    =============================================================
    Output:   ${params.outdir}
    Duration: ${workflow.duration}
    Success:  ${workflow.success}
    =============================================================
    """.stripIndent()
}

workflow.onError {
    log.error "RFD4-Proteina test failed: ${workflow.errorMessage}"
}
