/*
 * =============================================================================
 * modules/negsteer_manifest.nf
 *
 * P0-31 · Per-survivor manifest extraction.
 *
 * Single CPU process EXTRACT_SURVIVOR_MANIFEST that reads the P0-29
 * extended cross-sequence CSV (cross_sequence_summary_with_interface_metrics.csv)
 * plus every per-sequence workdir's plan.json, and emits a manifest CSV
 * keyed by seq_name with the per-survivor inputs the three orthogonal-
 * metrics streams need:
 *
 *   seq_name
 *   canonical_pdb_abs              — Boltz canonical prediction PDB
 *   ground_truth_abs               — RFDiffusion ground-truth PDB
 *   effector_template_cif_abs      — effector template CIF (reused from Boltz)
 *   receptor_seq, effector_seq     — chain sequences extracted from the PDB
 *
 * The downstream workflow consumes this CSV via splitCsv(header: true)
 * to fan out one tuple per survivor into AF3, biophysical, and Rosetta
 * streams.
 *
 * Promoted out of test_orthogonal_metrics.nf into this module by P0-34
 * (todo_list6) so the production main.nf and the test harness import the
 * same code.  The bin/extract_survivor_manifest.py script is unchanged.
 *
 * Runs inside boltz2_negsteer.img (uses the same numpy/gemmi/biopython
 * stack as the other orthogonal-metrics processes).  ~1 minute wall on
 * cohorts up to ~200 rows.
 * =============================================================================
 */

process EXTRACT_SURVIVOR_MANIFEST {
    tag "${params.project_name}"
    label 'cpu'

    publishDir "${params.outdir}/orthogonal_metrics", mode: 'copy',
        pattern: "survivor_manifest.csv"

    input:
    path extended_csv
    path workdirs, stageAs: 'workdirs/*'
    path manifest_script

    output:
    path "survivor_manifest.csv", emit: manifest

    script:
    """
    set -euo pipefail

    singularity exec \\
            --bind \${PWD}:\${PWD} \\
            --bind ${projectDir}:${projectDir} \\
            ${params.boltz2_container} \\
        python ${manifest_script} \\
            --input-csv ${extended_csv} \\
            --workdirs-glob 'workdirs/*' \\
            --receptor-chain ${params.rfdiff_output_receptor_chain} \\
            --effector-chain ${params.rfdiff_output_effector_chain} \\
            --tier-filter ${params.orthogonal_tier_filter} \\
            --output-manifest survivor_manifest.csv

    echo "Manifest built:"
    head -1 survivor_manifest.csv
    echo "(row count: \$(tail -n +2 survivor_manifest.csv | wc -l))"
    """

    // This is the one stub whose output the DAG dereferences.  The
    // workflow consumes the manifest via splitCsv and then calls
    // file() on three of its columns, so those paths must point at
    // files that exist or the three orthogonal streams fail to stage
    // their inputs.  They are resolved out of each staged workdir, the
    // same place the real script reads them from.
    //
    // Rows are driven off the extended CSV, with controls dropped and
    // the tier filter applied, so the survivor fan-out width here is
    // the width a real run would produce from the same table.
    stub:
    """
    set -euo pipefail

    printf 'seq_name,canonical_pdb_abs,ground_truth_abs,' > survivor_manifest.csv
    printf 'effector_template_cif_abs,receptor_seq,effector_seq\\n' \\
        >> survivor_manifest.csv

    awk -F, '
        NR == 1 {
            for (i = 1; i <= NF; i++) {
                if (\$i == "mpnn_sequence") s = i
                if (\$i == "row_type")      r = i
                if (\$i == "cross_tier")    t = i
                if (\$i == "rep_canonical_pdb") c = i
            }
            next
        }
        { print \$s "\\t" \$r "\\t" \$t "\\t" \$c }
    ' ${extended_csv} | while IFS=\$'\\t' read -r name rt tier canon_csv; do
        # Controls are diagnostic only and never promoted to the
        # orthogonal streams.
        case "\$rt" in control_*) continue ;; esac
        if [ "${params.orthogonal_tier_filter}" = "abc" ]; then
            case "\$tier" in A|B|C) ;; *) continue ;; esac
        fi

        wd="workdirs/\$name"
        [ -d "\$wd" ] || continue

        # Mirror the real script's _remap_canonical_pdb.  The cohort CSV
        # stamps an absolute rep_canonical_pdb from wherever the run that
        # produced it lived, so only the tail below the per-sequence
        # directory is reusable here.  Cut at the LAST /<seq_name>/, which
        # lands on the same tail in both of the shapes this stub sees:
        #
        #   .../runs/<name>/cycle_0/steered/<design>_s<seed>/prediction.pdb
        #   .../<work hash>/<name>/cycle_0/canonical_prediction.pdb
        #
        # The first is a committed fixture, where the representative is a
        # steered prediction several directories down, so the tail is not
        # cycle_0/<basename>.  The second is what the upstream stubs write
        # in a whole-pipeline -stub-run.  A path with no /<name>/ at all
        # falls through unchanged and is skipped by the check below.
        #
        # Absolutise by prefixing \$PWD rather than with `readlink -f`,
        # which on BSD exits non-zero on a path whose leaf does not
        # exist.  Under `set -e` that made this stub Linux-only, and on
        # Linux it silently wrote paths to files that were never there.
        rel="\${canon_csv##*/"\$name"/}"
        canon="\$PWD/\$wd/\$rel"
        cif="\$PWD/\$wd/cycle_0/effector_template.cif"
        # The real script skips a row whose canonical PDB does not
        # resolve locally, so skip here too.  The all-rows-skipped case
        # is caught after the loop.
        [ -f "\$canon" ] || continue
        [ -f "\$cif" ]   || continue
        # The ground truth is recorded in plan.json by the engine, which
        # is where the real script reads it from too.
        gt=\$(sed -n 's/.*"ground_truth": "\\([^"]*\\)".*/\\1/p' \\
            "\$wd/cycle_0/plan.json")
        rec=\$(tail -1 "\$wd/inputs/receptor.fasta")
        eff=\$(tail -1 "\$wd/inputs/effector.fasta")

        printf '%s,%s,%s,%s,%s,%s\\n' \\
            "\$name" "\$canon" "\$gt" "\$cif" "\$rec" "\$eff" \\
            >> survivor_manifest.csv
    done

    _rows=\$(tail -n +2 survivor_manifest.csv | wc -l | tr -d ' ')
    echo "stub manifest rows: \$_rows"
    # A header-only manifest is what a stub that resolves nothing
    # produces, and every downstream process then runs on no rows and
    # reports success.  Refuse it.
    [ "\$_rows" -gt 0 ] || { echo "stub: manifest resolved no survivors" >&2; exit 1; }
    """
}
