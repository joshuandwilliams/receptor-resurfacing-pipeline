# Known defects

Every entry here was found while writing the characterization suite, verified
by reading the code, and left unfixed on purpose. Each one is pinned by a test,
so it cannot change without a test changing too.

Two kinds of pin are used.

**An `xfail`** states the intended behaviour and is expected to fail. It is
paired with a passing test of today's behaviour, so the defect cannot be
half-fixed silently: fixing it flips the `xfail` to a pass and breaks its
partner, which forces both to be looked at.

**A passing test** asserting today's behaviour is used where there is no clean
statement of intent, only a design decision worth recording so it is not
mistaken for a bug by the next reader.

`xfail`s are `strict=False`, so a fix does not fail the suite. Running
`pytest -m logic -ra` prints every reason.

## All ten are fixed

Every one was closed on 2026-11-28. The entries are kept rather than deleted,
because every committed campaign ran with them, so any figure or table drawn
from a run before that date still carries whichever of them applied.

### The reasoning that held them open was wrong

This section used to say that six of the ten changed what a stage writes, and
that fixing one therefore meant re-running the AVR-PikF campaign and replacing
the committed outputs together.

That was an argument about what a fix COULD change, not evidence about what it
WOULD change here. Measured against the campaign's own output on 2026-11-28,
not one of the triggering conditions occurs:

| Defect | Condition | In `crystal_full_test_contig` |
|---|---|---|
| 1 | two equal composite scores in a tier | 0 ties in 130 rows |
| 2 | a `nan` median flagged `ok` | 0 of 42 rows across all 130 `passing_summary.csv` |
| 3 | a missing DockQ metric with a blank reason | 0 of 130 |
| 4 | MMseqs2 absent from `PATH` | never, real clustering ran |
| 5 | a blank `mpnn_score` cell | 0 of 128 across all four sequence tables |
| 6 | a contig resolving to no segments | never, `design_0` fixed 82 positions on chain A |
| 7 | two or more variable de novo segments | 0 of 64 mis-mapped |
| 8 | an inverted de novo range | no campaign contig carries one |
| 9 | a cold-start seed in (5.0, 6.0] A | the gap existed, the entry says what it cost |
| 10 | a selection that the sort changes | `mpnn_top_n: 128` against 128 sequences, in all 20 runs |

Defect 10 is the one worth stating precisely. The bad sort key did run, but
`rows[:128]` of 128 rows takes everything, so it decided the row order in
`top_metadata.csv` and the file order in `top_fastas/`, never which sequences
went forward. It becomes a real selection error only when `top_n` is set below
the sequence count.

So no figure and no table moves. The lesson is the one in the table: measure
whether a defect fires before arguing about what fixing it would cost.

### What is still outstanding

The two `auto` campaigns keep the guessed residue mapping from defect 7 until
those runs are repeated. `crystal_full_test_contig` was always exact, so
Chapter 5 needs nothing.

---

## 1. Tied cross-ranks were ordered by heap address — FIXED 2026-11-28

`bin/cross_sequence_summary.py:623`, `:633`

Both rank keys end in `id(rec)`:

```python
return (tier_order, -comp, id(rec))
```

`id()` is the object's memory address. For two records in the same tier with
an exactly equal composite score, which one gets the lower
`cross_rank_by_composite` depends on where CPython happened to allocate them.
Re-running the same stage on the same input can swap them.

The module's own comment says so. Input order would be deterministic and is
what a reader assumes a stable rank means.

Pinned by `tests/characterization/test_cross_sequence_summary.py::test_tied_cross_ranks_must_not_depend_on_object_identity`.

## 2. A `nan` median was reported as a confident prediction — FIXED 2026-11-28

`bin/extract_passing.py:219-239`

Every confidence check has the shape:

```python
if float(out.get("iptm_median", 1)) < iptm_min:
    triggers.append("low_iptm")
```

`float("nan") < anything` is `False` by IEEE 754, so a `nan` median triggers
nothing. With no triggers the function returns `"ok"`, which is the same value
a genuinely confident sequence gets. A sequence whose confidence could not be
measured is indistinguishable in `confidence_flag` from one that passed.

The `try`/`except (ValueError, TypeError)` around each check catches an
unparseable string but not a parseable `nan`.

Pinned by `tests/characterization/test_extract_passing.py::test_a_nan_metric_must_not_be_reported_as_confident`.

## 3. A `nan` DockQ metric left the row looking complete — FIXED 2026-11-28

`bin/compute_interface_metrics.py:390-398`

```python
if dq_err:
    failures.append(dq_err)
else:
    out["irmsd"] = f"{irmsd:.3f}" if not math.isnan(irmsd) else ""
```

When DockQ returns without an error but with `nan` for a metric, the column is
written blank and nothing is appended to `failures`, so `dockq_failures` ends
up empty. The row then carries blank metrics and no stated reason, and
`main()` counts it as fully populated.

The module's own docstring at line 58 says "Failures are flagged, never
silently dropped". This is the one path where that does not hold.

Pinned by `tests/characterization/test_interface_and_manifest_mains.py::test_a_nan_metric_must_not_be_reported_as_a_success`.

## 4. A missing MMseqs2 binary failed the stage instead of falling back — FIXED 2026-11-28

`bin/mpnn_cluster_sequences.py:87`

`run_mmseqs_cluster` catches `subprocess.CalledProcessError` and nothing else.
A binary that is not on `PATH` raises `FileNotFoundError`, which propagates out
of `main()` and fails `MPNN_CLUSTER`.

The module's stated design is to warn and fall back to reporting `n_seqs`, and
a container built without MMseqs2 is the likelier of the two failures.

Pinned by `tests/characterization/test_mpnn_cluster_sequences.py::test_an_absent_mmseqs_binary_should_fall_back_rather_than_raise`.

### Fixed by catching OSError

`run_mmseqs_cluster` caught only `CalledProcessError`. A binary that is not on
`PATH` raises `FileNotFoundError` and one that is not executable raises
`PermissionError`, and neither is a `CalledProcessError`, because the process
never starts. `OSError` is the common parent of both, so one added clause
covers them. The stage now warns and returns `None`, and the caller reports
`n_seqs`, which is the module's own stated design.

Pinned by `test_mpnn_cluster_sequences.py::test_an_absent_mmseqs_binary_should_fall_back_rather_than_raise`,
which no longer carries an `xfail`, with
`test_an_absent_mmseqs_binary_names_itself_on_stderr` on the message and a
`PermissionError` test on the other half of the clause.

## 5. An empty MPNN score cell failed the whole QC stage — FIXED 2026-11-28

`bin/mpnn_sequence_qc.py:134`

```python
score = float(row.get("mpnn_score", "999"))
```

`dict.get` returns the default only when the key is absent. A column that is
present but empty gives `""`, which reaches `float("")` and raises
`ValueError` out of `main()`. One unparsed score fails `SEQUENCE_QC` for the
whole cohort.

The `999` default exists to treat an unknown score as worst-possible. Applying
it to an empty cell too would match that intent.

Pinned by `tests/characterization/test_mpnn_sequence_qc.py::test_an_unparseable_mpnn_score_should_not_fail_the_stage`.

### Fixed by a shared helper that treats an unusable score as worst-possible

`mpnn_sequence_qc` gained `WORST_MPNN_SCORE = 999.0` and `mpnn_score(row)`,
which returns that default for an absent key, `None`, an empty string,
whitespace or an unparsable word. The dedup read uses it, and
`mpnn_select_top` imports it rather than repeating the idiom.

999 is a large number on a negative log-likelihood, where lower is better, so
an unscored sequence sorts last instead of taking the cohort down with it.
That is what the `"999"` default was always for.

Pinned by `test_mpnn_sequence_qc.py::test_an_unparseable_mpnn_score_should_not_fail_the_stage`,
which no longer carries an `xfail`, and a section covering every input the
helper takes.

## 6. A contig that fixed nothing freed the entire receptor, and exited 0 — FIXED 2026-11-28

`bin/pipeline_correct_sequences.py:391`, writer at `:473`

`parse_contig_segments` returning an empty list is indistinguishable from a
contig that genuinely fixes nothing. `generate_fixed_positions` carries on,
`fixed_resnums` stays empty, and it writes a `fixed_positions_*.jsonl` that
frees every receptor residue. ProteinMPNN then redesigns the whole receptor
instead of the design region, and the stage exits 0.

A contig that resolves to no segments for the named receptor chain is always a
specification error. Aborting, or at minimum warning, would catch a mistyped
chain letter at the stage that made it rather than in the metrics forty
minutes later.

Pinned by `tests/characterization/test_pipeline_correct_sequences.py::test_an_empty_segment_list_should_be_reported_as_an_error`.

### Fixed by aborting instead of guessing

`require_segments(segments, contigs, receptor_chain)` wraps both
`parse_contig_segments` call sites and exits when the list is empty, naming
the contig, the chain and what would otherwise happen. A contig with no block
for the named receptor chain is always a specification error, so it aborts
rather than warning.

Pinned by `test_pipeline_correct_sequences.py::test_an_empty_segment_list_should_be_reported_as_an_error`,
which no longer carries an `xfail`, plus tests driving the abort through
`main()` at both call sites.

## 7. The de novo length split was a guess when more than one segment varied — CANNOT RECUR 2026-12-18

`bin/rfdiffusion_filter.py`, `build_receptor_resnum_map`
Also `bin/pipeline_correct_sequences.py:455-467`, same arithmetic

The design PDB records only the TOTAL number of de novo residues. With one
variable-length segment the total IS that segment's length, so the mapping is
exact. With two or more, the total has to be divided, and the code divides it
proportionally by `max_len`:

```python
actual_len = round(total_denovo_actual * seg['max_len'] / total_max)
```

A design whose real regions are 4 and 8 cannot be told from 6 and 6. Every
residue after the first mis-sized segment is shifted, and everything keyed off
the residue map shifts with it: `motif_rmsd`, the per-region displacements,
and the design-versus-fixed contact split.

**This one has been measured**, and the damage scales with how many segments
carry a length range rather than a fixed length. Each run's designs compared
against their own `.trb`:

| Run | Variable segments | Designs mis-mapped | Motif RMSD reported | true |
|---|---|---|---|---|
| `crystal_full_test_contig` | 1 | 0 / 64 | 0.074 Å | 0.074 Å |
| `crystal_auto3A_contig` | 3 | 54 / 64 | 2.632 Å | 0.106 Å |
| `crystal_auto5A_contig` | 4 | 62 / 64 | 4.006 Å | 0.219 Å |

Medians, from `analyses/02-design-region-novelty/data/<run>.trb_corrected.json`
in `resurfacing-experiments`. The Chapter 5 campaign is the clean one:
`A1-32/10-20/A46-72/6-6 B` has exactly one variable segment, since the `6-6`
is a fixed length, so the total pins it.

### The reported RMSD is not where the cost lands

`motif_rmsd` is written into `rfdiffusion_metrics.json` and printed. It gates
nothing. The only gate in that stage is `min_hotspot_frac`, every one of these
runs set it to 0.0, and both auto runs' `filter_summary.json` reads
`"n_filtered": 0`. So no design was ever discarded on a wrong number.

The cost is that the same shifted map decides **which positions negative
steering may mutate**:

    build_receptor_resnum_map
      → receptor_position_order in rfdiffusion_metrics.json
      → derive_design_region.py
      → <design>_design_region.txt
      → negsteer run --design-region

Comparing the `_design_region.txt` files those runs actually wrote against
their own `.trb`:

| Run | Right COUNT of positions | Right SET of positions | Mean misplaced |
|---|---|---|---|
| `crystal_full_test_contig` | 64 / 64 | 64 / 64 | — |
| `crystal_auto3A_contig` | 64 / 64 | 10 / 64 | 6.3 |
| `crystal_auto5A_contig` | 64 / 64 | 2 / 64 | 8.0 |

The count is always right, because the total is recoverable. The identity is
not. The worst case, `crystal_auto5A_contig` design_16, had 16 positions
misplaced: 8 retained-scaffold positions were offered to negative steering for
mutation, and 8 genuinely de novo positions were protected from it.

So for those two runs the engine was pointed at partly the wrong residues. It
was allowed to mutate scaffold it was meant to hold, and blocked from
redesigning positions it was meant to build. `crystal_full_test_contig` is
unaffected on every one of these measures.

Recorded in `build_receptor_resnum_map`'s docstring, found 2026-08-29. The
design-region consequence was measured 2026-11-28.

### The fix

Not a better guess. RFdiffusion already knows the answer and writes it down,
and the pipeline was deleting it.

`RFDIFFUSION` now emits `design_*.trb` and `RFDIFFUSION_FILTER` receives them.
`bin/trb_mapping.py` reads the two keys
`rfdiffusion/contigs.py::ContigMap.get_mappings` puts in the file:

    con_ref_pdb_idx / con_hal_pdb_idx   the held residues, input and design
                                        numbering, index for index
    sampled_mask                        the realised contig, every segment at
                                        its sampled length

`resolve_receptor_resnum_map` prefers that route and falls back to the guess
only when no `.trb` is there, which is the case for every design made before
this change. Each design's `mapping_source` in `rfdiffusion_metrics.json` says
which route produced its numbers, `filter_summary.json` carries the cohort
split, and `--require-trb` turns the fallback off.

Two independent derivations inside the file are cross-checked. The mapping
comes from the pairs, which assume nothing about design-chain numbering. The
region boundaries come from the mask, which is the only thing that separates
two ADJACENT de novo segments, since in the design PDB they are one unbroken
run of unheld residues. If the two disagree on the total, neither is used.

Pinned by `tests/characterization/test_trb_mapping.py`, which asserts `[4, 8]`
on the very design the guess reports as `[6, 6]`, and by
`test_rfdiffusion_filter_mapping.py::test_two_variable_segments_still_split_the_budget_by_guessing`,
which pins the fallback's limit so the contrast cannot rot.

The fixture there is built to RFdiffusion's own layout rather than copied from
a real file. No `.trb` survives in any run tree reachable from this machine,
because the pipeline did not publish them and `clean_finished_run.sh` deletes
`work/`. The layout is taken from `scripts/run_inference.py`, which is a plain
`pickle.dump` of a dict, and corroborated by
`analyses/02-design-region-novelty/trb_metrics.py` in `resurfacing-experiments`,
which ran against real salvaged files and reads the same three keys the same
way.

### What is not fixed

The committed campaign outputs. `crystal_auto3A_contig` and
`crystal_auto5A_contig` still carry the guessed mapping, so their
`rfdiffusion_metrics.json`, their design-region files and every figure drawn
from them keep the numbers above until those runs are repeated.
`crystal_full_test_contig` was always exact and needs nothing.

### 2026-12-18: the arithmetic no longer exists to be wrong

The `.trb` fix above made the mapping exact where RFdiffusion published its
answer, and left the guess as a fallback. Replacing RFdiffusion and
ProteinMPNN with RFD4-Proteina removed the question instead.

RFD4 writes per-atom provenance into every generated CIF, in the
`_atom_site` column `annotation_src-component_1_atom`, its `SA_SRC`
standard annotation. Each atom carries the source contig label it came
from, such as `A17`, or `.` where the atom was generated. So which residues
are de novo is read off rather than derived: there is no total length to
divide across the gaps, and no segment whose share has to be inferred from
the others.

`bin/rfd4_filter.py` reads that column and writes `mapping_source`
`"sa_src"` into every entry, where the old file wrote `"trb"` or
`"contig_guess"`. It refuses a residue whose atoms disagree, because a
residue is kept or built and a mix is a malformed file rather than a case
to interpret.

This is structural rather than incidental. The model predicts the
correspondence itself through two auxiliary heads — Supplementary S3.1.5 of
the RFD4-Proteina preprint, "Sequence and motif-mapping prediction heads" —
which is why its own AME benchmark places it in the class of models that
need no greedy matching to score motif RMSD.

`bin/rfdiffusion_filter.py`, `bin/trb_mapping.py`,
`bin/pipeline_correct_sequences.py` and `bin/contig_utils.py`'s
`_resolve_denovo_lengths` are all deleted, so the three resolvers that
disagreed on how to split a budget are gone with them.

## 8. Only one of the two contig parsers validated the grammar — FIXED 2026-11-28

`bin/rfdiffusion_filter.py`, `_parse_receptor_segments`

`contig_spec.DeNovoSegment` refuses a segment whose maximum is below its
minimum:

```python
raise ValueError(f"DeNovoSegment max_len={self.max_len} < min_len={self.min_len}")
```

`_parse_receptor_segments` reads the same grammar with its own code and
accepts it. A mistyped `1-0` becomes `("denovo", 1, 0)`, which the budget
split then treats as a variable-length segment whose maximum is zero. The
proportional division divides by a total maximum of zero, falls back to an
even split, clamps each share up to the minimum, and hands the remainder to
the last segment. So a contig that cannot be satisfied still produces a
residue map, and everything keyed off that map is computed from it.

Refusing it means raising from a parser the filter calls once per design, so
a typo that reaches a cluster run would fail the stage instead of writing
wrong numbers. That is the right behaviour and it is a change to what the
stage does, not to a test, which is why it is pinned here.

Pinned by `tests/characterization/test_rfdiffusion_filter_mapping.py::test_an_inverted_denovo_range_should_be_refused`, with
`test_an_inverted_denovo_range_is_accepted_as_written` asserting today's
behaviour.

### Fixed by deleting the second parser

`_parse_receptor_segments` now goes through `ContigSpec.from_string` and
selects the receptor block by `ContigChain.chain_id`. It returns the same
`("fixed", start, end)` / `("denovo", min_len, max_len)` descriptors, so no
caller changed, and it produces identical output on every contig shape the
suite covers: fixed ranges, single-residue fixed segments, the `0` chain
break, a missing receptor block, lower-case chain letters, and multiple de
novo segments.

What changed is that an invalid contig now raises instead of being
reinterpreted. `1-0` used to be read as min 1, max 0, which made every
segment variable with a total maximum of zero and produced lengths `[1, 4]`
for a specification that cannot be satisfied at all. The contig is the same
for every design, so the first design now aborts the stage with a message
naming the segment.

Chain selection also stopped being a character test. The old code took the
first block containing a segment whose first character matched the receptor
chain, which its own comment warned was a false positive for a de novo
segment in another chain's block.

One consequence inside `build_receptor_resnum_map`: its `total_max == 0`
branch became unreachable, because `var_len_segs` holds only segments with
`min_len != max_len` and `DeNovoSegment` enforces `0 <= min_len <= max_len`,
so every such segment has `max_len >= 1`. It carries a pragma saying so.

Pinned by `test_rfdiffusion_filter_mapping.py::test_the_shared_parser_is_the_only_grammar`,
which asserts the two agree on what is valid as a property rather than on a
list of strings, so a grammar feature added to `contig_spec` cannot be
accepted by one and refused by the other.

### Why the second parser existed at all

`bin/contig_spec.py` is the typed parser and the only place the grammar is
written down. Two of the three readers go through it:

    contig_utils.parse_block_segments             adapter, contig_utils.py:80-91
    pipeline_correct_sequences.parse_contig_segments   adapter, :40-43

Both say so in their own docstrings. `contig_utils.py:94-95`'s empty-chain guard
is unreachable precisely because `ContigSpec.from_string` can never return a
spec with no chains, which is how the delegation is visible from the outside.

`rfdiffusion_filter._parse_receptor_segments` is the third reader and the only
one that hand-rolls the grammar, splitting on `/` and calling `int()` itself.
`rfdiffusion_filter.py` already imports `contig_utils`, so the validated
parser is in scope in that module and goes unused.

That made this defect and the duplication the same thing, which is why one
change closed both. `contig_spec` is now the only place the contig grammar is
written down.

---

## 9. The two negative-steering RMSD thresholds disagreed — FIXED 2026-11-28

`negsteer_rmsd_threshold` and `negsteer_postprocess_rmsd_threshold`

**Resolved.** Both are now 5.0. Kept here because every committed campaign ran
with the gap, so any figure drawn from a run before 2026-11-28 carries it.

The engine decides a sequence needs no steering when every cold-start seed is
intact and within `rmsd_threshold`. Its own message says so:

```
Cold-start all-clean (n/N seeds with ra_eff <= {rmsd_threshold} A and intact)
  - no steering needed.
```

The pipeline passed 6.0 for that, then called a pose correct at
`negsteer_postprocess_rmsd_threshold`, which every campaign set to 5.0. So a
sequence whose every cold-start seed landed between 5.0 and 6.0 A was skipped
as already good and then scored as not correctly posed. It received neither
steering nor credit, and nothing in its row said which of the two numbers
decided that.

Set to 5.0 in `main.nf:165`, `resample_mpnn.nf`, `params_example.yml`,
`pipeline_thresholds.cold_start_rmsd_threshold`, and both test harnesses. The
committed campaign `params.yml` files in `resurfacing-experiments` keep 6.0,
because they record what was actually run.

`test_pipeline_thresholds.py` now asserts
`cold_start_rmsd_threshold == steered_ra_eff` rather than a literal, so the two
cannot drift apart again without a test failing. That is the pin this defect
lacked while it was open: the skip decision itself belongs to
`structure-negative-steering`, but the equality of the two numbers is this
repository's to hold.

## 10. Top-N selection read the wrong score — FIXED 2026-11-28

`bin/mpnn_select_top.py:38`

```python
rows.sort(key=lambda r: float(r.get("mpnn_score", "999")))
```

`mpnn_score` is ProteinMPNN's whole-receptor negative log-likelihood. For a
receptor where the de novo region is 20 residues against a 390-residue
retained scaffold, that number is dominated by the scaffold, which is
identical across every sequence being ranked.

`bin/mpnn_design_region_score.py` exists to fix exactly this. It computes a
score confined to the free positions and writes `design_region_score` into the
metadata CSV that `mpnn_select_top` then reads. The selection never looks at
the column.

So the stage that picks which sequences go forward ranks them on a quantity
that barely varies, while the quantity that does vary sits unread in its
input.

The sort key was `mpnn_score`.

### Fixed by reading the column that varies

`ranking_column(rows)` picks `design_region_score` when at least one row
carries a usable value there, and falls back to `mpnn_score` otherwise. The
fallback is deliberate: a run whose scoring step wrote the column but failed
to fill it must not rank every sequence on the same sentinel.

`selection_report.txt` now records `Ranked on: <column>`, because a cohort
ranked on one is not comparable with a cohort ranked on the other. The report's
score range also stopped defaulting an unusable value to `0.0`, which is a
GOOD score on a negative log-likelihood and pulled the reported minimum below
anything the cohort contained.

It changed no committed output. Every campaign set `mpnn_top_n: 128` against
128 sequences, so `rows[:128]` took everything and the sort decided only the
row order.

Pinned by a test whose cohort ranks completely differently under the two
columns, asserting which sequences come out rather than only which column was
chosen.

---

# Design decisions that look like defects

These are deliberate. They are listed so the next reader does not "fix" one.

## interface pLDDT is flagged and never gates, and the old reason was wrong

`bin/merge_orthogonal_metrics.py`

**The reason this entry used to give was wrong.** It said gating on interface
pLDDT would be circular, because the metric comes from the same model negative
steering optimises against. That is not the mechanism.

Steering pushes the prediction AWAY from the pose Boltz prefers and towards
the designed one. Boltz has no notion of a "wrong" pose. To it the wrong
pose is the best pose. So a design that needed heavy steering ends up further from
Boltz's own first choice, and its confidence goes **down**, not up.

**Measured.** On the AVR-PikF campaign d26_s1 was the only design giving
effector-dependent cell death in planta. It required negative steering to
reach the designed interface, and its pLDDT of 84.9 was the lowest of the ten
infiltrated, while it ranked highest on shape complementarity (0.737) and
Rosetta binding energy (-88.8 REU). Chapter 5 records both at
`nextflow-pipeline-max-effectors.qmd:310` and `:318`.

So a minimum threshold selects against exactly the designs this pipeline
exists to find. The shipped `0.75` would have discarded the only working
design in that cohort.

### Changed 2026-11-28: it now warns

It is worth reporting rather than ignoring. The within-backbone sibling
analysis found interface pLDDT the strongest discriminator of which sibling
hits, at 88% accuracy, with receptor RMSD second at 81%
(`analyses/05-steerability-correlates/05-steerability-correlates.qmd:216`).

`_apply_filters` now emits `interface_plddt_below_min:<value>` and the gate
ignores it, the same treatment AF3 disagreement already gets. Two prefixes are
non-gating, `af3_nomsa` and `interface_plddt`, and everything else gates.

Pinned by `test_orthogonal_merge_and_collect.py::test_a_low_interface_plddt_is_flagged_but_does_not_gate`
and `::test_gating_on_interface_plddt_would_discard_the_one_working_design`,
which states d26_s1 as the case that proves it.

## `--min-hotspot-frac` never read the hotspot list — RENAMED 2026-11-28

`bin/rfdiffusion_filter.py`

The name was wrong rather than the code. The gate is `frac_in`, the fraction
of receptor-effector contacts whose receptor residue lies outside the fixed
set, which is to say inside the design region. `hotspot_residues` is parsed
from `--hotspot`, written into `rfdiffusion_metrics.json`, and never consulted
by the gate.

### Renamed, without breaking anything

The flag is `--min-design-region-contact-frac` and the param is
`min_design_region_contact_frac`.

The rename had to be non-breaking, because **twenty committed `params.yml`
files carry the old key and twenty-three committed `filter_summary.json` files
carry the old JSON key**. A blind rename would have left every one of those
params files silently falling back to `0.0`, turning a configured gate off
without saying so. So:

- the CLI keeps `--min-hotspot-frac` as a deprecated alias that warns and is
  honoured
- giving both at once is refused rather than silently preferring one
- `validate_params` keeps a spec for the old name, so those files are
  validated instead of reported as unknown and skipped
- the JSON output writes **both** keys
- `rfdiffusion_plots` reads either

Pinned by `test_rfdiffusion_filter_main.py::test_the_old_flag_name_still_works`
and `::test_giving_both_names_is_refused`.

## AF3 disagreement is flagged but does not gate

`bin/merge_orthogonal_metrics.py`

It gated until 2026-04-28. Negative steering optimises against Boltz, so an
AF3 disagreement is a sanity-check warning rather than a kill criterion. The
flag `af3_nomsa_ra_eff_too_high` is emitted and `passes_orthogonal_filters`
stays `1`.

## Rosetta ddG is carried but never thresholded

`bin/merge_orthogonal_metrics.py`

A wildly favourable and a wildly unfavourable ddG both pass. The column is
reported for inspection, not used as a filter.

## `mpnn_sequence_qc` requires `--receptor-seq` and never reads it — GONE 2026-12-18

`bin/mpnn_sequence_qc.py:29`

`args.receptor_seq` appears nowhere in the module. `SEQUENCE_QC` interpolates
the entire native receptor sequence onto the command line to satisfy it. Not a
correctness problem, but it is a long argument on every invocation for
nothing.

**2026-12-18: deleted.** `bin/mpnn_sequence_qc.py` went with the
ProteinMPNN stages. `bin/rfd4_select.py` replaces it and takes no native
sequence at all, so the unused argument could not be carried forward.

## An empty result writes a short, fixed header

`bin/mpnn_sequence_qc.py:177`, `bin/mpnn_design_region_score.py:253`

On the normal path both modules write whatever columns the input carried. When
nothing passes, both write a hardcoded header instead, seven columns in one
and four in the other. So an empty output file has a different schema from a
populated one.

Nothing downstream reads columns from an empty file today, which is why it has
not bitten.

## The shape-complementarity gate exists twice, and the backbone one is inert — RESOLVED 2026-12-18

`modules/rosetta_filtering.nf` and `modules/negsteer_rosetta_metrics.nf`

Both run Rosetta's InterfaceAnalyzer, on different structures, behind
different thresholds. Reading one gate's numbers as the other's is easy and
gives the wrong answer about both.

**The backbone gate.** `rosetta_filtering.nf` scores the RFdiffusion backbone
(`-s ${design_pdb}`). RFdiffusion writes N, CA, C and O only, with de novo
positions labelled glycine, so InterfaceAnalyzer builds side chains for the
retained scaffold and scores the design region on backbone alone. The campaign
sets `sc_threshold: 0.3` against Rosetta's 0.62 default for that reason.

It never fires. The campaign's own published
`results/rosetta_filtering/rosetta_filter_summary.json` reads
`{"n_total": 64, "n_passing": 64, "n_filtered": 0, "sc_threshold": 0.3,
"filtered_designs": []}`, and the 64 Sc values in
`rosetta_filter_metrics.json` run 0.444 to 0.611 with a median of 0.540. The
floor of that range sits 0.144 above the threshold. At Rosetta's 0.62 default
all 64 would have been rejected instead.

So the gate as configured passes everything, and at the documented default it
would pass nothing.

**Decided 2026-11-28: the gate stays.** Sc is kept as a per-design diagnostic
and `sc_threshold: 0.3` is left where it is, because the value may be worth
something later even though the gate does not currently discriminate. Do not
"fix" this by raising the threshold toward Rosetta's 0.62 default: on the
AVR-PikF backbones that rejects all 64 designs.

**The all-atom gate.** `negsteer_rosetta_metrics.nf` scores the relaxed
canonical Boltz pose, which has side chains. That is the `sc` column in the
survivors table, gated by `orthogonal_filter_sc_min: 0.55`, and it does fire.
`analyses/06-confidence-and-biophysical-metrics/data/crystal_full_test_contig.survivors.csv`
holds 130 rows with Sc from 0.454 to 0.774, median 0.667, and 7 carry an
`sc_too_low` flag at 0.454, 0.480, 0.519, 0.534, 0.539, 0.544 and 0.546. Ten
rows fail `passes_orthogonal_filters` altogether, the union of those 7 and
four `bsa_too_low` rows, with one row in both.

The two distributions are different populations, which is the point. 0.444 to
0.611 on 64 backbones, 0.454 to 0.774 on 130 all-atom poses. A threshold
argued from one does not transfer to the other.

**2026-12-18: there is only one gate now.** The RFD4-Proteina swap deleted
`modules/rosetta_filtering.nf`, so the backbone gate is gone along with
`sc_threshold`. It scored a polyvaline RFdiffusion backbone with de novo
positions labelled glycine, and RFD4 emits all-atom structures with real
sequences, so the thing it was measuring no longer arrives. The all-atom
gate at `orthogonal_filter_sc_min` 0.55 is unchanged and still fires. The
first RFD4 run measured 0.627 and 0.643 on its two designs, inside the
0.454 to 0.774 range recorded above.

## MDAnalysis is installed and never imported

`containers/boltz2_negsteer.def:548`, `bin/run_biophysical_metrics.py:15`

`boltz2_negsteer.def` installs MDAnalysis and its build asserts the import
succeeds. No file in `bin/` imports it, at module scope or lazily.

`run_biophysical_metrics.py:15` summarises the column as "Interface H-bond
count via MDAnalysis". The function that computes it, `_compute_hbonds`, uses
gemmi and numpy, and its own docstring explains why MDAnalysis cannot be used
here: Boltz emits heavy atoms only, and a charge-aware H-bond detector needs
explicit hydrogens or partial charges. So the summary line contradicts the
function it describes, and the dependency it names is dead weight in the
image.

The count itself is a heavy-atom geometric criterion, N/O pairs within 3.5 A
across the two chains, which the docstring states and attributes.

## A ColabFold container was declared and never executed — REMOVED 2026-11-30

Was `nextflow.config:65`, `bin/validate_params.py:408-409`.

`colabfold_container` was declared as a path and `validate_params` required
it to be a non-empty string. No process in `modules/`, `main.nf` or
`resample_mpnn.nf` ever ran it. The only other mention was a comment at
`main.nf:333` listing it among the containers declared in `nextflow.config`.

The image did exist on the cluster, at
`/jic/scratch/groups/Mark-Banfield/JoshW_Software/ColabFold/colabfold.img`
(checked 2026-11-29: a real 12,762,120,192-byte image dated 18 Nov 2026, with
its own `run_ColabFold.slurm.sh`, `run_ColabFold_search.slurm.sh` and help
file). It was simply never wired into this pipeline.

**Why it was there at all.** `colabfold_container` predates this
remediation — it is in the very first baseline commit, inherited rather than
added. No design document names a reason. The closest evidence: it shares a
container with Boltz
(`Boltz1_Boltz2_Chai1_ColabFold/boltz2_negsteer.img`, per
`resurfacing-experiments/notes/negsteer_notes/cluster_submission_guide.md:8-9`),
and the separate `structure-prediction-benchmarking` repo runs a
`colabfold_nomsa` variant alongside `boltz2`, `boltz2_msa` and others as one
of several predictors in a comparison study
(`structure-prediction-benchmarking/README.md:56`). That no-MSA mode is the
same shape as the `af3_nomsa` stream this pipeline actually uses for P0-31
orthogonal validation. So the parameter most likely started life as a planned
second independent structure predictor alongside AF3, and was never built
out — but that is an inference from the surrounding repos, not something any
commit message or note states.

**Decision 2026-11-30:** drop the parameter rather than build the stream.
Removed from `nextflow.config`, `bin/validate_params.py`, the comment at
`main.nf:333`, and the symlink instructions in `containers/README.md`.
`containers/colabfold.img` was never linked at the `JoshW_Software/
receptor_resurfacing/` install, so nothing there needed cleaning up.

## The pytest image goes stale silently when the `test` extra changes

`containers/pytest_runner.def`, `pyproject.toml`

The image's contents come from `.[test]`, and `addopts` in `pyproject.toml`
passes `--cov` on every invocation. So an image built before a dependency was
added does not merely lack it. It fails before running a single test.

Measured 2026-11-29. `pytest-cov` was added to the extra during this
remediation, the image at `~/singularity/pytest/pytest_runner.img` predated
it, and the first cluster run gave:

```
pytest: error: unrecognized arguments: --cov=bin
        --cov-report=lcov:lcov.info --cov-report=term-missing:skip-covered
```

Nothing warns. The image carries no record of which extra it was built from,
and `addopts` is applied before any test is collected, so the failure looks
like a broken test run rather than a stale container.

The workaround needs no rebuild and is in the def file:
`pytest -o addopts="-ra --strict-markers"`. It drops coverage, so the ratchet
is not enforced.

Not fixed, because the fix is to stamp the image with the dependency set it
was built from and check it at runtime, which is a change to how the image is
built rather than to anything in this repository's Python.

---

# The per-module harnesses had never run from a clean checkout

Measured 2026-11-29, by submitting all five twice. The first submission
(jobs 25378050-25378053, 25378075) lost four of the five to the missing
`containers` symlink and the racy launcher. The second (25379475-25379479,
run serially so the launcher race could not recur) gave:

| Job | Harness | `sacct` state | Elapsed |
|---|---|---|---|
| 25379475 | `rfdiffusion` | FAILED | 00:00:21 |
| 25379476 | `rosetta_filtering` | COMPLETED | 00:03:19 |
| 25379477 | `proteinmpnn` | COMPLETED | 00:05:04 |
| 25379478 | `negative_steering` | FAILED | 00:00:19 |
| 25379479 | `orthogonal_metrics` | RUNNING, DAG deadlocked | 00:21:05 and counting |

So two completed, two failed in about 20 seconds, and one sat in a DAG
deadlock. None of these is in the numbered list above, because none of them is
in the pipeline. They are in the harnesses that are supposed to exercise it,
which is why the `check_test_run` tier's 298 tests had never had a run tree to
assert against.

Five separate causes, each fixed in #66 or #67.

| | What it broke | Why nothing caught it |
|---|---|---|
| No `tests/<module>/containers` symlink | `${projectDir}/containers/...` resolved under `tests/<module>/`, so every Singularity call died `could not open image` | `tests/<module>/bin` is a tracked symlink; `containers` was simply never added alongside it. `projectDir` is the entry script's directory, not the config file's, so `nextflow.config`'s container params rebase onto the harness directory whenever a harness is the entry script |
| Racy launcher extraction | Two harnesses died `Text file busy`; one ran a truncated launcher, did nothing and exited 0 | All five share one `NXF_HOME`, and a half-written launcher is still `chmod +x`, so `[ ! -x ]` passed |
| No partition reached Nextflow | GPU stages were refused: `Requested node configuration is not available` | Neither the harnesses nor `tests/run_tests.sh` sourced `scripts/site_conf.sh`, so `System.getenv('RECEPTOR_PARTITION_GPU')` was null and no `#SBATCH -p` was emitted. It worked only from a shell that had already sourced `site.conf` by hand, which no document in the repository says to do. CPU stages survive it, so two of five still passed |
| A deleted script, still passed | `Process NEGSTEER_RUN_ONE declares 7 inputs but was called with 8` | `bin/negative_steering_run_one.sh` went with the vendored engine in 6f06cb3. `main.nf` dropped the argument at all four of its call sites; the harness kept it |
| A skipped AF3 stream hangs the DAG | `NEGSTEER_ORTHOGONAL_METRICS` waited on a value channel that never bound, for the job's whole 72-hour walltime | An empty `.collect()` emits nothing, and Nextflow calls that ACTIVE, not an error. `main.nf` has `.ifEmpty([])` at both of its call sites; the harness had the bare `.collect()` |

`pose_solver` was missed when the other five symlinks were added, and would
have failed the same way. Measured by probing the resolved value from a script
in its directory:

```
rfdiff_container = .../tests/pose_solver/containers/HADDOCK_RFDiffusion_ProteinMPNN_MMseqs2.img
exists?          = false
```

The stub profile does not invoke Singularity, so no stub run can catch this
one. Its symlink is added here.

The two wiring defects are the same shape as the three `main.nf` wiring
defects the stub DAG caught earlier in this remediation. A harness that copies a block out of
`main.nf` drifts from it, and nothing compares the two.

## A failed harness left an output root that looked finished

`tests/characterization/conftest.py`

`stage_output_root` skipped a stage when its
`receptor_resurfacing_results/` was absent, which is the right behaviour for a
stage that has never run. It is the wrong behaviour for one that ran and
failed, because Nextflow's four run reports are configured to
`${params.outdir}` at `nextflow.config:393-404` and are written whether or not
any process succeeded.

Measured on the cluster after job 25379475 died in 21 seconds. Its output root
held exactly:

```
timeline.html
pipeline_report.html
trace.txt
dag.html
```

and no stage output at all. `tests/negative_steering` held the same four after
its 19-second failure. The directory exists, so the existence check passes,
the 298 `check_test_run` tests run against nothing, and every one of them
fails on a missing file. Confirmed by building that state locally: the three
`test_rfdiffusion.py` tests ran and failed inside `compare_json_deep` on
`rfdiffusion_metrics.json`, which reads as a pipeline regression rather than
as a harness that never produced anything.

The fixture now skips unless the root holds at least one file that is not one
of those four reports. Checked both ways: reports only gives three skips
naming the cause, and adding one non-report file lets the tests proceed.
`[tool.coverage.run] source = ["bin"]`, so this does not move the 100% gate.

## A sentinel that never reached the process

`tests/negative_steering/test_negative_steering.nf`, `tests/NO_FILE`

`modules/negative_steering.nf:397` skips the `scored_metadata` join when
`scored_metadata.name == 'NO_FILE'`, and the committed sentinel's own text says
the downstream script checks exactly that. The file was named `_NO_FILE`, so
the check could never fire for it.

The one call site read `${projectDir}/tests/_NO_FILE`, which under this
harness resolves to `tests/negative_steering/tests/_NO_FILE` and does not
exist. Nextflow stages a `path` input by symlinking it and does not stat the
target, so the task received a broken symlink and nothing complained:

```
_NO_FILE -> .../tests/negative_steering/tests/_NO_FILE
```

The data was the same either way, which is why this stayed invisible.
`bin/cross_sequence_summary.py:678` treats a non-file as absent, warns, and
returns an empty lookup, so the three joined columns come out blank. Handing
the loader the real sentinel instead gives the same result: it reads zero rows
and returns `{}` rather than raising, because it uses `row.get("design", "")`
and not `row["design"]`.

So the fix is to the diagnostics. The sentinel is now `tests/NO_FILE`, reached
as `${projectDir}/../NO_FILE`, which makes the name check fire and drops the
`--scored-metadata` flag instead of passing a path that is then reported
missing on every run.

## And a stub that resolved nothing and reported success

`modules/negsteer_manifest.nf`

`EXTRACT_SURVIVOR_MANIFEST`'s stub built its canonical PDB path as
`cycle_0/canonical_prediction.pdb` and absolutised it with `readlink -f`. That
name is what the upstream stubs write in a whole-pipeline `-stub-run`, and it
is not what the committed `tests/orthogonal_metrics` fixture holds, where the
representative is a steered prediction at
`cycle_0/steered/<design>_s<seed>/prediction.pdb`.

On BSD `readlink -f` exits non-zero on a path whose leaf does not exist, and
under `set -e` that made the stub Linux-only. That is how it was found. On
Linux it prints the path and exits 0 — checked on the cluster, where
`readlink -f /tmp/definitely_absent_leaf_xyz` prints the path with rc=0 — so
the stub would have written a dead path into the manifest and reported
success. It had not done so yet, because nothing stubbed this harness until
the CI step added in the same change.

It now cuts the CSV's `rep_canonical_pdb` at the last `/<seq_name>/`, which
yields the right tail in both shapes, skips a row that does not resolve as the
real script skips it, and fails outright on a manifest that resolves nothing.

---

# The `check_test_run` tier compared a sampled pipeline exactly — FIXED 2026-11-30

All five per-module harnesses completed for the first time on 2026-11-29
(jobs 25380116, 25380130, 25380153, 25380164, 25380212), so the 298 tests
finally had output to read. Job 25380569 ran them:

```
121 failed, 151 passed, 26 skipped, 2262 deselected in 1301.02s
```

Not one failure was a missing file or a crash. All 121 were comparisons
against the committed reference, and they split two ways.

## 117 were a stochastic pipeline compared with exact strategies

`modules/rfdiffusion.nf:110-118` builds the RFdiffusion command line and
passes no `inference.seed`. Grepping `seed` across `nextflow.config` and that
module finds one comment and no parameter. A diffusion model with no seed
samples a different trajectory per run, so every per-design number downstream
of it differs, and `rfdiffusion/rfdiffusion_metrics.json` was compared
JSON-DEEP.

ProteinMPNN was the same. The two `test_mpnn.py` failures were:

```
row 0, column 'design_region_score': reference=1.5131 actual=1.5017
row 1, column 'design_region_score': reference=1.475  actual=1.4901
```

about 1% sampling drift, against CSV-EXACT. Negative steering runs Boltz-2
over `negsteer_num_seeds = 3`, and two sequences had `passing_summary.csv`
with `reference=1 actual=0` rows, which is the ordinary variation `n_pass` is
path-agnostic about. The 11 PNG-PERCEPTUAL failures were downstream of all of
it.

**Fixed by testing what the inputs fix instead.** Only the three models are
stochastic; every `bin/` script is a pure function of its inputs. So the tier
now asserts three things about a sampled file, none of which needs the
reference to hold a value:

- its **shape**, against the reference: `CSV-SCHEMA` and `JSON-SCHEMA` pin
  column names and order, column kinds, identity keys, and JSON keys and leaf
  types. `TEXT-MASKED` pins a report line for line with its figures masked.
- its **invariants**: `CSV-INVARIANT` checks ranges, allowed sets, non-null,
  uniqueness and sort order.
- its **arithmetic**, recomputed on this run's own numbers. `CSV-RECOMPUTED`,
  or a hand-written rebuild, re-runs the producer's own rule and requires
  agreement. `passes_filter` for both filters, the orthogonal gate, the MPNN
  top-N selection, and the cohort summary's tier counts and row order are all
  rebuilt this way, importing the rule from `bin/` rather than copying it.

Where only one column is sampled, `CSV-EXACT-EXCEPT` keeps every other cell
pinned exactly; `scored_metadata.csv` is the case it was written for. Plots
move to `PNG-RENDERED`: they decode, carry more than one colour, and match the
reference's exact pixel dimensions, which `figsize` and `dpi` fix. All 26
matched across two independent runs, and the smallest colour count was 264.

`tests/characterization/README.md` has the full strategy table and how to
choose one. `NON_GATING` in `bin/merge_orthogonal_metrics.py` was promoted
from a local to a module constant so the test reads the producer's own value.

## 4 were two committed fixtures from different pipeline versions

Real, and not about determinism. `tests/orthogonal_metrics/` carried both the
input the harness ran on and the reference it was compared with, and the two
disagreed:

| | Columns | Data rows |
|---|---|---|
| `data/negsteer_run/cross_sequence_summary.csv`, the input | 60 | 2 |
| `example_output_files/.../cross_sequence_summary_with_interface_metrics.csv`, the reference | 67 | — |
| what the run produced | 64 | — |

The three columns the reference had and the run did not were
`corrected_receptor`, `designed_residues` and `native_residues`.
`NEGSTEER_INTERFACE_METRICS` passes its input's columns through and appends
its own, so the input predated those three being added while the reference
postdated it. Checked that this was not the `NO_FILE` change in #67: the
negative-steering harness's own `cross_sequence_summary.csv` carries all three,
at positions 14, 15 and 16 of 63, over 10 rows. `survivor_manifest.csv` was
the same mismatch by row count, `reference=10 actual=2`.

**Fixed by refreshing all five reference sets** with
`tests/_update_example_dataset_impl.py`, from the 2026-11-29 harness runs. Two
manifests changed with them:

- `tests/negative_steering/reference_manifest.txt` no longer pins
  `cycle_0/contamination_scratch/*.csv`. The engine writes those only for
  candidates whose steered pose passes `ra_eff < rmsd_threshold`, so whether
  any file exists is sampled, and a manifest line that matches nothing is a
  hard error. After `rmsd_threshold` went from 6.0 to 5.0 (defect 9) no
  candidate passed. No test read them; the verdict they feed is pinned through
  `cycle_0/contaminated.json`.
- `tests/orthogonal_metrics/reference_manifest.txt` now pins
  `survivors_with_orthogonal_metrics.csv` and `plots/orthogonal_*.png`, which
  exist for the first time now that AF3 runs.

## What the refresh recorded about the engine swap

The refreshed references carry three deliberate changes from the installed
negative-steering engine, each confirmed against its source before being
accepted rather than treated as drift:

- `plan.json` gained `boltz_constraints_block`, written at
  `bin/boltz2_negative_steering.py:2110` in the engine.
- `summary.txt` now reads `Effector template used: no`. The engine's
  `--effector-template` defaults to off, and its own help says the flag "was
  on by default but the template never reached Boltz, so turning it on now is
  a change of behaviour rather than a return to an old one".
  `plan.json`'s `effector_template_cif` is `None` for all 10 sequences as a
  result, and `cycle_0/effector_template.cif` is absent, so
  `extract_survivor_manifest.py` skips a survivor on
  `effector_template_missing` unless the flag is passed.
- `rmsd_threshold` is 5.0, not the 6.0 the old reference carried, which is
  defect 9 above.

## Measured after the conversion

```
check_test_run:  277 passed, 21 skipped, 0 failed
logic:         2333 passed,  8 skipped, coverage 100.00% of 9845 statements
```

The 21 skips are files the reference set does not carry, each naming which.
`logic` gained 79 tests, the unit tests for the new strategies and the
repository-root path rule.

## Re-curating the reference cohort for RFD4-Proteina (2026-12-19)

The `check_test_run` tier stood at 192 failed / 61 passed against the
RFD4-Proteina reference run (`tests/full_test_run/params_rfd4_reference.yml`,
SLURM job 25907624, 3h 26m, 468 tasks, zero retries). Every failure was the
same cause: `SEQUENCE_COHORT` named eight sequences from the 2026-05-02
RFdiffusion + ProteinMPNN discovery run, and a run of the RFD4 pipeline
contains none of them.

The cohort could not be regenerated from the 4-design cover run either.
`tests/negative_steering/data/README.md` curated its eight sequences to span
seven outcome classes across tiers A, B, C and none, and three of those are
`pose_holds` ratios over seeds: 3/3, 2/3, 1/3. At `negsteer_num_seeds: 1`,
`n_pass` can only be 0 or 1, so those three are unreachable by construction,
which is why every row of the cover run came out `tier=none`. Hence the
larger run.

### What the re-curated cohort covers, and what it cannot

Measured over all 109 per-sequence subtrees the reference run published:

| Shape | Sequences in the run | In the cohort |
|---|---|---|
| tier A | 6 | design_6_seq_0 (2 passing rows), design_7_seq_1 (3, the most any reached), design_30_seq_1 (1) |
| tier B | 6 | design_15_seq_0 (n_pass 2/3), design_42_seq_0 |
| tier none, empty passing_summary.csv | 97 | design_0_seq_0 |
| 280-column aggregated_results.csv (the `reverted_*` block) | 1 | design_38_seq_1 |
| `cycle_0/reversions/` present | 1 | design_38_seq_1 (3 attempt directories) |
| `pose_collapses` outcome | 1 | design_38_seq_1 |
| sampling mode | 3 | design_42_seq_0 |
| 4 aggregated rows / 9 steered candidates | 1 | design_22_seq_0 |

Tier C: no sequence reached it. Three rows have `n_pass` 1 and all three are
`cross_tier=none`.

Steering skipped (`skip_steering`, the old `design_28_seq_1` case, 106
columns): not produced. `cold_start_n_clean` was 0 for 107 sequences and 2
for 2, never 3, so `cold_start_all_clean` was false throughout.

Sampling mode is a pathway the old cohort did not carry at all. The engine
takes it when the wrong and true interfaces coincide and the second-shell
fallback yields under 3 candidates, and then re-runs the wild-type sequence
on `n_designs × num_seeds` = 12 seeds rather than steering. All three
instances report "interfaces overlap at 100%". Both interface logs are absent
in that mode, guarded by `if not sampling_mode` at
structure-negative-steering `bin/boltz2_negative_steering.py:2560`.

### Three tests changed, with reasons

- **`reversion_applied.json` dropped from the negsteer manifest.** The engine
  writes it into a steered candidate's workdir only when that candidate's
  reversion verdict is `pose_holds` (`bin/negsteer_coldstart.py:429-446`).
  The run produced none: aggregated verdicts over all 109 sequences were
  `no_reversion` 419, `singleton` 109, `pose_collapses` 1, `pose_holds` 0.
  A manifest line matching nothing is a hard error, and no test reads the
  file. Same shape as the `contamination_scratch` line dropped in 2026-11-29.

- **`key_columns=["mpnn_sequence", "row_type"]` dropped from the two
  cross-summary schema tests.** It pinned the exact row set, which was right
  when the fixture was a harness over eight committed FASTAs and is wrong
  against a full run: RFD4 is unseeded and `bin/rfd4_select.py` then drops
  duplicate receptor sequences, which took 128 to 107 here. A
  different-but-correct cohort would have read as a regression. Replaced with
  what a run does fix — the naming contract on every row, exactly one of each
  control, and that every summarised sequence has the
  `negative_steering/runs/<sequence>/` subtree it claims to summarise, which
  is what catches the silent truncation that `--name design` fixed earlier on
  this branch.

- **`TestRealFixture::test_reads_all_top_level_floats` reads its expected
  values out of the fixture.** It carried four Boltz numbers as literals
  (confidence_score 0.7694, ptm 0.6589, iptm 0.4295, complex_plddt 0.8543)
  from the pre-RFD4 reference, so replacing the reference failed it on a run
  with nothing wrong. Boltz output is sampled; what the wrapper fixes is
  which JSON key each property names and the 4-dp rounding its docstring
  promises, and that is what is asserted now.

`test_survivor_manifest_from_extract_survivor_manifest_py` resolves a stamped
path three ways now, in order: as written, through the producer's own
`_remap_repo_path`, and through a host-prefix swap. The swap is what lets the
test run off a laptop rather than only off the cluster. Two of its three path
columns name files outside the published tree — `ground_truth_abs` is the
split design PDB inside RFD4_FILTER's Nextflow workdir — so neither of the
first two ways reaches them when the run is read over the SMB mount of group
scratch. All of them are still there: every one of the 327 paths across the
reference run's 109 rows resolved through the swap, and none through the
first two.

Nothing about one site is written into the test. The run names its own output
root one way and the host reached the same directory another way, and both
strings end in the same trailing components, because the mount does not
change the run's own directory layout. The longest common suffix therefore
separates layout from host, and the heads either side of it are the swap.
`canonical_pdb_abs` is always `<outdir>/negative_steering/runs/...`, which is
what makes the stamped root recoverable from any row. On the host that
produced the run the two agree, the swap is None, and the raw path resolves
on the first try.

### Measured after the re-curation

```
check_test_run:  369 passed, 16 skipped, 0 failed
logic:          1954 passed,  8 skipped, coverage 100.00% of 7799 statements
```

Both measured on the Mac against the run tree over the group-scratch mount,
so nothing in this tier needs the cluster. See the next section for what
happened to the 16 skips.

## 14 of the 16 skips were permanent, and AF3 left the plots (2026-12-19)

A skip that no run can ever turn into a pass is a test that does not exist,
written so it looks like it does. Of the 16, 14 were that and 2 were not.

### Deleted: the effector-template pin, 10 of the 16

`cycle_0/effector_template.cif` is written by the engine only when
`--effector-template` is passed. `modules/negative_steering.nf:236-249` is the
whole `negsteer run` invocation and it does not pass it, and the engine's own
help at `bin/boltz2_negative_steering.py:3214-3220` says the flag is "OFF by
default". So the file is never written, and
`bin/extract_survivor_manifest.py:235-245` substitutes the `bin/NO_FILE`
sentinel rather than skipping the survivor, which is why all 109 rows of the
reference run still reach the manifest with
`effector_template_cif_abs` pointing at `bin/NO_FILE`. Turning the flag on is
a change of behaviour, not a test fix, so the test went instead.

### Narrowed: the receptor-FASTA pin, 2 of the 16

`test_inputs_receptor_fasta_from_negative_steering_run_one_sh` was
parametrized over the whole cohort including the two controls, which never
have `inputs/receptor.fasta`: `bin/build_control_sequences.py` writes
`control_polyA_receptor.fasta` and `control_scrambled_receptor.fasta`
instead, and those are pinned by
`test_control_inputs_fasta_from_negative_steering_run_one_sh`. It now runs
over `STEERED_COHORT`.

### Deleted: a placeholder that looked in the wrong reference root, 1 of the 16

`test_negsteer_cohort.py` carried a copy of
`test_cross_sequence_summary_with_interface_metrics_from_compute_interface_metrics_py`
whose file is published under the orthogonal_metrics reference root, not this
stage's, so it could only ever skip. `test_orthogonal_metrics.py` has the
real pin.

### Made real: preprocessing, 1 of the 16

`test_preprocessing.py` was `pytest.mark.skip` at module scope, on the
grounds that preprocessing had no per-module reference set. The file it wants,
`preprocessing/processed_contigs.txt`, is 30 bytes and every full run
publishes it, so `tests/preprocessing/example_output_files/` now holds it with
a one-line manifest, `preprocessing` is in `STAGE_ROOTS`, and the test runs
TEXT-EXACT. Its producer is `bin/resolve_contigs.py`, not the
`bin/rfdiffusion_contigs.py` the docstring still named.

### Kept: the two sampling-mode absences

`cycle_0/true_interface_residues.txt` and `wrong_interface_residues.txt` are
absent for `design_42_seq_0` only. They are guarded by `if not sampling_mode`
at `bin/boltz2_negative_steering.py:2560` in the engine, and a run whose
interfaces do not coincide produces them. These are conditional, not
permanent, and pinning the absence is the point.

```
check_test_run:  370 passed, 2 skipped, 0 failed
```

### AF3 out of the plots

No AlphaFold3 stage runs on this branch, and it showed: all seven
`af3_nomsa_*` columns are empty in every one of the 109 rows of
`survivors_with_orthogonal_metrics.csv`, and every row carries the
`af3_nomsa_missing` flag. `bin/orthogonal_metrics_plots.py` drew that nothing
four times over, so four things went:

- `plot_af3_vs_boltz` and `orthogonal_af3_vs_boltz.png` with it. Its x-axis
  was `af3_nomsa_best_ra_eff`, so every point landed in its missing-AF3
  right-arrow stack at the axis edge. Three published figures now, not four.
- The trailing yellow informational bar on the filter cascade, and the
  third legend entry that explained it. Four bars now: 109 → 101 after Sc,
  100 after BSA, 100 after interface pLDDT.
- The fifth panel of metrics-vs-composite. Four panels in the same 3x2 grid,
  two cells switched off instead of one.
- The `AF3 ra_eff (best)` column of the combined cohort summary.

`af3_nomsa_total_predictions` also left `ORTHOG_PRESENCE_COLS`, the check for
whether a survivor entered the orthogonal stage at all. It is empty in every
row, so it could never make that check true.

What is NOT removed, and why: the seven `af3_nomsa_*` columns and the
`af3_nomsa_missing` flag in `survivors_with_orthogonal_metrics.csv`. Taking
those out means editing `bin/merge_orthogonal_metrics.py`,
`modules/negsteer_orthogonal_metrics.nf`'s `--af3-summaries-glob` and header
padding, main.nf's channel plumbing, `bin/af3_confidence.py` and
`bin/orthogonal_metrics.py`'s `AF3ConfidenceAggregate`,
`pipeline_thresholds.orthogonal_af3_ra_max` and
`validate_params.orthogonal_filter_af3_ra_max` -- and hand-editing the
committed reference CSVs, which would leave them no longer derived from any
run. That is its own change with its own run to validate it.

### PNG-RENDERED needed a size tolerance

`compare_png_rendered` defaults to requiring the exact pixel size, and every
one of these figures is saved with `bbox_inches="tight"`, so its size follows
the rendered extent of its text. The default therefore only ever passed when
the reference and the run were rendered on the same machine, which the
documented route is not: the tier runs on a laptop against a cluster run.

1% is measured. Rendering the same plot code on both hosts against the
reference run's own CSVs gave, cluster against Mac: cascade 0.07% / 0.82%,
metrics-vs-composite 0.05% / 0.09%, combined summary 0.13% / 0.03%,
af3-vs-boltz 0.24% / 0.23% (width / height). The largest is 0.82%. Dropping
the AF3 column from the combined summary moved its width 5.26% on one host,
so a column leaving is still five times the tolerance.

### One test is red until the pipeline is re-run

`test_plot_from_plot_module[orthogonal_metrics-orthogonal_combined_cohort_summary.png]`
fails, correctly. The committed reference is what the current code draws, 3783
px wide with three orthogonal columns; the reference run's own `plots/`
directory still holds the 3998 px four-column figure its code drew before this
change. The other two orthogonal figures pass, because losing a bar and a
panel moved them under 1%. It clears when ORTHOG_PLOTS next runs, which needs
no GPU and no re-prediction -- the two CSVs it reads are already on disk.
