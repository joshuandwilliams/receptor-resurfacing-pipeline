"""
rfd4_spec.py
------------
Translate this pipeline's :class:`~contig_spec.ContigSpec` into the contig
string and ``conditions`` block RFD4-Proteina expects.

The two grammars look similar and are not.  Writing one where the other is
expected does not error, it silently designs the wrong thing, so every
difference is spelled out here.

================  ====================================  ======================
                  This repo (RFdiffusion 1)             RFD4-Proteina
================  ====================================  ======================
separator         ``/`` between segments                ``,`` between tokens
chain blocks      space-separated, ``A1-10/5 B``        one run per output
                                                        chain, runs split by
                                                        a ``/0`` token
chain break       ``0`` as a segment                    ``/0`` as a token
fixed segment     ``A1-10``                             ``A1-10`` (same)
de novo range     ``10-20``                             ``10-20`` (same)
de novo fixed     ``6-6`` or ``6``                      ``6`` (``6-6`` also
                                                        parses)
carried chain     bare letter ``B``, expanded from
                  the input PDB at run time             an explicit preserved
                                                        segment ``B12-180``
================  ====================================  ======================

The carried-chain row is the one that bites.  RFdiffusion took a bare ``C``
and worked the range out itself.  RFD4 has no such token, so this module
needs the input structure's per-chain residue extents and writes them in.

THE CONTIG ALONE FIXES NOTHING
------------------------------
Under RFdiffusion, naming a segment in the contig both kept it and held it
in place.  Under RFD4 those are two separate statements.  A preserved
segment that no ``conditions`` selector names is carried into the output and
then *regenerated*, with no error.  Quoting the model's own integration test
(``tests/test_inference_integration.py``, ``_motif_condition_spec``):

    Any contig residue outside the selection (a diffused expandable segment,
    or a preserved block left unselected) carries no conditioning, so it is
    generated / partially diffused.

So every kept segment this module writes into the contig is also written
into ``C_CRD`` (hold the coordinates) and ``C_SEQ`` (hold the sequence).
:func:`rfd4_conditions` and :func:`rfd4_contig` derive both from the same
``ContigSpec``, so the two cannot drift apart.

WHY C_CRD AND NOT C_CRDGRP
--------------------------
``C_CRD`` pins absolute coordinates.  ``C_CRDGRP`` pins the relative geometry
of a group of atoms and lets the group float as a rigid body.  They are
mutually exclusive per atom: setting ``C_CRD: true`` removes those atoms from
their internal-coordinate group.

RFD4's binder recipe prefers ``C_CRDGRP``, because a binder target has no
meaningful absolute frame.  Resurfacing is the other case.  The retained
receptor scaffold and the effector come from one complex, and holding their
relative pose while the interface is rebuilt is the whole point, so both go
into one absolute frame.  That also keeps motif RMSD meaningful against the
input without a superposition step.

Splitting them across ``C_CRD`` and ``C_CRDGRP`` would leave the relative
geometry unconstrained, because a coordinate group carries no absolute
frame.  :func:`rfd4_conditions` therefore puts every kept atom under
``C_CRD`` and never mixes the two.

RESIDUE NUMBERING
-----------------
Selectors and contig tokens both resolve against the input structure's
pre-contig numbering, not the renumbered output.  Measured against
RFD4's own ``apply_contig`` on this repo's own fixture:

    contig ``A1-32, 10-20, A46-72, 6, /0, C32-113``
    in  chain A res_id 1..78,   chain C res_id 32..113
    out chain A res_id 1..61,   chain C res_id 1..82
        original_res_id  1..72                32..113

Output residues are renumbered per chain from 1, and ``original_res_id`` --
written into the generated CIF as the ``SA_SRC`` annotation -- is the only
link back.  Nothing downstream may key on output numbering.

``atomworks`` loads a PDB with ``res_id`` equal to the author numbering,
which is what this repo's contigs are written in, so they translate
unchanged.  The prep stage writes its CIF with ``label_seq_id`` equal to
``auth_seq_id`` and asserts it, so the two cannot diverge later.
"""

from __future__ import annotations

from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

from contig_spec import (
    BreakSegment,
    ContigChain,
    ContigSpec,
    DeNovoSegment,
    FixedSegment,
    PassthroughSegment,
)

__all__ = [
    "Rfd4SpecError",
    "rfd4_contig",
    "rfd4_conditions",
    "rfd4_spec",
    "kept_ranges",
]


class Rfd4SpecError(ValueError):
    """A contig that cannot be expressed as an RFD4 spec.

    Raised rather than guessed.  Every case this covers would otherwise
    reach the container and either abort there, with a message naming
    RFD4's internals rather than this pipeline's contig, or silently
    design something other than what was asked for.
    """


# ═════════════════════════════════════════════════════════════════════════
# Kept ranges
# ═════════════════════════════════════════════════════════════════════════


def kept_ranges(
    chain: ContigChain,
    extents: Optional[Tuple[int, int]] = None,
) -> List[Tuple[int, int]]:
    """The input residue ranges this chain holds, as ``(start, end)`` pairs.

    A chain with explicit fixed segments yields those, in contig order.  A
    chain with none -- the bare-letter passthrough form -- yields its whole
    extent, which the caller must supply.

    Raises:
        Rfd4SpecError: the chain keeps nothing and no extent was given.
    """
    fixed = [(s.start, s.end) for s in chain.segments if isinstance(s, FixedSegment)]
    if fixed:
        return fixed
    if extents is None:
        raise Rfd4SpecError(
            f"chain {chain.chain_id!r} keeps no explicit residue range and no "
            f"extent was supplied, so there is nothing to write into the "
            f"contig.  Pass chain_extents for every chain in the contig."
        )
    return [extents]


def _check_within_extent(
    chain_id: str,
    ranges: Sequence[Tuple[int, int]],
    extents: Optional[Tuple[int, int]],
) -> None:
    """Refuse a kept range that runs outside the chain.

    RFD4 raises the same condition inside ``_build_run_preserved_atoms``
    ("Preserved segment ... runs outside chain ..."), but only once the
    container is running on a GPU.  Catching it here fails the prep stage
    in seconds instead, and names this repo's contig rather than RFD4's.
    """
    if extents is None:
        return
    lo, hi = extents
    for start, end in ranges:
        if start < lo or end > hi:
            raise Rfd4SpecError(
                f"contig keeps {chain_id}{start}-{end}, but chain {chain_id} "
                f"spans only {lo}-{hi} in the input structure.  Fix the "
                f"contig or the input, rather than letting RFD4 reject it "
                f"after the job has started."
            )


# ═════════════════════════════════════════════════════════════════════════
# Contig
# ═════════════════════════════════════════════════════════════════════════


def _tokens_for_design_chain(chain: ContigChain) -> List[str]:
    """Contig tokens for the chain being redesigned, in order."""
    tokens: List[str] = []
    for seg in chain.segments:
        if isinstance(seg, FixedSegment):
            tokens.append(f"{chain.chain_id}{seg.start}-{seg.end}")
        elif isinstance(seg, DeNovoSegment):
            # RFD4 accepts `6-6`, but `6` is what its own docs and configs
            # write for a fixed length, so emit the shorter form.
            tokens.append(
                str(seg.min_len)
                if seg.is_resolved
                else f"{seg.min_len}-{seg.max_len}"
            )
        elif isinstance(seg, BreakSegment):
            tokens.append("/0")
        elif isinstance(seg, PassthroughSegment):
            raise Rfd4SpecError(
                f"chain {chain.chain_id!r} mixes explicit segments with a "
                f"bare-chain passthrough.  RFD4 has no passthrough token, "
                f"and which residues the bare letter stands for cannot be "
                f"recovered once other segments name ranges in the same "
                f"chain.  Write the range out."
            )
        else:  # pragma: no cover - ContigSpec admits no other segment type
            raise Rfd4SpecError(
                f"chain {chain.chain_id!r} carries an unknown segment "
                f"{seg!r}"
            )
    return tokens


def rfd4_contig(
    spec: ContigSpec,
    chain_extents: Mapping[str, Tuple[int, int]],
    design_chain: Optional[str] = None,
) -> str:
    """Render ``spec`` as an RFD4-Proteina contig string.

    Args:
        spec: the parsed RFdiffusion-form contig.
        chain_extents: ``{chain_id: (first_res, last_res)}`` from the input
            structure, in the same numbering the contig uses.  Needed for
            every chain, and the only way a bare-letter chain can be
            written out at all.
        design_chain: the chain to place first.  Defaults to the first
            chain in ``spec`` that carries a de novo segment, and falls
            back to the first chain.

    Returns:
        A comma-separated contig, runs separated by ``/0``, design chain
        first.

    Raises:
        Rfd4SpecError: a chain has no extent, a kept range runs outside
            its chain, or the contig keeps nothing at all.
    """
    if not spec.chains:
        raise Rfd4SpecError("contig has no chains")

    design = design_chain if design_chain is not None else _default_design_chain(spec)
    if design not in spec.chain_ids:
        raise Rfd4SpecError(
            f"design_chain {design!r} is not in the contig "
            f"(chains: {spec.chain_ids})"
        )

    ordered = [spec.chain(design)] + [c for c in spec.chains if c.chain_id != design]

    runs: List[str] = []
    for chain in ordered:
        extent = chain_extents.get(chain.chain_id)
        ranges = kept_ranges(chain, extent)
        _check_within_extent(chain.chain_id, ranges, extent)
        if chain.chain_id == design and chain.segments:
            tokens = _tokens_for_design_chain(chain)
        else:
            # A carried chain is one preserved segment over its whole
            # extent.  RFD4 has no bare-letter form.
            tokens = [f"{chain.chain_id}{lo}-{hi}" for lo, hi in ranges]
        runs.append(", ".join(tokens))

    return ", /0, ".join(runs)


def _default_design_chain(spec: ContigSpec) -> str:
    """The chain carrying de novo segments, else the first chain."""
    for chain in spec.chains:
        if any(isinstance(s, DeNovoSegment) for s in chain.segments):
            return chain.chain_id
    return spec.chains[0].chain_id


# ═════════════════════════════════════════════════════════════════════════
# Conditions
# ═════════════════════════════════════════════════════════════════════════


def _range_selector(chain_id: str, ranges: Sequence[Tuple[int, int]]) -> str:
    """An atomworks selector for these residue ranges of one chain.

    A chain held whole is written ``sel('C')`` rather than as a range, so
    the selector stays true if the structure is re-cropped.  Ranges are
    written ``sel('A/*/[1-32, 46-72]')``, the bracketed res_id list form.
    """
    body = ", ".join(
        str(start) if start == end else f"{start}-{end}" for start, end in ranges
    )
    return f"sel('{chain_id}/*/[{body}]')"


def rfd4_conditions(
    spec: ContigSpec,
    chain_extents: Mapping[str, Tuple[int, int]],
    design_chain: Optional[str] = None,
    hotspots: Optional[Iterable[str]] = None,
) -> Dict[str, dict]:
    """The ``conditions`` block holding every kept segment of ``spec``.

    Mirrors :func:`rfd4_contig` segment for segment, so a residue the
    contig keeps is always also conditioned.  See the module docstring for
    why this is not optional and why ``C_CRD`` is used rather than
    ``C_CRDGRP``.

    Args:
        hotspots: residue references like ``C45`` or atom-level selectors
            already in ``sel(...)`` form.  A bare residue reference is
            expanded to that residue's whole side chain.  Empty or ``None``
            omits ``C_HOT`` entirely, which is what every campaign in this
            repo has used so far.
    """
    design = design_chain if design_chain is not None else _default_design_chain(spec)
    ordered = [spec.chain(design)] + [c for c in spec.chains if c.chain_id != design]

    bases: List[str] = []
    for chain in ordered:
        extent = chain_extents.get(chain.chain_id)
        ranges = kept_ranges(chain, extent)
        _check_within_extent(chain.chain_id, ranges, extent)
        held_whole = extent is not None and list(ranges) == [tuple(extent)]
        if held_whole:
            bases.append(f"sel('{chain.chain_id}')")
        else:
            bases.append(_range_selector(chain.chain_id, ranges))

    # C_CRD is per-atom and C_SEQ is per-residue, so only the coordinate
    # arm needs the NaN guard.  A structure parsed from a PDB gains
    # hydrogen placeholders with no coordinates -- on this repo's own
    # fixture, 1123 of 2220 atoms -- and conditioning asks those atoms to
    # hold a position they do not have.  RFD4 drops them silently, so the
    # guard changes no result here; it is written out because a selector
    # that states its own precondition cannot start quietly depending on
    # that silence.  It matches the guard in RFD4's shipped binder recipe.
    conditions: Dict[str, dict] = {
        "C_CRD": {
            True: [{"select": f"{b} and not has_nan_coord()"} for b in bases]
        },
        "C_SEQ": {True: [{"select": b} for b in bases]},
    }

    hot = [h for h in (hotspots or []) if str(h).strip()]
    if hot:
        conditions["C_HOT"] = {True: [{"select": _hotspot_selector(h)} for h in hot]}
    return conditions


def _hotspot_selector(hotspot: str) -> str:
    """Normalise one hotspot reference to a selector.

    Already-formed selectors pass through untouched, so an atom-level
    hotspot such as ``sel('C/*/56/[CG,OH]')`` can be given directly.  A
    bare residue reference such as ``C45`` becomes that whole residue,
    because this pipeline's hotspots have only ever been residue-level.
    """
    h = str(hotspot).strip()
    if h.startswith("sel("):
        return h
    chain = h[0]
    rest = h[1:]
    if not chain.isalpha() or not rest.isdigit():
        raise Rfd4SpecError(
            f"hotspot {hotspot!r} is neither a sel(...) selector nor a "
            f"chain-prefixed residue number such as 'C45'"
        )
    return f"sel('{chain}/*/{rest}')"


def rfd4_spec(
    spec: ContigSpec,
    chain_extents: Mapping[str, Tuple[int, int]],
    input_path: str,
    design_chain: Optional[str] = None,
    hotspots: Optional[Iterable[str]] = None,
    name: str = "design",
) -> Dict[str, dict]:
    """The whole condition spec, ready to serialise as RFD4's input YAML."""
    return {
        name: {
            "input": input_path,
            "contig": rfd4_contig(spec, chain_extents, design_chain),
            "conditions": rfd4_conditions(
                spec, chain_extents, design_chain, hotspots
            ),
        }
    }
