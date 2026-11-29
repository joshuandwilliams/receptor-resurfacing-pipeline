from __future__ import annotations

import re

# Nextflow workdir: …/work/AB/HASH where AB is two hex chars and HASH is the
# per-task hash (30 hex chars in current Nextflow versions; quantifier widened
# to {28,40} to absorb minor version variation).
_WORKDIR_RE = re.compile(
    r"(?:/[^/\s\"']+)*?/work/[0-9a-f]{2}/[0-9a-f]{28,40}"
)

# This repository's own checkout, wherever it is. The same file is
# /Users/<u>/Documents/GitHub/receptor-resurfacing-pipeline/tests/... on a
# laptop and /jic/scratch/groups/<g>/.../receptor-resurfacing-pipeline/tests/...
# on the cluster, and only the part after the checkout means anything. The
# home rule below cannot cover the second, because a group share is not a
# home directory.
_REPO_RE = re.compile(
    r"(?:/[^/\s\"']+)+?/receptor-resurfacing-pipeline(?=/|$|[\s\"'])"
)

# User-home prefixes on the platforms this pipeline runs on.
_HOME_RE = re.compile(
    r"/(?:hpc-home|Users|home)/[^/\s\"']+"
)


def canonicalize_workdir_paths(s: str) -> str:
    """Rewrite Nextflow workdir prefixes and user-home prefixes to canonical placeholders.

    Most specific first, so the longer match wins (see plan §4.4): a Nextflow
    workdir, then this repository's checkout, then a home directory.
    """
    s = _WORKDIR_RE.sub("<WORKDIR>", s)
    s = _REPO_RE.sub("<REPO>", s)
    s = _HOME_RE.sub("<HOME>", s)
    return s
