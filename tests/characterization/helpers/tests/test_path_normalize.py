from __future__ import annotations

import pytest

from tests.characterization.helpers.path_normalize import canonicalize_workdir_paths


@pytest.mark.logic
def test_canonicalize_workdir_paths_workdir_hash_replaced():
    """Standalone /work/AB/HASH/... is rewritten to <WORKDIR>/..."""
    s = "/work/ab/0123456789abcdef0123456789abcd/file.txt"
    assert canonicalize_workdir_paths(s) == "<WORKDIR>/file.txt"


@pytest.mark.logic
def test_canonicalize_workdir_paths_workdir_with_hpc_home_prefix():
    """A workdir path nested under /hpc-home/<user>/... has the hpc-home prefix absorbed."""
    s = "/hpc-home/jowillia/receptor_design/x/work/50/97ffcec2913113c9106d53dfe9d00b/sub"
    assert canonicalize_workdir_paths(s) == "<WORKDIR>/sub"


@pytest.mark.logic
def test_canonicalize_workdir_paths_hpc_home_replaced():
    """/hpc-home/<user>/... outside a workdir becomes <HOME>/..."""
    s = "/hpc-home/jowillia/notes/foo.md"
    assert canonicalize_workdir_paths(s) == "<HOME>/notes/foo.md"


@pytest.mark.logic
def test_canonicalize_workdir_paths_macos_home_replaced():
    """/Users/<user>/... becomes <HOME>/... (Mac home prefix)."""
    s = "/Users/jowillia/dev/receptor"
    assert canonicalize_workdir_paths(s) == "<HOME>/dev/receptor"


@pytest.mark.logic
def test_canonicalize_workdir_paths_linux_home_replaced():
    """/home/<user>/... becomes <HOME>/... (typical Linux home prefix)."""
    s = "/home/jowillia/dev/receptor"
    assert canonicalize_workdir_paths(s) == "<HOME>/dev/receptor"


@pytest.mark.logic
def test_canonicalize_workdir_paths_idempotent():
    """Applying the function twice equals applying it once."""
    s = "/hpc-home/jowillia/x/work/50/97ffcec2913113c9106d53dfe9d00b/sub"
    once = canonicalize_workdir_paths(s)
    twice = canonicalize_workdir_paths(once)
    assert once == twice


@pytest.mark.logic
def test_canonicalize_workdir_paths_non_path_strings_pass_through():
    """Strings that don't contain workdir or home prefixes must come back unchanged."""
    for s in [
        "A50/0-50",
        "design_42_seq_3",
        "1234567890",
        "hello world",
        "RFDIFFUSION_FILTER",
        "motif_rmsd",
    ]:
        assert canonicalize_workdir_paths(s) == s


@pytest.mark.logic
def test_canonicalize_workdir_paths_short_hash_not_matched():
    """A workdir-shaped path with a hash shorter than the regex floor must NOT match."""
    s = "/work/ab/0123456789abcdef0123/sub"  # 20 hex chars; below the {28,40} floor
    assert canonicalize_workdir_paths(s) == s


@pytest.mark.logic
@pytest.mark.parametrize(
    "s",
    [
        "/jic/scratch/groups/Mark-Banfield/JoshW_Software/receptor_resurfacing/"
        "receptor-resurfacing-pipeline/tests/negative_steering/data/design_42.pdb",
        "/hpc-home/jowillia/receptor_design/receptor-resurfacing-pipeline/"
        "tests/negative_steering/data/design_42.pdb",
        "/Users/someone/Documents/GitHub/receptor-resurfacing-pipeline/"
        "tests/negative_steering/data/design_42.pdb",
    ],
)
def test_checkout_paths_on_every_host_normalise_to_one_repo_path(s):
    """A group share is not a home directory, so <HOME> alone left the cluster path raw."""
    assert canonicalize_workdir_paths(s) == "<REPO>/tests/negative_steering/data/design_42.pdb"


@pytest.mark.logic
def test_a_sibling_directory_with_a_longer_name_is_not_the_checkout():
    s = "/Users/someone/dev/receptor-resurfacing-pipeline-old/x.txt"
    assert canonicalize_workdir_paths(s) == "<HOME>/dev/receptor-resurfacing-pipeline-old/x.txt"


@pytest.mark.logic
def test_a_workdir_inside_the_checkout_is_still_a_workdir():
    s = "/Users/a/receptor-resurfacing-pipeline/tests/x/work/ab/" + "c" * 30 + "/f.pdb"
    assert canonicalize_workdir_paths(s) == "<WORKDIR>/f.pdb"
