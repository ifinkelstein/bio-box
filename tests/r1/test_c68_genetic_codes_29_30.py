"""Ring R1 tests for card C-68 (DEC-119): NCBI genetic codes 29 and 30 in `biobox.search.orfs`.

Oracle: NCBI's published translation tables, "The Genetic Codes" (NCBI Taxonomy, compiled by A. Elzanowski and
J. Ostell, https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi), in their 64-letter "AAs" form, codons in the
order TTT, TTC, TTA, TTG, TCT, ... (first, second and third base each running T, C, A, G):

    transl_table=1  (The Standard Code)
        AAs = FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG
    transl_table=29 (Mesodinium Nuclear Code): TAA and TAG are Tyr (Y), TGA the only stop
        AAs = FFLLSSSSYYYYCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG
    transl_table=30 (Peritrich Nuclear Code): TAA and TAG are Glu (E), TGA the only stop
        AAs = FFLLSSSSYYEECC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG

The strings are copied from the NCBI page, not computed by the code under test.
"""
from __future__ import annotations

import itertools

import pytest

from biobox.search import orfs

pytestmark = pytest.mark.covers("C-68")  # ring R1 by directory (tests/conftest.py)

NCBI_AAS = {
    1: "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    29: "FFLLSSSSYYYYCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    30: "FFLLSSSSYYEECC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
}
CODONS = ["".join(c) for c in itertools.product("TCAG", repeat=3)]  # NCBI's order


def test_ncbi_strings_are_well_formed():
    assert len(CODONS) == 64
    for aas in NCBI_AAS.values():
        assert len(aas) == 64


@pytest.mark.parametrize("code", [29, 30])
def test_codes_29_and_30_are_supported(code):
    orfs.check_code(code)
    assert code in orfs.supported_codes()


@pytest.mark.parametrize("code", [1, 29, 30])
def test_translation_matches_ncbi_table_codon_by_codon(code):
    for codon, aa in zip(CODONS, NCBI_AAS[code]):
        assert orfs._translate(codon, code) == aa, (code, codon)
    assert orfs._translate("".join(CODONS), code) == NCBI_AAS[code]  # all 64 codons in one frame


@pytest.mark.parametrize("code, read_as", [(29, "Y"), (30, "E")])
def test_taa_and_tag_read_through_tga_stops(code, read_as):
    body = "GCT" * 40
    seq = "ATG" + body + "TAA" + body + "TAG" + body + "TGA"
    plus = {(o.start, o.end, o.aa) for o in orfs.six_frame_orfs(seq.encode(), False, code, 30) if o.strand == 1}
    whole = (0, len(seq), "M" + "A" * 40 + read_as + "A" * 40 + read_as + "A" * 40)
    assert whole in plus  # one ORF closed by TGA, TAA and TAG read as sense codons
    std = {(o.start, o.end, o.aa) for o in orfs.six_frame_orfs(seq.encode(), False, 1, 30) if o.strand == 1}
    assert whole not in std and (0, 3 + 120 + 3, "M" + "A" * 40) in std  # under code 1 TAA stops


def test_codon_split_across_frames_is_not_rewritten():
    # "ATAAG" holds TAA at offset 1, not on a codon boundary: frame 0 reads ATA AGx, no override applies
    assert orfs._translate("ATAAGC", 29) == orfs._translate("ATAAGC", 1) == "IS"
