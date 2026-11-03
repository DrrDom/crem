"""Fragments that are the same cut reached twice.

`make_cycle(ring_closures=False)` runs two fragmenters over one molecule and
they overlap: a sizeable part of the fragment list asks the database a question
it has already asked. Those duplicates were paid for in full - a query, a row
fetch and an assembly each - and then thrown away by the SMILES set that
collects the products.

These tests pin both halves of the fix: that the duplicates are real (so the
saving is not imaginary), and that dropping them changes no product.
"""

import pytest
from rdkit import Chem

from crem import crem as crem_mod
from crem.crem import make_cycle, mutate_mol

dedupe_fragments = getattr(crem_mod, "__dedupe_fragments")

CYCLIC = "CC1CCCCC1"


def frag(env, core, context_smi, num_heavy_atoms=1, query_dist2=None,
         is_ring_closure=None):
    """A fragment tuple shaped the way __gen_replacements builds them."""
    return (env, core, Chem.MolFromSmiles(context_smi), num_heavy_atoms,
            query_dist2, is_ring_closure)


class Spy:
    """Count what the fragment list costs before and after deduplication."""

    def __init__(self, monkeypatch, passthrough=True):
        self.before = self.after = 0
        real = dedupe_fragments

        def spy(f):
            out = real(f) if passthrough else f
            self.before += len(f)
            self.after += len(out)
            return out

        monkeypatch.setattr(crem_mod, "__dedupe_fragments", spy)


def test_dedupe_keeps_one_of_each_and_preserves_order():
    f = [frag("e1", "[*:1]C", "CC[*:1]"),
         frag("e2", "[*:1]C", "CC[*:1]"),
         frag("e1", "[*:1]C", "CC[*:1]"),
         frag("e1", "[*:1]CC", "CC[*:1]", num_heavy_atoms=2)]
    out = dedupe_fragments(f)
    assert [x[0] for x in out] == ["e1", "e2", "e1"]
    assert out[0] is f[0] and out[1] is f[1] and out[2] is f[3]


def test_dedupe_separates_fragments_that_only_look_alike():
    """Same environment and core, genuinely different contexts: both stay."""
    f = [frag("e1", "[*:1]C", "CC[*:1]"),
         frag("e1", "[*:1]C", "CCC[*:1]")]
    assert len(dedupe_fragments(f)) == 2


@pytest.mark.parametrize("field, a, b", [
    ("num_heavy_atoms", 1, 2),
    ("query_dist2", None, (3, 5)),
    ("is_ring_closure", 0, 1),
])
def test_dedupe_compares_the_whole_query(field, a, b):
    """Two fragments that ask different questions are not the same fragment."""
    f = [frag("e1", "[*:1]C", "CC[*:1]", **{field: a}),
         frag("e1", "[*:1]C", "CC[*:1]", **{field: b})]
    assert len(dedupe_fragments(f)) == 2


def test_a_list_without_duplicates_is_returned_unchanged():
    f = [frag("e1", "[*:1]C", "CC[*:1]"), frag("e2", "[*:1]C", "CCC[*:1]")]
    assert dedupe_fragments(f) is f
    short = f[:1]
    assert dedupe_fragments(short) is short
    assert dedupe_fragments([]) == []


def test_broad_make_cycle_asks_fewer_questions_for_the_same_products(db_rc, monkeypatch):
    """The duplicates are real, and dropping them changes no product."""
    mol = Chem.MolFromSmiles(CYCLIC)
    kw = dict(radius=1, min_freq=0, min_atoms=1, max_atoms=6,
              ring_closures=False)

    spy = Spy(monkeypatch)
    deduped = set(make_cycle(mol, db_rc, **kw))
    assert spy.before > spy.after, (
        "no duplicate fragments in this corpus, so this test proves nothing")

    Spy(monkeypatch, passthrough=False)      # put the old behaviour back
    assert set(make_cycle(mol, db_rc, **kw)) == deduped
    assert deduped, "no products to compare"


@pytest.mark.parametrize("ring_closures", [True, False])
def test_strict_make_cycle_has_no_duplicates_to_drop(db_rc, monkeypatch, ring_closures):
    """The default path pays for the dictionary and nothing else."""
    spy = Spy(monkeypatch)
    list(make_cycle(Chem.MolFromSmiles(CYCLIC), db_rc, radius=1, min_freq=0,
                    min_atoms=1, max_atoms=6, ring_closures=ring_closures))
    assert spy.before > 0
    if ring_closures:
        assert spy.before == spy.after


def test_mutate_has_no_duplicates_to_drop(db, monkeypatch, mol_aniline):
    spy = Spy(monkeypatch)
    list(mutate_mol(mol_aniline, db, radius=1, min_freq=0, max_size=8))
    assert spy.before > 0 and spy.before == spy.after
