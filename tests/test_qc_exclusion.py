"""Sample-QC exclusion flags and combination keys (instruction 129)."""
from parascape import qc_exclusion as Q


def row(**kw):
    base = {"run": "SRR1", "source": "reads", "mycoplasma_status": "clean", "strain_status": "match",
            "species_status": "match", "host_status": "match", "library_status": "match", "call": "strain",
            "strain_confidence": "0.95", "species_called": "Toxoplasma gondii", "species_confidence": "0.99"}
    base.update(kw)
    return base


def test_clean_run_has_no_flags():
    assert Q.run_flags(row()) == set()


def test_each_flag():
    assert Q.run_flags(row(mycoplasma_status="contaminated")) == {"myco"}
    assert Q.run_flags(row(strain_status="mismatch")) == {"strain"}
    assert Q.run_flags(row(species_status="mismatch")) == {"species"}
    assert Q.run_flags(row(host_status="mismatch")) == {"species"}
    assert Q.run_flags(row(library_status="mismatch")) == {"lib"}
    assert Q.run_flags(row(strain_confidence="0.4")) == {"lowconf"}
    assert Q.run_flags(row(species_confidence="0.3")) == {"lowconf"}


def test_lowconf_only_counts_calls_made():
    assert Q.run_flags(row(call="undetermined", strain_confidence="0.1")) == set()
    assert Q.run_flags(row(species_called="", species_confidence="0.1")) == set()
    assert Q.run_flags(row(strain_confidence="0.5")) == set()          # threshold is strict
    assert Q.run_flags(row(strain_confidence="0.7"), lowconf_threshold=0.8) == {"lowconf"}


def test_not_checked():
    assert Q.run_flags(None) == {"nc"}
    assert Q.run_flags(row(source="mapping_rate", strain_status="mismatch")) == {"nc"}
    assert Q.flags_for(["A", "SRR1"], {"SRR1": row()}) == {"A": {"nc"}, "SRR1": set()}


def test_keys_and_slugs():
    assert Q.key([]) == ""
    assert Q.key(["strain", "myco", "nc"]) == "myco+nc+strain"
    assert Q.parse_key("myco+nc+strain") == {"myco", "nc", "strain"}
    assert Q.parse_key("") == frozenset()
    assert Q.slug("") == "none" and Q.slug("lib+myco") == "lib_myco"
    try:
        Q.key(["dirty"])
    except ValueError:
        pass
    else:
        raise AssertionError("unknown name accepted")


def test_combinations_cover_every_subset():
    c = Q.combinations()
    assert len(c) == 2 ** len(Q.NAMES) and len(set(c)) == len(c)
    assert c[0] == frozenset() and c[-1] == frozenset(Q.NAMES)


def test_aliases_point_to_the_smallest_equal_subset():
    flags = {"a": {"myco"}, "b": {"nc"}, "c": set()}
    can = Q.canonical(flags, names=("myco", "nc", "strain"))
    assert can[""] == "" and can["myco"] == "myco" and can["nc"] == "nc"
    assert can["strain"] == ""                          # excludes nothing
    assert can["myco+strain"] == "myco"
    assert can["myco+nc+strain"] == "myco+nc"
    assert Q.excluded(flags, {"myco", "nc"}) == {"a", "b"}


def test_aliases_by_effect():
    # run b already fails QC: excluding it changes nothing, so nc is an alias of ''
    flags = {"a": {"myco"}, "b": {"nc"}}
    can = Q.canonical(flags, names=("myco", "nc"), effect=lambda ex: frozenset(ex - {"b"}))
    assert can == {"": "", "myco": "myco", "nc": "", "myco+nc": "myco"}
