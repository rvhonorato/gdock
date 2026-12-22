import pytest

import gdock


def complex_cif(ligand_x=(10.0, 13.8)):
    """Two CA atoms in chain A, and two in chain B at the given x."""
    rows = [("A", 1, 0.0), ("A", 2, 3.8), ("B", 1, ligand_x[0]), ("B", 2, ligand_x[1])]
    header = (
        "data_test\nloop_\n"
        "_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n"
        "_atom_site.label_atom_id\n_atom_site.label_comp_id\n"
        "_atom_site.auth_asym_id\n_atom_site.auth_seq_id\n"
        "_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n"
    )
    atoms = "".join(
        f"ATOM {i} C CA ALA {chain} {resseq} {x:.3f} 0.000 0.000\n"
        for i, (chain, resseq, x) in enumerate(rows, start=1)
    )
    return header + atoms


CIF = complex_cif()
CHAINS = {"receptor_chain": "A", "ligand_chain": "B"}
# The chains are in contact in this position.
CLOSE = complex_cif(ligand_x=(7.0, 10.8))


def dock(**kwargs):
    return gdock.dock(CIF, CIF, **CHAINS, **kwargs)


def atom_column(cif, item):
    """The values of one `_atom_site` item in the ATOM rows."""
    tags = [line for line in cif.splitlines() if line.startswith("_atom_site.")]
    index = tags.index(f"_atom_site.{item}")
    return [line.split()[index] for line in cif.splitlines() if line.startswith("ATOM")]


def test_score():
    result = gdock.score(CIF, CIF, **CHAINS)
    assert set(result.keys()) == {"vdw", "elec", "desolv", "clash", "total"}
    for value in result.values():
        assert isinstance(value, float)


def test_score_energy_weights():
    default = gdock.score(CIF, CIF, **CHAINS)
    custom = gdock.score(
        CIF, CIF, **CHAINS, w_vdw=0.0, w_elec=0.0, w_desolv=0.0, w_clash=0.0
    )
    assert custom["total"] == 0.0
    assert default["total"] != 0.0


def test_score_total_includes_clash():
    # The two CA atoms overlap, so the clash count is not zero.
    overlapping = complex_cif(ligand_x=(0.5, 4.3))
    with_clash = gdock.score(
        overlapping, overlapping, **CHAINS, w_vdw=0.0, w_elec=0.0, w_desolv=0.0
    )
    assert with_clash["clash"] > 0
    assert with_clash["total"] == with_clash["clash"]


def test_a_text_with_two_chains_needs_a_chain():
    with pytest.raises(ValueError, match="chain"):
        gdock.score(CIF, CIF)


def test_a_text_with_one_chain_needs_no_chain():
    def only(chain):
        lines = CIF.splitlines(keepends=True)
        return "".join(
            line for line in lines if not line.startswith("ATOM") or line.split()[5] == chain
        )

    receptor, ligand = only("A"), only("B")
    assert gdock.score(receptor, ligand) == gdock.score(CIF, CIF, **CHAINS)


def test_dock():
    result = dock(restraints=[(1, 1)], max_generations=2, seed=1)
    assert result["generationsRun"] >= 1
    assert isinstance(result["convergedEarly"], bool)
    assert len(result["models"]) > 0

    model = result["models"][0]
    assert model["model"] == 1
    assert model["scoreRank"] == 1


def test_dock_model_fields():
    model = dock(max_generations=2, seed=1)["models"][0]
    for key in ("model", "scoreRank", "generation", "individual"):
        assert isinstance(model[key], int)
    for key in ("score", "vdw", "elec", "desolv", "air", "clash"):
        assert isinstance(model[key], float)
    assert isinstance(model["cif"], str)
    assert "clusterRank" in model
    assert "clusterSize" in model


def test_dock_model_cif_has_both_chains():
    cif = dock(max_generations=2, seed=1)["models"][0]["cif"]
    assert set(atom_column(cif, "auth_asym_id")) == {"A", "B"}


def test_dock_models_are_sorted_by_score():
    models = dock(max_generations=5, seed=1)["models"]
    assert [m["model"] for m in models] == list(range(1, len(models) + 1))
    scores = [m["score"] for m in models]
    assert scores == sorted(scores)


def test_dock_cluster_centres_have_a_cluster():
    models = dock(max_generations=2, seed=1)["models"]
    centres = [m for m in models if m["clusterRank"] is not None]
    assert len(centres) > 0
    for model in centres:
        assert model["clusterSize"] >= 1
    for model in models:
        if model["clusterRank"] is None:
            assert model["clusterSize"] is None


def test_dock_output_is_the_run_file():
    result = dock(max_generations=2, seed=1)
    output = result["output"]
    assert output.startswith("data_gdock")
    for category in ("_ma_model_list.", "_gdock_individual."):
        assert category in output
    # The run file holds the two input models and no decoy: the genes of
    # `_gdock_individual` rebuild each decoy from them.
    models = atom_column(output, "pdbx_PDB_model_num")
    assert len(set(models)) == 2
    assert "input receptor" in output
    assert "input ligand" in output
    # The inputs are named after the chains.
    assert "receptor:A" in output
    assert "ligand:B" in output


def test_dock_energy_weights():
    weights = {
        "w_vdw": 1.0,
        "w_elec": 0.5,
        "w_desolv": 2.0,
        "w_air": 0.1,
        "w_clash": 3.0,
    }
    m = dock(restraints=[(933, 6), (936, 8)], max_generations=3, seed=1, **weights)[
        "models"
    ][0]
    expected = sum(w * m[name[2:]] for name, w in weights.items())
    assert m["score"] == pytest.approx(expected)

    default = dock(restraints=[(933, 6), (936, 8)], max_generations=3, seed=1)
    assert default["models"][0]["score"] != m["score"]


def test_dock_seed_reproducibility():
    r1 = dock(max_generations=3, seed=99)
    r2 = dock(max_generations=3, seed=99)
    assert r1["models"][0]["score"] == r2["models"][0]["score"]
    assert r1["output"] == r2["output"]


def test_dock_different_seeds_differ():
    r1 = dock(max_generations=5, seed=1)
    r2 = dock(max_generations=5, seed=2)
    assert [m["score"] for m in r1["models"]] != [m["score"] for m in r2["models"]]


def test_dock_population_size():
    result = dock(max_generations=2, population_size=10, seed=1)
    assert result["generationsRun"] >= 1
    assert len(result["models"]) > 0


def test_dock_ncores_accepts_parameter():
    result = dock(max_generations=2, seed=1, ncores=2)
    assert result["generationsRun"] >= 1
    assert len(result["models"]) > 0


def test_dock_ncores_results_match_single_core():
    r1 = dock(max_generations=5, seed=42, ncores=1)
    r2 = dock(max_generations=5, seed=42, ncores=2)
    assert len(r1["models"]) == len(r2["models"])
    for m1, m2 in zip(r1["models"], r2["models"]):
        assert m1["score"] == m2["score"]


def test_dock_restraints_as_tbl_file(tmp_path):
    # Standard HADDOCK TBL: bidirectional assign blocks so both segids appear as anchors
    # (tbl_to_pairs requires active-active pairs — both residues must appear as anchors).
    tbl_file = tmp_path / "ambig.tbl"
    tbl_file.write_text(
        "assign (resid 1 and segid A) (resid 1 and segid B) 2.0 2.0 0.0\n"
        "assign (resid 1 and segid B) (resid 1 and segid A) 2.0 2.0 0.0\n"
    )
    result = dock(restraints=str(tbl_file), max_generations=2, seed=1)
    assert result["generationsRun"] >= 1
    assert len(result["models"]) > 0


def test_dock_restraints_tbl_equals_pairs(tmp_path):
    # Bidirectional TBL with resid 1 A ↔ resid 1 B should produce the same pairs as [(1, 1)].
    tbl_file = tmp_path / "ambig.tbl"
    tbl_file.write_text(
        "assign (resid 1 and segid A) (resid 1 and segid B) 2.0 2.0 0.0\n"
        "assign (resid 1 and segid B) (resid 1 and segid A) 2.0 2.0 0.0\n"
    )
    r_pairs = dock(restraints=[(1, 1)], max_generations=2, seed=1)
    r_tbl = dock(restraints=str(tbl_file), max_generations=2, seed=1)
    assert r_pairs["models"][0]["score"] == r_tbl["models"][0]["score"]


def test_dock_invalid_cif_raises():
    with pytest.raises(ValueError):
        gdock.dock("not a cif", CIF, ligand_chain="B")


def test_dock_missing_tbl_file_raises():
    with pytest.raises(ValueError):
        dock(restraints="/no/such/file.tbl")


def test_generate_restraints_modes():
    ambig = gdock.generate_restraints(CLOSE, CLOSE, **CHAINS, cutoff=5.0)
    unambig = gdock.generate_restraints(CLOSE, CLOSE, **CHAINS, cutoff=5.0, mode="unambig")
    assert ambig == [(2, 1)]
    assert unambig == [(2, 1)]
    assert gdock.generate_restraints(CIF, CIF, **CHAINS, cutoff=5.0) == []


def test_generate_restraints_invalid_mode_raises():
    with pytest.raises(ValueError):
        gdock.generate_restraints(CIF, CIF, **CHAINS, mode="nope")


def test_tbl_to_pairs():
    tbl = (
        "assign (resid 1 and segid A) (resid 1 and segid B) 2.0 2.0 0.0\n"
        "assign (resid 1 and segid B) (resid 1 and segid A) 2.0 2.0 0.0\n"
    )
    assert gdock.tbl_to_pairs(tbl) == [(1, 1)]


def test_contacts_and_cluster_contacts():
    found = gdock.contacts(CLOSE, CLOSE, **CHAINS)
    assert len(found) > 0
    assert gdock.contacts(CIF, CIF, **CHAINS) == []

    clusters = gdock.cluster_contacts([found, found, ["A 9 B 9"]], min_cluster_size=2)
    assert len(clusters) == 1
    assert clusters[0]["members"] == [0, 1]
    assert clusters[0]["size"] == 2
