import ast
import gzip
import inspect
from pathlib import Path

import pytest

import gdock

# A real complex, for the tests that need residues in contact. The toy
# complex below has two residues in each chain, so no decoy of it ever makes
# a contact, and FCC clustering has nothing to group.
REAL_COMPLEX = Path(__file__).resolve().parents[2] / "data" / "2oob.cif.gz"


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
CHAINS = {"receptor_chains": ["A"], "ligand_chains": ["B"]}
# The chains are in contact in this position.
CLOSE = complex_cif(ligand_x=(7.0, 10.8))


def run(**kwargs):
    return gdock.run(CIF, CIF, **CHAINS, **kwargs)


def individual_rows(cif):
    """The `_gdock_individual` rows of a run file."""
    lines = cif.splitlines()
    tags = [i for i, line in enumerate(lines) if line.startswith("_gdock_individual.")]
    rows = []
    for line in lines[tags[-1] + 1 :]:
        if line.startswith("#"):
            break
        rows.append(line)
    return rows


def atom_column(cif, item):
    """The values of one `_atom_site` item in the ATOM rows."""
    tags = [line for line in cif.splitlines() if line.startswith("_atom_site.")]
    index = tags.index(f"_atom_site.{item}")
    return [line.split()[index] for line in cif.splitlines() if line.startswith("ATOM")]


def test_score():
    result = gdock.score(CIF, CIF, **CHAINS)
    assert set(result.keys()) == {"vdw", "desolv", "total"}
    for value in result.values():
        assert isinstance(value, float)


def test_score_energy_weights():
    default = gdock.score(CIF, CIF, **CHAINS)
    custom = gdock.score(CIF, CIF, **CHAINS, w_vdw=0.0, w_desolv=0.0)
    assert custom["total"] == 0.0
    assert default["total"] != 0.0


def test_score_total_is_the_weighted_sum():
    result = gdock.score(CIF, CIF, **CHAINS, w_vdw=0.4, w_desolv=3.4)
    expected = 0.4 * result["vdw"] + 3.4 * result["desolv"]
    assert result["total"] == pytest.approx(expected)


def test_a_text_with_two_chains_needs_the_chains():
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


def test_run():
    result = run(restraints=[("A.1", "B.1")], max_generations=2, seed=1)
    assert set(result.keys()) == {"generationsRun", "convergedEarly", "output"}
    assert result["generationsRun"] >= 1
    assert isinstance(result["convergedEarly"], bool)


def test_run_selects_no_model():
    # `run` writes the trace. `select` picks the models, as the CLI does.
    assert "models" not in run(max_generations=2, seed=1)


def test_run_output_is_the_run_file():
    output = run(max_generations=2, seed=1)["output"]
    assert output.startswith("data_gdock")
    for category in ("_ma_model_list.", "_gdock_individual."):
        assert category in output
    # The run file holds the two input models and no decoy: the genes of
    # `_gdock_individual` rebuild each decoy from them.
    assert len(set(atom_column(output, "pdbx_PDB_model_num"))) == 2
    assert "input receptor" in output
    assert "input ligand" in output
    # The inputs are named after the chains.
    assert "receptor:A" in output
    assert "ligand:B" in output


def run_file(**kwargs):
    """The run file text of a short run."""
    return run(max_generations=3, population_size=20, seed=1, **kwargs)["output"]


def test_select_gives_models_and_the_models_file():
    result = gdock.select(run_file())
    assert set(result.keys()) == {"models", "output"}
    assert len(result["models"]) > 0
    assert result["output"].startswith("data_gdock")
    # A `models.cif` holds the decoys and names the step that picked them.
    assert "model selection" in result["output"]
    assert "_ma_qa_metric_global." in result["output"]


def test_select_model_fields():
    model = gdock.select(run_file())["models"][0]
    for key in ("model", "scoreRank", "generation", "individual"):
        assert isinstance(model[key], int)
    for key in ("score", "vdw", "desolv", "air"):
        assert isinstance(model[key], float)
    assert isinstance(model["cif"], str)
    assert "clusterRank" in model
    assert "clusterSize" in model


def test_select_model_cif_has_both_chains():
    cif = gdock.select(run_file())["models"][0]["cif"]
    assert set(atom_column(cif, "auth_asym_id")) == {"A", "B"}


def test_select_top_limits_the_models():
    text = run_file()
    for top in (1, 2, 3):
        assert len(gdock.select(text, top=top)["models"]) == top


def test_select_models_are_sorted_by_score():
    models = gdock.select(run_file(), top=3)["models"]
    assert [m["model"] for m in models] == [1, 2, 3]
    assert [m["scoreRank"] for m in models][0] == 1
    assert [m["score"] for m in models] == sorted(m["score"] for m in models)


def test_select_ordered_by_a_term():
    text = run_file()
    by_vdw = gdock.select(text, ordered_by="vdw", top=3)["models"]
    assert [m["vdw"] for m in by_vdw] == sorted(m["vdw"] for m in by_vdw)
    # The best decoy by vdw need not be the best by score.
    assert by_vdw[0]["vdw"] <= gdock.select(text, top=3)["models"][0]["vdw"]


def test_select_again_from_one_run_needs_no_new_run():
    # The point of the two steps: one run, many selections.
    text = run_file()
    assert gdock.select(text, top=2)["models"] == gdock.select(text, top=2)["models"]


@pytest.fixture(scope="module")
def real_run_file():
    """The run file of a short run on a real complex."""
    text = gzip.open(REAL_COMPLEX, "rt").read()
    return gdock.run(
        text,
        text,
        receptor_chains=["A"],
        ligand_chains=["B"],
        restraints=[("A.933", "B.6")],
        max_generations=12,
        population_size=30,
        seed=1,
    )["output"]


def test_select_cluster_centres_have_a_cluster(real_run_file):
    # A short run gives decoys that share few contacts, so this clusters at
    # a lower bar than a real run.
    models = gdock.select(
        real_run_file, criterion="cluster", pool=60, fcc_cutoff=0.1, min_cluster_size=2
    )["models"]
    assert len(models) > 0
    for model in models:
        assert model["clusterRank"] is not None
        assert model["clusterSize"] >= 2
    assert [m["clusterRank"] for m in models] == list(range(1, len(models) + 1))
    # The clusters come in the sequence of the score of their centre.
    assert [m["score"] for m in models] == sorted(m["score"] for m in models)


def test_select_cluster_writes_the_cluster_rows(real_run_file):
    output = gdock.select(
        real_run_file, criterion="cluster", pool=60, fcc_cutoff=0.1, min_cluster_size=2
    )["output"]
    for category in ("_ma_model_group.", "_ma_model_representative."):
        assert category in output


def test_select_rank_gives_no_cluster(real_run_file):
    # One criterion at a time: a ranked decoy is not a cluster centre.
    for model in gdock.select(real_run_file, top=5)["models"]:
        assert model["clusterRank"] is None
        assert model["clusterSize"] is None


def test_select_records_the_source_of_the_decoys():
    output = gdock.select(run_file(), source="my_run.cif.gz")["output"]
    assert "my_run.cif.gz" in output


def test_select_invalid_criterion_raises():
    text = run_file()
    with pytest.raises(ValueError, match="criterion"):
        gdock.select(text, criterion="nope")
    with pytest.raises(ValueError, match="ordered_by"):
        gdock.select(text, ordered_by="nope")


def test_select_needs_a_run_file():
    with pytest.raises(ValueError):
        gdock.select(CIF)


def test_run_energy_weights():
    weights = {
        "w_vdw": 1.0,
        "w_desolv": 2.0,
        "w_air": 0.1,
    }
    text = run(restraints=[("A.933", "B.6"), ("A.936", "B.8")], max_generations=3, seed=1, **weights)[
        "output"
    ]
    m = gdock.select(text, top=1)["models"][0]
    expected = sum(w * m[name[2:]] for name, w in weights.items())
    # The run file writes each score with 4 decimals, and `select` reads them
    # back, so the sum of the rounded terms is not the rounded score.
    assert m["score"] == pytest.approx(expected, abs=1e-3)

    default = run(restraints=[("A.933", "B.6"), ("A.936", "B.8")], max_generations=3, seed=1)["output"]
    assert gdock.select(default, top=1)["models"][0]["score"] != m["score"]


def test_run_seed_reproducibility():
    assert run(max_generations=3, seed=99) == run(max_generations=3, seed=99)


def test_run_different_seeds_differ():
    assert run(max_generations=5, seed=1)["output"] != run(max_generations=5, seed=2)["output"]


def test_run_population_size():
    result = run(max_generations=2, population_size=10, seed=1)
    assert result["generationsRun"] >= 1
    # Two generations plus the final evaluation, 10 individuals each.
    assert len(individual_rows(result["output"])) == 30


def test_run_ncores_accepts_parameter():
    assert run(max_generations=2, seed=1, ncores=2)["generationsRun"] >= 1


def test_run_ncores_results_match_single_core():
    r1 = run(max_generations=5, seed=42, ncores=1)
    r2 = run(max_generations=5, seed=42, ncores=2)
    assert r1["output"] == r2["output"]


def test_run_restraints_as_tbl_file(tmp_path):
    # Standard HADDOCK TBL: bidirectional assign blocks so both segids appear as anchors
    # (tbl_to_pairs requires active-active pairs — both residues must appear as anchors).
    tbl_file = tmp_path / "ambig.tbl"
    tbl_file.write_text(
        "assign (resid 1 and segid A) (resid 1 and segid B) 2.0 2.0 0.0\n"
        "assign (resid 1 and segid B) (resid 1 and segid A) 2.0 2.0 0.0\n"
    )
    assert run(restraints=str(tbl_file), max_generations=2, seed=1)["generationsRun"] >= 1


def test_run_restraints_tbl_equals_pairs(tmp_path):
    # A two-way TBL of resid 1 A and resid 1 B gives the same pairs as
    # [("A.1", "B.1")].
    tbl_file = tmp_path / "ambig.tbl"
    tbl_file.write_text(
        "assign (resid 1 and segid A) (resid 1 and segid B) 2.0 2.0 0.0\n"
        "assign (resid 1 and segid B) (resid 1 and segid A) 2.0 2.0 0.0\n"
    )
    r_pairs = run(restraints=[("A.1", "B.1")], max_generations=2, seed=1)
    r_tbl = run(restraints=str(tbl_file), max_generations=2, seed=1)
    assert r_pairs["output"] == r_tbl["output"]


def test_run_invalid_cif_raises():
    with pytest.raises(ValueError):
        gdock.run("not a cif", CIF, ligand_chains=["B"])


def test_run_missing_tbl_file_raises():
    with pytest.raises(ValueError):
        run(restraints="/no/such/file.tbl")


def test_generate_restraints_modes():
    ambig = gdock.generate_restraints(CLOSE, CLOSE, **CHAINS, cutoff=5.0)
    unambig = gdock.generate_restraints(CLOSE, CLOSE, **CHAINS, cutoff=5.0, mode="unambig")
    assert ambig == [("A.2", "B.1")]
    assert unambig == [("A.2", "B.1")]
    assert gdock.generate_restraints(CIF, CIF, **CHAINS, cutoff=5.0) == []


def test_generate_restraints_invalid_mode_raises():
    with pytest.raises(ValueError):
        gdock.generate_restraints(CIF, CIF, **CHAINS, mode="nope")


def test_tbl_to_pairs():
    tbl = (
        "assign (resid 1 and segid A) (resid 1 and segid B) 2.0 2.0 0.0\n"
        "assign (resid 1 and segid B) (resid 1 and segid A) 2.0 2.0 0.0\n"
    )
    assert gdock.tbl_to_pairs(tbl, ["A"], ["B"]) == [("A.1", "B.1")]


def test_contacts_and_cluster_contacts():
    found = gdock.contacts(CLOSE, CLOSE, **CHAINS)
    assert len(found) > 0
    assert gdock.contacts(CIF, CIF, **CHAINS) == []

    clusters = gdock.cluster_contacts([found, found, ["A 9 B 9"]], min_cluster_size=2)
    assert len(clusters) == 1
    assert clusters[0]["members"] == [0, 1]
    assert clusters[0]["size"] == 2


def test_the_type_stub_matches_the_module():
    # Nothing else reads the stub, so a renamed function goes unnoticed there.
    stub = Path(gdock.__file__).with_name("_internal.pyi")
    tree = ast.parse(stub.read_text(encoding="utf-8"))
    declared = {
        node.name: [arg.arg for arg in node.args.args]
        for node in tree.body
        if isinstance(node, ast.FunctionDef)
    }
    actual = {
        name: list(inspect.signature(getattr(gdock, name)).parameters)
        for name in gdock.__all__
    }
    assert declared == actual
