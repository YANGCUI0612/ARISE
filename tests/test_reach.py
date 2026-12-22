"""Gene-site pairs, site inputs and set network (stage 2)."""

import numpy as np
import pandas as pd
import pytest
import torch

from arise import reach
from arise.config import ReachParams


# ------------------------------------------------------------------------------- set network
def numpy_forward(network: reach.SetNetwork, inputs: np.ndarray, segment: np.ndarray, n_genes: int) -> np.ndarray:
    """The forward pass of the set network written out with NumPy."""
    parameter = {name: value.detach().numpy().astype(float) for name, value in network.named_parameters()}
    relu = lambda x: np.maximum(x, 0)
    hidden = relu(inputs @ parameter["encoder.0.weight"].T + parameter["encoder.0.bias"])
    vectors = relu(hidden @ parameter["encoder.2.weight"].T + parameter["encoder.2.bias"])
    weight = np.log1p(np.exp(vectors @ parameter["site_weight.weight"].T + parameter["site_weight.bias"]))
    pooled = np.zeros((n_genes, vectors.shape[1]))
    np.add.at(pooled, segment, weight * vectors)
    head = relu(np.log1p(pooled) @ parameter["head.0.weight"].T + parameter["head.0.bias"])
    return (head @ parameter["head.2.weight"].T + parameter["head.2.bias"])[:, 0]


def test_forward_pass_gives_one_logit_per_gene():
    torch.manual_seed(0)
    network = reach.SetNetwork()
    logits = network(torch.randn(9, 6), torch.tensor([0, 0, 0, 1, 2, 2, 2, 2, 2]), 3)
    assert logits.shape == (3,)
    assert torch.isfinite(logits).all()


def test_forward_pass_equals_the_written_out_formula():
    torch.manual_seed(1)
    network = reach.SetNetwork()
    inputs = torch.randn(12, 6)
    segment = np.array([0, 0, 0, 0, 1, 1, 3, 3, 3, 3, 3, 3])  # gene 2 has no site
    logits = network(inputs, torch.tensor(segment), 4).detach().numpy()
    np.testing.assert_allclose(
        logits, numpy_forward(network, inputs.numpy().astype(float), segment, 4), rtol=1e-5, atol=1e-6
    )


def test_forward_pass_does_not_depend_on_the_order_of_the_sites():
    torch.manual_seed(2)
    network = reach.SetNetwork()
    inputs = torch.randn(10, 6)
    segment = torch.tensor([0, 0, 0, 0, 1, 1, 1, 2, 2, 2])
    order = torch.randperm(10)
    np.testing.assert_allclose(
        network(inputs, segment, 3).detach().numpy(),
        network(inputs[order], segment[order], 3).detach().numpy(),
        rtol=1e-5,
        atol=1e-6,
    )


def test_gene_without_sites_gets_the_logit_of_an_empty_set():
    torch.manual_seed(3)
    network = reach.SetNetwork()
    logits = network(torch.randn(4, 6), torch.tensor([0, 0, 2, 2]), 4)
    empty = network.head(torch.zeros(1, 4)).squeeze()
    assert torch.allclose(logits[1], empty) and torch.allclose(logits[3], empty)


def test_score_of_a_gene_depends_on_its_own_sites_only():
    torch.manual_seed(4)
    network = reach.SetNetwork()
    inputs = torch.randn(8, 6)
    together = network(inputs, torch.tensor([0, 0, 0, 1, 1, 1, 1, 1]), 2)
    alone = network(inputs[:3], torch.tensor([0, 0, 0]), 1)
    assert torch.allclose(together[0], alone[0], atol=1e-6)


def test_default_network_has_122_parameters():
    assert sum(parameter.numel() for parameter in reach.SetNetwork().parameters()) == 122


def test_network_size_follows_the_parameters():
    network = reach.SetNetwork(n_inputs=6, hidden_size=16, site_vector_size=8)
    assert network(torch.randn(5, 6), torch.tensor([0, 0, 1, 1, 1]), 2).shape == (2,)
    assert network.encoder[0].out_features == 16 and network.encoder[2].out_features == 8


# ------------------------------------------------------------------------------- site inputs
def toy_pairs() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "gene": ["A", "A", "A", "B", "B", "C"],
            "site": [0, 1, 2, 1, 3, 4],
            "offset": [-1000, 20000, -600000, 5000, 80000, 0],
            "atac": [5.0, 1.0, 2.0, 1.0, 9.0, 3.0],
            "k27ac": [2.0, 0.5, 1.0, 0.5, 4.0, 1.5],
            "ar": [8.0, 2.0, 3.0, 2.0, 12.0, 4.0],
            "lfc": [-0.36, 0.04, np.nan, -0.01, -5.0, 0.0],
            "dist": [1000, 20000, 600000, 5000, 80000, 0],
        }
    )


def test_site_inputs_have_six_columns_with_the_documented_meaning():
    inputs = reach.site_inputs(toy_pairs(), distance_floor=5000, effect_clip=3.0)
    assert inputs.shape == (6, 6)
    np.testing.assert_allclose(inputs[:, :4].mean(0), 0, atol=1e-12)
    np.testing.assert_allclose(inputs[:, :4].std(0), 1)
    # distances below the floor count as the floor: rows 0, 3 and 5 share the smallest distance input
    assert inputs[0, 0] == inputs[3, 0] == inputs[5, 0] == inputs[:, 0].min()
    # predicted drop: signed square root of minus the log fold change, clipped at 3, in units of its standard deviation
    drop = np.array([0.6, -0.2, 0.0, 0.1, np.sqrt(3.0), 0.0])
    np.testing.assert_allclose(inputs[:, 4], drop / drop.std())
    np.testing.assert_array_equal(inputs[:, 5], [1, 1, 0, 1, 1, 1])


def test_gene_sites_gathers_the_rows_of_a_list_of_genes():
    inputs = np.arange(36, dtype=float).reshape(6, 6)
    data = reach.GeneSites(inputs, gene_number=np.array([0, 0, 0, 1, 1, 3]), n_genes=4)
    rows, segment = data.gather(np.array([3, 0, 2]))
    np.testing.assert_array_equal(rows.numpy()[:, 0], [30, 0, 6, 12])
    assert segment.tolist() == [0, 1, 1, 1]
    rows, segment = data.gather(np.array([2]))
    assert rows.shape == (0, 6) and segment.shape == (0,)


# ------------------------------------------------------------------------------------- pairs
def test_build_pairs_takes_sites_within_the_distance_window():
    genes = pd.DataFrame(
        {"gene": ["A", "B", "C"], "chr": ["chr1", "chr1", "chr2"], "tss": [2_000_000, 5_000_000, 2_000_000]}
    )
    sites = pd.DataFrame(
        {
            "chr": ["chr1", "chr1", "chr1", "chr1", "chr2"],
            "mid": [1_000_000, 1_500_000, 2_999_999, 3_000_000, 2_000_500],
            "atac": [1.0, 2.0, 3.0, 4.0, 5.0],
            "k27ac": [1.5, 2.5, 3.5, 4.5, 5.5],
            "ar": [10.0, 20.0, 30.0, 40.0, 50.0],
        },
        index=pd.Index(range(5), name="site"),
    )
    effects = pd.DataFrame({"site": [1, 4, 4], "gene": ["A", "C", "A"], "lfc": [-0.2, -0.1, 0.3]})
    pairs = reach.build_pairs(genes, sites, effects, max_distance=1_000_000)
    assert list(pairs.columns) == ["gene", "site", "offset", "atac", "k27ac", "ar", "lfc", "dist"]
    # gene A: sites at -1,000,000 (included), -500,000 and +999,999; the site at +1,000,000 is outside
    a = pairs[pairs["gene"] == "A"]
    assert a["site"].tolist() == [1, 2, 0] and a["dist"].tolist() == [500_000, 999_999, 1_000_000]
    assert a["lfc"].tolist()[0] == -0.2 and a["lfc"].isna().tolist() == [False, True, True]
    assert pairs[pairs["gene"] == "B"].empty
    c = pairs[pairs["gene"] == "C"].iloc[0]
    assert (c["site"], c["offset"], c["ar"], c["lfc"]) == (4, 500, 50.0, -0.1)


def write_chunk(directory, first, rows):
    pd.DataFrame(rows, columns=["site", "gene_id", "gene_name", "gene_type", "lfc"]).to_csv(
        directory / f"chunk_{first:05d}.tsv.gz", sep="\t", index=False
    )


def test_read_site_effects_averages_repeated_gene_names_and_drops_other_genes(tmp_path):
    write_chunk(
        tmp_path,
        0,
        [
            (0, "ID1", "A", "protein_coding", -0.2),
            (0, "ID2", "A", "protein_coding", -0.4),
            (0, "ID3", "Z", "lncRNA", 0.1),
            (1, "ID4", "B", "protein_coding", 0.05),
        ],
    )
    effects = reach.read_site_effects(tmp_path, n_sites=2, genes=pd.Series(["A", "B"]))
    assert effects["gene"].tolist() == ["A", "B"] and effects["site"].tolist() == [0, 1]
    np.testing.assert_allclose(effects["lfc"], [-0.3, 0.05])


def test_read_site_effects_reports_sites_without_prediction(tmp_path):
    write_chunk(tmp_path, 0, [(0, "ID1", "A", "protein_coding", -0.2), (1, "ERROR", "timeout", "", np.nan)])
    with pytest.raises(ValueError, match="no AlphaGenome prediction"):
        reach.read_site_effects(tmp_path, n_sites=2, genes=pd.Series(["A"]))


def test_read_site_effects_checks_the_number_of_sites(tmp_path):
    write_chunk(tmp_path, 0, [(0, "ID1", "A", "protein_coding", -0.2)])
    with pytest.raises(ValueError, match="site table has 3"):
        reach.read_site_effects(tmp_path, n_sites=3, genes=pd.Series(["A"]))
    with pytest.raises(FileNotFoundError):
        reach.read_site_effects(tmp_path / "empty", n_sites=1, genes=pd.Series(["A"]))


# ---------------------------------------------------------------------------------- training
def test_reach_scores_separate_genes_with_strong_sites(gene_table):
    rng = np.random.default_rng(0)
    positive = np.zeros(60, bool)
    positive[::10] = True  # one positive gene per chromosome
    rows = []
    for number, gene in enumerate(gene_table["gene"]):
        for site in range(4):
            strong = positive[number] and site < 2
            rows.append(
                {
                    "gene": gene,
                    "site": number * 4 + site,
                    "offset": 0,
                    "atac": rng.uniform(1, 3),
                    "k27ac": rng.uniform(1, 3),
                    "ar": rng.uniform(1, 3),
                    "lfc": -rng.uniform(0.3, 0.6) if strong else rng.normal(0, 0.005),
                    "dist": int(rng.integers(1000, 400_000)),
                }
            )
    params = ReachParams(models_per_fold=3, split_seeds=2, epochs=60, negative_ratio=3, threads=1)
    per_seed = reach.reach_scores(pd.DataFrame(rows), gene_table, positive, params)
    assert per_seed.shape == (60, 2)
    score = per_seed.mean(1)
    assert score.min() >= 0 and score.max() <= 1
    assert score[positive].min() > score[~positive].max()
    np.testing.assert_array_equal(per_seed, reach.reach_scores(pd.DataFrame(rows), gene_table, positive, params))
