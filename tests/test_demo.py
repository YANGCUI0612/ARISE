"""The demo as a smoke test: all five stages on the toy dataset, compared with the expected output."""

import importlib.util

import numpy as np
import pandas as pd
import pytest
import yaml

from arise import __version__, cli

RANKING_COLUMNS = [
    "pct_reach",
    "pct_response",
    "pct_relevance",
    "score",
    "FDR",
    "rank",
    "p_reach",
    "p_response",
    "relevance_t",
    "positive",
    "selected",
]


@pytest.fixture(scope="module")
def demo_run(repo, tmp_path_factory):
    """Run ``arise run`` with the demo config, writing the results to a temporary directory."""
    demo = repo / "demo"
    work = tmp_path_factory.mktemp("demo")
    config = yaml.safe_load((demo / "config.yaml").read_text())
    config["inputs"] = {key: str(demo / value) for key, value in config["inputs"].items()}
    config["alphagenome_dir"] = str(demo / config["alphagenome_dir"])
    config["output_dir"] = str(work / "results")
    (work / "config.yaml").write_text(yaml.safe_dump(config))
    assert cli.main(["run", "--config", str(work / "config.yaml")]) == 0
    return work / "results"


def test_demo_writes_the_outputs_of_every_stage(demo_run):
    written = sorted(path.name for path in demo_run.iterdir())
    assert written == [
        "arise_ranking.tsv",
        "reach_pairs.tsv.gz",
        "reach_scores.tsv",
        "relevance.tsv",
        "response_features.tsv",
        "response_scores.tsv",
        "sites.tsv",
    ]


def test_demo_ranking_has_the_documented_format(demo_run, repo):
    ranking = pd.read_csv(demo_run / "arise_ranking.tsv", sep="\t")
    genes = pd.read_csv(repo / "demo" / "data" / "genes.tsv", sep="\t")
    assert list(ranking.columns) == ["gene", *RANKING_COLUMNS]
    assert sorted(ranking["gene"]) == sorted(genes["gene"])
    assert ranking["rank"].tolist() == list(range(1, len(genes) + 1))
    assert ranking["score"].is_monotonic_decreasing and ranking["FDR"].is_monotonic_increasing
    assert ranking["FDR"].between(0, 1).all()
    assert (ranking["selected"] == (ranking["FDR"] < 0.05)).all()
    np.testing.assert_allclose(
        ranking["score"], ranking["pct_reach"] * ranking["pct_response"] * ranking["pct_relevance"], rtol=5e-4
    )


def test_demo_ranking_agrees_with_the_expected_output(demo_run, repo):
    ranking = pd.read_csv(demo_run / "arise_ranking.tsv", sep="\t", index_col=0)
    expected = pd.read_csv(repo / "demo" / "expected" / "arise_ranking.tsv", sep="\t", index_col=0)
    assert ranking["score"].corr(expected["score"].reindex(ranking.index), method="spearman") > 0.99
    np.testing.assert_allclose(ranking["relevance_t"], expected["relevance_t"].reindex(ranking.index), rtol=1e-4)
    selected, expected_selected = set(ranking.index[ranking["selected"]]), set(expected.index[expected["selected"]])
    assert len(selected & expected_selected) >= 0.9 * len(expected_selected)
    assert len(selected) <= 1.1 * len(expected_selected)


def test_demo_recovers_the_planted_targets(demo_run, repo):
    ranking = pd.read_csv(demo_run / "arise_ranking.tsv", sep="\t", index_col=0)
    lines = (repo / "demo" / "data" / "planted_targets.txt").read_text().split("\n")
    planted = [line for line in lines if line and not line.startswith("#")]
    assert len(planted) == 15 and not ranking.loc[planted, "positive"].any()
    assert ranking.loc[planted, "selected"].mean() >= 0.8
    assert ranking.loc[ranking["positive"], "selected"].mean() >= 0.8


def read_toy_file(path):
    """Tables as data frames, gene lists and chromosome sizes as text."""
    if path.name in ("positives.txt", "planted_targets.txt", "chrom_sizes.tsv"):
        return path.read_text()
    return pd.read_csv(path, sep="\t", comment="#" if path.name == "tumor_samples.txt" else None)


def test_toy_data_are_reproduced_by_the_generator(repo, tmp_path):
    spec = importlib.util.spec_from_file_location("make_toy_data", repo / "demo" / "make_toy_data.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.simulate(tmp_path)
    stored = repo / "demo" / "data"
    names = sorted(
        str(path.relative_to(stored)) for path in stored.rglob("*") if path.is_file() and path.name != ".DS_Store"
    )
    assert names == sorted(str(path.relative_to(tmp_path)) for path in tmp_path.rglob("*") if path.is_file())
    for name in names:
        old, new = read_toy_file(stored / name), read_toy_file(tmp_path / name)
        if isinstance(old, str):
            assert new == old, name
        else:
            pd.testing.assert_frame_equal(new, old, rtol=1e-9, obj=name)


def test_command_line_lists_one_command_per_stage(capsys):
    with pytest.raises(SystemExit) as stop:
        cli.main(["--version"])
    assert stop.value.code == 0 and capsys.readouterr().out.strip() == f"arise {__version__}"
    with pytest.raises(SystemExit):
        cli.main(["--help"])
    listed = capsys.readouterr().out
    assert all(command in listed for command in ("sites", "reach", "response", "relevance", "integrate", "run"))
    assert [name for name, _, _ in cli.STAGES] == ["sites", "reach", "response", "relevance", "integrate"]
