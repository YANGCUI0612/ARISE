"""Validation of the input tables and of the config file."""

import numpy as np
import pandas as pd
import pytest

from arise import integrate, io, reach, relevance, response
from arise.config import INPUT_KEYS, Config, IntegrationParams, ReachParams, load_config


def write(path, table, **kwargs):
    table.to_csv(path, sep="\t", index=False, **kwargs)
    return path


# ------------------------------------------------------------------------------ input tables
def test_gene_table_is_read_in_its_own_order(tmp_path, gene_table):
    shuffled = gene_table.sample(frac=1, random_state=0)
    genes = io.read_genes(write(tmp_path / "genes.tsv", shuffled))
    assert genes["gene"].tolist() == shuffled["gene"].tolist()


def test_gene_table_needs_its_four_columns(tmp_path, gene_table):
    with pytest.raises(ValueError, match="missing column.*tss, mean_expr"):
        io.read_genes(write(tmp_path / "genes.tsv", gene_table[["gene", "chr"]]))


def test_gene_table_rejects_duplicated_symbols(tmp_path, gene_table):
    gene_table.loc[5, "gene"] = "G00"
    with pytest.raises(ValueError, match="duplicated gene symbol.*G00"):
        io.read_genes(write(tmp_path / "genes.tsv", gene_table))


def test_gene_table_rejects_missing_values(tmp_path, gene_table):
    gene_table.loc[3, "mean_expr"] = np.nan
    with pytest.raises(ValueError, match="missing values in column.*mean_expr"):
        io.read_genes(write(tmp_path / "genes.tsv", gene_table))


def test_gene_table_rejects_text_in_numeric_columns(tmp_path, gene_table):
    gene_table["tss"] = gene_table["tss"].astype(str) + "bp"
    with pytest.raises(ValueError, match="must be numeric"):
        io.read_genes(write(tmp_path / "genes.tsv", gene_table))


def test_positives_are_matched_to_the_gene_table(tmp_path, gene_table):
    path = tmp_path / "positives.txt"
    path.write_text("# a gene set\nG03\n\nG17\nNOT_IN_TABLE\n")
    positive = io.read_positives(path, gene_table["gene"])
    assert positive.dtype == bool and np.where(positive)[0].tolist() == [3, 17]


def test_positives_outside_the_gene_table_are_an_error(tmp_path, gene_table):
    path = tmp_path / "positives.txt"
    path.write_text("X1\nX2\n")
    with pytest.raises(ValueError, match="none of its 2 genes"):
        io.read_positives(path, gene_table["gene"])


def test_element_table_needs_signal_columns(tmp_path):
    table = pd.DataFrame({"chr": ["chr1"], "s": [1], "e": [2], "mid": [1], "atac": [1.0]})
    with pytest.raises(ValueError, match="missing column.*k27ac, ar"):
        io.read_elements(write(tmp_path / "elements.tsv", table))


def test_element_table_keeps_the_seven_columns_in_order(tmp_path):
    table = pd.DataFrame(
        {
            "id": ["E1"],
            "ar": [3.0],
            "chr": ["chr1"],
            "s": [100],
            "e": [300],
            "mid": [200],
            "atac": [1.0],
            "k27ac": [2.0],
        }
    )
    assert list(io.read_elements(write(tmp_path / "elements.tsv", table)).columns) == [
        "chr",
        "s",
        "e",
        "mid",
        "atac",
        "k27ac",
        "ar",
    ]


def test_peak_table_needs_coordinates(tmp_path):
    with pytest.raises(ValueError, match="missing column.*e"):
        io.read_peaks(write(tmp_path / "peaks.tsv", pd.DataFrame({"chr": ["chr1"], "s": [1]})))


def test_chromosome_sizes_leave_out_names_with_underscore(tmp_path):
    path = tmp_path / "chrom.sizes"
    path.write_text("chr1\t248956422\nchr1_KI270706v1_random\t175055\nchrX\t156040895\nchrUn_GL000195v1\t182896\n")
    assert io.read_chrom_sizes(path) == {"chr1": 248956422, "chrX": 156040895}


def test_chromosome_sizes_with_a_header_are_an_error(tmp_path):
    path = tmp_path / "chrom.sizes"
    path.write_text("chrom\tsize\nchr1\t1000\n")
    with pytest.raises(ValueError, match="without header"):
        io.read_chrom_sizes(path)


def test_scores_must_cover_the_gene_table(tmp_path, gene_table):
    scores = pd.DataFrame({"gene": gene_table["gene"][:50], "p_reach": np.linspace(0, 1, 50)})
    with pytest.raises(ValueError, match="lacks 10 gene"):
        io.read_scores(write(tmp_path / "reach_scores.tsv", scores), gene_table["gene"])


def test_scores_are_returned_in_gene_table_order(tmp_path, gene_table):
    scores = pd.DataFrame({"gene": gene_table["gene"], "p_reach": np.arange(60.0)}).sample(frac=1, random_state=1)
    table = io.read_scores(write(tmp_path / "reach_scores.tsv", scores), gene_table["gene"])
    assert table["p_reach"].tolist() == list(np.arange(60.0))


def test_sample_table_needs_the_clinical_columns(tmp_path):
    table = pd.DataFrame({"SAMPLE_ID": ["S1"], "PATIENT_ID": ["P1"], "TISSUE_SITE": ["Bone"]})
    with pytest.raises(ValueError, match="PATHOLOGY_CLASSIFICATION, NEPC_POLYA_SCORE"):
        relevance.read_samples(write(tmp_path / "samples.txt", table))


def test_expression_matrix_needs_the_symbol_column(tmp_path):
    with pytest.raises(ValueError, match="Hugo_Symbol"):
        relevance.read_expression(write(tmp_path / "expression.txt", pd.DataFrame({"gene": ["A"], "S1": [1.0]})))


# -------------------------------------------------------------------------- stage-level checks
def stage_config(tmp_path, gene_table, **inputs) -> Config:
    write(tmp_path / "genes.tsv", gene_table)
    (tmp_path / "positives.txt").write_text("G00\nG10\nG20\nG30\nG40\nG50\n")
    lines = ["inputs:", "  genes: genes.tsv", "  positives: positives.txt"]
    lines += [f"  {key}: {value}" for key, value in inputs.items()]
    (tmp_path / "config.yaml").write_text("\n".join(lines + ["output_dir: out"]) + "\n")
    return load_config(tmp_path / "config.yaml")


def test_relevance_rejects_the_regulator_in_the_gene_table(tmp_path, gene_table):
    gene_table.loc[0, "gene"] = "AR"
    cfg = stage_config(tmp_path, gene_table, tumor_expression="e.txt", tumor_samples="s.txt")
    with pytest.raises(ValueError, match="contains the regulator AR"):
        relevance.run(cfg)


def test_relevance_reports_genes_absent_from_the_expression_matrix(tmp_path, gene_table):
    cfg = stage_config(tmp_path, gene_table, tumor_expression="e.txt", tumor_samples="s.txt")
    (tmp_path / "e.txt").write_text("Hugo_Symbol\tS1\tS2\nAR\t1\t2\nG00\t3\t4\n")
    (tmp_path / "s.txt").write_text(
        "SAMPLE_ID\tPATIENT_ID\tTISSUE_SITE\tPATHOLOGY_CLASSIFICATION\tNEPC_POLYA_SCORE\n"
        "S1\tP1\tBone\tAdenocarcinoma\t0.1\n"
    )
    with pytest.raises(ValueError, match="59 gene.*absent from the expression matrix"):
        relevance.run(cfg)


def test_response_rejects_repeated_symbols_in_the_contrast_table(tmp_path, gene_table):
    cfg = stage_config(tmp_path, gene_table, contrasts="contrasts.tsv")
    (tmp_path / "contrasts.tsv").write_text("feature_id\tS1__LNCaP\tS2__VCaP\nG00\t1\t1\nG00\t2\t2\n")
    with pytest.raises(ValueError, match="must be unique"):
        response.run(cfg)


def test_stages_name_the_missing_input(tmp_path, gene_table):
    cfg = stage_config(tmp_path, gene_table)
    with pytest.raises(KeyError, match="inputs: contrasts"):
        response.run(cfg)
    with pytest.raises(FileNotFoundError, match="Run stage 1 first"):
        reach.run(cfg)
    with pytest.raises(FileNotFoundError, match="Run the stage that writes it first"):
        integrate.run(cfg)


def test_missing_input_file_is_reported_with_its_path(tmp_path, gene_table):
    cfg = stage_config(tmp_path, gene_table, contrasts="not_there.tsv")
    with pytest.raises(FileNotFoundError, match="not_there.tsv"):
        cfg.input("contrasts")


# ------------------------------------------------------------------------------- config file
def test_example_config_lists_the_defaults(repo):
    cfg = load_config(repo / "config" / "example.yaml")
    assert cfg.reach == ReachParams() and cfg.integration == IntegrationParams()
    reference = Config(inputs={}, output_dir=cfg.output_dir, alphagenome_dir=cfg.alphagenome_dir)
    for section in ("sites", "reach", "response", "relevance", "integration"):
        assert getattr(cfg, section) == getattr(reference, section), section
    assert set(cfg.inputs) == set(INPUT_KEYS)


def test_paper_config_lists_the_defaults(repo):
    cfg = load_config(repo / "config" / "paper.yaml")
    reference = Config(inputs={}, output_dir=cfg.output_dir, alphagenome_dir=cfg.alphagenome_dir)
    for section in ("sites", "reach", "response", "relevance", "integration"):
        assert getattr(cfg, section) == getattr(reference, section), section
    assert set(cfg.inputs) == set(INPUT_KEYS)


def test_defaults_are_the_settings_of_the_paper():
    cfg = Config(inputs={}, output_dir=None, alphagenome_dir=None)
    assert (cfg.sites.atac_quantile, cfg.sites.ar_quantile, cfg.sites.window, cfg.sites.chunk_size) == (
        0.75,
        0.90,
        2**20,
        500,
    )
    assert (cfg.reach.epochs, cfg.reach.weight_decay, cfg.reach.hidden_size, cfg.reach.site_vector_size) == (
        60,
        0.01,
        8,
        4,
    )
    assert (cfg.reach.models_per_fold, cfg.reach.n_folds, cfg.reach.split_seeds, cfg.reach.negative_ratio) == (
        100,
        5,
        5,
        10,
    )
    assert (cfg.response.models_per_fold, cfg.response.hidden_layers, cfg.response.alpha, cfg.response.max_iter) == (
        20,
        [8, 8],
        0.01,
        500,
    )
    assert cfg.response.groups == {"lncap": ["LNCaP", "C4-2"], "vcap": ["VCaP"]}
    assert (cfg.relevance.regulator, cfg.relevance.max_nepc_score) == ("AR", 0.4)
    assert cfg.relevance.site_levels == ["Bone", "LN", "Liver", "Prostate"]
    assert (
        cfg.integration.n_strata,
        cfg.integration.n_permutations,
        cfg.integration.seed,
        cfg.integration.fdr_threshold,
    ) == (10, 1000, 0, 0.05)


def test_paths_are_relative_to_the_config_file(tmp_path):
    (tmp_path / "sub").mkdir()
    (tmp_path / "sub" / "run.yaml").write_text("inputs:\n  genes: ../data/genes.tsv\noutput_dir: results\n")
    cfg = load_config(tmp_path / "sub" / "run.yaml")
    assert cfg.inputs["genes"] == (tmp_path / "data" / "genes.tsv").resolve()
    assert cfg.output_dir == (tmp_path / "sub" / "results").resolve()
    assert cfg.alphagenome_dir == cfg.output_dir / "alphagenome"
    assert cfg.ranking == cfg.output_dir / "arise_ranking.tsv"


def test_parameters_are_read_with_their_type(tmp_path):
    (tmp_path / "run.yaml").write_text(
        "output_dir: out\nalphagenome_dir: stored\n"
        "reach:\n  weight_decay: 1e-3\n  epochs: 30\n"
        "response:\n  groups:\n    one: [A]\n    two: [B, C]\n  hidden_layers: [4]\n"
        "relevance:\n  site_levels: [Bone]\n"
    )
    cfg = load_config(tmp_path / "run.yaml")
    assert cfg.reach.weight_decay == 0.001 and cfg.reach.epochs == 30 and cfg.reach.hidden_size == 8
    assert cfg.response.groups == {"one": ["A"], "two": ["B", "C"]} and cfg.response.hidden_layers == [4]
    assert cfg.relevance.site_levels == ["Bone"]
    assert cfg.alphagenome_dir == (tmp_path / "stored").resolve()


@pytest.mark.parametrize(
    "text, message",
    [
        ("output_dir: out\nreach:\n  epoch: 10\n", "Unknown parameter 'reach: epoch'"),
        ("output_dir: out\nreach:\n  epochs: many\n", "cannot read the value"),
        ("output_dir: out\nreach:\n  epochs: 2.5\n", "cannot read the value"),
        ("output_dir: out\nintegrate:\n  seed: 1\n", "Unknown entries"),
        ("output_dir: out\ninputs:\n  gene_table: genes.tsv\n", "Unknown entries under 'inputs'"),
        ("inputs:\n  genes: genes.tsv\n", "'output_dir' is required"),
    ],
)
def test_config_errors_name_the_entry(tmp_path, text, message):
    (tmp_path / "run.yaml").write_text(text)
    with pytest.raises(ValueError, match=message):
        load_config(tmp_path / "run.yaml")
