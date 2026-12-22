"""Site selection and the perturbation loop (stage 1). The AlphaGenome API is replaced by a stub."""

import threading
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from arise import sites
from arise.config import SitesParams, load_config


def element_table() -> pd.DataFrame:
    """Forty elements on chr1 whose quantiles are easy to follow.

    ATAC 1..40: the 75th percentile is 30.25, so elements 30..39 are accessible.
    AR is 0 except 1, 5, 6, 7, 8 for elements 35..39: the 90th percentile is 1.4.
    Element 39 has no H3K27ac. Elements 36, 37 and 38 have a positive weight.
    """
    table = pd.DataFrame({"chr": "chr1", "s": np.arange(40) * 1000 + 100})
    table["e"] = table["s"] + 200
    table["mid"] = table["s"] + 100
    table["atac"] = np.arange(1.0, 41.0)
    table["k27ac"] = 2.0
    table["ar"] = np.r_[np.zeros(35), [1.0, 5.0, 6.0, 7.0, 8.0]]
    table.loc[39, "k27ac"] = 0.0
    return table


def test_element_weights_follow_the_formula():
    weights = sites.element_weights(element_table(), atac_quantile=0.75, ar_quantile=0.90)
    expected = np.zeros(40)
    expected[36:39] = 2.0 * (np.array([5.0, 6.0, 7.0]) - 1.4)
    np.testing.assert_allclose(weights, expected)


def test_select_sites_keeps_weighted_elements_inside_a_peak():
    peaks = pd.DataFrame(
        {"chr": ["chr1", "chr1", "chr2"], "s": [37_100, 50_000, 36_100], "e": [37_300, 51_000, 36_300]}
    )
    selected = sites.select_sites(element_table(), peaks, ["chr1"])
    assert selected.index.name == "site" and selected.index.tolist() == [0]
    assert selected["s"].tolist() == [37_100]  # elements 36 and 38 have a weight but lie outside every peak
    assert list(selected.columns) == ["chr", "s", "e", "mid", "atac", "k27ac", "ar", "w"]
    np.testing.assert_allclose(selected["w"], [9.2])


def test_select_sites_drops_chromosomes_that_are_not_listed_and_sorts():
    table = pd.concat(
        [element_table().assign(chr="chr2"), element_table().assign(chr="chr10"), element_table().assign(chr="chrUn_x")]
    )
    table = table.reset_index(drop=True)
    peaks = pd.DataFrame({"chr": ["chr2", "chr10", "chrUn_x"], "s": [36_000] * 3, "e": [39_000] * 3})
    selected = sites.select_sites(table, peaks, {"chr2": 10**6, "chr10": 10**6})
    assert selected["chr"].tolist() == ["chr10"] * 3 + ["chr2"] * 3
    assert selected["s"].tolist() == [36_100, 37_100, 38_100] * 2
    assert selected.index.tolist() == [0, 1, 2, 3, 4, 5]


def test_shuffled_copy_keeps_the_bases_and_depends_on_the_site_number():
    sequence = "ACGT" * 30 + "AAAA"
    shuffled = sites.shuffled_copy(sequence, 7)
    assert sorted(shuffled) == sorted(sequence) and shuffled != sequence
    assert shuffled == sites.shuffled_copy(sequence, 7)
    assert shuffled != sites.shuffled_copy(sequence, 8)
    assert sites.shuffled_copy("ACGTTGCA", 0) == "TCGGATAC"


def test_window_start_centers_the_site_and_stays_inside_the_chromosome():
    assert sites.window_start(5_000_000, 10_000_000, 1_048_576) == 5_000_000 - 524_288
    assert sites.window_start(100_000, 10_000_000, 1_048_576) == 0
    assert sites.window_start(9_900_000, 10_000_000, 1_048_576) == 10_000_000 - 1_048_576


class StubScorer:
    """Returns two genes per site; counts the calls; fails for sites listed in ``failing``."""

    def __init__(self, failing=()):
        self.calls = []
        self.failing = set(failing)

    def gene_effects(self, chrom, start, end, position, reference, alternate):
        self.calls.append((chrom, start, end, position, reference, alternate))
        if position in self.failing:
            raise RuntimeError("service unavailable")
        obs = pd.DataFrame(
            {"gene_id": ["ID1", "ID2"], "gene_name": ["A", "B"], "gene_type": ["protein_coding", "lncRNA"]}
        )
        return SimpleNamespace(X=np.array([[-0.2, -0.4, -0.6], [0.1, 0.1, 0.1]]), obs=obs)


@pytest.fixture
def toy_sites():
    genome = {"chr1": "ACGT" * 1000}
    table = pd.DataFrame({"chr": "chr1", "s": [100, 500, 900, 1300, 1700], "e": [140, 540, 940, 1340, 1705]})
    table["mid"] = (table["s"] + table["e"]) // 2
    table.index.name = "site"
    return table, genome, {"chr1": 4000}


def test_perturbation_writes_one_file_per_chunk_and_resumes(tmp_path, toy_sites):
    table, genome, sizes = toy_sites
    params = SitesParams(chunk_size=2, workers=2, window=2000, min_length=20, attempts=1)
    scorer = StubScorer()
    sites.run_perturbation(table, genome, sizes, scorer, tmp_path, params)
    assert sorted(path.name for path in tmp_path.glob("chunk_*")) == [
        "chunk_00000.tsv.gz",
        "chunk_00002.tsv.gz",
        "chunk_00004.tsv.gz",
    ]
    first = pd.read_csv(tmp_path / "chunk_00000.tsv.gz", sep="\t")
    assert list(first.columns) == ["site", "gene_id", "gene_name", "gene_type", "lfc"]
    assert first["site"].tolist() == [0, 0, 1, 1] and first["gene_name"].tolist() == ["A", "B", "A", "B"]
    np.testing.assert_allclose(first["lfc"], [-0.4, 0.1, -0.4, 0.1])  # mean over the tracks
    # site 4 is 8 bp long: recorded as skipped, without a request
    last = pd.read_csv(tmp_path / "chunk_00004.tsv.gz", sep="\t")
    assert last["gene_id"].tolist() == ["SKIP"] and last["lfc"].isna().all()
    assert len(scorer.calls) == 4
    # the request: window centered on the site, 1-based position, shuffled bases of the same length
    chrom, start, end, position, reference, alternate = sorted(scorer.calls)[0]
    assert (chrom, end - start, position) == ("chr1", 2000, 101)
    assert reference == genome["chr1"][100:140] and sorted(alternate) == sorted(reference)
    assert alternate == sites.shuffled_copy(reference, 0)

    (tmp_path / "chunk_00002.tsv.gz").unlink()
    again = StubScorer()
    sites.run_perturbation(table, genome, sizes, again, tmp_path, params)
    assert sorted(call[3] for call in again.calls) == [901, 1301]  # only the missing chunk is computed


def test_failed_requests_are_recorded_as_errors(tmp_path, toy_sites):
    table, genome, sizes = toy_sites
    params = SitesParams(chunk_size=5, workers=1, window=2000, attempts=1)
    sites.run_perturbation(table, genome, sizes, StubScorer(failing=[501]), tmp_path, params)
    chunk = pd.read_csv(tmp_path / "chunk_00000.tsv.gz", sep="\t")
    assert chunk.loc[chunk["site"] == 1, "gene_id"].tolist() == ["ERROR"]
    assert chunk.loc[chunk["site"] == 1, "gene_name"].tolist() == ["service unavailable"]


def test_request_is_repeated_after_a_failure(toy_sites, monkeypatch):
    table, genome, sizes = toy_sites
    pauses = []
    monkeypatch.setattr(sites.time, "sleep", pauses.append)

    class FailsTwice(StubScorer):
        def gene_effects(self, *request):
            if len(self.calls) < 2:
                self.calls.append(request)
                raise RuntimeError("service unavailable")
            return super().gene_effects(*request)

    scorer = FailsTwice()
    reference = sites.site_sequence(genome, table.loc[0])
    rows = sites.perturb_site(0, table.loc[0], reference, sizes, scorer, SitesParams(window=2000, attempts=6))
    assert [row[2] for row in rows] == ["A", "B"] and len(scorer.calls) == 3
    assert pauses == [5, 10]


def test_sequences_with_n_are_skipped(toy_sites):
    table, genome, sizes = toy_sites
    genome = {"chr1": genome["chr1"][:110] + "n" + genome["chr1"][111:]}
    reference = sites.site_sequence(genome, table.loc[0])
    assert reference[10] == "N" and len(reference) == 40
    rows = sites.perturb_site(0, table.loc[0], reference, sizes, StubScorer(), SitesParams(window=2000))
    assert rows[0][1] == "SKIP" and len(rows) == 1


def test_sequences_are_read_in_the_calling_thread(tmp_path, toy_sites):
    table, genome, sizes = toy_sites

    class RecordingGenome(dict):
        threads = set()

        def __getitem__(self, chrom):
            self.threads.add(threading.get_ident())
            return super().__getitem__(chrom)

    params = SitesParams(chunk_size=5, workers=4, window=2000, attempts=1)
    sites.run_perturbation(table, RecordingGenome(genome), sizes, StubScorer(), tmp_path, params)
    assert RecordingGenome.threads == {threading.get_ident()}


def test_stage_needs_the_api_key_only_for_missing_chunks(tmp_path, monkeypatch):
    table = element_table()
    table.to_csv(tmp_path / "elements.tsv", sep="\t", index=False)
    pd.DataFrame({"chr": ["chr1"], "s": [36_000], "e": [39_000]}).to_csv(tmp_path / "peaks.tsv", sep="\t", index=False)
    (tmp_path / "chrom_sizes.tsv").write_text("chr1\t3000000\n")
    (tmp_path / "config.yaml").write_text(
        "inputs:\n  elements: elements.tsv\n  ar_peaks: peaks.tsv\n  chrom_sizes: chrom_sizes.tsv\noutput_dir: out\n"
    )
    cfg = load_config(tmp_path / "config.yaml")
    monkeypatch.delenv(sites.API_KEY_VARIABLE, raising=False)
    with pytest.raises(RuntimeError, match=sites.API_KEY_VARIABLE):
        sites.run(cfg)
    stored = pd.read_csv(cfg.sites_table, sep="\t", index_col=0)
    assert stored["s"].tolist() == [36_100, 37_100, 38_100]

    cfg.alphagenome_dir.mkdir()
    (cfg.alphagenome_dir / "chunk_00000.tsv.gz").write_bytes(b"")
    sites.run(cfg)  # every chunk is present: no request, no key

    table.loc[35, "ar"] = 9.0  # the AR threshold rises to 5.1 and element 36 drops out: another set of sites
    table.to_csv(tmp_path / "elements.tsv", sep="\t", index=False)
    with pytest.raises(ValueError, match="different set of sites"):
        sites.run(cfg)
