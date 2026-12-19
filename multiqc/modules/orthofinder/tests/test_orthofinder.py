"""Parser edge cases for the OrthoFinder module that the test-data run does not exercise."""

from multiqc.modules.orthofinder.orthofinder import MultiqcModule


def _loaded(path):
    """Mimic the dict find_log_files yields, so parsers can be tested directly."""
    return {"f": path.read_text(), "fn": path.name, "root": str(path.parent), "s_name": path.stem}


class TestParsePerSpecies:
    def test_a_metric_label_below_the_blank_line_is_not_read(self, tmp_path):
        """Parsing stops at the blank line, not merely on unrecognised labels.

        The real distribution block happens to use labels no metric shares, so a
        parser that only filtered by label would look correct on real files while
        still being wrong. This pins the stop itself.
        """
        m = MultiqcModule.__new__(MultiqcModule)
        path = tmp_path / "Statistics_PerSpecies.tsv"
        path.write_text("\tsp_a\nNumber of genes\t10\n\nNumber of genes\t999\n")
        assert m._parse_per_species(_loaded(path)) == {"sp_a": {"genes": 10}}

    def test_crlf_line_endings_are_handled(self, tmp_path):
        """OrthoFinder output is CRLF in the wild, and a stray \\r must not survive."""
        m = MultiqcModule.__new__(MultiqcModule)
        path = tmp_path / "Statistics_PerSpecies.tsv"
        path.write_bytes(
            b"\tsp_a\tsp_b\r\nNumber of genes\t10\t20\r\n\r\nNumber of genes per-species in orthogroup\r\n'0\t1\t2\r\n"
        )
        parsed = m._parse_per_species(_loaded(path))
        assert parsed == {"sp_a": {"genes": 10}, "sp_b": {"genes": 20}}


class TestParseOverall:
    def test_a_metric_label_below_the_blank_line_is_not_read(self, tmp_path):
        """As above: pin the stop at the blank line, not the label allowlist."""
        m = MultiqcModule.__new__(MultiqcModule)
        path = tmp_path / "Statistics_Overall.tsv"
        path.write_text("Number of species\t3\n\nNumber of species\t999\n")
        assert m._parse_overall(_loaded(path)) == {"species": 3}


class TestRunName:
    def test_named_after_the_run_dir_not_the_stats_dir(self, tmp_path):
        """Every run has a Comparative_Genomics_Statistics dir, so it names nothing."""
        m = MultiqcModule.__new__(MultiqcModule)
        m.clean_s_name = lambda name, f: name
        stats = tmp_path / "Results_Jan01" / "Comparative_Genomics_Statistics"
        stats.mkdir(parents=True)
        path = stats / "Statistics_Overall.tsv"
        path.write_text("Number of species\t3\n")
        assert m._run_name(_loaded(path)) == "Results_Jan01"

    def test_relative_root_resolves_against_cwd(self, tmp_path, monkeypatch):
        """`multiqc .` from inside the run dir hands the module a relative root.

        Without resolving it, the stats dir has no parent to fall back on and every
        run collapses to the same name.
        """
        m = MultiqcModule.__new__(MultiqcModule)
        m.clean_s_name = lambda name, f: name
        run_dir = tmp_path / "Results_Feb02"
        stats = run_dir / "Comparative_Genomics_Statistics"
        stats.mkdir(parents=True)
        (stats / "Statistics_Overall.tsv").write_text("Number of species\t3\n")
        monkeypatch.chdir(run_dir)
        f = {"f": "", "fn": "Statistics_Overall.tsv", "root": "Comparative_Genomics_Statistics", "s_name": "x"}
        assert m._run_name(f) == "Results_Feb02"

    def test_other_directories_are_used_as_is(self, tmp_path):
        m = MultiqcModule.__new__(MultiqcModule)
        m.clean_s_name = lambda name, f: name
        other = tmp_path / "my_run"
        other.mkdir()
        path = other / "Statistics_Overall.tsv"
        path.write_text("Number of species\t3\n")
        assert m._run_name(_loaded(path)) == "my_run"
