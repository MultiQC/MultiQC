import json
import logging
from pathlib import Path

from multiqc.base_module import BaseMultiqcModule, ModuleNoSamplesFound
from multiqc.plots import linegraph

log = logging.getLogger(__name__)


class MultiqcModule(BaseMultiqcModule):
    """
    The module reads the `dmgprof.json` files of DamageProfiler, and the `damageprofiler-rs.json`
    files that the `profile` command of
    [damageprofiler-rs](https://github.com/apeltzer/damageprofiler-rs), a Rust rewrite of
    DamageProfiler, writes. Both are shown in the same plots and columns.

    For damageprofiler-rs, the numbers are those of all reads, without the groups of `--by`. At the
    3' end, the substitution shown is the one that damage causes in the kind of library given with
    `--library`: G>A for double-stranded and C>T for single-stranded libraries. Samples are named
    after the input file, or after the output folder if the input was standard input.
    """

    def __init__(self):
        super().__init__(
            name="DamageProfiler",
            anchor="damageprofiler",
            href="https://github.com/Integrative-Transcriptomics/DamageProfiler",
            info="DNA damage pattern retrieval for ancient DNA analysis",
            doi="10.1093/bioinformatics/btab190",
            license="GNU General Public License v3.0",
            license_url="https://github.com/Integrative-Transcriptomics/DamageProfiler/blob/master/LICENSE",
        )

        # Init empty dictionaries
        self.threepGtoAfreq_data = {}
        self.threepCtoTfreq_data = {}  # Single-stranded libraries, damageprofiler-rs only
        self.fivepCtoTfreq_data = {}
        self.lgdist_fw_data = {}
        self.lgdist_rv_data = {}
        self.summary_metrics_data = {}

        # Find and load JSON file
        for f in self.find_log_files("damageprofiler", filehandles=True):
            self.parseJSON(f)

        # Filter to strip out ignored sample names
        self.threepGtoAfreq_data = self.ignore_samples(self.threepGtoAfreq_data)
        self.threepCtoTfreq_data = self.ignore_samples(self.threepCtoTfreq_data)
        self.fivepCtoTfreq_data = self.ignore_samples(self.fivepCtoTfreq_data)
        self.lgdist_fw_data = self.ignore_samples(self.lgdist_fw_data)
        self.lgdist_rv_data = self.ignore_samples(self.lgdist_rv_data)
        self.summary_metrics_data = self.ignore_samples(self.summary_metrics_data)

        if len(self.summary_metrics_data) == 0:
            raise ModuleNoSamplesFound

        # Write parsed report data to a file
        self.write_data_file(self.summary_metrics_data, "multiqc_damageprofiler_metrics")

        # Basic Stats Table, use generic function to add data to general table
        self.dmgprof_misinc_stats(self.threepGtoAfreq_data, "3 Prime", "G>A")
        if len(self.threepCtoTfreq_data) > 0:
            self.dmgprof_misinc_stats(self.threepCtoTfreq_data, "3 Prime", "C>T")
        self.dmgprof_misinc_stats(self.fivepCtoTfreq_data, "5 Prime", "C>T")
        self.add_summary_metrics(self.summary_metrics_data)

        # Add plots
        if len(self.threepGtoAfreq_data) > 0:
            self.add_section(
                name="3P misincorporation plot",
                description="3' misincorporation plot for G>A substitutions",
                helptext="""
                This plot shows the frequency of G>A substitutions at the 3' read ends. Typically, one would observe high substitution percentages for ancient DNA, whereas modern DNA does not show these in higher extents.
                """,
                plot=self.threeprime_plot(),
            )
        if len(self.threepCtoTfreq_data) > 0:
            self.add_section(
                name="3P misincorporation plot (single-stranded libraries)",
                anchor="damageprofiler-threeprime-c-to-t",
                description="3' misincorporation plot for C>T substitutions in single-stranded libraries",
                helptext="""
                This plot shows the frequency of C>T substitutions at the 3' read ends. In single-stranded libraries, ancient DNA damage shows as C>T at both ends, whereas in double-stranded libraries it shows as G>A at the 3' end. Typically, one would observe high substitution percentages for ancient DNA, whereas modern DNA does not show these in higher extents.
                """,
                plot=self.threeprime_c_to_t_plot(),
            )
        if len(self.fivepCtoTfreq_data) > 0:
            self.add_section(
                name="5P misincorporation plot",
                description="5' misincorporation plot for C>T substitutions",
                helptext="""
                This plot shows the frequency of C>T substitutions at the 5' read ends. Typically, one would observe high substitution percentages for ancient DNA, whereas modern DNA does not show these in higher extents.
                """,
                plot=self.fiveprime_plot(),
            )
        if len(self.lgdist_fw_data) > 0 and len(self.lgdist_rv_data) > 0:
            self.add_section(
                name="Forward read length distribution",
                description="Read length distribution for forward strand (+) reads.",
                helptext="""
                This plot shows the read length distribution of the forward reads in the investigated sample. Reads below lengths of 30bp are typically filtered, so the plot doesn't show these in many cases. A shifted distribution of read lengths towards smaller read lengths (e.g around 30-50bp) is also an indicator of ancient DNA.
                """,
                plot=self.lgdistplot(self.lgdist_fw_data, "Forward"),
            )
            self.add_section(
                name="Reverse read length distribution",
                description="Read length distribution for reverse strand (-) reads.",
                helptext="""
                This plot shows the read length distribution of the reverse reads in the investigated sample. Reads below lengths of 30bp are typically filtered, so the plot doesn't show these in many cases. A shifted distribution of read lengths towards smaller read lengths (e.g around 30-50bp) is also an indicator of ancient DNA.
                """,
                plot=self.lgdistplot(self.lgdist_rv_data, "Reverse"),
            )

    # Parse our nice little JSON file
    def parseJSON(self, f):
        """Parse the JSON output from DamageProfiler and save the summary statistics"""
        try:
            parsed_json = json.load(f["f"])
        except Exception as e:
            log.warning(f"Could not parse DamageProfiler JSON: '{f['fn']}': {e}")
            return

        if parsed_json.get("tool_name") == "damageprofiler-rs":
            self.parse_damageprofiler_rs(f, parsed_json)
            return

        # Get sample name from JSON first
        s_name = self.clean_s_name(parsed_json["metadata"]["sample_name"], f)
        self.add_data_source(f, s_name)

        # Add version info
        version = parsed_json["metadata"]["version"]
        self.add_software_version(version, s_name)

        # Add 3' G to A data
        self.threepGtoAfreq_data[s_name] = parsed_json["dmg_3p"]

        # Add 5' C to T data
        self.fivepCtoTfreq_data[s_name] = parsed_json["dmg_5p"]

        # Add lendist forward
        self.lgdist_fw_data[s_name] = parsed_json["lendist_fw"]

        # Add lendist reverse
        self.lgdist_rv_data[s_name] = parsed_json["lendist_rv"]

        # Add summary metrics
        self.summary_metrics_data[s_name] = parsed_json["summary_stats"]

    def parse_damageprofiler_rs(self, f, parsed_json):
        """Save the numbers of all reads from the JSON summary of damageprofiler-rs `profile`"""
        format_version = parsed_json["format_version"]
        if format_version.split(".")[0] != "1":
            log.warning(f"Skipping '{f['fn']}': unsupported damageprofiler-rs format version {format_version}")
            return

        input_name = parsed_json["input"]
        if input_name == "-":
            input_name = Path(f["root"]).resolve().name
        s_name = self.clean_s_name(Path(input_name).name, f)
        self.add_data_source(f, s_name)
        self.add_software_version(
            parsed_json["tool_version"],
            s_name,
            software_name="damageprofiler-rs",
            license="GNU General Public License v3.0 or later",
            license_url="https://github.com/apeltzer/damageprofiler-rs/blob/main/LICENSE",
            doi=[],
        )

        # The first stratum is always all reads, the others are the groups of --by
        all_reads = parsed_json["strata"][0]
        self.fivepCtoTfreq_data[s_name] = all_reads["damage"]["5p"]["C>T"]
        substitution = all_reads["deamination"]["3p"]["substitution"]
        threep_data = self.threepCtoTfreq_data if substitution == "C>T" else self.threepGtoAfreq_data
        threep_data[s_name] = all_reads["damage"]["3p"][substitution]
        self.lgdist_fw_data[s_name] = dict(all_reads["lengths"]["+"])
        self.lgdist_rv_data[s_name] = dict(all_reads["lengths"]["-"])

        # Null if no read was counted
        length = all_reads["length"]
        self.summary_metrics_data[s_name] = (
            {"std": length["std_dev"], "median": length["median"], "mean_readlength": length["mean"]} if length else {}
        )

    #### Tables from here on

    def dmgprof_misinc_stats(self, dict_to_plot, readend, substitution):
        """Take the parsed stats from the DamageProfiler and add it to the
        basic stats table at the top of the report"""

        headers = {
            f"{readend}1": {
                "rid": f"misinc-stats-1st-{readend}-{substitution}",
                "title": f"{readend} {substitution} 1st base",
                "description": f"{readend} 1st base substitution frequency for {substitution}",
                "max": 100,
                "min": 0,
                "suffix": "%",
                "scale": "YlGnBu",
                "modify": lambda x: x * 100.0,
            },
            f"{readend}2": {
                "rid": f"misinc-stats-2nd-{readend}-{substitution}",
                "title": f"{readend} {substitution} 2nd base",
                "description": f"{readend} 2nd base substitution frequency for {substitution}",
                "max": 100,
                "min": 0,
                "suffix": "%",
                "scale": "BuGn",
                "hidden": True,
                "modify": lambda x: x * 100.0,
            },
        }

        # Create new small subset dictionary for entries (we need just the first two data (k,v) pairs from each report)
        # Only the first two parts are informative from both 3' and 5' ends of reads (1st, 2nd base damage pattern)
        dict_to_add = {}

        for key in dict_to_plot:
            tmp = dict_to_plot[key]
            pos = [readend + "1", readend + "2"]
            strlist = tmp[:2]
            tuples = list(zip(pos, strlist))
            data = dict(tuples)
            # Extract first two elements from list
            dict_to_add[key] = data

        self.general_stats_addcols(dict_to_add, headers)

    def add_summary_metrics(self, dict_to_plot):
        """Take the parsed stats from the DamageProfiler and add it to the
        basic stats table at the top of the report"""

        headers = {
            "std": {
                "title": "Read length std. dev.",
                "description": "Read length std. dev.",
                "suffix": "bp",
                "scale": "PuBu",
                "format": "{:,.2f}",
                "shared_key": "read_length",
                "hidden": True,
            },
            "median": {
                "title": "Median read length",
                "description": "Median read length",
                "suffix": "bp",
                "scale": "YlGnBu",
                "format": "{:,.2f}",
                "shared_key": "read_length",
            },
            "mean_readlength": {
                "title": "Mean read length",
                "description": "Mean read length",
                "suffix": "bp",
                "scale": "PuBuGn",
                "format": "{:,.2f}",
                "shared_key": "read_length",
                "hidden": True,
            },
        }

        self.general_stats_addcols(dict_to_plot, headers)

    #### Plotting from here on
    # Nice Linegraph plot for lgdist data

    def lgdistplot(self, dict_to_use, orientation):
        """Generate a read length distribution plot"""

        data = {}
        for s_name in dict_to_use:
            try:
                data[s_name] = {int(d): int(dict_to_use[s_name][d]) for d in dict_to_use[s_name]}
            except KeyError:
                pass
        if len(data) == 0:
            log.debug("No valid data for forward read lgdist input!")
            return None

        config = {
            "id": f"length-distribution-{orientation}",
            "title": f"DamageProfiler: Read length distribution - {orientation} ",
            "ylab": "Number of reads",
            "xlab": "Readlength (bp)",
            "x_decimals": False,
            "tt_label": "{point.y} reads of length {point.x} bp",
            "ysuffix": " reads",
            "ymin": 0,
            "xmin": 0,
        }
        return linegraph.plot(data, config)

    @staticmethod
    def misinc_percentages(frequencies):
        """Get percentages by position. damageprofiler-rs has null where no read had the reference base."""
        return {
            s_name: {pos: freq * 100.0 for pos, freq in zip(range(1, len(values)), values) if freq is not None}
            for s_name, values in frequencies.items()
        }

    # Linegraph plot for 3pGtoA
    def threeprime_plot(self):
        """Generate a 3' G>A linegraph plot"""

        config = {
            "id": "threeprime_misinc_plot",
            "title": "DamageProfiler: 3' G>A misincorporation plot",
            "ylab": "% G to A substituted",
            "xlab": "Nucleotide position from 3'",
            "tt_label": "{point.y:.2f}% G>A misincorporations at nucleotide position {point.x}",
            "ysuffix": "%",
            "ymin": 0,
            "xmin": 1,
        }

        return linegraph.plot(self.misinc_percentages(self.threepGtoAfreq_data), config)

    # Linegraph plot for 3pCtoT, single-stranded libraries
    def threeprime_c_to_t_plot(self):
        """Generate a 3' C>T linegraph plot"""

        config = {
            "id": "threeprime_c_to_t_misinc_plot",
            "title": "DamageProfiler: 3' C>T misincorporation plot",
            "ylab": "% C to T substituted",
            "xlab": "Nucleotide position from 3'",
            "tt_label": "{point.y:.2f}% C>T misincorporations at nucleotide position {point.x}",
            "ysuffix": "%",
            "ymin": 0,
            "xmin": 1,
        }

        return linegraph.plot(self.misinc_percentages(self.threepCtoTfreq_data), config)

    # Linegraph plot for 5pCtoT
    def fiveprime_plot(self):
        """Generate a 5' C>T linegraph plot"""

        config = {
            "id": "fiveprime_misinc_plot",
            "title": "DamageProfiler: 5' C>T misincorporation plot",
            "ylab": "% C to T substituted",
            "xlab": "Nucleotide position from 5'",
            "tt_label": "{point.y:.2f}% C>T misincorporations at nucleotide position {point.x}",
            "ysuffix": "%",
            "ymin": 0,
            "xmin": 1,
        }

        return linegraph.plot(self.misinc_percentages(self.fivepCtoTfreq_data), config)
