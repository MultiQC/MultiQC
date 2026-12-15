import json
import logging
import os
import re

from multiqc import config
from multiqc.base_module import BaseMultiqcModule, ModuleNoSamplesFound
from multiqc.plots import bargraph, linegraph
from multiqc.types import SectionAlert

from . import v3

log = logging.getLogger(__name__)

VERSION_REGEX = r"AdapterRemoval ver. ([\d\.]+)"

# Filters in AdapterRemoval v3 reports, in the order in which they are applied
V3_FILTERS = {
    "min_length": "Too Short",
    "max_length": "Too Long",
    "ambiguous_bases": "Too Many Ns",
    "mean_quality": "Low Mean Quality",
    "low_complexity": "Low Complexity",
}


class MultiqcModule(BaseMultiqcModule):
    """
    The module parses the reports written by AdapterRemoval v2 and v3.

    #### AdapterRemoval v3

    The JSON reports (`*.json`) of AdapterRemoval v3.0.0 and later are supported. They are written by
    default, next to the trimmed reads:

    ```bash
    adapterremoval3 --in-file1 sample_1.fastq.gz --in-file2 sample_2.fastq.gz --out-prefix sample --merge
    ```

    Merged reads are what AdapterRemoval v2 calls collapsed reads, and are shown as such in the report.

    The percentage of trimmed reads is not comparable between versions. For v3 it is the percentage of reads
    that adapters were removed from. For v2 it is the percentage of well aligned reads, which includes read
    pairs that overlap but do not contain any adapter sequence.

    If reads were demultiplexed, the module shows the demultiplexed samples under the names given in the
    barcode table. Adapter trimming, filtering and insert size statistics are only available for the run as
    a whole, and are shown under the name of the report.

    #### AdapterRemoval v2

    The `*.settings` logs of AdapterRemoval v2 are supported for the following types of results:

    - `single end`
    - `paired end noncollapsed`
    - `paired end collapsed`
    """

    def __init__(self):
        super().__init__(
            name="Adapter Removal",
            anchor="adapterremoval",
            href="https://github.com/mikkelschubert/adapterremoval",
            info="Removes adapter sequences, trims low quality bases from 3' ends, or merges overlapping pairs into consensus",
            extra="AdapterRemoval searches for and removes remnant adapter sequences from High-Throughput "
            "Sequencing (HTS) data and (optionally) trims low quality bases from the 3' end of "
            "reads following adapter removal. It can analyze both single end and paired end data, "
            "and can be used to merge overlapping paired-ended reads into (longer) consensus sequences. "
            "Additionally, the AdapterRemoval may be used to recover a consensus adapter sequence for "
            "paired-ended data, for which this information is not available.",
            doi=["10.1186/s13104-016-1900-2", "10.1186/1756-0500-5-337"],
            license="GNU General Public License v3.0",
            license_url="https://github.com/mikkelschubert/adapterremoval/blob/main/LICENSE",
        )

        self.__read_type = None
        self.__any_paired = False
        self.__collapsed = None
        self.__any_collapsed = False
        self.s_name = None
        self.adapter_removal_data = {}

        self.len_dist_plot_data: dict[str, dict] = {
            "mate1": {},
            "mate2": {},
            "singleton": {},
            "collapsed": {},
            "collapsed_truncated": {},
            "discarded": {},
            "all": {},
        }

        # Only available from AdapterRemoval v3 reports
        self.v3_demultiplexing: dict[str, dict[str, int]] = {}
        self.v3_filters: dict[str, dict[str, int]] = {}
        self.v3_insert_sizes: dict[str, dict[int, int]] = {}

        parsed_data = None
        for f in self.find_log_files("adapterremoval", filehandles=True):
            self.s_name = f["s_name"]
            try:
                parsed_data = self.parse_settings_file(f)
            except ModuleNoSamplesFound:
                continue
            if parsed_data is not None:
                self.adapter_removal_data[self.s_name] = parsed_data
                self.add_data_source(f)

        for f in self.find_log_files("adapterremoval/v3"):
            self.parse_v3_report(f)

        # Filter to strip out ignored sample names
        self.adapter_removal_data = self.ignore_samples(self.adapter_removal_data)

        if len(self.adapter_removal_data) == 0:
            raise ModuleNoSamplesFound

        log.info(f"Found {len(self.adapter_removal_data)} reports")

        # add data to Basic Stats Table
        self.adapter_removal_stats_table()

        self.adapter_removal_retained_chart()
        if self.v3_demultiplexing:
            self.v3_demultiplexing_chart()
        if self.v3_filters:
            self.v3_filters_chart()
        if any(self.len_dist_plot_data.values()):
            self.adapter_removal_length_dist_plot()
        if self.v3_insert_sizes:
            self.v3_insert_size_plot()

        # Write parsed report data to a file
        self.write_data_file(self.adapter_removal_data, "multiqc_adapter_removal")

    def parse_v3_report(self, f):
        try:
            report = json.loads(f["f"])
        except json.JSONDecodeError as e:
            raise ValueError(f"Invalid AdapterRemoval v3 report '{os.path.join(f['root'], f['fn'])}': {e}") from e

        run_name = f["s_name"]
        self.add_software_version(v3.clean_version(report["meta"]["version"]), run_name)

        demultiplexing = report["demultiplexing"]
        if not self.is_ignore_sample(run_name):
            self.add_v3_data(run_name, v3.parse_run_stats(report), f)
            if filters := v3.parse_filters(report):
                self.v3_filters[run_name] = filters
            # Null for single-end data, and empty if no read pairs overlapped
            if insert_sizes := report["analyses"]["insert_sizes"]:
                self.v3_insert_sizes[run_name] = dict(enumerate(insert_sizes))
            if demultiplexing is not None:
                self.v3_demultiplexing[run_name] = {
                    key: demultiplexing[key] for key in ("assigned_reads", "ambiguous_reads", "unassigned_reads")
                }

        if demultiplexing is not None:
            for barcode_name, sample in demultiplexing["samples"].items():
                s_name = self.clean_s_name(barcode_name, f)
                if not self.is_ignore_sample(s_name):
                    self.add_v3_data(s_name, v3.parse_output_stats(sample["output"]), f)
                    self.add_v3_length_distributions(s_name, sample["output"])
        # Null for --report-only
        elif report["output"] is not None and not self.is_ignore_sample(run_name):
            self.adapter_removal_data[run_name].update(v3.parse_output_stats(report["output"]))
            self.add_v3_length_distributions(run_name, report["output"])

    def add_v3_data(self, s_name, data, f):
        if s_name in self.adapter_removal_data:
            log.warning(f"Duplicate sample name found in {f['fn']}! Overwriting: {s_name}")
        self.adapter_removal_data[s_name] = data
        self.add_data_source(f, s_name)

    def add_v3_length_distributions(self, s_name, output):
        for key, counts in v3.parse_length_distributions(output).items():
            self.len_dist_plot_data[key][s_name] = counts

    def parse_settings_file(self, f):
        self.result_data = {
            "total": None,
            "unaligned": None,
            "aligned": None,
            "reads_total": None,
            "retained": None,
            "percent_aligned": None,
        }

        settings_data = {"header": []}

        block_title = None
        for i, line in enumerate(f["f"]):
            line = line.rstrip("\n")
            if line == "":
                continue

            if line.startswith("AdapterRemoval"):
                version_match = re.search(VERSION_REGEX, line)
                if version_match:
                    self.add_software_version(version_match.group(1), self.s_name)

            if not block_title:
                block_title = "header"
                settings_data[block_title].append(str(line))
                continue

            if line.startswith("["):
                block_title = str(line.strip("[]"))
                settings_data[block_title] = []
                continue

            settings_data[block_title].append(str(line))

        # set data for further working
        self.set_result_data(settings_data)

        return self.result_data

    def set_result_data(self, settings_data):
        # set read and collapsed type
        self.set_ar_type(settings_data["Length distribution"])

        # set result_data
        self.set_trim_stat(settings_data["Trimming statistics"])
        self.set_len_dist(settings_data["Length distribution"])

    def set_ar_type(self, len_dist_data):
        head_line = len_dist_data[0].rstrip("\n").split("\t")

        self.__read_type = "paired" if head_line[2] == "Mate2" else "single"
        if not self.__any_paired:
            self.__any_paired = head_line[2] == "Mate2"

        self.__collapsed = head_line[-3] == "CollapsedTruncated"
        if not self.__any_collapsed:
            self.__any_collapsed = head_line[-3] == "CollapsedTruncated"

        # biological/technical relevance is not clear -> skip
        if self.__read_type == "single" and self.__collapsed:
            log.warning(f"Case single-end and collapse is not implemented -> File {self.s_name} skipped")
            raise ModuleNoSamplesFound

    def set_trim_stat(self, trim_data):
        required = [
            "total",
            "unaligned",
            "aligned",
            "discarded_m1",
            "singleton_m1",
            "retained",
            "discarded_m2",
            "singleton_m2",
            "full-length_cp",
            "truncated_cp",
        ]
        data_pattern = {"total": 0, "unaligned": 1, "aligned": 2, "discarded_m1": 3, "singleton_m1": 4, "retained": 6}

        if self.__read_type == "paired":
            data_pattern["discarded_m2"] = 5
            data_pattern["singleton_m2"] = 6
            if not self.__collapsed:
                data_pattern["retained"] = 8
            else:
                data_pattern["full-length_cp"] = 8
                data_pattern["truncated_cp"] = 9
                data_pattern["retained"] = 10

        for field in required:
            if field in data_pattern:
                tmp = trim_data[data_pattern[field]]
                value = tmp.split(": ")[1]
                self.result_data[field] = int(value)
            else:
                self.result_data[field] = 0

        reads_total = self.result_data["total"]
        aligned_total = self.result_data["aligned"]
        unaligned_total = self.result_data["unaligned"]
        if self.__read_type == "paired":
            reads_total = self.result_data["total"] * 2
            aligned_total = self.result_data["aligned"] * 2
            unaligned_total = self.result_data["unaligned"] * 2

        self.result_data["aligned_total"] = aligned_total
        self.result_data["unaligned_total"] = unaligned_total
        self.result_data["reads_total"] = reads_total
        self.result_data["discarded_total"] = reads_total - self.result_data["retained"]
        if self.__read_type == "paired":
            if not self.__collapsed:
                self.result_data["paired_reads"] = (
                    self.result_data["retained"] - self.result_data["singleton_m1"] - self.result_data["singleton_m2"]
                )
            else:
                self.result_data["paired_reads"] = (
                    self.result_data["retained"]
                    - self.result_data["full-length_cp"]
                    - self.result_data["truncated_cp"]
                    - self.result_data["singleton_m1"]
                    - self.result_data["singleton_m2"]
                )
            full_length_cp = self.result_data["full-length_cp"] * 2
            truncated_cp = self.result_data["truncated_cp"] * 2
            self.result_data["full-length_cp"] = full_length_cp
            self.result_data["truncated_cp"] = truncated_cp
        try:
            self.result_data["percent_aligned"] = (
                float(self.result_data["aligned"]) * 100.0 / float(self.result_data["total"])
            )
        except ZeroDivisionError:
            self.result_data["percent_aligned"] = 0
        if self.__collapsed:
            try:
                self.result_data["percent_collapsed"] = (
                    float(self.result_data["full-length_cp"] + self.result_data["truncated_cp"])
                    * 100.0
                    / float(self.result_data["reads_total"])
                )
            except ZeroDivisionError:
                self.result_data["percent_collapsed"] = 0
        try:
            self.result_data["percent_discarded"] = (
                float(self.result_data["discarded_m1"] + self.result_data["discarded_m2"])
                * 100.0
                / float(self.result_data["reads_total"])
            )
        except ZeroDivisionError:
            self.result_data["percent_discarded"] = 0

    def set_len_dist(self, len_dist_data):
        for line in len_dist_data[1:]:
            l_data = line.rstrip("\n").split("\t")
            l_data = list(map(int, l_data))

            # initialize file name
            if self.s_name not in self.len_dist_plot_data["mate1"]:
                self.len_dist_plot_data["mate1"][self.s_name] = {}
                self.len_dist_plot_data["mate2"][self.s_name] = {}
                self.len_dist_plot_data["singleton"][self.s_name] = {}
                self.len_dist_plot_data["collapsed"][self.s_name] = {}
                self.len_dist_plot_data["collapsed_truncated"][self.s_name] = {}
                self.len_dist_plot_data["discarded"][self.s_name] = {}
                self.len_dist_plot_data["all"][self.s_name] = {}

            if self.__read_type == "single":
                if not self.__collapsed:
                    self.len_dist_plot_data["mate1"][self.s_name][l_data[0]] = l_data[1]
                    self.len_dist_plot_data["mate2"][self.s_name][l_data[0]] = None
                    self.len_dist_plot_data["singleton"][self.s_name][l_data[0]] = None
                    self.len_dist_plot_data["collapsed"][self.s_name][l_data[0]] = None
                    self.len_dist_plot_data["collapsed_truncated"][self.s_name][l_data[0]] = None
                    self.len_dist_plot_data["discarded"][self.s_name][l_data[0]] = l_data[2]
                    self.len_dist_plot_data["all"][self.s_name][l_data[0]] = l_data[3]
                else:
                    # this case should not be reached (see case at method set_ar_type())
                    pass
            else:
                if not self.__collapsed:
                    self.len_dist_plot_data["mate1"][self.s_name][l_data[0]] = l_data[1]
                    self.len_dist_plot_data["mate2"][self.s_name][l_data[0]] = l_data[2]
                    self.len_dist_plot_data["singleton"][self.s_name][l_data[0]] = l_data[3]
                    self.len_dist_plot_data["collapsed"][self.s_name][l_data[0]] = None
                    self.len_dist_plot_data["collapsed_truncated"][self.s_name][l_data[0]] = None
                    self.len_dist_plot_data["discarded"][self.s_name][l_data[0]] = l_data[4]
                    self.len_dist_plot_data["all"][self.s_name][l_data[0]] = l_data[5]
                else:
                    self.len_dist_plot_data["mate1"][self.s_name][l_data[0]] = l_data[1]
                    self.len_dist_plot_data["mate2"][self.s_name][l_data[0]] = l_data[2]
                    self.len_dist_plot_data["singleton"][self.s_name][l_data[0]] = l_data[3]
                    self.len_dist_plot_data["collapsed"][self.s_name][l_data[0]] = l_data[4]
                    self.len_dist_plot_data["collapsed_truncated"][self.s_name][l_data[0]] = l_data[5]
                    self.len_dist_plot_data["discarded"][self.s_name][l_data[0]] = l_data[6]
                    self.len_dist_plot_data["all"][self.s_name][l_data[0]] = l_data[7]

    def adapter_removal_stats_table(self):
        headers = {
            "percent_aligned": {
                "title": "% Trimmed",
                "description": "% trimmed reads",
                "max": 100,
                "min": 0,
                "suffix": "%",
                "scale": "RdYlGn-rev",
                "shared_key": "percent_aligned",
            },
            "aligned_total": {
                "title": f"{config.read_count_prefix} Reads Trimmed",
                "description": f"Total trimmed reads ({config.read_count_desc})",
                "modify": lambda x: x * config.read_count_multiplier,
                "min": 0,
                "scale": "PuBu",
                "shared_key": "read_count",
            },
        }
        if any("percent_collapsed" in data for data in self.adapter_removal_data.values()):
            headers["percent_collapsed"] = {
                "title": "% Collapsed",
                "description": "% collapsed (merged) reads",
                "max": 100,
                "min": 0,
                "suffix": "%",
                "scale": "RdYlGn-rev",
                "shared_key": "percent_aligned",
            }
        headers["percent_discarded"] = {
            "title": "% Discarded",
            "description": "% discarded reads",
            "max": 100,
            "min": 0,
            "suffix": "%",
            "scale": "RdYlGn-rev",
            "shared_key": "percent_discarded",
        }
        if any("input_reads" in data for data in self.adapter_removal_data.values()):
            headers["input_reads"] = {
                "title": f"{config.read_count_prefix} Input Reads",
                "description": f"Total input reads ({config.read_count_desc})",
                "modify": lambda x: x * config.read_count_multiplier,
                "min": 0,
                "scale": "Blues",
                "shared_key": "read_count",
                "hidden": True,
            }
        self.general_stats_addcols(self.adapter_removal_data, headers)

    def adapter_removal_retained_chart(self):
        pconfig = {
            "title": "Adapter Removal: Discarded Reads",
            "id": f"{self.anchor}_retained_plot",
            "ylab": "# Reads",
            "hide_zero_cats": False,
            "cpswitch_counts_label": "Number of Reads",
        }

        available = {key for data in self.adapter_removal_data.values() for key in data}

        cats_pec = {}
        if self.__any_paired or "paired_reads" in available:
            cats_pec["paired_reads"] = {"name": "Uncollapsed Paired Reads"}

        # Only v2 reports split singletons and discarded reads by mate
        if "singleton_m1" in available:
            cats_pec["singleton_m1"] = {"name": "Singleton R1"}

            if self.__any_paired:
                cats_pec["singleton_m2"] = {"name": "Singleton R2"}

                if self.__any_collapsed:
                    cats_pec["full-length_cp"] = {"name": "Full-length Collapsed Reads"}
                    cats_pec["truncated_cp"] = {"name": "Truncated Collapsed Reads"}

            cats_pec["discarded_m1"] = {"name": "Discarded R1"}

            if self.__any_paired:
                cats_pec["discarded_m2"] = {"name": "Discarded R2"}

        v3_cats = {
            "single_end_reads": "Single-end Reads",
            "singleton_reads": "Singletons",
            "merged_reads": "Collapsed Reads",
            "discarded_reads": "Discarded Reads",
        }
        cats_pec.update({key: {"name": name} for key, name in v3_cats.items() if key in available})

        # Runs that were demultiplexed or only used to generate a report have no output reads of their own
        retained_data = {
            s_name: data for s_name, data in self.adapter_removal_data.items() if data.keys() & cats_pec.keys()
        }
        if not retained_data:
            return

        if "percent_collapsed" in available:
            retained_chart_description = "The number of input sequences that were retained, collapsed, and discarded. Be aware that the number of collapsed reads in the output FASTQ will be half of the numbers displayed in this plot, because both R1 and R2 of the collapsed sequences are counted here."
        else:
            retained_chart_description = "The number of input sequences that were retained and discarded."
        self.add_section(
            name="Retained and Discarded Reads",
            anchor=f"{self.anchor}_retained",
            description=retained_chart_description,
            plot=bargraph.plot(retained_data, cats_pec, pconfig),
        )

    def adapter_removal_length_dist_plot(self):
        pconfig = {
            "title": "Adapter Removal: Length Distribution",
            "id": f"{self.anchor}_length_dist_plot",
            "ylab": "Counts",
            "xlab": "read length",
            "x_decimals": False,
            "ymin": 0,
            "tt_label": "<b>{point.x} bp trimmed</b>: {point.y:.0f}",
            "data_labels": None,
        }

        tabs = {
            "all": "All",
            "mate1": "Mate1",
            "mate2": "Mate2",
            "singleton": "Singleton",
            "collapsed": "Collapsed",
            "collapsed_truncated": "Collapsed Truncated",
            "discarded": "Discarded",
        }
        lineplot_data = []
        data_labels = []
        for key, name in tabs.items():
            # Counts are None if the read type does not apply to a v2 report
            if any(count is not None for counts in self.len_dist_plot_data[key].values() for count in counts.values()):
                lineplot_data.append(self.len_dist_plot_data[key])
                data_labels.append({"name": name, "ylab": "Count"})

        pconfig["data_labels"] = data_labels

        self.add_section(
            name="Length Distribution",
            anchor=f"{self.anchor}_length_dist",
            description="The length distribution of reads after processing adapter alignment.",
            plot=linegraph.plot(lineplot_data, pconfig),
        )

    def v3_demultiplexing_chart(self):
        self.add_section(
            name="Demultiplexing",
            anchor=f"{self.anchor}_demultiplexing",
            description="The number of input reads that were assigned to a sample based on their barcodes.",
            helptext="""
            * **Assigned**: the barcodes match exactly one sample.
            * **Ambiguous**: the barcodes match several samples equally well.
            * **Unassigned**: the barcodes do not match any sample.

            Only assigned reads are trimmed and filtered.
            """,
            plot=bargraph.plot(
                self.v3_demultiplexing,
                {
                    "assigned_reads": {"name": "Assigned"},
                    "ambiguous_reads": {"name": "Ambiguous"},
                    "unassigned_reads": {"name": "Unassigned"},
                },
                {
                    "title": "Adapter Removal: Demultiplexing",
                    "id": f"{self.anchor}_demultiplexing_plot",
                    "ylab": "# Reads",
                    "cpswitch_counts_label": "Number of Reads",
                },
            ),
        )

    def v3_filters_chart(self):
        # Keep filters that are missing from V3_FILTERS, so that the bars always add up to the discarded reads
        steps = {step: None for filters in self.v3_filters.values() for step in filters}
        cats = {step: {"name": V3_FILTERS.get(step, step.replace("_", " ").title())} for step in [*V3_FILTERS, *steps]}
        any_discarded = any(reads for filters in self.v3_filters.values() for reads in filters.values())

        self.add_section(
            name="Reasons for Discarding Reads",
            anchor=f"{self.anchor}_filters",
            description="The number of input reads that were discarded by each filter after trimming.",
            helptext="""
            Reads are discarded by the first filter that they fail, so each read is counted once.
            Both mates are counted if a collapsed read is discarded.

            This is only available for AdapterRemoval v3.
            """,
            plot=bargraph.plot(
                self.v3_filters,
                cats,
                {
                    "title": "Adapter Removal: Reasons for Discarding Reads",
                    "id": f"{self.anchor}_filters_plot",
                    "ylab": "# Reads",
                    "cpswitch_counts_label": "Number of Reads",
                },
            )
            if any_discarded
            else None,
            alerts=None if any_discarded else SectionAlert(message="No reads were discarded in any of the samples."),
        )

    def v3_insert_size_plot(self):
        self.add_section(
            name="Insert Sizes",
            anchor=f"{self.anchor}_insert_sizes",
            description="The distribution of insert sizes, inferred from overlapping read pairs.",
            helptext="""
            The insert size can only be inferred if the two mates of a pair overlap. Inserts that are too long
            for the mates to overlap are missing from this plot, so it does not show the full distribution
            for libraries with long inserts.

            This is only available for paired-end data processed with AdapterRemoval v3.
            """,
            plot=linegraph.plot(
                self.v3_insert_sizes,
                {
                    "title": "Adapter Removal: Insert Sizes",
                    "id": f"{self.anchor}_insert_sizes_plot",
                    "xlab": "Insert size (bp)",
                    "ylab": "# Read pairs",
                    "x_decimals": False,
                    "ymin": 0,
                    "tt_label": "<b>{point.x} bp</b>: {point.y:,.0f} read pairs",
                },
            ),
        )
