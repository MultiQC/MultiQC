"""Core MultiQC module to parse output from custom script output"""

# Deferred until first use on Python 3.15+ (PEP 810 lazy imports); ignored on older versions
__lazy_modules__ = ["markdown", "natsort"]

import base64
import json
import logging
import os
import re
from collections import defaultdict
from collections.abc import Mapping
from io import BufferedReader
from typing import Any, TypedDict, TypeVar, cast

import markdown
import yaml
from natsort import natsorted
from pydantic import BaseModel

from multiqc import Plot, config, report
from multiqc.base_module import BaseMultiqcModule, ModuleNoSamplesFound
from multiqc.plots import bargraph, box, heatmap, linegraph, scatter, table, violin
from multiqc.types import Anchor, LoadedFileDict, ModuleId, PlotType, SectionId, SectionKey
from multiqc.validation import ModuleConfigValidationError

# Initialise the logger
log = logging.getLogger(__name__)


class CcDict(BaseModel):
    config: dict[str, Any] = {}
    data: dict[str, Any] | list[dict[str, Any]] | str = {}


class ParsedDict(TypedDict, total=False):
    id: str
    plot_type: str | None
    data: str | dict[str, dict[str, Any]]
    config: dict[str, Any]
    section_name: str | None


def custom_module_classes() -> list[BaseMultiqcModule]:
    """
    MultiQC Custom Content class. This module does a lot of different
    things depending on the input and is as flexible as possible.

    NB: THIS IS TOTALLY DIFFERENT TO ALL OTHER MODULES
    """

    # Dict to hold parsed data. Each key should contain a custom data type
    # e.g. output from a particular script. Note that this script may pick
    # up many different types of data from many different sources.
    # Second level keys should be 'config' and 'data'. Data key should then
    # contain sample names, and finally data.
    ccdict_by_id: dict[ModuleId, CcDict] = {}

    # Dictionary to hold search patterns - start with those defined in the config
    search_pattern_keys: list[ModuleId] = [ModuleId("custom_content")]

    # First - find files using patterns described in the config
    mod_cust_config = {}
    config_custom_data_id: ModuleId
    for config_custom_data_id, config_custom_data_item in config.custom_data.items():
        # Check that we have a dictionary
        if not isinstance(config_custom_data_item, dict):
            log.debug(f"config.custom_data row was not a dictionary: {config_custom_data_id}")
            continue
        cc_id: ModuleId = config_custom_data_item.get("id", config_custom_data_id)
        cc_mod_anchor: Anchor = config_custom_data_item.get("anchor", config_custom_data_id)

        # Data supplied in with config (e.g. from a multiqc_config.yaml file in working directory)
        if "data" in config_custom_data_item:
            ccdict: CcDict
            if cc_id in ccdict_by_id:
                ccdict = ccdict_by_id[cc_id]
                if isinstance(ccdict.data, dict):
                    assert isinstance(ccdict.data, dict)
                    ccdict.data.update(config_custom_data_item["data"])
                else:
                    # HTML plot type doesn't have a data sample-id key, so just take the whole chunk of data
                    ccdict.data = config_custom_data_item["data"]
            else:
                ccdict = CcDict(config={}, data=config_custom_data_item["data"])
                ccdict_by_id[cc_id] = ccdict

            assert isinstance(ccdict.config, dict)
            ccdict.config.update({k: v for k, v in config_custom_data_item.items() if k != "data"})
            if "id" not in ccdict.config:
                ccdict.config["id"] = cc_id
            if "anchor" not in ccdict.config:
                ccdict.config["anchor"] = cc_mod_anchor
            continue

        # Custom Content ID has search patterns in the config
        if report.files.get(cc_id):
            if "id" not in config_custom_data_item:
                config_custom_data_item["id"] = cc_id
            if "anchor" not in config_custom_data_item:
                config_custom_data_item["anchor"] = cc_mod_anchor
            if cc_id not in ccdict_by_id:
                ccdict_by_id[cc_id] = CcDict(config=config_custom_data_item)
            else:
                ccdict_by_id[cc_id].config = config_custom_data_item
            search_pattern_keys.append(cc_id)
            continue

        # Must just be configuration for a separate custom-content class
        mod_cust_config[cc_id] = config_custom_data_item

    bm: BaseMultiqcModule = BaseMultiqcModule(name="Custom content", anchor=Anchor("custom_content"))

    # Now go through each of the file search patterns
    for config_custom_data_id in search_pattern_keys:
        num_sp_found_files = 0
        for f in bm.find_log_files(config_custom_data_id):
            num_sp_found_files += 1

            f_extension = os.path.splitext(f["fn"])[1]

            # YAML and JSON files are the easiest
            parsed_dict: ParsedDict | None = None
            if f_extension == ".yaml" or f_extension == ".yml":
                try:
                    parsed_dict = yaml.safe_load(f["f"])
                except Exception as e:
                    log.warning(f"Error parsing YAML file '{f['fn']}' (probably invalid YAML)")
                    log.debug(f"YAML error: {e}", exc_info=True)
                    break
                assert parsed_dict is not None
                parsed_dict["id"] = parsed_dict.get("id", f["s_name"])
            elif f_extension == ".json":
                try:
                    parsed_dict = json.loads(f["f"])
                except Exception as e:
                    log.warning(f"Error parsing JSON file '{f['fn']}' (probably invalid JSON)")
                    log.warning(f"JSON error: {e}")
                    break
                assert parsed_dict is not None
                parsed_dict["id"] = parsed_dict.get("id", f["s_name"])
            elif f_extension in [".png", ".jpeg", ".jpg", ".gif", ".webp", ".tiff"]:
                # image is an exception - will return a file handler
                image_string = base64.b64encode(cast(BufferedReader, f["f"]).read()).decode("utf-8")
                image_format = "jpg" if f_extension in [".jpeg", ".jpg"] else f_extension[1:]
                img_html = f'<div class="mqc-custom-content-image"><img src="data:image/{image_format};base64,{image_string}" /></div>'
                parsed_dict = {
                    "id": f["s_name"],
                    "plot_type": "image",
                    "section_name": f["s_name"]
                    .removesuffix(f_extension)
                    .removesuffix("_mqc")
                    .replace("_", " ")
                    .replace("-", " ")
                    .replace(".", " "),
                    "data": img_html,
                }
                # If the search pattern 'k' has an associated custom content section config, use it:
                if config_custom_data_id in ccdict_by_id:
                    parsed_dict.update(ccdict_by_id[config_custom_data_id].config)  # type: ignore
            elif f_extension == ".html":
                parsed_dict = {"id": f["s_name"], "plot_type": "html", "data": str(f["f"])}
                parsed_dict.update(_find_html_file_header(f))
            elif f_extension == ".md":
                # Render Markdown content to HTML for custom content sections
                md_raw: str = str(f["f"])
                # Support optional YAML front-matter fenced by '---' lines
                md_config: dict[str, Any] = {}
                if md_raw.lstrip().startswith("---"):
                    # Attempt to parse front-matter
                    front_end = md_raw.find("\n---", 3)
                    if front_end != -1:
                        fm_text = md_raw.lstrip()[3:front_end]
                        try:
                            md_config = yaml.safe_load(fm_text) or {}
                        except Exception:
                            md_config = {}
                        md_raw = md_raw[front_end + 4 :]
                html_content = markdown.markdown(md_raw)
                parsed_dict = {
                    "id": f["s_name"],
                    "plot_type": "html",
                    "section_name": f["s_name"]
                    .removesuffix(f_extension)
                    .removesuffix("_mqc")
                    .replace("_", " ")
                    .replace("-", " ")
                    .replace(".", " "),
                    "data": html_content,
                }
                # Merge any configuration from YAML front-matter or matching config item
                parsed_dict.update(md_config)  # type: ignore
                if config_custom_data_id in ccdict_by_id:
                    parsed_dict.update(ccdict_by_id[config_custom_data_id].config)  # type: ignore

            if parsed_dict is not None:
                parsed_item: str | dict | list | None = parsed_dict.get("data", {})
                parsed_item_with_clean_sn: dict[str, dict[str, Any]] = {}
                if isinstance(parsed_item, dict):
                    # Run sample-name cleaning on the data keys
                    for sn, val_by_metric in parsed_item.items():
                        sn = bm.clean_s_name(sn, f)
                        if sn not in parsed_item_with_clean_sn:
                            parsed_item_with_clean_sn[sn] = val_by_metric
                        else:
                            parsed_item_with_clean_sn[sn].update(val_by_metric)
                    parsed_dict["data"] = parsed_item_with_clean_sn

                _c_id = parsed_dict.get("id", config_custom_data_id)
                parsed_item = parsed_dict.get("data", {})
                if parsed_item:
                    if _c_id not in ccdict_by_id:
                        ccdict_by_id[ModuleId(_c_id)] = CcDict()
                    _ccdict = ccdict_by_id[ModuleId(_c_id)]
                    if isinstance(parsed_item, dict) and isinstance(_ccdict.data, dict):
                        _ccdict.data.update(parsed_item)
                    elif (
                        isinstance(parsed_item, list)
                        and isinstance(_ccdict.data, list)
                        and all(isinstance(ds, dict) for ds in parsed_item + _ccdict.data)
                    ):
                        # Multi-dataset data is a list of {sample: values} dicts, one per dataset.
                        # Merge it per dataset so that files sharing an id each add their samples.
                        # Datasets are matched by position, so the files must list them in the same order.
                        # Other lists (e.g. heatmap rows) are still replaced.
                        for i, dataset in enumerate(parsed_item):
                            if i < len(_ccdict.data):
                                _ccdict.data[i].update(dataset)
                            else:
                                _ccdict.data.append(dataset)
                    else:
                        _ccdict.data = parsed_item
                    assert isinstance(_ccdict.config, dict)
                    _ccdict.config.update({j: k for j, k in parsed_dict.items() if j != "data"})
                else:
                    log.warning(f"No data found in {f['fn']}")

            # txt, csv, tsv etc
            else:
                # Look for configuration details in the header
                m_config: dict[str, Any] | None
                m_config, non_header_lines = _find_file_header(f)
                s_name = None
                c_id: ModuleId
                if m_config is not None:
                    c_id = m_config.get("id", config_custom_data_id)
                    # Update the base config with anything parsed from the file
                    b_config = ccdict_by_id.get(c_id, CcDict()).config
                    assert isinstance(b_config, dict)
                    b_config.update(m_config)
                    # Now set the module config to the merged dict
                    m_config = dict(b_config)
                    s_name = m_config.get("sample_name")
                else:
                    c_id = config_custom_data_id
                    m_config = (ccdict_by_id.get(c_id) or CcDict()).config

                # Guess sample name if not given
                if s_name is None:
                    s_name = f["s_name"]

                # Guess c_id if no information known
                if config_custom_data_id == "custom_content":
                    c_id = ModuleId(s_name)
                    if not m_config.get("id"):
                        m_config["id"] = c_id

                # Merge with config from a MultiQC config file if we have it
                m_config.update(mod_cust_config.get(c_id, {}))

                # Add information about the file to the config dict
                if "files" not in m_config:
                    m_config["files"] = {}
                m_config["files"].update({s_name: {"fn": f["fn"], "root": f["root"]}})

                # Guess file format if not given
                if m_config.get("file_format") is None:
                    m_config["file_format"] = _guess_file_format(f)

                # Parse data and optionally guess plot type from data
                parsed_item, m_config, plot_type = _parse_txt(f, m_config, non_header_lines)
                m_config["plot_type"] = plot_type
                if parsed_item is None or len(parsed_item) == 0:
                    log.warning(f"Not able to parse custom data in {f['fn']}")
                else:
                    # Did we get a new section id from the file?
                    if m_config.get("id") is not None:
                        c_id = ModuleId(m_config["id"])
                    if c_id not in ccdict_by_id:
                        ccdict_by_id[c_id] = CcDict()
                    # heatmap - special data type
                    if isinstance(parsed_item, list):
                        existing = ccdict_by_id[c_id].data
                        if isinstance(existing, dict) and existing:
                            log.warning(
                                f"Conflicting data types for custom content section '{c_id}' "
                                f"in '{f['fn']}': overwriting existing dict data with list data "
                                f"(heatmap). To avoid this, add distinct '# id: ...' comment "
                                f"headers to your custom content files."
                            )
                        ccdict_by_id[c_id].data = parsed_item
                    elif plot_type == PlotType.HTML:
                        ccdict_by_id[c_id].data = parsed_item
                    else:
                        assert isinstance(parsed_item, dict)
                        d = ccdict_by_id[c_id].data
                        if not isinstance(d, dict):
                            log.warning(
                                f"Conflicting data types for custom content section '{c_id}' "
                                f"in '{f['fn']}': overwriting existing {type(d).__name__} data "
                                f"with dict data. To avoid this, add distinct '# id: ...' "
                                f"comment headers to your custom content files."
                            )
                            ccdict_by_id[c_id].data = parsed_item
                        else:
                            d.update(parsed_item)
                    assert isinstance(ccdict_by_id[c_id].config, dict)
                    ccdict_by_id[c_id].config.update(m_config)

        # Give log message if no files found for search pattern
        if num_sp_found_files == 0 and config_custom_data_id != "custom_content":
            log.debug(f"No samples found: custom content ({config_custom_data_id})")

    # Filter to strip out ignored sample names
    for config_custom_data_id, ccdict in ccdict_by_id.items():
        if isinstance(ccdict.data, dict):
            ccdict.data = bm.ignore_samples(ccdict.data)

    # Remove any configs that have no data
    remove_cids = [k for k in ccdict_by_id if len(ccdict_by_id[k].data) == 0]
    for config_custom_data_id in remove_cids:
        del ccdict_by_id[config_custom_data_id]

    if len(ccdict_by_id) == 0:
        raise ModuleNoSamplesFound

    # Go through each data type
    parsed_modules: dict[ModuleId, MultiqcModule] = {}
    mod_id: ModuleId
    for mod_id, ccdict in ccdict_by_id.items():
        # General Stats
        assert isinstance(ccdict.config, dict)
        plot_type = PlotType.from_str(ccdict.config.get("plot_type"))
        if plot_type == PlotType.GENERALSTATS:
            assert isinstance(ccdict.data, dict), ccdict.data
            if (gs_headers := ccdict.config.get("headers", ccdict.config.get("pconfig", {}))) is None:
                headers_set: set[str] = set()
                for _hd in ccdict.data.values():
                    headers_set.update(_hd.keys())
                headers = list(headers_set)
                headers.sort()
                gs_headers = {}
                for h in headers:
                    gs_headers[h] = {}

            # Headers is a list of dicts
            if isinstance(gs_headers, list):
                gs_headers_dict = {}
                for gs_header in gs_headers:
                    for col_id, col_data in gs_header.items():
                        gs_headers_dict[col_id] = col_data
                gs_headers = gs_headers_dict

            # Add namespace and description if not specified
            for m_id in gs_headers:
                if "namespace" not in gs_headers[m_id]:
                    gs_headers[m_id]["namespace"] = ccdict.config.get("namespace", mod_id)
            log.info(f"{mod_id}: Found {len(ccdict.data)} General Statistics columns")
            bm.general_stats_addcols(ccdict.data, gs_headers)

        # Initialise this new module class and append to list
        else:
            # Is this file asking to be a sub-section under a parent section?
            mod_id = cast(ModuleId, ccdict.config.get("parent_id", ccdict.config.get("id", mod_id)))
            section_id: SectionId = cast(SectionId, ccdict.config.get("section_id", ccdict.config.get("id", mod_id)))

            mod_anchor: Anchor | None = None
            if "parent_anchor" in ccdict.config:
                mod_anchor = ccdict.config["parent_anchor"]

            section_anchor: Anchor | None = None
            if "section_anchor" in ccdict.config:
                section_anchor = ccdict.config["section_anchor"]
            elif "anchor" in ccdict.config:
                section_anchor = ccdict.config["anchor"]

            # Assuring anchors are unique, but prioritizing section over module
            if not section_anchor:
                section_anchor = Anchor(section_id)
            if not mod_anchor:
                mod_anchor = Anchor(mod_id)
            if section_anchor == mod_anchor:
                section_anchor = Anchor(f"{section_anchor}-section")

            # If we have any custom configuration from a MultiQC config file, update here
            # This is done earlier for tsv files too, but we do it here so that it overwrites what was in the file
            if mod_id in mod_cust_config:
                ccdict.config.update(mod_cust_config[mod_id])

            if mod_id in parsed_modules:
                # We've seen this module section before
                parsed_modules[mod_id].update_init(ccdict)
            else:
                parsed_modules[mod_id] = MultiqcModule(mod_id, anchor=mod_anchor, cc_dict=ccdict)

            parsed_modules[mod_id].add_cc_section(section_id, section_anchor=section_anchor, ccdict=ccdict)

            if plot_type == PlotType.HTML:
                log.info(f"{section_id}: Found 1 sample (html)")
            elif plot_type == PlotType.IMAGE:
                log.info(f"{section_id}: Found 1 sample (image)")
            else:
                log.info(f"{section_id}: Found {len(ccdict.data)} samples ({plot_type})")

    # Sort sections if we have a config option for order
    mod_order = getattr(config, "custom_content", {}).get("order", [])
    # after each element, also add a version with a "-module" next to it for back-compat with < 1.24
    mod_order = [x for x in mod_order for x in [x, re.sub("-module$", "", x), f"{x}-module"]]
    # remove duplicates, but keep order
    mod_order = list(dict.fromkeys(mod_order))
    modules__not_in_order: list[BaseMultiqcModule] = [
        parsed_mod for parsed_mod in parsed_modules.values() if parsed_mod.anchor not in mod_order
    ]
    modules_in_order = [
        parsed_mod for mod_id in mod_order for parsed_mod in parsed_modules.values() if parsed_mod.anchor == mod_id
    ]
    sorted_modules = modules_in_order + modules__not_in_order

    # sort the sections in each module by name by default
    # this can always be overridden via config
    for module in sorted_modules:
        module.sections = natsorted(module.sections, key=lambda s: s.name)

    # If we only have General Stats columns then there are no module outputs
    if len(sorted_modules) == 0:
        cfgs: list[dict] = []
        for ccdict in ccdict_by_id.values():
            assert isinstance(ccdict.config, dict)
            cfgs.append(ccdict.config)
        if len(ccdict_by_id) >= 1 and all(
            PlotType.from_str(cfg.get("plot_type")) == PlotType.GENERALSTATS for cfg in cfgs
        ):
            sorted_modules = [bm]
        else:
            raise ModuleNoSamplesFound

    return sorted_modules


class MultiqcModule(BaseMultiqcModule):
    """Module class, used for each custom content type"""

    def __init__(self, id: ModuleId, anchor: Anchor, cc_dict: CcDict):
        modname: str = id.replace("_", " ").title()
        if modname == "":
            modname = "Custom Content"

        assert isinstance(cc_dict.config, dict)
        mod_info = cc_dict.config.get("description")
        if "parent_name" in cc_dict.config:
            assert isinstance(cc_dict.config["parent_name"], str)
            modname = cc_dict.config["parent_name"]
            mod_info = cc_dict.config.get("parent_description")
        elif "section_name" in cc_dict.config:
            assert isinstance(cc_dict.config["section_name"], str)
            modname = cc_dict.config["section_name"]

        super().__init__(
            name=modname,
            anchor=anchor,
            href=cc_dict.config.get("section_href"),
            info=mod_info,
            extra=cc_dict.config.get("extra"),
            doi=cc_dict.config.get("doi"),
            license=cc_dict.config.get("license"),
            license_url=cc_dict.config.get("license_url"),
        )
        self.id = id

        if "custom_content" in config.run_modules:
            # To allow file_search.include_or_exclude_modules() correctly filter these modules
            config.custom_content_modules.append(anchor)

    def update_init(self, ccdict: CcDict):
        """
        This function runs when we have already initialised a module
        and this is a subsequent file that will be another subsection.

        So most info should already be initialised properly.
        We check if anything is empty and if we have it set in this file
        we set it here.
        """

        if self.info is None or self.info == "":
            _cc_desc = ccdict.config.get("description")
            if _cc_desc is not None:
                self.info = str(_cc_desc)
        if self.extra is None or self.info == "":
            _cc_extra = ccdict.config.get("extra")
            if _cc_extra is not None:
                self.extra = str(_cc_extra)
        # This needs overwriting again as it has already run on init
        self.intro = self._get_intro()

    def add_cc_section(self, section_id: SectionId, section_anchor: Anchor, ccdict: CcDict):
        plot: Plot[Any, Any] | str | None = None
        content = None

        # Set section and plot id and anchor
        section_name: str = ccdict.config.get("section_name", section_id.replace("_", " ").title())
        if section_name == "":
            section_name = "Custom Content"

        pconfig = ccdict.config.get("pconfig", {})
        if pconfig.get("anchor") is None:
            pconfig["anchor"] = pconfig["id"] if pconfig.get("id") is not None else section_anchor

        # Making sure plot anchor is globally unique
        if pconfig["anchor"] == self.anchor or pconfig["anchor"] == section_anchor:
            pconfig["anchor"] += "-plot"

        if pconfig.get("id") is None:
            pconfig["id"] = section_id
        if pconfig.get("title") is None:
            pconfig["title"] = section_name

        # But don't repeat header if it's the same title as the module title
        if section_name == self.name:
            section_name = ""

        plot_type: PlotType | None = None
        _pt = ccdict.config.get("plot_type")
        if _pt is None:
            log.warning(f"'plot_type' value is not sepcified for content ID '{section_id}'")
        else:
            plot_type = PlotType.from_str(_pt)
            if plot_type is None:
                log.warning(f"Error: custom content plot type '{_pt}' not recognised for content ID {section_id}")

        plot_datasets: list[Any]  # to save after rendering

        # Heatmap
        if plot_type == PlotType.HEATMAP:
            plot = heatmap.plot(
                ccdict.data,  # type: ignore
                ccdict.config.get("xcats"),
                ccdict.config.get("ycats"),
                pconfig=heatmap.HeatmapConfig(**pconfig),
            )
            plot_datasets = [ccdict.data]  # to save after rendering
            if isinstance(ccdict.data, list) and isinstance(plot, heatmap.HeatmapPlot):
                # The rows alone have no labels
                plot_datasets = [plot.datasets[0].labeled_rows()]
        else:
            plot_datasets = [ccdict.data] if not isinstance(ccdict.data, list) else ccdict.data

            # Try to coerce x-axis to numeric
            if plot_type in [PlotType.LINE, PlotType.SCATTER]:
                try:
                    # a series is represented by a dict
                    ccdict.data = [{k: {float(x): v[x] for x in v} for k, v in ds.items()} for ds in plot_datasets]
                except (ValueError, TypeError):
                    try:
                        # a series is represented by a list of paris
                        ccdict.data = [
                            {_sname: {float(x): float(y) for x, y in _sdata} for _sname, _sdata in ds.items()}
                            for ds in plot_datasets
                        ]
                    except ValueError:
                        pass

            # Table
            if plot_type in [PlotType.TABLE, PlotType.VIOLIN]:
                headers = ccdict.config.get("headers")

                # handle some legacy fields for backwards compat
                sort_rows = pconfig.pop("sortRows", None)
                if sort_rows is not None:
                    pconfig["sort_rows"] = sort_rows
                no_violin = pconfig.pop("no_beeswarm", None)
                if no_violin is not None:
                    pconfig["no_violin"] = no_violin
                pconfig["parse_numeric"] = False

                plot = (table if plot_type == PlotType.TABLE else violin).plot(
                    plot_datasets[0],  # type: ignore
                    headers=headers,
                    pconfig=pconfig,  # type: ignore
                )

            # Bar plot
            elif plot_type == PlotType.BAR:
                ccdict.data = [{str(k): v for k, v in ds.items()} for ds in plot_datasets]
                plot = bargraph.plot(
                    plot_datasets,  # type: ignore
                    ccdict.config.get("categories"),
                    pconfig=bargraph.BarPlotConfig(**pconfig),  # type: ignore
                )

            # Line plot
            elif plot_type == PlotType.LINE:
                plot = linegraph.plot(plot_datasets, pconfig=linegraph.LinePlotConfig(**pconfig))

            # Scatter plot
            elif plot_type == PlotType.SCATTER:
                scatter_data = ccdict.data
                assert not isinstance(scatter_data, str)
                plot = scatter.plot(scatter_data, pconfig=scatter.ScatterConfig(**pconfig))

            # Box plot
            elif plot_type == PlotType.BOX:
                from multiqc.plots.box import BoxT

                box_data = cast(Mapping[str, BoxT] | list[Mapping[str, BoxT]], plot_datasets)
                plot = box.plot(box_data, pconfig=box.BoxPlotConfig(**pconfig))

            # Violin plot
            elif plot_type == PlotType.VIOLIN:
                violin_data = cast(list[tuple[SectionKey, Mapping[str, Any]]], plot_datasets)
                plot = violin.plot(violin_data, pconfig=violin.TableConfig(**pconfig))  # type: ignore

            # Raw HTML
            elif plot_type == PlotType.HTML:
                if isinstance(ccdict.data, list) and len(ccdict.data) > 1:
                    log.warning(f"HTML plot type found with more than one dataset in {section_id}")
                content = cast(str, ccdict.data)

            # Raw image file as html
            elif plot_type == PlotType.IMAGE:
                if isinstance(ccdict.data, list) and len(ccdict.data) > 1:
                    log.warning(f"Image plot type found with more than one dataset in {section_id}")
                content = cast(str, ccdict.data)

        if plot is not None:
            for i, ds in enumerate(plot_datasets):
                # Save the data if it's not a html string
                if not isinstance(plot, str):
                    did = plot.pconfig.id
                    if i > 0:
                        did = f"{did}_{i}"
                    self.write_data_file(ds, f"multiqc_{did}")
                    plot.pconfig.save_data_file = False

        if plot is not None or content:
            # Only add description to section if section name is different from module name
            # to avoid duplication between module intro and section description
            section_description = ""
            if section_name and section_name != self.name:
                section_description = ccdict.config.get("description", "")

            self.add_section(
                name=section_name,
                anchor=section_anchor,
                id=section_id,
                description=section_description,
                plot=plot,
                content=content or "",
                helptext=ccdict.config.get("helptext", ""),
            )


def _find_file_header(f: LoadedFileDict[str]) -> tuple[dict[str, Any] | None, list[str]]:
    # Collect commented out header lines
    hlines: list[str] = []
    other_lines: list[str] = []
    line: str
    for line in f["f"].splitlines():
        if line.startswith("#"):
            hlines.append(line[1:])
        else:
            other_lines.append(line)

    # Check if the last header line is the '#'-commented column names
    sep = None
    if f["fn"].endswith(".tsv"):
        sep = "\t"
    elif f["fn"].endswith(".csv"):
        sep = ","
    if (
        sep
        and len(hlines) > 0
        and len(other_lines) > 0
        and ":" not in hlines[-1]
        and len(hlines[-1].split(sep)) == len(other_lines[0].split(sep))
    ):
        other_lines = [hlines.pop()] + other_lines

    if len(hlines) == 0:
        return None, other_lines

    try:
        hconfig = yaml.safe_load("\n".join(hlines))
    except yaml.YAMLError:
        raise ModuleConfigValidationError(
            f"Could not parse comment file header for MultiQC custom content: {f['fn']}. "
            + "Note that everything behind a comment character '#' is expected to in YAML format. "
            + "To provide column names in a TSV or CSV file, put them as the first raw without fencing it with a '#'.",
            "custom_content",
        )
    if not isinstance(hconfig, dict):
        raise ModuleConfigValidationError(
            "Custom Content comment file header looked wrong. It's expected to "
            + f"be parsed to a dict, got {type(hconfig)}: {hconfig}",
            "custom_content",
        )
    return cast(dict[str, Any], hconfig), other_lines


def _find_html_file_header(f):
    """Look for a HTML comment config at the start of a custom content HTML file"""
    if f["f"].lstrip().startswith("<!--"):
        match = re.search(r"^\<\!\-\-((?:.|\n|\r)*?)-->", f["f"].lstrip())
        if match:
            comment = match.group(1)
            if comment:
                try:
                    return yaml.load(comment, Loader=yaml.SafeLoader)
                except Exception as e:
                    log.debug(f"Found Custom Content HTML comment, but couldn't load as YAML: {e}", exc_info=True)
                    log.debug(f"Comment:\n{comment}")
    return {}


def _guess_file_format(f):
    """
    Tries to guess file format, first based on file extension (csv / tsv),
    then by looking for common column separators in the first 10 non-commented lines.
    Splits by tab / comma / space and counts resulting number of columns. Finds the most
    common column count, then compared how many lines had this number.
    e.g. if tab, all 10 lines should have x columns when split by tab.
    Returns: csv | tsv | spaces   (spaces by default if all else fails)
    """
    _filename, _file_extension = os.path.splitext(f["fn"])
    tabs = []
    commas = []
    spaces = []
    j = 0
    for line in f["f"].splitlines():
        if not line.startswith("#"):
            j += 1
            tabs.append(len(line.split("\t")))
            commas.append(len(line.split(",")))
            spaces.append(len(line.split()))
        if j == 10:
            break

    # Handle empty files
    if not tabs:
        return "spaces"  # default format for empty files

    tab_mode = max(set(tabs), key=tabs.count)
    commas_mode = max(set(commas), key=commas.count)
    spaces_mode = max(set(spaces), key=spaces.count)
    tab_lc = tabs.count(tab_mode) if tab_mode > 1 else 0
    commas_lc = commas.count(commas_mode) if commas_mode > 1 else 0
    spaces_lc = spaces.count(spaces_mode) if spaces_mode > 1 else 0
    if tab_lc == j:
        return "tsv"
    elif commas_lc == j:
        return "csv"
    else:
        if tab_lc > commas_lc and tab_lc > spaces_lc:
            return "tsv"
        elif commas_lc > tab_lc and commas_lc > spaces_lc:
            return "csv"
        elif spaces_lc > tab_lc and spaces_lc > commas_lc:
            return "spaces"
        else:
            if tab_mode == commas_lc and tab_mode > spaces_lc:
                if tab_mode > commas_mode:
                    return "tsv"
                else:
                    return "csv"
    return "spaces"


T = TypeVar("T")


def unquote(s: T) -> T:
    """Remove quotes from the start and end of a string if present"""
    if isinstance(s, str) and (s.startswith('"') and s.endswith('"') or s.startswith("'") and s.endswith("'")):
        return s[1:-1]  # type: ignore
    return s


def isnumber(val: Any) -> bool:
    """Check if a value is a number"""
    return isinstance(val, (float, int))


def _parse_txt(f, conf: dict, non_header_lines: list[str]) -> tuple[str | dict | list | None, dict, PlotType | None]:
    """
    Parse data and optionally guess plot type
    """

    # Split the data into a list of lists by column
    sep = None
    if conf.get("file_format") == "csv":
        sep = ","
    if conf.get("file_format") == "tsv":
        sep = "\t"

    plot_type: PlotType | None = None
    _pt: str | None = conf.get("plot_type")
    if _pt is not None:
        plot_type = PlotType.from_str(_pt)

    # Check for special case - HTML
    if plot_type == PlotType.HTML:
        lines: list[str] = []
        for line in non_header_lines:
            if line:
                lines.append(line)
        return "\n".join(lines), conf, plot_type

    # Not HTML, need to parse data
    ncols = None
    matrix_str: list[list[str]] = []
    row_str: list[str]
    for line in non_header_lines:
        if line.rstrip():
            row_str = [cell.strip() for cell in line.rstrip("\n").split(sep)]
            matrix_str.append(row_str)
            if ncols is None:
                ncols = len(row_str)
            elif ncols != len(row_str):
                log.warning(
                    f"Inconsistent number of columns found in {f['fn']}.\n"
                    + f"Expected {ncols} columns as in first row:\n{matrix_str[0]}\n"
                    + f"Got {len(row_str)} columns as in current row:\n{row_str}\nSkipping.."
                )
                return None, conf, plot_type

    # Convert values to floats if we can
    matrix: list[list[str | float | int]] = []
    first_row_all_strings = True
    inner_cells_all_numeric = True
    v_str: str
    v: str | float | int
    for i, row_str in enumerate(matrix_str):
        matrix.append([])
        for j, v_str in enumerate(row_str):
            # Count strings in first row (header?)
            if (v := unquote(v_str)) != v_str:
                # do not parse quoted strings
                matrix_str[i][j] = v
            else:
                # parse strings to numbers to count numerics
                if v_str.isdigit():
                    v = int(v_str)
                else:
                    try:
                        v = float(v_str)
                    except ValueError:
                        pass
            matrix[i].append(v)
            if i == 0 and not isinstance(v, str):
                first_row_all_strings = False
            if i != 0 and j != 0 and isinstance(v, str):
                inner_cells_all_numeric = False

    # Return None for empty files
    if len(matrix) == 0:
        return None, conf, plot_type

    # General stat info files - expected to have at least 2 rows (first row always being the header)
    # and have at least 2 columns (first column always being sample name)
    if plot_type == PlotType.GENERALSTATS and len(matrix) >= 2 and ncols and ncols >= 2:
        data_ddict: dict[str, dict] = defaultdict(dict)
        for i, row in enumerate(matrix[1:], 1):
            for j, v in enumerate(row[1:], 1):
                s_name = matrix_str[i][0]
                col_name = matrix_str[0][j]
                data_ddict[s_name][col_name] = v
        return data_ddict, conf, plot_type

    # Heatmap: square, all inner cells numeric, all headers strings
    if plot_type is None and first_row_all_strings and len(matrix[0]) == len(matrix) and inner_cells_all_numeric:
        plot_type = PlotType.HEATMAP
    if plot_type == PlotType.HEATMAP:
        conf["xcats"] = matrix_str[0][1:]
        conf["ycats"] = [row_str[0] for row_str in matrix_str[1:]]
        data_list: list = [row[1:] for row in matrix[1:]]
        return data_list, conf, plot_type

    # Header row of strings box plot
    if first_row_all_strings and plot_type == PlotType.BOX:
        box_ddict: dict[str, list[float]] = {}
        for sidx, s_name in enumerate(matrix_str[0]):
            box_ddict[s_name] = []
            for row in matrix[1:]:
                try:
                    val = float(row[sidx])
                except ValueError:
                    pass
                else:
                    box_ddict[s_name].append(val)
        return box_ddict, conf, plot_type

    # Header row of strings, or configured as table
    if first_row_all_strings or plot_type in [PlotType.TABLE, PlotType.VIOLIN]:
        data_ddict = {}
        for i, row in enumerate(matrix[1:], 1):
            s_name = matrix_str[i][0]
            data_ddict[s_name] = {}
            for j, v in enumerate(row[1:]):
                col_name = matrix_str[0][j + 1]
                data_ddict[s_name][col_name] = v
        # Bar graph or table - if numeric data, go for bar graph
        if plot_type is None:
            if inner_cells_all_numeric:
                plot_type = PlotType.BAR
            else:
                plot_type = PlotType.TABLE
        # Set table col_1 header
        col_name = matrix_str[0][0]
        if plot_type in [PlotType.TABLE, PlotType.VIOLIN] and col_name.strip() != "":
            conf["pconfig"] = conf.get("pconfig", {})
            if not conf["pconfig"].get("col1_header"):
                conf["pconfig"]["col1_header"] = col_name.strip()
        # Return parsed data
        if plot_type in [PlotType.BAR, PlotType.TABLE, PlotType.VIOLIN]:
            return data_ddict, conf, plot_type
        else:
            data_ddict = {}  # reset

    # Scatter plot: first row is str : num : num
    if (
        plot_type is None
        and len(matrix[0]) == 3
        and isinstance(matrix[0][0], str)
        and isinstance(matrix[0][1], float)
        and isinstance(matrix[0][2], float)
    ):
        plot_type = PlotType.SCATTER

    if plot_type == PlotType.SCATTER:
        dicts: dict[str, dict[str, float]] = {}
        for i, row in enumerate(matrix):
            try:
                dicts[matrix_str[i][0]] = {"x": float(row[1]), "y": float(row[2])}
            except (IndexError, ValueError):
                pass
        return dicts, conf, plot_type

    # Single-sample box/bar/line plot
    if len(matrix[0]) == 2 or len(matrix[0]) == 1:
        # Set section id based on directory if not known
        if conf.get("id") is None:
            conf["id"] = os.path.basename(f["root"])

        # Single-sample box plot
        if len(matrix[0]) == 1:
            if plot_type is None and isnumber(matrix[0][0]):
                plot_type = PlotType.BOX
            if plot_type == PlotType.BOX:
                return {f["s_name"]: [r[0] for r in matrix]}, conf, plot_type

        # Single sample line/bar plot - first row has two columns
        if len(matrix[0]) == 2:
            # Line graph - num : num
            if plot_type is None and isnumber(matrix[0][0]) and isnumber(matrix[0][1]):
                plot_type = PlotType.LINE
            # Bar graph - str : num
            if plot_type is None and not isnumber(matrix[0][0]) and isnumber(matrix[0][1]):
                plot_type = PlotType.BAR

            # Data structure is the same
            if plot_type in [PlotType.LINE, PlotType.BAR]:
                data_dict: dict = {}
                for row in matrix:
                    data_dict[unquote(row[0])] = unquote(row[1])
                return {f["s_name"]: data_dict}, conf, plot_type

    # Multi-sample line graph: No header row, lots of num columns
    if plot_type is None and len(matrix[0]) > 4 and inner_cells_all_numeric:
        plot_type = PlotType.LINE

    if plot_type == PlotType.LINE:
        data_ddict = {}
        # If the first row has empty first column, it's the header - use it as x-axis labels
        x_vals: list[str | float | int] = []
        if matrix_str[0][0].strip() == "":
            x_vals = [str(unquote(v)) for v in matrix.pop(0)[1:]]
        # Use 1..n range for x values
        for i, row in enumerate(matrix):
            s_name = str(unquote(row[0]))
            data_ddict[s_name] = {}
            for i, v in enumerate(row[1:]):
                try:
                    x_val = x_vals[i]
                except IndexError:
                    x_val = i + 1
                data_ddict[s_name][x_val] = v
        return data_ddict, conf, plot_type

    # Got to the end and haven't returned. It's a mystery, capn'!
    log.debug(
        f"Not able to figure out a plot type for '{f['fn']}' "
        + f"plot type = {plot_type}, all numeric = {inner_cells_all_numeric}, first row str = {first_row_all_strings}"
    )
    return None, conf, plot_type
