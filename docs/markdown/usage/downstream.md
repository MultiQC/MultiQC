---
title: Downstream analysis
description: How to use MultiQC raw data outputs
---

# Downstream analysis

Whilst MultiQC is typically used as a final reporting step in an analysis, it can also be used as an intermediate in your analysis.

MultiQC saves a directory of machine-readable outputs called `multiqc_data/`. It holds:

- One file for each module and table. These are tab-separated `.tsv` files by default. Use the `-k`/`--data-format` flag or the `data_format` config option to write them as JSON or YAML.
- `multiqc.jsonl.gz`: all the data of the report in one file. See [MultiQC JSON data](#multiqc-json-data-multiqcjsonlgz) below.
- `multiqc_data.json`: the older JSON data file. See [Moving from `multiqc_data.json`](#moving-from-multiqc_datajson).
- `multiqc.parquet`: the plot and table data in Parquet format. See [MultiQC Parquet output](#multiqc-parquet-output).
- `multiqc.log`: the log of the run.

These files can be useful as MultiQC essentially standardises the outputs from a lot of different tools.
Typical usage of MultiQC outputs could be filtering of large datasets (eg. single-cell analysis) or trend-monitoring of repeated runs.

## MultiQC JSON data (`multiqc.jsonl.gz`)

MultiQC writes all the data of a report to `multiqc_data/multiqc.jsonl.gz`.
This is version 2 of the MultiQC JSON data export.
It has the metadata of the run, the modules, every table with its column definitions, the input data of every plot, and the data that each module saved.
MultiQC can also read the file back, to [re-run or merge reports](#re-running-and-merging-reports).

The file is gzipped by default. Set `data_json_compress: false` to write an uncompressed `multiqc.jsonl` instead.

### File format

The file is [JSON Lines](https://jsonlines.org/): one JSON object per line, in UTF-8.
Each line is one _record_.
Every record has a `type` and an `id`, and every line starts with them, in this form:

```text
{"type":"table_rows","id":"general_stats_table",...
```

So you can pick out the records you want by comparing the start of each line, without parsing the JSON.
Fields without a value are left out of a record.

Records come in this order:

| Order | `type`              | One record per                                          | Holds                                                                                                                                                                                                                                                                                                                     |
| ----- | ------------------- | ------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| 1     | `header`            | File (always the first line)                            | `schema_version` (`2`), `includes` (which blocks the file has) and `run`: the run `id`, `created_at` (ISO 8601, UTC), `multiqc_version`, `title`, `subtitle`, `comment`, `header_info`, `command`, `merged_from` (the runs that were merged into this one) and `external` (the run of the pipeline that launched MultiQC) |
| 2     | `module`            | Module                                                  | `id` (the module anchor), `module_id`, `name`, `origin` (the Python package that provided the module), `custom_content` and `versions`. With the `report` block also `info`, `intro`, `comment` and `sections`                                                                                                            |
| 3     | `software_versions` | File                                                    | `versions`: group, then software name, then a list of versions. `metadata`, in the same shape: the `license`, `license_url` and `doi` list of each software that has them                                                                                                                                                 |
| 4     | `data_sources`      | Module                                                  | `sources`: section, then sample, then the path of the file it was read from. `key` when the module filed them under a name other than its own                                                                                                                                                                             |
| 5     | `table`             | Table                                                   | `module`, `pconfig`, `show_table_by_default` and `sections`. Each section has `columns` (the column definitions) and `column_order`                                                                                                                                                                                       |
| 6     | `table_rows`        | Up to 1,000 rows of one table section                   | `section` and `rows`, a list of rows in report order. Each row has a `sample`, its raw `values` in `column_order`, its `group` (when that is not the sample) and `display`                                                                                                                                                |
| 7     | `plot`              | Bar plot, line plot, box plot, heatmap and scatter plot | `plot_type`, `module`, `pconfig`, bar plot `cats` and heatmap `xcats`                                                                                                                                                                                                                                                     |
| 8     | `plot_data`         | Up to 1,000 samples of one plot dataset                 | `dataset` (the index of the dataset in the plot) and `data`. Bar plots also have `group_labels` and `offset_groups`, heatmaps `ycats`                                                                                                                                                                                     |
| 9     | `raw`               | Up to 1,000 samples or rows of one raw data section     | `section`, `shape`, `source_key` and `data`                                                                                                                                                                                                                                                                               |
| 10    | `x-<plugin>-<name>` | Defined by the plugin                                   | Records that [plugins](../development/plugins.md#data-export) add. They can also come earlier in the file                                                                                                                                                                                                                 |
| 11    | `end`               | File (always the last line)                             | `records`: the number of lines before this one                                                                                                                                                                                                                                                                            |

Some details:

- Other records refer to a module by its anchor, which is the `id` of its `module` record.
  The anchor is unique in a run. The `module_id` is not unique when a module runs more than once.
- `header`, `module`, `software_versions`, `data_sources` and `end` records are always written.
  The others are in four blocks, set with the `data_json_include` config option: `report` (module and section text), `tables`, `plots` and `raw`.
  All four are written by default. `data_dump_file_write_raw: false` also leaves out `raw`.
- Modules that are hidden in the report are left out of every record, apart from `software_versions`.
- When custom content files make both general statistics columns and other sections, the general statistics columns belong to a `custom_content` module that is not in the report. The file then has a `module` record for `custom_content` without sections, so that the general statistics sections can refer to it.
- Missing values are written as `null`.
  In `plot_data` records, numbers that are `NaN` or infinite are written as the strings `"NaN"`, `"Infinity"` and `"-Infinity"`, so they read back differently from missing values.
  Only values are written this way: a sample name, a category or a categorical x value can also be the text `"NaN"`.
  In `table_rows` and `raw` records, `NaN` and infinite values are written as `null`, like missing values.
- The general statistics table has the `id` `general_stats_table` and no `module`. Each of its sections names its module instead.
- Each column in a `table` record has a `dtype` (`int`, `float`, `str`, `bool` or `mixed`) and `modified`. `modified` is true when the report shows values that are different from the raw values, for example reads in millions.
- A sample can have more than one row in a table section, for example when a module shows several results for one sample.
- The `display` of a row holds, by column, the value and the text that the report shows for a cell, but only where the column definition can't give them from the raw value. This happens when a column used a Python function to change or format its values, and for `NaN` and infinite values.
- Violin plots are tables, so they are in the `table` records and not in `plot` records.
- `plot_type` is one of `bar plot`, `x/y line`, `box plot`, `heatmap` and `scatter plot`. The title of a plot or table is in `pconfig.title`.
- `plot_data.data` has the shape of the plot input in MultiQC:
  - Bar plot: sample, then category, then value. The categories of each dataset are in `cats` of the `plot` record.
  - Line plot: a list of series. Each series has a `name` and `pairs` of x and y values. Other fields of a series, such as `width` and `showlegend`, are left out when they have their default value.
  - Box plot: sample, then a list of values or the box statistics.
  - Scatter plot: point name, then one point or a list of points.
  - Heatmap: a list of rows of values. `ycats` names the rows in the record and `xcats` in the `plot` record names the columns. Heatmaps have one dataset, so `dataset` is always 0.
- `raw` records hold what each module saved with `write_data_file()`, the same data as in the `multiqc_<tool>` data files. `id` is the module anchor and `source_key` is the data file name without its extension. `shape` tells you how to read `data`:
  - `sample_scalar`: sample, then key, then a single value.
  - `sample_nested`: sample, then key, then a value, list or object.
  - `rows`: a list of objects or lists.
  - `other`: anything else.

### Linking to a pipeline run

`run.external` in the `header` record links a report to the run of the pipeline, or other tool, that launched MultiQC.
MultiQC doesn't use it.
Set it with the `--external-run-id`, `--external-run-name` and `--external-pipeline` flags, or with the `run_external` config option:

```yaml
run_external:
  run_id: 4d3c2b1a-0f9e-8d7c-6b5a-493827161504
  run_name: happy_turing
  pipeline: nf-core/rnaseq
  revision: "3.14.0" # other keys are written as given
```

They don't change `run.id`, which is always the ID that MultiQC gives to its own run.

For example, in a Nextflow process:

```groovy
script:
"""
multiqc . \\
    --external-run-id ${workflow.sessionId} \\
    --external-run-name ${workflow.runName} \\
    --external-pipeline ${workflow.manifest.name}
"""
```

`run` in the header of `multiqc.jsonl.gz` then has:

```json
{
  "external": {
    "run_id": "4d3c2b1a-0f9e-8d7c-6b5a-493827161504",
    "run_name": "happy_turing",
    "pipeline": "nf-core/rnaseq"
  }
}
```

### Chunks

Records that hold data are split into chunks, so that a line doesn't grow with the number of samples.
A `table_rows` record holds up to 1,000 rows, a `plot_data` record up to 1,000 samples of one dataset, and a `raw` record up to 1,000 samples or rows.
`raw` records with the `other` shape are not split.
To get all the data, join the chunks of the same table section, plot dataset or raw section in the order they are in the file: merge objects, or append lists.
Every plot dataset has at least one `plot_data` record, even when it is empty, so the number of datasets is always known.

Chunks limit the number of samples in a line, not the size of a line. Some lines can still be large, for example the rows of a heatmap that compares every sample with every other sample.

### Incomplete files

The last line of a complete file is the `end` record.
Its `records` field is the number of lines before it.
If the `end` record is missing or the count is wrong, the file is incomplete, for example because MultiQC stopped while it wrote the file.
MultiQC refuses to load such a file.

```python
import gzip
import json

with gzip.open("multiqc_data/multiqc.jsonl.gz", "rt", encoding="utf-8") as f:
    lines = 0
    last = None
    for line in f:
        lines += 1
        last = line

end = json.loads(last)
if end["type"] != "end" or end["records"] != lines - 1:
    raise ValueError("multiqc.jsonl.gz is incomplete")
```

### JSON Schema

The JSON Schema for one line of the file is in the MultiQC package, at [`multiqc/schemas/multiqc-json-v2.json`](https://github.com/MultiQC/MultiQC/blob/main/multiqc/schemas/multiqc-json-v2.json).
MultiQC makes it from the record models in `multiqc/core/data_export.py`.

The records follow `schema_version`.
New optional fields can be added without a change of version, so readers must ignore fields that they don't know.
Removing or renaming a field changes the version.

### Which records to use

| To get                                                   | Read                                                       |
| -------------------------------------------------------- | ---------------------------------------------------------- |
| When and how the report was made                         | The `header` record                                        |
| One value for each sample and metric, with column titles | The `general_stats_table` `table` and `table_rows` records |
| Other tables of a module                                 | The other `table` and `table_rows` records                 |
| The data behind a plot                                   | The `plot` and `plot_data` records with the plot's anchor  |
| Everything a module read from the log files              | The `raw` records of the module                            |
| Tool versions and input files                            | The `software_versions` and `data_sources` records         |
| Report text                                              | The `module` records                                       |

Table columns have definitions and types, so prefer `tables` when they have what you need.
`raw` data is as the module saved it, and its keys are often not described anywhere.

### Examples

These examples use only the Python standard library.

Read the header only:

```python
import gzip
import json

with gzip.open("multiqc_data/multiqc.jsonl.gz", "rt", encoding="utf-8") as f:
    header = json.loads(f.readline())

print(header["run"]["id"], header["run"]["created_at"], header["includes"])
```

On the command line:

```bash
gzip -dc multiqc_data/multiqc.jsonl.gz | head -n 1 | jq .run
```

Read all general statistics values.
Column keys are only unique within a section, so this keeps the section with each value:

```python
import gzip
import json

column_order = {}  # section: column keys
values = {}  # (sample, section, column): value

with gzip.open("multiqc_data/multiqc.jsonl.gz", "rt", encoding="utf-8") as f:
    for line in f:
        if line.startswith('{"type":"table","id":"general_stats_table",'):
            table = json.loads(line)
            column_order = {key: section["column_order"] for key, section in table["sections"].items()}
        elif line.startswith('{"type":"table_rows","id":"general_stats_table",'):
            record = json.loads(line)
            for row in record["rows"]:
                for column, value in zip(column_order[record["section"]], row["values"]):
                    values[(row["sample"], record["section"], column)] = value
        elif line.startswith('{"type":"plot"'):
            break  # All tables come before the first plot

for (sample, section, column), value in values.items():
    module = table["sections"][section]["module"]
    title = table["sections"][section]["columns"][column]["title"]
    print(sample, module, title, value)
```

Read the data of one plot by joining its `plot_data` chunks:

```python
import gzip
import json

plot_id = "fastp-insert-size-plot"
plot = None
datasets = []

with gzip.open("multiqc_data/multiqc.jsonl.gz", "rt", encoding="utf-8") as f:
    for line in f:
        if line.startswith(f'{{"type":"plot","id":"{plot_id}",'):
            plot = json.loads(line)
        elif line.startswith(f'{{"type":"plot_data","id":"{plot_id}",'):
            record = json.loads(line)
            if record["dataset"] == len(datasets):
                datasets.append(record["data"])
            elif isinstance(record["data"], list):
                datasets[record["dataset"]].extend(record["data"])
            else:
                datasets[record["dataset"]].update(record["data"])
        elif line.startswith('{"type":"raw"'):
            break

print(plot["plot_type"], plot["pconfig"]["title"])
for series in datasets[0]:
    print(series["name"], series["pairs"][:3])
```

Read the raw data of one module:

```python
import gzip
import json

module = "samtools"
raw = {}  # section: data

with gzip.open("multiqc_data/multiqc.jsonl.gz", "rt", encoding="utf-8") as f:
    for line in f:
        if line.startswith(f'{{"type":"raw","id":"{module}",'):
            record = json.loads(line)
            section, data = record["section"], record["data"]
            if record["shape"] in ("sample_scalar", "sample_nested"):
                raw.setdefault(section, {}).update(data)
            elif record["shape"] == "rows":
                raw.setdefault(section, []).extend(data)
            else:
                raw[section] = data

for section, data in raw.items():
    print(section, len(data))
```

### Re-running and merging reports

MultiQC can make a new report from `multiqc.jsonl.gz`, without the original log files:

```bash
multiqc multiqc_data/multiqc.jsonl.gz
```

It can also merge runs, with or without new log files:

```bash
multiqc run1/multiqc_data/multiqc.jsonl.gz run2/multiqc_data/multiqc.jsonl.gz /path/to/new/analysis/
```

- MultiQC finds files whose names end with `multiqc.jsonl.gz`, `multiqc.jsonl` or `multiqc.parquet`.
  It doesn't search inside directories called `multiqc_data`, so give the path of the file.
- It loads one file for each run. Files in the same directory with the same name before `multiqc.` are the same run.
  MultiQC tries `.jsonl.gz` first, then `.jsonl`, then `.parquet`. If a file can't be loaded, it tries the next one.
- It refuses a file that was written without the `report`, `tables` or `plots` blocks, or that is incomplete.
- `run.merged_from` in the new file lists the runs that were merged into it, including the runs that those were merged from. Each has its `id`, and its `external` if it has one.
- When MultiQC loads only one file, the new file keeps `run.external` of that file. [External values](#linking-to-a-pipeline-run) given to the new run replace the loaded ones, key by key. A merge of several files has only the values given to the new run.
- The configuration of the old run is not loaded. The configuration of the new run applies.
- When runs have the same sample in the same plot or table, the values of the newest run are kept, by `run.created_at`. Data from new log files always wins.
  In a table, the newest run's values replace the old ones cell by cell. When a sample has more than one row in a table section, the newest run's rows of that sample replace all of its old rows.
- `raw` data is carried into the new file. When two runs have the same raw section of a module, their samples are merged by the same rule. Raw sections of the `rows` and `other` shapes are replaced by the newest run's, not merged.

## Moving from `multiqc_data.json`

`multiqc_data.json` is version 1 of the MultiQC JSON data export.
`multiqc.jsonl.gz` is version 2.
MultiQC writes both by default:

```yaml
data_json_versions: [1, 2]
```

To write only one of them, set `data_json_versions` in a config file, or on the command line:

```bash
multiqc . --cl-config "data_json_versions: [2]"  # only multiqc.jsonl.gz
multiqc . --cl-config "data_json_versions: [1]"  # only multiqc_data.json
```

`data_dump_file: false` turns off both files.
When a MegaQC upload is set up (`megaqc_url` and `megaqc_upload`), MultiQC writes `multiqc_data.json` whatever `data_json_versions` says.

The main changes:

- v1 is one large JSON object. v2 is JSON Lines with one record per line, so you can read it one record at a time.
- v2 has a JSON Schema.
- Every table has its column definitions, a type for each column, and the raw values of each cell.
- v2 has the input data of each plot. v1 had the data of the rendered plots, with Plotly settings.
- v2 has a run ID, the module list, and software versions.
- MultiQC can re-run and merge from v2, but not from v1.

Where each v1 key is in v2:

| v1 key                                                                                                         | v2                                                                                                                                                                                               |
| -------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `report_general_stats_data`                                                                                    | `rows` of the `table_rows` records of `general_stats_table`, with the values in the `column_order` of the section. Keys without a column definition are not in tables. Most of them are in `raw` |
| `report_general_stats_headers`                                                                                 | `sections.<section>.columns` of the `general_stats_table` `table` record                                                                                                                         |
| `report_plot_data`                                                                                             | `plot` and `plot_data` records hold the plot inputs. Tables and violin plots are `table` and `table_rows` records                                                                                |
| `report_saved_raw_data.multiqc_<tool>`                                                                         | `raw` records with `source_key` `multiqc_<tool>`. Table data files such as `multiqc_general_stats` are in `table_rows` instead                                                                   |
| `report_data_sources`                                                                                          | `data_sources` records, one per module. The v1 key is the module name, or `key` when it is set                                                                                                   |
| `report_creation_date`                                                                                         | `run.created_at` in the `header`, in UTC                                                                                                                                                         |
| `report_multiqc_command`                                                                                       | `run.command`                                                                                                                                                                                    |
| `config_version`, `config_short_version`                                                                       | `run.multiqc_version`                                                                                                                                                                            |
| `config_title`, `config_subtitle`, `config_report_comment`                                                     | `run.title`, `run.subtitle`, `run.comment`                                                                                                                                                       |
| `config_report_header_info`                                                                                    | `run.header_info`, with all values as text                                                                                                                                                       |
| `config_intro_text`, `config_sample_names_rename`, `config_sample_names_rename_buttons`                        | Not written                                                                                                                                                                                      |
| `config_analysis_dir`, `config_analysis_dir_abs`, `config_script_path`, `config_output_dir`, `config_git_hash` | Not written                                                                                                                                                                                      |

## Programmatic HTML Report Access

MultiQC provides clean programmatic access to HTML report content, making it easy to integrate MultiQC into web applications, Jupyter notebooks, Streamlit dashboards, and other interactive environments.

### Method 1: Using `multiqc.run()` with `return_html=True`

```python
import multiqc
from multiqc.core.update_config import ClConfig

result = multiqc.run("./analysis_data", cfg=ClConfig(quiet=True, no_data_dir=True), return_html=True)

if result.sys_exit_code == 0 and result.html_content:
    html_content = result.html_content
    print(f"Generated {len(html_content)} characters of HTML")
    # Use html_content in your application
else:
    print(f"MultiQC failed: {result.message}")
```

### Method 2: Using `multiqc.write_report()` with `return_html=True`

```python
import multiqc

# Parse the analysis files first
multiqc.parse_logs("./analysis_data", quiet=True)

# Generate HTML report
html_content = multiqc.write_report(title="My Quality Control Report", quiet=True, return_html=True)

if html_content:
    # Use html_content in Streamlit, Jupyter, Flask, etc.
    pass
```

### Integration Examples

#### Streamlit Dashboard

```python
import streamlit as st
import multiqc
from multiqc.core.update_config import ClConfig

st.title("Quality Control Dashboard")
uploaded_files = st.file_uploader("Upload analysis files", accept_multiple_files=True)

if uploaded_files:
    # Process files and generate report
    with tempfile.TemporaryDirectory() as temp_dir:
        # Save uploaded files to temp directory
        for file in uploaded_files:
            with open(os.path.join(temp_dir, file.name), "wb") as f:
                f.write(file.read())

        # Generate MultiQC report
        result = multiqc.run(temp_dir, cfg=ClConfig(quiet=True), return_html=True)

        if result.html_content:
            st.components.v1.html(result.html_content, height=800, scrolling=True)
```

#### Jupyter Notebook

```python
from IPython.display import HTML
import multiqc

result = multiqc.run("./experiment_data", return_html=True)
if result.html_content:
    display(HTML(result.html_content))
```

#### Flask Web Application

```python
from flask import Flask
import multiqc

app = Flask(__name__)


@app.route("/qc-report/<path:analysis_path>")
def generate_qc_report(analysis_path):
    result = multiqc.run(analysis_path, return_html=True)
    return result.html_content if result.html_content else "Error generating report"
```

### Notes

- The HTML content is fully self-contained with all CSS and JavaScript
- Use `quiet=True` and `no_data_dir=True` for cleaner programmatic usage
- Always check `result.sys_exit_code` and `result.html_content` before using the HTML
- The returned HTML can be several MB in size for large datasets

Below are a few tools that are specifically designed to work with MultiQC.
They are not created by or endorsed by the MultiQC author but may be helpful for your research.

## TidyMultiqc

- Homepage: [https://CRAN.R-project.org/package=TidyMultiqc](https://CRAN.R-project.org/package=TidyMultiqc)
- Source: [https://github.com/TMiguelT/TidyMultiqc](https://github.com/TMiguelT/TidyMultiqc)

Provides the means to convert `multiqc_data.json` files into `tidy` data frames for downstream analysis in R.

This analysis might involve cohort analysis, quality control visualisation, change-point detection, statistical process control, clustering, or any other type of quality analysis.

## Programmatic HTML Report Capture

MultiQC supports capturing the HTML report content programmatically, which is useful for integrating MultiQC into web applications, Jupyter notebooks, or other interactive environments like Streamlit dashboards.

### Method 1: Using filename='stdout' with Python API

```python
import sys
from io import StringIO
import multiqc
from multiqc.core.update_config import ClConfig


def get_multiqc_html(analysis_dir):
    """Capture MultiQC HTML report as a string variable"""
    # Save the original stdout
    original_stdout = sys.stdout
    captured_output = StringIO()

    try:
        # Redirect stdout to capture the HTML
        sys.stdout = captured_output

        # Configure MultiQC to output HTML to stdout
        cfg = ClConfig(
            filename="stdout",
            quiet=True,  # Suppress log messages
            no_data_dir=True,  # Don't create data directory
        )

        # Run MultiQC
        result = multiqc.run(analysis_dir, cfg=cfg)

        if result.sys_exit_code == 0:
            return captured_output.getvalue()
        return None

    finally:
        # Always restore stdout
        sys.stdout = original_stdout
        captured_output.close()


# Usage example
html_content = get_multiqc_html("./analysis_data")
if html_content:
    print(f"Captured {len(html_content)} characters of HTML content")
    # Use html_content in your application
```

### Method 2: Using CLI with subprocess

```python
import subprocess
import sys


def get_multiqc_html_cli(analysis_dir):
    """Capture MultiQC HTML using CLI interface"""
    result = subprocess.run(
        [sys.executable, "-m", "multiqc", analysis_dir, "--filename", "stdout", "--quiet", "--no-data-dir"],
        capture_output=True,
        text=True,
    )

    if result.returncode == 0:
        return result.stdout
    return None


# Usage
html_content = get_multiqc_html_cli("./data")
```

### Integration Examples

#### Streamlit Dashboard

```python
import streamlit as st


def generate_multiqc_report(data_dir):
    # Use Method 1 from above
    return get_multiqc_html(data_dir)


st.title("Quality Control Dashboard")

# File uploader
uploaded_files = st.file_uploader("Upload analysis files", accept_multiple_files=True)

if uploaded_files:
    # Process uploaded files and generate report
    html_report = generate_multiqc_report("./temp_data")

    if html_report:
        # Display the HTML report directly in Streamlit
        st.components.v1.html(html_report, height=800, scrolling=True)
    else:
        st.error("Failed to generate MultiQC report")
```

#### Jupyter Notebook

```python
from IPython.display import HTML

# Generate and display MultiQC report inline
html_content = get_multiqc_html("./experiment_data")
if html_content:
    display(HTML(html_content))
```

#### Flask Web Application

```python
from flask import Flask, render_template_string

app = Flask(__name__)


@app.route("/qc/<path:analysis_path>")
def quality_control_report(analysis_path):
    """Serve MultiQC report dynamically"""
    html_content = get_multiqc_html(analysis_path)

    if html_content:
        return html_content  # Return HTML directly
    else:
        return "Error generating report", 500


@app.route("/dashboard/<path:analysis_path>")
def embedded_dashboard(analysis_path):
    """Embed MultiQC report in a larger dashboard"""
    html_content = get_multiqc_html(analysis_path)

    dashboard_template = """
    <html>
    <head><title>Analysis Dashboard</title></head>
    <body>
        <div class="header">
            <h1>Lab Quality Control Dashboard</h1>
            <nav><!-- Navigation links --></nav>
        </div>
        <div class="multiqc-container">
            {{ multiqc_html|safe }}
        </div>
        <div class="footer">
            <p>Generated with MultiQC</p>
        </div>
    </body>
    </html>
    """

    return render_template_string(dashboard_template, multiqc_html=html_content)
```

### Notes

- The HTML content includes all CSS and JavaScript needed for interactive plots
- Use `quiet=True` to suppress log messages when capturing HTML
- Consider using `no_data_dir=True` if you don't need the raw data files
- The captured HTML is fully self-contained and can be saved, served, or embedded as needed
- This approach works with all MultiQC modules and configurations

## MegaQC

- Homepage: [https://megaqc.info](https://megaqc.info)
- Source: [https://github.com/ewels/MegaQC](https://github.com/ewels/MegaQC)

Started off by MultiQC author [@ewels](https://github.com/ewels/) this project has had further development by a team of several contributors. It is functional but still has several parts of its codebase that have never quite been finished.

MegaQC imports data from multiple MultiQC runs and provides an interface to explore this with an interactive web server using a database backend.
It can plot data over time, across runs and even has an interactive dashboard builder.
It's useful for anyone who wants to monitor MultiQC statistics (eg. clinical labs) or work interactively with large datasets (eg. single cell analysis).

## ChronQC

- Docs: [https://chronqc.readthedocs.io](https://chronqc.readthedocs.io)
- Source: [https://github.com/nilesh-tawari/ChronQC](https://github.com/nilesh-tawari/ChronQC)

ChronQC is a quality control (QC) tracking system for clinical implementation of next-generation sequencing (NGS). ChronQC generates time series plots for various QC metrics, which allows comparison of the current run to historical runs. ChronQC has multiple features for tracking QC data including Westgard rules for clinical validity, laboratory-defined thresholds, and historical observations within a specified period. Users can record their notes and corrective actions directly onto the plots for long-term recordkeeping.

## MultiQC Parquet output

Starting from version 1.29, MultiQC writes out all plot and table data in a standardized Apache Parquet file format (`multiqc.parquet`) in the `multiqc_data` directory. This feature provides several significant benefits:

- **Persistence**: The parquet file contains all the data necessary to regenerate MultiQC reports without needing access to the original analysis files
- **Reusability**: The data is structured in a way that's optimized for cross-run analysis and data warehousing
- **Interoperability**: Parquet is a widely supported columnar format that can be used with various data analysis tools and platforms

### Parquet File Structure

The `multiqc.parquet` file contains several different types of rows that can be distinguished by the `type` column:

1. **`run_metadata`**: Contains metadata about the MultiQC run, including:
   - `creation_date`: Timestamp when the report was generated
   - `modules`: JSON-encoded list of modules included in the report
   - `data_sources`: JSON-encoded paths of the data source files, by module anchor, section and sample name
   - `data_source_labels`: JSON-encoded name that each module anchor's sources are listed under in `multiqc_sources.txt`
   - `config`: JSON-encoded MultiQC configuration used for the run
   - `multiqc_version`: The version of MultiQC used

2. **`plot_input`**: Contains the serialized plot configuration and data:
   - `anchor`: Unique identifier for the plot
   - `plot_type`: Type of plot (e.g., "line", "bar", "heatmap", "violin", "scatter", "table")
   - `plot_input_data`: JSON-encoded representation of the plot data and configuration

3. **`plot_input_row`**: Contains the values of tables, one row per cell (with the default `parquet_format: long`):
   - `anchor`: Anchor of the table
   - `dt_anchor`, `section_key`: The table and its section
   - `sample`: Name of the sample group of the row
   - `row_sample`: Name of the row
   - `metric`: Key of the column
   - `val_raw`, `val_raw_type`: Raw value of the cell as a number, and the name of its Python type (e.g., "int", "float", "str")
   - `val_mod`, `val_mod_type`: The value that the report shows, and its type
   - `val_fmt`: The text that the report shows
   - `column_meta`: JSON-encoded column definition
   - `show_table_by_default`: Whether the report shows the table or a violin plot

With `parquet_format: wide`, tables are stored as **`table_row`** rows instead, one row per sample, with a `sample` column and one column per metric.

Additional columns may be present depending on the specific plot or table type.

#### Rows and Schema

The schema is dynamically created based on the data, but here's a representative schema of the core columns:

```python
{
    "anchor": pl.Utf8,
    "type": pl.Utf8,
    "creation_date": pl.Datetime(
        time_unit="us"
    ),  # no timezone specifier, but assumed UTC (for compatibility with Iceberg)
    "plot_type": pl.Utf8,
    "plot_input_data": pl.Utf8,
    "dt_anchor": pl.Utf8,
    "section_key": pl.Utf8,
    "sample": pl.Utf8,
    "row_sample": pl.Utf8,
    "metric": pl.Utf8,
    "val_raw": pl.Float64,
    "val_raw_type": pl.Utf8,
    "val_mod": pl.Float64,
    "val_mod_type": pl.Utf8,
    "val_fmt": pl.Utf8,
    "column_meta": pl.Utf8,
}
```

#### Working with Parquet Data

To explore the structure programmatically:

```python
import polars as pl

# Load the parquet file
df = pl.read_parquet("multiqc_data/multiqc.parquet")

# Get unique row types
print(df.select("type").unique())

# Access metadata
metadata_rows = df.filter(pl.col("type") == "run_metadata")

# Get all plot configurations
plot_inputs = df.filter(pl.col("type") == "plot_input")

# Extract the values of the general statistics table
general_stats = df.filter((pl.col("type") == "plot_input_row") & (pl.col("anchor") == "general_stats_table"))

# Get all unique metrics available
metrics = df.filter(pl.col("type") == "plot_input_row").select("metric").unique()
```

#### Relationships Between Data

- The `anchor` column connects `plot_input` rows with their corresponding data rows
- The `modules` column of the `run_metadata` row lists each module with its sections. The `plot_anchor` of a section is the `anchor` of its plot or table
- `creation_date` allows tracking when the data was generated

Developers can use these relationships to reconstruct the full structure of the MultiQC report from the parquet file alone.

### Rerunning MultiQC from Parquet

MultiQC can regenerate a report from `multiqc.parquet`, or from `multiqc.jsonl.gz`, without the original data files:

```bash
multiqc multiqc_data/multiqc.parquet
```

This will load all the data from the file and generate a new report.

To be discovered, the file name must end with `multiqc.parquet`, `multiqc.jsonl` or `multiqc.jsonl.gz`.
When MultiQC finds `multiqc.jsonl.gz` and `multiqc.parquet` of the same run, it loads `multiqc.jsonl.gz` and only uses `multiqc.parquet` if that fails.
See [Re-running and merging reports](#re-running-and-merging-reports) for details.

### Combining Multiple MultiQC Runs

Data from several MultiQC runs can be combined into one report:

```bash
# Run MultiQC on the first set of data
multiqc /path/to/analysis1/ -o run1_output

# Run MultiQC on both the second set of data and the data file of the first run
multiqc /path/to/analysis2/ run1_output/multiqc_data/multiqc.jsonl.gz -o combined_output
```

This will generate a report containing data from both runs. You can combine any number of `multiqc.jsonl.gz` or `multiqc.parquet` files with new data in a single command.

### Using MultiQC Data in Python Scripts

For programmatic access to MultiQC data, you can use the Python API to load these files directly:

```python
import multiqc

# Load data from a data file
multiqc.parse_logs("multiqc_data/multiqc.jsonl.gz")

# List loaded modules and plots, and get a plot
modules = multiqc.list_modules()
plots = multiqc.list_plots()
plot = multiqc.get_plot("fastp", "Insert Sizes")
```

### Integrating with OLAP Databases

The structured format of MultiQC's parquet output makes it ideal for integration with analytical databases and OLAP systems like Apache Iceberg:

```python
import polars as pl
from pyiceberg.catalog import load_catalog

# Load the MultiQC parquet file
multiqc_df = pl.read_parquet("multiqc_data/multiqc.parquet")

# Configure and load Iceberg catalog
catalog = load_catalog("glue", **{"type": "glue", "warehouse": "s3://your-bucket/iceberg-warehouse/"})

# Create or load Iceberg table
table = catalog.load_table("your_database.multiqc_data")

# Append data to Iceberg table
table.append(multiqc_df.to_arrow())
```

This approach enables more sophisticated analysis workflows, better reproducibility, and easier collaboration across teams - all while maintaining the comprehensive and intuitive reporting that MultiQC is known for.

### Parquet Format Options

Currently MultiQC offers two format options for the parquet output, but we might settle with only one format in the future.

1. **Long format** (default): Data is stored as `plot_input_row` rows with columns `sample`, `metric`, `val_raw`, `val_raw_type`, `val_mod`, `val_mod_type` and `val_fmt`. This format is very flexible and ensures all data types can be preserved.

2. **Wide format**: Data is stored with each metric as a separate column, prefixed with the table name and optional namespace. While more intuitive for analytics, it may hit limits on the maximum number of columns in certain edge cases, and can have issues with mixed types (since Parquet requires columns to have consistent types).

You can configure the format in your MultiQC configuration file:

```yaml
parquet_format: "long" # or "wide"
```
