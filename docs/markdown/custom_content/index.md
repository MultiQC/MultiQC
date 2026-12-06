---
title: Custom content
description: Report on your data, even without a MultiQC module
---

# Introduction

Bioinformatics projects often include non-standardised analyses, with results from custom
scripts or in-house packages. It can be frustrating to have a MultiQC report describing
results from 90% of your pipeline but missing the final key plot. To help with this,
MultiQC has a special _"custom content"_ module.

Custom content parsing is a little more restricted than standard modules. Specifically:

- Only one plot per section is possible
- Plot customisation is more limited

All plot types can be generated using custom content - see the
[test files](https://github.com/MultiQC/test-data/tree/main/data/custom_content)
for examples of how data should be structured.

:::note
Use the name `custom_content` to refer to this module within configuration
settings that require a module name, such as [`module_order`](../reports/customisation.md#order-of-modules) or
[`run_modules`](../reports/customisation.md#removing-modules-or-sections).
:::

## Data from a released tool

If your data comes from a released bioinformatics tool, you shouldn't be using this
feature of MultiQC! Sure, you can probably get it to work, but it's better if a
fully-fledged core MultiQC module is written instead. That way, other users of MultiQC
can also benefit from results parsing.

Note that proper MultiQC modules are more robust and powerful than this custom-content
feature. You can also [write modules](../development/modules.md)
in [MultiQC plugins](../development/plugins.md) if they're not suitable for
general release.

# Examples by plot and output type

Choose the type of output below. Each plot example shows the same sample data in
a structured YAML file and as tabular input. The [input formats](#input-formats)
section explains how to use those same examples with JSON, an embedded header,
a separate config file, or a config file that contains all the data.

## Bar chart

Each row is one sample. Each numeric column is a category.

**Structured input**

```yaml
id: checks
section_name: Bar chart
plot_type: bargraph
pconfig: {id: checks_plot, title: Bar chart}
data:
  sample_a: {Passed: 12, Failed: 3}
  sample_b: {Passed: 9, Failed: 4}
  sample_c: {Passed: 10, Failed: 1}
```

**Tabular input**

```text
Sample	Passed	Failed
sample_a	12	3
sample_b	9	4
sample_c	10	1
```

## Line graph

Each sample maps to its x and y values. In the tabular form, the header starts with an empty cell followed by the x values.

**Structured input**

```yaml
id: trajectory
section_name: Line graph
plot_type: linegraph
pconfig: {id: trajectory_plot, title: Line graph, xlab: Time, ylab: Signal}
data:
  sample_a: {0: 5, 1: 6, 2: 7, 3: 8, 4: 9}
  sample_b: {0: 6, 1: 8, 2: 7, 3: 7, 4: 8}
```

**Tabular input**

```text
	0	1	2	3	4
sample_a	5	6	7	8	9
sample_b	6	8	7	7	8
```

## Scatter plot

Each sample has an x and a y coordinate. The tabular form has no header.

**Structured input**

```yaml
id: components
section_name: Scatter plot
plot_type: scatter
pconfig: {id: components_plot, title: Scatter plot, xlab: PC1, ylab: PC2}
data:
  sample_a: {x: 1.2, y: 2.3}
  sample_b: {x: 2.1, y: 3.2}
```

**Tabular input**

```text
sample_a	1.2	2.3
sample_b	2.1	3.2
```

## Box plot

List the observations for each sample. In the tabular form each sample is one column.

**Structured input**

```yaml
id: distribution
section_name: Box plot
plot_type: boxplot
pconfig: {id: distribution_plot, title: Box plot}
data:
  sample_a: [1, 2, 3]
  sample_b: [2, 4, 5]
```

**Tabular input**

```text
sample_a	sample_b
1	2
2	4
3	5
```

## Heatmap

Put x and y labels beside the data matrix. In the tabular form the first row and first column contain the labels.

**Structured input**

```yaml
id: scores
section_name: Heatmap
plot_type: heatmap
pconfig: {id: scores_plot, title: Heatmap}
xcats: [Passed, Failed]
ycats: [sample_a, sample_b]
data:
- [12, 3]
- [9, 4]
```

**Tabular input**

```text
Sample	Passed	Failed
sample_a	12	3
sample_b	9	4
```

For a heatmap, use a standalone YAML or JSON file for the data matrix, or use
a tabular file with its labels. A heatmap matrix is unsupported inside a config
file's `custom_data` entry.

## Table

Each sample maps to named columns. A table can contain both text and numeric data.

**Structured input**

```yaml
id: checks_table
section_name: Table
plot_type: table
pconfig: {id: checks_table_plot, title: Table}
data:
  sample_a: {Count: 12, Status: Pass}
  sample_b: {Count: 9, Status: Review}
```

**Tabular input**

```text
Sample	Count	Status
sample_a	12	Pass
sample_b	9	Review
```

## Violin plot

Give each sample one numeric value per metric. Set the plot type explicitly.

**Structured input**

```yaml
id: scores_violin
section_name: Violin plot
plot_type: violin
pconfig: {id: scores_violin_plot, title: Violin plot}
data:
  sample_a: {Score: 12}
  sample_b: {Score: 9}
  sample_c: {Score: 10}
```

**Tabular input**

```text
Sample	Score
sample_a	12
sample_b	9
sample_c	10
```

## General Statistics

Add one or more metrics per sample to the report's General Statistics table. Set the plot type explicitly.

**Structured input**

```yaml
id: check_stats
section_name: General Statistics
plot_type: generalstats
pconfig: {namespace: Custom checks}
headers:
  passed: {title: Passed checks}
data:
  sample_a: {passed: 12}
  sample_b: {passed: 9}
  sample_c: {passed: 10}
```

**Tabular input**

```text
Sample	passed
sample_a	12
sample_b	9
sample_c	10
```

## HTML and Markdown

To add formatted text, use `plot_type: html` and supply `data` as a string.
You can include this YAML in a standalone file, as JSON, or inside `custom_data`.

```yaml
id: review_notes
section_name: Review notes
plot_type: html
data: "<p>Manual review complete.</p>"
```

Alternatively, save the following as `review_notes_mqc.html`. The HTML comment
is optional and contains section settings.

```html
<!--
id: review_notes
section_name: Review notes
-->
<p>Manual review complete.</p>
```

To use Markdown, save the same content as `review_notes_mqc.md`.
A YAML front matter block can supply the section settings.

```markdown
---
id: review_notes
section_name: Review notes
---

Manual review complete.
```

## Images

Save the image as `diagram_mqc.png` to let MultiQC discover it automatically.
The filename supplies the default section name. Supported extensions are PNG,
JPEG, GIF, WebP, and TIFF. MultiQC embeds these images in the report as base64.

To give the same image a custom section and use a filename without the
`_mqc` suffix, save it as `diagram.png` and use this configuration.

```yaml
custom_data:
  review_image:
    section_name: Review diagram
sp:
  review_image:
    fn: diagram.png
ignore_images: false
```

## Input formats

Use one of these alternatives each time you run MultiQC. Files sharing a section
ID are combined, so loading two versions of the same example can duplicate data.

### Standalone YAML or JSON

Save a structured example as `<id>_mqc.yaml` or encode the same object as JSON
and save it as `<id>_mqc.json`. In both cases run `multiqc .` from the directory
containing the file. Quote numeric object keys in JSON. To preserve the order of
line-plot points explicitly, use a list of `[x, y]` pairs.

For example, this is the bar chart as `checks_mqc.json`.

```json
{
  "id": "checks",
  "section_name": "Bar chart",
  "plot_type": "bargraph",
  "pconfig": {"id": "checks_plot", "title": "Bar chart"},
  "data": {
    "sample_a": {"Passed": 12, "Failed": 3},
    "sample_b": {"Passed": 9, "Failed": 4},
    "sample_c": {"Passed": 10, "Failed": 1}
  }
}
```


### Configuration containing the data

Copy the structured example under its ID in `custom_data`, keeping its `data`
and any plot settings. This form accepts sample mappings and HTML strings.
Use a standalone or tabular data file for heatmap matrices. For example,
save this equivalent of the bar chart as
`multiqc_config.yaml` and run `multiqc . -c multiqc_config.yaml`.

```yaml
custom_data:
  checks:
    section_name: Bar chart
    plot_type: bargraph
    pconfig:
      id: checks_plot
      title: Bar chart
    data:
      sample_a: {Passed: 12, Failed: 3}
      sample_b: {Passed: 9, Failed: 4}
      sample_c: {Passed: 10, Failed: 1}
```

### Tabular file with an embedded header

For any of the tabular examples, save the data as `<id>_mqc.tsv` and prefix the
settings with `#`. Use `file_format: csv` and commas between the same fields to
make a CSV version. The suffixes `_mqc.txt`, `_mqc.log`, and `_mqc.out` also
accept tabular data with the corresponding `file_format`. For the bar chart,
the complete TSV is as follows.

```text
# id: checks
# section_name: Bar chart
# file_format: tsv
# plot_type: bargraph
# pconfig:
#   id: checks_plot
#   title: Bar chart
Sample	Passed	Failed
sample_a	12	3
sample_b	9	4
sample_c	10	1
```

### Tabular file with a separate configuration

Save the tabular example without comment headers, for example in `checks.tsv`.
Add the plot settings to `custom_data` without its `data` key, and use the same
ID as the search pattern key. Run `multiqc . -c multiqc_config.yaml`.

```yaml
custom_data:
  checks:
    section_name: Bar chart
    file_format: tsv
    plot_type: bargraph
    pconfig:
      id: checks_plot
      title: Bar chart
sp:
  checks:
    fn: checks.tsv
```

For CSV, select `file_format: csv` and point the search pattern at the CSV file.
When using tabular heatmap data, put the category labels in the rows and columns.
MultiQC reads them from the file.

### Tabular file without configuration

A filename ending in `_mqc.tsv` or `_mqc.csv` also works without configuration
when MultiQC can infer the plot type from the data layout.

| Output | Layout that MultiQC recognizes |
| --- | --- |
| Bar chart | A non-square table with text headers and numeric data, or category names paired with numbers |
| Line graph | Two numeric columns, or a sample per row with more than four columns and numeric data |
| Scatter plot | Sample names followed by two decimal coordinates, with no header |
| Box plot | One numeric observation per row for a single sample. Set the plot type for a multicolumn box plot. |
| Heatmap | A square table including the header row and label column, with numeric data and text headers |
| Table | A header row and data containing text |
| Violin plot or General Statistics | Requires an explicit plot type |

Set `plot_type` in a header or config file when the layout is ambiguous.
For more input examples, see the [custom content test files](https://github.com/MultiQC/test-data/tree/main/data/custom_content).

# Configuration

## Grouping sections and subsections

If you have multiple content types that you would like to group together with MultiQC sub-sections,
you can do so using the following keys:

```yaml
parent_id: custom_section
parent_name: "Some grouped data"
parent_description: "This parent section contains one or more sub-sections below it"
```

Any custom-content files that share the same `parent_id` will be grouped.

Note that some things, such as `parent_name` are taken from the first file that MultiQC finds
with this `parent_id`. So it's a good idea to specify this in every file.
`parent_description` and `extra` is taken from the first file where it is set.

:::warning
`parent_id` only works within Custom Content.
It is not currently possible to add custom content output into a report section
from a core MultiQC module.
:::

## Order of sections

If you have multiple different Custom Content sections, their order will be random
and may vary between runs. To avoid this, you can specify an order in your MultiQC
config as follows:

```yaml
custom_content:
  order:
    - first_cc_section
    - second_cc_section
```

Each section name should be the ID assigned to that section. You can explicitly set
this (see below), or the Custom Content module will automatically assign an ID.
To find out what your custom content section ID is, generate a report and click
the side navigation to your section. The browser URL should update and show something
that looks like this:

```
multiqc_report.html#my_cc_section
```

The section ID is the part after the `#` (`my_cc_section` in the above section).

Note that any Custom Content sections found that are _not_ specified in the config
will be placed at the top of the report.

## Section configuration

See [Input formats](#input-formats) for where to put these settings. All of these configuration parameters
are optional, and MultiQC will do its best to guess sensible defaults if they are
not specified.

All possible configuration keys and their default values are shown below:

```yaml
id: null # Unique ID for report section.
section_anchor: <id> # Used in report section #soft-links
section_name: <id> # Nice name used for the report section header
section_href: null # External URL for the data, to find more information
description: null # Introductory text to be printed under the section header
helptext: null # Help text to be shown in a collapsible box (toggled with a help button)
section_extra: null # Custom HTML to add after the section description
file_format: null # File format of the data (eg. csv / tsv)
plot_type:
  null # The plot type to visualise the data with.
  # generalstats | table | bargraph | linegraph | boxplot | scatter | heatmap | violin
pconfig: {} # Configuration for the plot.
```

:::info
Data types `generalstats` and `violin` are _only_ possible by setting the above
configuration keys (these can't be guessed by data format).
:::

Note that any _custom content_ data found with the same section `id` will be merged
into the same report section / plot. The other section configuration keys are merged
for each file, with identical keys overwriting what was previously parsed.

This approach means that it's possible to have a single file containing data for multiple
samples, but it's also possible to have one file per sample and still have all of them
summarised.

:::note
If you're using `plot_type: 'generalstats'` then a report section will not be created and
most of the configuration keys above are ignored.
:::

## Plot configuration

Configuration of specific plots follows the same syntax as used when writing modules.
To find out more, please see the later docs. Specifically, the plot config docs for
[bar graphs](../development/plots.md#bar-graphs),
[line graphs](../development/plots.md#line-graphs),
[box plots](../development/plots.md#box-plots),
[scatter plots](../development/plots.md#scatter-plots),
[tables](../development/plots.md#creating-a-table),
[violin plots](../development/plots.md#violin-plots) and
[heatmaps](../development/plots.md#heatmaps).

Wherever you see `pconfig`, any key can be used within the above syntax.

## Tricky extras

Because of the way this module works, there are a few specifics that can trip you up.
Most of these should probably be fixed one day. Feel free to ask for help on the [community forum](https://community.seqera.io/c/multiqc/6), or submit a pull request!
I'll try to keep a list here to help the wary...

### Differences between Tables and General Stats

Although they're both tables, note that general stats configures columns with a list
in the `pconfig` scope (see above example). Files that are just tables use `headers` instead.

### First columns in tables are special

The first column in every table is reserved for the sample name. As such, it shouldn't contain data.
All header configuration will be ignored for the first column. The only exception is name:
this can be tweaked using the somewhat tricky `col1_header` field in the `pconfig` scope (see table docs).
Alternatively, you can customise the column name by including a 'header row' in the first line of the `tsv`
or `csv` itself specifying the column names, with the first column with the name of your choice, and
subsequent columns including the key(s) defined in the header.

### Quoting strings

If you happen to use sample names or other values that appear number-like, and want to prevent MultiQC from attempt to parse them, you can quote them. For example, in this TSV defining a table all values would have been interpreted as numbers if they were not wrapped in quotes `"`:

```
# plot_type: "table"
Sample Name,Size,Representative Id
"01",100,"1446399400_1_131"
"02",120,"782510898_278_395"
```

## Linting

MultiQC has been developed to be as forgiving as possible and will handle lots of
invalid or ignored configurations. This is useful for most users but can make life
difficult when getting MultiQC to work with a new custom content format.

To help with this, you can run MultiQC with the `--strict` flag, which will give
explicit warnings about anything that is not optimally configured. For example:

```bash
multiqc --strict test-data
```

You can alternatively enable the strict mode by setting the environment variable
`MULTIQC_STRICT`, or by setting it into the [config](../getting_started/config.md): `strict: true`.
