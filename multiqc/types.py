import dataclasses
import io
from enum import Enum
from typing import ClassVar, Generic, NewType, Optional, TypeVar, Union

from pydantic import BaseModel, Field, field_validator

# typing.TypedDict only supports Generic from Python 3.11
from typing_extensions import TypedDict

Anchor = NewType("Anchor", str)
ModuleId = NewType("ModuleId", str)
SectionId = NewType("SectionId", str)

ColumnKey = NewType("ColumnKey", str)
SectionKey = NewType("SectionKey", str)
SampleName = NewType("SampleName", str)
SampleGroup = NewType("SampleGroup", str)


@dataclasses.dataclass
class SoftwareVersionMetadata:
    """
    FAIR metadata about a software tool, shown alongside its version(s) in the
    Software Versions section of the report: the software license and its
    citation DOI(s).
    """

    license: str | None = None
    license_url: str | None = None
    doi: list[str] = dataclasses.field(default_factory=list)


class FileDict(TypedDict):
    fn: str
    root: str
    sp_key: str


FT = TypeVar("FT", bound=str | io.IOBase | None)


class LoadedFileDict(TypedDict, Generic[FT]):
    fn: str
    root: str
    sp_key: str
    s_name: str
    f: FT


class PlotType(Enum):
    """
    Plot labels used in custom content, as well as in JS to load plot into Plotly-js
    """

    BAR = "bar plot"
    LINE = "x/y line"
    BOX = "box plot"
    SCATTER = "scatter plot"
    VIOLIN = "violin plot"
    TABLE = "table"
    HEATMAP = "heatmap"
    SEQCONTENT = "seqcontent"
    HTML = "html"
    IMAGE = "image"
    GENERALSTATS = "generalstats"

    @staticmethod
    def from_str(val: Union[str, None, "PlotType"]) -> Optional["PlotType"]:
        if val is None:
            return None
        if isinstance(val, PlotType):
            return val
        if val in ["bar", "bargraph", "bar_graph", "bar graph", "barplot", "bar plot", "bar_plot"]:
            return PlotType.BAR
        elif val in [
            "line",
            "linegraph",
            "line_graph",
            "line graph",
            "lineplot",
            "line_plot",
            "line plot",
            "xy_line",
            "x/y line",
        ]:
            return PlotType.LINE
        elif val in ["box", "boxplot", "box_plot", "box plot"]:
            return PlotType.BOX
        elif val in ["scatter", "scatterplot", "scatter_plot", "scatter plot"]:
            return PlotType.SCATTER
        elif val in ["violin", "beeswarm", "violinplot", "violin_plot", "violin plot"]:
            return PlotType.VIOLIN
        elif val == "heatmap":
            return PlotType.HEATMAP
        elif val in ["seqcontent", "seq_content", "seq content"]:
            return PlotType.SEQCONTENT
        elif val == "table":
            return PlotType.TABLE
        elif val == "html":
            return PlotType.HTML
        elif val == "image":
            return PlotType.IMAGE
        elif val in ["generalstats", "general_stats", "general stats"]:
            return PlotType.GENERALSTATS
        return None


@dataclasses.dataclass
class SampleNameMeta:
    original_name: SampleName
    trimmed_name: SampleName | None = None
    trimmed_suffixes: list[str] = dataclasses.field(default_factory=list)
    group: SampleGroup | None = None
    labels: list[str] = dataclasses.field(default_factory=list)


class SectionAlert(BaseModel):
    valid_levels: ClassVar[set[str]] = {"primary", "secondary", "success", "danger", "warning", "info", "light", "dark"}

    message: str
    level: str = "info"
    affected_samples: list[str] = Field(default_factory=list)

    @field_validator("level")
    @classmethod
    def validate_level(cls, level: str) -> str:
        if level not in cls.valid_levels:
            valid_levels = ", ".join(sorted(cls.valid_levels))
            raise ValueError(f"Alert level must be one of: {valid_levels}")
        return level


class Section(BaseModel):
    name: str
    anchor: Anchor
    id: SectionId  # unlike anchor, doesn't have to be different from the module or plot ids
    description: str
    module: str
    module_anchor: Anchor
    module_info: str = ""
    comment: str = ""
    helptext: str = ""
    content_before_plot: str = ""
    content: str = ""
    plot: str = ""
    print_section: bool = True
    plot_anchor: Anchor | None = None
    ai_summary: str = ""
    status_bar_html: str = ""
    alerts: list[SectionAlert] = Field(default_factory=list)
