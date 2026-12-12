"""Shared configuration for the FEL window and plotting process."""

from dataclasses import dataclass, fields
import math


COLORMAPS = {"彩虹（jet）": "jet", "蓝绿黄（viridis）": "viridis",
             "紫橙黄（plasma）": "plasma", "青黄（cividis）": "cividis",
             "红蓝（coolwarm）": "coolwarm"}
METHODS_2D = {"双线性": "bilinear", "最近邻": "nearest", "双三次": "bicubic"}
METHODS_3D = {"三次": "cubic", "线性": "linear", "最近邻": "nearest", "关闭": "none"}


@dataclass(frozen=True)
class PlotStyle:
    cmap2: str = "jet"
    method2: str = "bilinear"
    width2: float = 6.4
    height2: float = 4.8
    dpi2: int = 600
    xticks2: int = 4
    yticks2: int = 4
    cmap3: str = "jet"
    method3: str = "cubic"
    width3: float = 8
    height3: float = 6
    dpi3: int = 300
    refine: int = 4
    rows: int = 200
    columns: int = 200
    elevation: float = 15
    azimuth: float = 45
    projection: bool = True
    contours: int = 50
    alpha: float = 0.6
    title2: str = "Gibbs Energy Landscape"
    title3: str = "Gibbs Energy Landscape"
    xlabel: str = "RMSD (nm)"
    ylabel: str = "RG (nm)"
    energy_label: str = "Relative free energy (kJ/mol)"
    low: float | None = None
    high: float | None = None

    @classmethod
    def parse(cls, values):
        settings = {}
        defaults = cls()
        ranges = {
            "xticks2": (2, 20), "yticks2": (2, 20), "refine": (1, 12),
            "rows": (2, 1000), "columns": (2, 1000), "elevation": (-90, 90),
            "azimuth": (-360, 360), "alpha": (0, 1), "contours": (2, 200),
            **{f"{size}{i}": (2, 30) for size in ("width", "height") for i in (2, 3)},
            "dpi2": (72, 1200), "dpi3": (72, 1200),
        }
        choices = {"cmap2": COLORMAPS, "cmap3": COLORMAPS, "method2": METHODS_2D, "method3": METHODS_3D}
        for field in fields(cls):
            key = field.name
            default = getattr(defaults, key)
            value = values.get(key, default)
            if key in choices:
                if value not in choices[key].values():
                    raise ValueError("请选择有效的色图和插值方法。")
            elif key in ranges or key in {"low", "high"}:
                if key in {"low", "high"} and value in ("", None):
                    value = None
                else:
                    try:
                        value = int(value) if isinstance(default, int) else float(value)
                    except (ValueError, TypeError) as error:
                        raise ValueError("绘图参数中有无效的数字，请检查图尺寸、插值和色条设置。") from error
                    low, high = ranges.get(key, (-1e6, 1e6))
                    if not math.isfinite(value) or not low <= value <= high:
                        raise ValueError(f"绘图参数超出范围（{low:g}–{high:g}）。请检查填写的数值。")
            settings[key] = value
        style = cls(**settings)
        if style.low is not None and style.high is not None and style.low >= style.high:
            raise ValueError("色条上限须大于下限。")
        if any(w*h*d*d > 40_000_000 for w, h, d in (
                (style.width2, style.height2, style.dpi2), (style.width3, style.height3, style.dpi3))):
            raise ValueError("图片超过 4,000 万像素，请降低 DPI 或缩小尺寸。")
        return style

    def validate_grid_size(self, nx, ny):
        if self.method3 != "none" and nx * ny * self.refine ** 2 > 1_000_000:
            raise ValueError("插值网格超过 100 万点，请降低 3D 网格细化倍数或 SHAM 网格数。")

