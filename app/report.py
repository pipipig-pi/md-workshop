import base64
import gzip
import html
import json
import math
import re
import tempfile
from pathlib import Path

from analysis_guide import CHAIN_DISTANCE_TITLE, CUSTOM_DISTANCE_TITLE, GUIDES, metric_metadata


REPORT_VERSION = 5
REPORT_DATA = re.compile(r'<script type="application/json" id="report-data">(.*?)</script>', re.DOTALL)


def reduce_points(points):
    if len(points) <= 5000:
        return points
    stride = math.ceil(len(points) / 2499)
    sampled = [points[0]]
    for start in range(1, len(points) - 1, stride):
        chunk = points[start:min(start + stride, len(points) - 1)]
        low = min(range(len(chunk)), key=lambda i: chunk[i][1])
        high = max(range(len(chunk)), key=lambda i: chunk[i][1])
        sampled.extend(chunk[index] for index in sorted({low, high}))
    return sampled + [points[-1]]


def write_report(path, name, results, *, files=None, issues=None, selected=None, ligand=False,
                 trajectory_window=None, custom_commands=None, index_note=""):
    data = {key: {**trace, "points": reduce_points(trace["points"]), "count": len(trace["points"])}
            for key, trace in results.items()}
    write_page(path, name, {"metrics": data, "files": files or {},
                            "issues": issues or {}, "selected": selected or [],
                            "trajectory_window": trajectory_window or {}, "custom_commands": custom_commands or {},
                            "index_note": index_note}, ligand=ligand)


def chart_downloads(directory, metrics):
    names = {f"{key}.csv" for key in metrics}
    names.update(trace.get("raw") or f"{key}.xvg" for key, trace in metrics.items())
    directory = directory.resolve()
    downloads = {}
    for name in sorted(names):
        path = directory / name
        if path.name != name or path.suffix.lower() not in {".csv", ".xvg"}:
            continue
        if path.is_file() and path.resolve().parent == directory:
            compressed = gzip.compress(path.read_bytes(), compresslevel=5, mtime=0)
            downloads[name] = base64.b64encode(compressed).decode("ascii")
    return downloads


def updated_distance_title(title):
    if not title.startswith("界面残基距离分析"):
        return title
    tail = title.removeprefix("界面残基距离分析")
    if "自定义选区" in tail:
        return CUSTOM_DISTANCE_TITLE + tail.removeprefix(" · 自定义选区")
    return CHAIN_DISTANCE_TITLE + tail.removeprefix(" · A/B 质心距离")


def updated_report_data(data):
    updated = data.copy()
    updated.pop("surface", None)
    updated["metrics"] = {}
    for key, original in data["metrics"].items():
        trace = {"count": len(original["points"]), **original}
        if key == "distance_ab":
            trace["title"] = updated_distance_title(trace["title"])
            trace["y"] = trace["y"].replace("A/B 质心距离", CHAIN_DISTANCE_TITLE)
        updated["metrics"][key] = trace
    updated["files"] = data.get("files") or {}
    updated["selected"] = list(map(updated_distance_title, data.get("selected") or []))
    updated["issues"] = {updated_distance_title(key): detail for key, detail in (data.get("issues") or {}).items()}
    return updated


def write_page(path, name, data, *, ligand):
    data = updated_report_data(data)
    metrics = {key: {**trace, **metric_metadata(key, trace, ligand=ligand)}
               for key, trace in data["metrics"].items()}
    downloads = {**(data.get("downloads") or {}), **chart_downloads(path.parent, metrics)}
    payload = json.dumps({**data, "metrics": metrics, "guides": GUIDES, "version": REPORT_VERSION,
                          "downloads": downloads},
                         ensure_ascii=False, separators=(",", ":")).replace("<", "\\u003c")
    assets = Path(__file__).parent
    template = (assets / "report-template.html").read_text(encoding="utf-8")
    script = (assets / "report-plots.js").read_text(encoding="utf-8")
    support_image = base64.b64encode((assets / "support-wechat.jpg").read_bytes()).decode("ascii")
    page = (template.replace("{{PROJECT}}", html.escape(name))
            .replace("{{SUPPORT_IMAGE}}", support_image)
            .replace("<!--SCRIPT-->", script).replace("<!--DATA-->", payload))
    temporary = None
    try:
        with tempfile.NamedTemporaryFile("w", encoding="utf-8", dir=path.parent, delete=False) as file:
            temporary = Path(file.name)
            file.write(page)
        temporary.replace(path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def current_report(path, name, *, ligand=False):
    match = REPORT_DATA.search(path.read_text(encoding="utf-8"))
    if not match:
        return path
    data = json.loads(match[1])
    if not isinstance(data.get("metrics"), dict):
        raise ValueError("报告的分析数据格式无效。")
    if data.get("version") == REPORT_VERSION:
        return path
    upgraded = path.with_name(f"report-v{REPORT_VERSION}.html")
    write_page(upgraded, name, data, ligand=ligand)
    return upgraded
