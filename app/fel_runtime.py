"""Locate the dedicated FEL plotting environment in the workbench package."""

from dataclasses import dataclass
import json
from pathlib import Path
import subprocess

from molecular_tools import PYMOL_PYTHON, TOOLS


FEL_DIR = TOOLS / "FEL"
REFERENCE_DIR = FEL_DIR / "reference"
SITE_PACKAGES = FEL_DIR / "site-packages"
PROBE = """
import importlib
import importlib.metadata
import json
from pathlib import Path
import sys
target = Path(sys.path[0]).resolve()
packages = {
    "numpy": "numpy", "matplotlib": "matplotlib", "scipy": "scipy",
    "contourpy": "contourpy", "cycler": "cycler", "fonttools": "fontTools",
    "kiwisolver": "kiwisolver", "packaging": "packaging", "pillow": "PIL",
    "pyparsing": "pyparsing", "python-dateutil": "dateutil", "tzdata": "tzdata",
}
versions = {}
for package, module in packages.items():
    try:
        loaded = importlib.import_module(module)
        if not Path(loaded.__file__).resolve().is_relative_to(target):
            raise RuntimeError("module did not load from the bundled directory")
        versions[package] = importlib.metadata.version(package)
    except Exception as error:
        print(f"{package}: {error}", file=sys.stderr)
        sys.exit(1)
try:
    from scipy.interpolate import griddata
    from matplotlib.backends.backend_agg import FigureCanvasAgg
except Exception as error:
    print(f"matplotlib/scipy: {error}", file=sys.stderr)
    sys.exit(1)
print(json.dumps(versions))
"""


@dataclass(frozen=True)
class PlotRuntime:
    python: Path
    target: Path
    versions: dict

    def command(self, arguments):
        if arguments[0] == "-c":
            body, forwarded = arguments[1], arguments[2:]
        else:
            body, forwarded = "import runpy; sys.argv.pop(0); runpy.run_path(sys.argv[0], run_name='__main__')", arguments
        bootstrap = "import sys; sys.path.insert(0, sys.argv.pop(1)); " + body
        return [str(self.python), "-I", "-B", "-X", "utf8", "-c", bootstrap, str(self.target), *forwarded]


def find_runtime():
    if not PYMOL_PYTHON.is_file():
        raise ValueError(f"找不到内置 Python。请从完整工作台包恢复 {PYMOL_PYTHON}。")
    if not SITE_PACKAGES.is_dir():
        raise ValueError(f"找不到 FEL 离线依赖。请从完整工作台包恢复 {SITE_PACKAGES}。")
    candidate = PlotRuntime(PYMOL_PYTHON, SITE_PACKAGES, {})
    try:
        run = subprocess.run(candidate.command(["-c", PROBE]), stdin=subprocess.DEVNULL, capture_output=True,
                             encoding="utf-8", errors="replace", timeout=25, creationflags=subprocess.CREATE_NO_WINDOW)
        if run.returncode:
            message = (run.stderr or run.stdout).strip()
            raise RuntimeError(message.splitlines()[-1] if message else f"Python 错误代码 {run.returncode}")
        versions = json.loads(run.stdout.strip().splitlines()[-1])
    except (OSError, ValueError, RuntimeError, IndexError, subprocess.TimeoutExpired) as error:
        raise ValueError(f"无法加载 FEL 离线依赖。{error}\n请从完整工作台包恢复 {SITE_PACKAGES}。") from error
    return PlotRuntime(PYMOL_PYTHON, SITE_PACKAGES, versions)

