import sys
import traceback
from pathlib import Path
import runpy


if __name__ == "__main__":
    app = Path(__file__).resolve().parent
    sys.path.insert(0, str(app))
    try:
        runpy.run_path(str(app / "workbench.py"), run_name="__main__")
    except Exception:
        import ctypes
        ctypes.windll.user32.MessageBoxW(None, traceback.format_exc(), "GROMACS 工作台启动失败", 0x10)
        raise
