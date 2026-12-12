import ctypes
import sys
import tkinter as tk
from ctypes import wintypes
from tkinter import ttk


def enable_system_dpi():
    if sys.platform != "win32":
        return
    user32 = ctypes.WinDLL("user32", use_last_error=True)
    set_context = getattr(user32, "SetProcessDpiAwarenessContext", None)
    if set_context:
        set_context.argtypes = [ctypes.c_void_p]
        set_context.restype = wintypes.BOOL
        if set_context(ctypes.c_void_p(-2)) or ctypes.get_last_error() == 5:
            return
    user32.SetProcessDPIAware()


def configure_tk_scaling(root):
    if sys.platform != "win32":
        return
    get_dpi = getattr(ctypes.windll.user32, "GetDpiForWindow", None)
    if get_dpi:
        get_dpi.argtypes = [wintypes.HWND]
        get_dpi.restype = wintypes.UINT
        dpi = get_dpi(root.winfo_id())
        if dpi:
            root.tk.call("tk", "scaling", dpi / 72)


def pixels(widget, size):
    dpi = round(float(widget.tk.call("tk", "scaling")) * 72)
    return max(1, round(size * dpi / 96))


def work_bounds(window):
    if sys.platform == "win32":
        user32 = ctypes.windll.user32
        monitor_from_window = user32.MonitorFromWindow
        monitor_from_window.argtypes = [wintypes.HWND, wintypes.DWORD]
        monitor_from_window.restype = wintypes.HANDLE

        class MonitorInfo(ctypes.Structure):
            _fields_ = [("size", wintypes.DWORD), ("monitor", wintypes.RECT),
                        ("work", wintypes.RECT), ("flags", wintypes.DWORD)]

        info = MonitorInfo()
        info.size = ctypes.sizeof(info)
        get_info = user32.GetMonitorInfoW
        get_info.argtypes = [wintypes.HANDLE, ctypes.POINTER(MonitorInfo)]
        get_info.restype = wintypes.BOOL
        if get_info(monitor_from_window(window.winfo_id(), 2), ctypes.byref(info)):
            return info.work.left, info.work.top, info.work.right, info.work.bottom
    return 0, 0, window.winfo_screenwidth(), window.winfo_screenheight()


def size_window(window, preferred=None, minimum=None, *, center_on=None):
    # Keep a newly created dialog hidden while measuring its content for placement.
    show_after_sizing = center_on is not None and not window.winfo_ismapped()
    if show_after_sizing:
        window.withdraw()
    if center_on is not None:
        center_on.update_idletasks()
    left, top, right, bottom = work_bounds(center_on if center_on is not None else window)
    limits = (max(1, right - left - pixels(window, 24)), max(1, bottom - top - pixels(window, 56)))
    if preferred is None:
        window.update_idletasks()
        requested = window.winfo_reqwidth(), window.winfo_reqheight()
    else:
        requested = (pixels(window, size) for size in preferred)
    width, height = (min(size, limit) for size, limit in zip(requested, limits))
    geometry = f"{width}x{height}"
    if center_on is not None:
        x = center_on.winfo_rootx() + (center_on.winfo_width() - width) // 2
        y = center_on.winfo_rooty() + (center_on.winfo_height() - height) // 2
        x = max(left, min(x, right - width - pixels(window, 16)))
        y = max(top, min(y, bottom - height - pixels(window, 42)))
        # Tk reads the signed value after "+" as an absolute desktop coordinate.
        geometry += f"+{x}+{y}"
    window.geometry(geometry)
    if minimum is not None:
        window.minsize(*(min(pixels(window, size), limit) for size, limit in zip(minimum, limits)))
    if show_after_sizing:
        window.deiconify()
    return width, height


class ScrollArea(ttk.Frame):
    def __init__(self, parent, *, width=1, hide_when_fitted=False):
        super().__init__(parent)
        self.canvas = tk.Canvas(self, width=width, height=1, bg="#ffffff", highlightthickness=0)
        scrollbar = ttk.Scrollbar(self, orient="vertical", command=self.canvas.yview)
        if hide_when_fitted:
            self.canvas.grid(row=0, column=0, sticky="nsew")
            scrollbar.grid(row=0, column=1, sticky="ns")
            self.columnconfigure(0, weight=1)
            self.rowconfigure(0, weight=1)

            def update_scrollbar(first, last):
                scrollbar.set(first, last)
                if float(first) == 0 and float(last) == 1:
                    scrollbar.grid_remove()
                else:
                    scrollbar.grid()
            self.canvas.configure(yscrollcommand=update_scrollbar)
        else:
            self.canvas.pack(side="left", fill="both", expand=True)
            scrollbar.pack(side="right", fill="y")
            self.canvas.configure(yscrollcommand=scrollbar.set)
        self.content = ttk.Frame(self.canvas)
        item = self.canvas.create_window((0, 0), window=self.content, anchor="nw")
        self.canvas.bind("<Configure>", lambda event: self.canvas.itemconfigure(item, width=event.width))
        self.content.bind("<Configure>", lambda _event: self.canvas.configure(scrollregion=self.canvas.bbox("all")))
        self.canvas.bind("<MouseWheel>", self.scroll)
        self.content.bind("<MouseWheel>", self.scroll)

    def fit_contents(self):
        self.update_idletasks()
        self.canvas.configure(width=self.content.winfo_reqwidth(), height=self.content.winfo_reqheight())

    def scroll(self, event):
        self.canvas.yview_scroll(-int(event.delta / 120), "units")
        return "break"


def check_image(parent, *, selected=False, disabled=False):
    size = pixels(parent, 17)
    image = tk.PhotoImage(master=parent, width=size, height=size)

    def rectangle(color, *coordinates):
        image.put(color, to=tuple(pixels(parent, value) for value in coordinates))

    rectangle("#a6bbc4" if disabled else "#64838f", 1, 1, 16, 16)
    background = "#edf2f5" if disabled else "#ffffff"
    fill = ("#a6bbc4" if disabled else "#087179") if selected else background
    rectangle(fill, 2, 2, 15, 15)
    if selected:
        for x, y in ((4, 8), (5, 9), (6, 10), (7, 9), (8, 8), (9, 7), (10, 6), (11, 5), (12, 4)):
            rectangle("#ffffff", x, y, x + 2, y + 2)
    return image


def configure_checkbuttons(widget):
    root = widget._root()
    if getattr(root, "_workbench_check_images", None):
        return
    style = ttk.Style(root)
    images = [check_image(root, selected=selected, disabled=disabled)
              for disabled, selected in ((False, False), (False, True), (True, False), (True, True))]
    root._workbench_check_images = images
    blank, tick, disabled_blank, disabled_tick = images
    indicator = "Analysis.Checkbutton.indicator"
    style.element_create(indicator, "image", blank, ("disabled", "selected", disabled_tick),
                         ("disabled", disabled_blank), ("selected", tick), sticky="")
    style.layout("Analysis.TCheckbutton", [
        ("Checkbutton.padding", {"sticky": "nswe", "children": [
            (indicator, {"side": "left"}),
            ("Checkbutton.focus", {"side": "left", "children": [("Checkbutton.label", {"sticky": "w"})]}),
        ]}),
    ])


def label_text_width(label):
    """Leave room for ttk's label border, text overhang and horizontal padding."""
    style = ttk.Style(label)
    padding = label.cget("padding") or style.lookup(label.cget("style") or "TLabel", "padding")
    sides = label.tk.splitlist(padding)
    horizontal = 0
    if sides:
        right = sides[2] if len(sides) >= 3 else sides[0]
        horizontal = label.winfo_pixels(sides[0]) + label.winfo_pixels(right)
    return max(1, label.winfo_width() - horizontal - pixels(label, 4))


def wrap_to_width(label):
    """Wrap to the widget's usable text width."""
    def resize(_event):
        width = label_text_width(label)
        if int(label.cget("wraplength") or 0) != width:
            label.configure(wraplength=width)

    label.bind("<Configure>", resize)
