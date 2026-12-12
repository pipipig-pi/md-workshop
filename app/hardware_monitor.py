"""Read and display device-wide Windows hardware measurements during a job."""

import base64
import csv
import ctypes
import hashlib
import json
import math
import os
import queue
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import time
import tkinter as tk
import winreg
from collections import Counter
from ctypes import wintypes
from dataclasses import dataclass
from itertools import count
from pathlib import Path
from tkinter import messagebox, ttk

from molecular_tools import TOOLS


INTERVAL = 2.0
POWER_MONITOR = TOOLS / "librehardwaremonitor" / "LibreHardwareMonitor.exe"
PAWNIO_SETUP = TOOLS / "pawnio" / "PawnIO_setup.exe"
PAWNIO_SHA256 = "1f519a22e47187f70a1379a48ca604981c4fcf694f4e65b734aaa74a9fba3032"
CPU_POWER_SCRIPT = r"""
$ErrorActionPreference = 'Stop'
$directory = __DIRECTORY__
$active = [IO.Path]::Combine($directory, 'active')
$output = [IO.Path]::Combine($directory, 'watts')
$graphics = [IO.Path]::Combine($directory, 'graphics.json')
$temperatureFile = [IO.Path]::Combine($directory, 'temperature')
$computer = $null
try {
    $parent = [Diagnostics.Process]::GetProcessById(__PARENT__)
    $null = $parent.Handle
    [Reflection.Assembly]::LoadFrom(__LIBRARY__) | Out-Null
    $computer = New-Object LibreHardwareMonitor.Hardware.Computer
    $computer.IsCpuEnabled = $true
    $computer.IsGpuEnabled = $true
    $computer.Open()
    $cpus = @($computer.Hardware | Where-Object { $_.HardwareType -eq 'Cpu' })
    $gpus = @($computer.Hardware | Where-Object { $_.HardwareType -in 'GpuNvidia', 'GpuAmd', 'GpuIntel' })
    while (!$parent.HasExited -and [IO.Directory]::Exists($directory)) {
        if (![IO.File]::Exists($active)) {
            Start-Sleep -Milliseconds 300
            continue
        }
        $total = 0.0
        $temperatures = @()
        foreach ($cpu in $cpus) {
            $cpu.Update()
            $tempSensors = @($cpu.Sensors | Where-Object {
                $_.SensorType -eq 'Temperature' -and $null -ne $_.Value
            })
            foreach ($sensorName in 'CPU Package', 'Core (Tdie)', 'Core (Tctl/Tdie)', 'Core (Tctl)', 'CPU Core') {
                $temperature = ($tempSensors | Where-Object { $_.Name -eq $sensorName } |
                    Select-Object -First 1).Value
                if ($null -ne $temperature -and $temperature -gt 0) {
                    $temperatures += $temperature
                    break
                }
            }
            $package = $cpu.Sensors | Where-Object {
                $_.SensorType -eq 'Power' -and $_.Name -in 'Package', 'CPU Package', 'CPU Package Power'
            } | Select-Object -First 1
            $value = [double]$package.Value
            if ($value -le 0 -or [double]::IsNaN($value) -or [double]::IsInfinity($value)) {
                $total = 0.0
                break
            }
            $total += $value
        }
        try {
            [IO.File]::WriteAllText($output, $total.ToString([Globalization.CultureInfo]::InvariantCulture))
            $maxTemp = ($temperatures | Measure-Object -Maximum).Maximum
            $text = if ($null -ne $maxTemp) { $maxTemp.ToString([Globalization.CultureInfo]::InvariantCulture) } else { '' }
            [IO.File]::WriteAllText($temperatureFile, $text)
        } catch [IO.IOException] {}
        $gpuReadings = @(
            foreach ($gpu in $gpus) {
                $load = $null
                $power = $null
                $temperature = $null
                try {
                    $gpu.Update()
                    $load = $gpu.Sensors | Where-Object {
                        $_.SensorType -eq 'Load' -and $_.Name -eq 'GPU Core' -and $null -ne $_.Value
                    } | Select-Object -First 1
                    if ($null -ne $load) {
                        $load = $load.Value
                    } else {
                        $load = ($gpu.Sensors | Where-Object {
                            $_.SensorType -eq 'Load' -and $_.Name -like 'D3D *' -and $null -ne $_.Value
                        } | Measure-Object -Property Value -Maximum).Maximum
                    }
                    $temperature = ($gpu.Sensors | Where-Object {
                        $_.SensorType -eq 'Temperature' -and $_.Name -eq 'GPU Core'
                    } | Select-Object -First 1).Value
                    $power = ($gpu.Sensors | Where-Object {
                        $_.SensorType -eq 'Power' -and $null -ne $_.Value -and
                        ($_.Name -in 'GPU Package', 'Total Board Power (TBP)' -or
                         ($gpu.HardwareType -eq 'GpuIntel' -and $_.Name -eq 'GPU Power'))
                    } | Select-Object -First 1).Value
                } catch {}
                [PSCustomObject]@{ name = $gpu.Name; vendor = $gpu.HardwareType.ToString().Substring(3).ToLowerInvariant()
                                  load = $load; watts = $power; temperature = $temperature }
            }
        )
        try {
            [IO.File]::WriteAllText($graphics, (ConvertTo-Json -InputObject $gpuReadings -Compress))
        } catch [IO.IOException] {}
        Start-Sleep -Milliseconds 1000
    }
} catch {
    if ([IO.Directory]::Exists($directory)) {
        [IO.File]::WriteAllText([IO.Path]::Combine($directory, 'error'), $_.Exception.Message)
    }
} finally {
    if ($null -ne $computer) { $computer.Close() }
}
"""


def system_times():
    if sys.platform != "win32":
        return None
    counts = [wintypes.FILETIME() for _ in range(3)]
    if not ctypes.windll.kernel32.GetSystemTimes(*(ctypes.byref(value) for value in counts)):
        return None
    return tuple((value.dwHighDateTime << 32) | value.dwLowDateTime for value in counts)


def processor_load(before, after):
    if before is None or after is None:
        return None
    idle, kernel, user = (b - a for a, b in zip(before, after))
    total = kernel + user
    if kernel < idle or idle < 0 or user < 0 or total <= 0:
        return None
    return 100 * (total - idle) / total


def query(executable, *arguments):
    if not executable:
        return ""
    try:
        result = subprocess.run([executable, *arguments], stdin=subprocess.DEVNULL, capture_output=True,
                                text=True, errors="replace", timeout=1.5,
                                creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
    except (OSError, subprocess.TimeoutExpired):
        return ""
    return result.stdout.strip() if result.returncode == 0 else ""


def reading(text, *, maximum=math.inf):
    try:
        number = float(text)
    except (ValueError, TypeError):
        return None
    return number if math.isfinite(number) and 0 <= number <= maximum else None


@dataclass(frozen=True)
class GpuReading:
    index: str
    name: str
    load: float | None
    watts: float | None
    vendor: str = ""
    temperature: float | None = None


class DisplayDevice(ctypes.Structure):
    _fields_ = [("size", wintypes.DWORD), ("device", wintypes.WCHAR * 32),
                ("name", wintypes.WCHAR * 128), ("flags", wintypes.DWORD),
                ("hardware_id", wintypes.WCHAR * 128), ("registry_key", wintypes.WCHAR * 128)]


def compact_gpu(name):
    return re.sub(r"^(?:NVIDIA (?:GeForce )?|AMD (?=Radeon))", "", name.strip(), flags=re.IGNORECASE).replace("(TM)", "")


def discrete_adapter(gpu):
    name = gpu.name.casefold()
    if gpu.vendor == "nvidia":
        return True
    if gpu.vendor == "intel":
        return bool(re.search(r"\barc\s+(?:pro\s+)?[ab]\d{2,3}\b", name))
    if gpu.vendor == "amd":
        return not (re.fullmatch(r"(?:amd\s+)?radeon\s+(?:(?:\(tm\)|tm)\s*)?(?:graphics|\d{3}m(?:\s+graphics)?)", name)
                    or "integrated" in name or "radeon vega " in name)
    return False


def windows_graphics():
    if sys.platform != "win32":
        return ()
    enum = ctypes.windll.user32.EnumDisplayDevicesW
    enum.argtypes = (wintypes.LPCWSTR, wintypes.DWORD, ctypes.POINTER(DisplayDevice), wintypes.DWORD)
    enum.restype = wintypes.BOOL
    adapter_names = {}
    vendors = {"1002": "amd", "10de": "nvidia", "8086": "intel"}
    for index in count():
        adapter = DisplayDevice()
        adapter.size = ctypes.sizeof(adapter)
        if not enum(None, index, ctypes.byref(adapter), 0):
            break
        match = re.match(r"PCI\\VEN_([0-9A-F]{4})", adapter.hardware_id, re.IGNORECASE)
        if not match or not adapter.name:
            continue
        # Windows exposes multiple display outputs for one physical adapter.
        key = adapter.registry_key.rpartition("\\")[0] or adapter.hardware_id
        vendor = vendors.get(match[1].casefold(), "")
        adapter_names.setdefault(key, GpuReading(str(index), compact_gpu(adapter.name), None, None, vendor))
    return tuple(filter(discrete_adapter, adapter_names.values()))


def nvidia_readings(executable):
    output = query(executable, "--query-gpu=index,name,utilization.gpu,power.draw,temperature.gpu", "--format=csv,noheader,nounits")
    devices = []
    for row in csv.reader(output.splitlines(), skipinitialspace=True):
        if len(row) != 5 or not row[0].strip().isdigit():
            continue
        index, name, load, watts, temperature = (value.strip() for value in row)
        devices.append(GpuReading(index, compact_gpu(name), reading(load, maximum=100), reading(watts), "nvidia", reading(temperature, maximum=150)))
    return tuple(devices)


def pawnio_installed():
    try:
        with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE, r"SYSTEM\CurrentControlSet\Services\PawnIO"):
            return True
    except OSError:
        return False


def start_power_reader(directory):
    windows = Path(os.environ.get("SystemRoot", r"C:\Windows"))
    powershell = windows / "System32" / "WindowsPowerShell" / "v1.0" / "powershell.exe"
    library = POWER_MONITOR.with_name("LibreHardwareMonitorLib.dll")
    if not powershell.is_file() or not library.is_file():
        raise OSError("找不到 Windows PowerShell 或 Libre Hardware Monitor 传感器库。")

    def literal(value):
        return "'" + str(value).replace("'", "''") + "'"

    script = (CPU_POWER_SCRIPT.replace("__PARENT__", str(os.getpid()))
              .replace("__DIRECTORY__", literal(directory)).replace("__LIBRARY__", literal(library)))
    encoded = base64.b64encode(script.encode("utf-16-le")).decode("ascii")
    os.startfile(str(powershell), "runas", f"-NoProfile -NonInteractive -EncodedCommand {encoded}", show_cmd=0)


def read_sensor_output(directory, name):
    if directory is None:
        return ""
    path = directory / name
    try:
        written = path.stat().st_mtime
        if time.time() - written > 5 or written < (directory / "active").stat().st_mtime:
            return ""
        return path.read_text(encoding="utf-8")
    except (OSError, UnicodeError):
        return ""


def read_package_power(directory):
    return reading(read_sensor_output(directory, "watts")) or None


def read_graphics_sensors(directory):
    try:
        payload = json.loads(read_sensor_output(directory, "graphics.json"))
    except ValueError:
        return ()
    if not isinstance(payload, list):
        return ()
    devices = (
        GpuReading(str(index), compact_gpu(row["name"]), reading(row.get("load"), maximum=100),
                   reading(row.get("watts")), row["vendor"], reading(row.get("temperature"), maximum=150))
        for index, row in enumerate(payload)
        if isinstance(row, dict) and isinstance(row.get("name"), str) and row["name"].strip()
        and row.get("vendor") in ("amd", "intel", "nvidia")
    )
    return tuple(filter(discrete_adapter, devices))


def graphics_readings(inventory, nvidia, sensors):
    detected = list(nvidia)
    detected.extend(gpu for gpu in sensors if not nvidia or gpu.vendor != "nvidia")
    missing = Counter(gpu.vendor for gpu in inventory) - Counter(gpu.vendor for gpu in detected)
    names = Counter((gpu.vendor, gpu.name.casefold()) for gpu in detected)
    for gpu in inventory:
        key = (gpu.vendor, gpu.name.casefold())
        if names[key]:
            names[key] -= 1
        elif missing[gpu.vendor]:
            detected.append(gpu)
            missing[gpu.vendor] -= 1
    return tuple(detected)


def sample_hardware(stop, publish, sensor_directory, inventory):
    nvidia = shutil.which("nvidia-smi.exe")
    previous = system_times()
    if stop.wait(0.25):
        return
    while not stop.is_set():
        started = time.monotonic()
        current = system_times()
        load = processor_load(previous, current)
        previous = current
        native = nvidia_readings(nvidia)
        if stop.is_set():
            return
        directory = sensor_directory()
        gpus = graphics_readings(inventory, native, read_graphics_sensors(directory))
        temperature = reading(read_sensor_output(directory, "temperature"), maximum=150)
        publish(load, read_package_power(directory), temperature, gpus)
        if stop.wait(max(0.0, INTERVAL - (time.monotonic() - started))):
            return


class HardwareMonitor(ttk.LabelFrame):
    def __init__(self, parent):
        super().__init__(parent, padding=(8, 5))
        self.result_queue = queue.SimpleQueue()
        self.worker = None
        self.stop = None
        self.generation = 0
        self.active = False
        self.graphic_adapters = windows_graphics()
        self.power_session = None
        self.power_directory = None
        self.rows = []

        title = ttk.Frame(self)
        self.configure(labelwidget=title)
        ttk.Label(title, text="实时硬件监控").pack(side="left", padx=(2, 6))
        ttk.Style(self).configure("Monitor.TButton", padding=(4, 2))
        self.power_button = ttk.Button(title, text="启动传感器", command=self.launch_power_monitor,
                                       style="Monitor.TButton")
        self.power_button.pack(side="left")
        self.caption = tk.StringVar(self, "等待计算")
        ttk.Label(self, textvariable=self.caption, style="Muted.TLabel").pack(anchor="w")

        self.table = ttk.Frame(self)
        self.table.pack(fill="x", pady=(4, 1))
        self.table.columnconfigure((0, 1, 2, 3), weight=1)
        self.show_measurements(None, None, None, ())
        self.bind("<Destroy>", self.close_monitor, add="+")

    def launch_power_monitor(self):
        if not POWER_MONITOR.is_file():
            messagebox.showerror("无法启动功耗监测",
                                 "工具目录中缺少 Libre Hardware Monitor。", parent=self.winfo_toplevel())
            return
        if self.power_directory is not None:
            return
        session = None
        try:
            if not pawnio_installed():
                if not PAWNIO_SETUP.is_file():
                    raise OSError("工具目录中缺少 PawnIO 安装器。")
                if hashlib.sha256(PAWNIO_SETUP.read_bytes()).hexdigest() != PAWNIO_SHA256:
                    raise OSError("内置 PawnIO 安装器的 SHA-256 校验失败。")
                if messagebox.askyesno("安装 PawnIO", "需要安装内置 PawnIO 才能读取 CPU 传感器。现在打开安装器？",
                                       parent=self.winfo_toplevel()):
                    os.startfile(str(PAWNIO_SETUP), "runas", cwd=str(PAWNIO_SETUP.parent))
                    self.caption.set("安装后再点击「启动传感器」")
                return
            session = tempfile.TemporaryDirectory(prefix="gmx-cpu-power-", ignore_cleanup_errors=True)
            directory = Path(session.name)
            # Keep both files owned and readable by the workbench user after the elevated update.
            (directory / "watts").touch()
            (directory / "temperature").touch()
            (directory / "graphics.json").touch()
            (directory / "error").touch()
            if self.active:
                (directory / "active").touch()
            start_power_reader(directory)
        except OSError as error:
            if session is not None:
                session.cleanup()
            if getattr(error, "winerror", None) != 1223:
                messagebox.showerror("无法启动功耗监测", str(error), parent=self.winfo_toplevel())
            return
        self.power_session, self.power_directory = session, directory
        self.power_button.configure(state="disabled")

    def check_power_reader(self):
        if self.power_directory is None:
            return
        try:
            failed = (self.power_directory / "error").stat().st_size > 0
        except OSError:
            failed = True
        if failed:
            self.power_session.cleanup()
            self.power_session = None
            self.power_directory = None
            self.power_button.configure(state="normal")
            self.caption.set("CPU 功耗监测未就绪")

    def tick(self, active):
        self.check_power_reader()
        if active != self.active:
            self.active = active
            self.generation += 1
            if self.stop is not None:
                self.stop.set()
            if self.power_directory is not None:
                marker = self.power_directory / "active"
                if active:
                    marker.touch()
                else:
                    marker.unlink(missing_ok=True)
            self.caption.set("本机设备读数" if active else "等待计算")
            self.show_measurements(None, None, None, ())
        if active and (self.worker is None or not self.worker.is_alive()):
            self.stop = threading.Event()
            sample_generation = self.generation

            def publish(*readings):
                self.result_queue.put((sample_generation, readings))

            self.worker = threading.Thread(target=sample_hardware,
                                           args=(self.stop, publish, lambda: self.power_directory, self.graphic_adapters),
                                           daemon=True)
            self.worker.start()
        while not self.result_queue.empty():
            generation, readings = self.result_queue.get_nowait()
            if active and generation == self.generation:
                self.show_measurements(*readings)

    def show_measurements(self, cpu_load, cpu_watts, cpu_temperature, gpus):
        devices = [("CPU", cpu_temperature, cpu_load, cpu_watts)]
        gpus = gpus or self.graphic_adapters
        devices.extend((f"GPU {index}" if len(gpus) > 1 else "GPU", gpu.temperature, gpu.load, gpu.watts)
                       for index, gpu in enumerate(gpus, 1))
        if len(devices) != len(self.rows):
            for row in self.rows:
                for label in row:
                    label.destroy()
            self.rows = []
            for index in range(len(devices)):
                row = tuple(ttk.Label(self.table, anchor="w" if column == 0 else "e",
                                      padding=(4, 0, 0, 0) if column else 0)
                            for column in range(4))
                for column, label in enumerate(row):
                    label.grid(row=index, column=column, sticky="ew")
                self.rows.append(row)
        for (device, temperature, load, watts), (kind, temp, percent, power) in zip(devices, self.rows):
            kind.configure(text=device)
            temp.configure(text=f"{temperature:.0f} °C" if temperature is not None else "— °C")
            percent.configure(text=f"{load:.0f}%" if load is not None else "—%")
            power.configure(text=f"{watts:.1f} W" if watts is not None else "— W")

    def close_monitor(self, event):
        if event.widget is self:
            if self.stop is not None:
                self.stop.set()
            if self.power_session is not None:
                self.power_session.cleanup()
