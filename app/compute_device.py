
"""Choose an effective device for an installed Windows GROMACS engine."""

import ctypes
import os

from command_parameters import arguments_by_flag

DISABLE_GPU = "GMX_DISABLE_GPU_DETECTION"
OFFLOAD_FLAGS = ("-nb", "-pme", "-pmefft", "-bonded", "-update")
GPU_ONLY_FLAGS = ("-gpu_id", "-gputasks")


def cuda_unavailable():
    if DISABLE_GPU in os.environ:
        return f"环境变量 {DISABLE_GPU} 已禁用 GPU 检测"
    try:
        driver = ctypes.WinDLL("nvcuda.dll", winmode=0x800)
        driver.cuGetErrorName.argtypes = (ctypes.c_int, ctypes.POINTER(ctypes.c_char_p))
        driver.cuInit.argtypes = (ctypes.c_uint,)
        driver.cuDeviceGetCount.argtypes = (ctypes.POINTER(ctypes.c_int),)
        count = ctypes.c_int()
        error = driver.cuInit(0) or driver.cuDeviceGetCount(ctypes.byref(count))
        if error:
            name = ctypes.c_char_p()
            driver.cuGetErrorName(error, ctypes.byref(name))
            reason = name.value.decode("ascii") if name.value else str(error)
            return f"CUDA 驱动初始化失败（{reason}）"
        if not count.value:
            return "CUDA 驱动未发现可用 GPU"
    except (OSError, AttributeError):
        return "Windows 找不到可用的 NVIDIA CUDA 驱动"
    return ""


def effective_device(requested, backend):
    if requested == "cpu":
        return "cpu", ""
    backend = backend.strip().casefold()
    if backend in {"disabled", "none", "no"}:
        reason = "当前 GROMACS 未编译 GPU 支持"
    elif backend.startswith("cuda"):
        reason = cuda_unavailable()
    else:
        reason = ""
    if reason and requested == "gpu":
        raise ValueError(f"无法使用 GPU。{reason}。")
    return ("cpu", reason) if reason else (requested, "")


def cpu_arguments(arguments):
    positional, options = arguments_by_flag(arguments)
    for flag in GPU_ONLY_FLAGS:
        options.pop(flag, None)
    for flag in OFFLOAD_FLAGS:
        if flag in options or flag in {"-nb", "-pme"}:
            options[flag] = ["cpu"]
    return [*positional, *(item for flag, values in options.items() for item in (flag, *values))]

