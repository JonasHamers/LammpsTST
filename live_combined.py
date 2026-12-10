#!/usr/bin/env python3
"""Display completed combined snapshots in an X11 window (XQuartz on macOS)."""
import ctypes as C
import ctypes.util
from pathlib import Path
import queue
import sys
import threading
import time
import traceback

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from plot_ecm import plot_combined


class Visual(C.Structure):
    _fields_ = [("ext_data", C.c_void_p), ("visualid", C.c_ulong),
                ("visual_class", C.c_int), ("red_mask", C.c_ulong),
                ("green_mask", C.c_ulong), ("blue_mask", C.c_ulong),
                ("bits_per_rgb", C.c_int), ("map_entries", C.c_int)]


class XImage(C.Structure):
    _fields_ = [("width", C.c_int), ("height", C.c_int), ("xoffset", C.c_int),
                ("format", C.c_int), ("data", C.c_void_p), ("byte_order", C.c_int),
                ("bitmap_unit", C.c_int), ("bitmap_bit_order", C.c_int),
                ("bitmap_pad", C.c_int), ("depth", C.c_int),
                ("bytes_per_line", C.c_int), ("bits_per_pixel", C.c_int)]


class XEvent(C.Union):
    _fields_ = [("type", C.c_int), ("pad", C.c_long * 24)]


def main():
    if len(sys.argv) != 2:
        raise SystemExit("usage: live_combined.py FRAME_DIRECTORY")
    frames = Path(sys.argv[1])
    pending = queue.Queue(maxsize=1)

    def receive_frames():
        for line in sys.stdin:
            try:
                step = int(line.strip())
            except ValueError:
                continue
            try:
                pending.get_nowait()
            except queue.Empty:
                pass
            pending.put_nowait(step)

    library = ctypes.util.find_library("X11") or "/opt/X11/lib/libX11.dylib"
    x = C.CDLL(library)
    libc = C.CDLL(None)

    def bind(name, result, *args):
        func = getattr(x, name)
        func.restype = result
        func.argtypes = args
        return func

    ptr, window, integer = C.c_void_p, C.c_ulong, C.c_int
    open_display = bind("XOpenDisplay", ptr, C.c_char_p)
    screen = bind("XDefaultScreen", integer, ptr)
    root_window = bind("XRootWindow", window, ptr, integer)
    visual = bind("XDefaultVisual", C.POINTER(Visual), ptr, integer)
    depth = bind("XDefaultDepth", integer, ptr, integer)
    create_window = bind("XCreateSimpleWindow", window, ptr, window, integer, integer,
                         C.c_uint, C.c_uint, C.c_uint, window, window)
    select = bind("XSelectInput", integer, ptr, window, C.c_long)
    store_name = bind("XStoreName", integer, ptr, window, C.c_char_p)
    map_window = bind("XMapWindow", integer, ptr, window)
    resize = bind("XResizeWindow", integer, ptr, window, C.c_uint, C.c_uint)
    create_gc = bind("XCreateGC", ptr, ptr, window, C.c_ulong, ptr)
    create_image = bind("XCreateImage", C.POINTER(XImage), ptr, C.POINTER(Visual),
                        C.c_uint, integer, integer, ptr, C.c_uint, C.c_uint,
                        integer, integer)
    put_image = bind("XPutImage", integer, ptr, window, ptr, C.POINTER(XImage),
                     integer, integer, integer, integer, C.c_uint, C.c_uint)
    destroy_image = bind("XDestroyImage", integer, C.POINTER(XImage))
    pending_events = bind("XPending", integer, ptr)
    next_event = bind("XNextEvent", integer, ptr, C.POINTER(XEvent))
    flush = bind("XFlush", integer, ptr)
    destroy_window = bind("XDestroyWindow", integer, ptr, window)
    close_display = bind("XCloseDisplay", integer, ptr)
    intern_atom = bind("XInternAtom", window, ptr, C.c_char_p, integer)
    set_protocols = bind("XSetWMProtocols", integer, ptr, window, C.POINTER(window), integer)
    libc.malloc.argtypes = [C.c_size_t]
    libc.malloc.restype = ptr

    display = open_display(None)
    if not display:
        raise RuntimeError("Cannot open X11 display. Start XQuartz and check DISPLAY.")
    sc = screen(display)
    vis = visual(display, sc)
    dep = depth(display, sc)
    win = create_window(display, root_window(display, sc), 50, 50, 800, 200, 0, 0, 0xffffff)
    select(display, win, (1 << 15) | (1 << 17))  # ExposureMask, StructureNotifyMask
    store_name(display, win, b"Live CPM-PDE-ECM - waiting for first frame")
    delete = window(intern_atom(display, b"WM_DELETE_WINDOW", 0))
    set_protocols(display, win, C.byref(delete), 1)
    gc = create_gc(display, win, 0, None)
    map_window(display, win)
    flush(display)
    threading.Thread(target=receive_frames, daemon=True).start()
    current = None
    running = True

    def draw():
        if current:
            image = current.contents
            put_image(display, win, gc, current, 0, 0, 0, 0, image.width, image.height)
            flush(display)

    def channel(values, mask):
        shift = (mask & -mask).bit_length() - 1
        maximum = mask >> shift
        return ((values.astype(np.uint32) * maximum // 255) << shift) & mask

    try:
        while running:
            while pending_events(display):
                event = XEvent()
                next_event(display, C.byref(event))
                if event.type == 12:  # Expose
                    draw()
                elif event.type == 33 and event.pad[4] == delete.value:  # ClientMessage
                    running = False
                elif event.type == 17:  # DestroyNotify
                    running = False
            try:
                step = pending.get_nowait()
            except queue.Empty:
                time.sleep(0.05)
                continue
            fig = None
            try:
                fig = plot_combined(frames / f"step_{step}")
                fig.canvas.draw()
                rgba = np.asarray(fig.canvas.buffer_rgba())
                height, width = rgba.shape[:2]
                image = create_image(display, vis, dep, 2, 0, None, width, height, 32, 0)
                if not image:
                    raise RuntimeError("XCreateImage failed")
                info = image.contents
                if info.bits_per_pixel != 32:
                    destroy_image(image)
                    raise RuntimeError(f"Unsupported X11 pixel depth: {info.bits_per_pixel} bits per pixel")
                pixels = (channel(rgba[:, :, 0], vis.contents.red_mask) |
                          channel(rgba[:, :, 1], vis.contents.green_mask) |
                          channel(rgba[:, :, 2], vis.contents.blue_mask))
                byteorder = "<u4" if info.byte_order == 0 else ">u4"
                packed = pixels.astype(byteorder).view(np.uint8).reshape(height, width * 4)
                size = info.bytes_per_line * height
                data = libc.malloc(size)
                if not data:
                    destroy_image(image)
                    raise MemoryError("Could not allocate X11 image")
                info.data = data
                for row in range(height):
                    C.memmove(data + row * info.bytes_per_line, packed[row].ctypes.data, width * 4)
                if current:
                    destroy_image(current)
                current = image
                resize(display, win, width, height)
                store_name(display, win, f"Live CPM-PDE-ECM - MCS {step}".encode())
                draw()
                print(f"Displayed MCS {step}", flush=True)
            except Exception:
                print(f"Live plot failed for MCS {step}:", file=sys.stderr, flush=True)
                traceback.print_exc()
            finally:
                if fig is not None:
                    plt.close(fig)
    finally:
        if current:
            destroy_image(current)
        destroy_window(display, win)
        close_display(display)


if __name__ == "__main__":
    main()
