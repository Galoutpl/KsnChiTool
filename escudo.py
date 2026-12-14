"""Encabezado comun (escudo + titulos) y soporte de pantallas de alta resolucion (Windows 125-200 %)."""
import os
import sys
import tkinter as tk
from tkinter import ttk

# Sin esto Windows "estira" la ventana como una foto cuando la escala es >100 % y todo sale pixelado.
if sys.platform.startswith("win"):
    try:
        import ctypes
        try:
            ctypes.windll.shcore.SetProcessDpiAwareness(1)
        except Exception:
            ctypes.windll.user32.SetProcessDPIAware()
    except Exception:
        pass


def factor(root):
    """1.0 a 100 %, 1.25 a 125 %, 1.5 a 150 %..."""
    try:
        return max(1.0, root.winfo_fpixels("1i") / 96.0)
    except Exception:
        return 1.0


def geom(root, texto):
    """'880x900' escalado a la pantalla y sin pasar del tamano del monitor."""
    w, h = (int(v) for v in texto.split("x"))
    f = factor(root)
    w = min(int(w * f), int(root.winfo_screenwidth() * 0.95))
    h = min(int(h * f), int(root.winfo_screenheight() * 0.90))
    return f"{w}x{h}"


def cargar_escudo(alto):
    """Busca escudo.png junto al programa (o dentro del .exe) y lo reduce con suavizado."""
    dirs = [getattr(sys, "_MEIPASS", ""), os.path.dirname(sys.executable), os.path.dirname(os.path.abspath(__file__))]
    for d in dirs:
        p = os.path.join(d, "escudo.png")
        if d and os.path.exists(p):
            try:
                from PIL import Image, ImageTk
                im = Image.open(p).convert("RGBA")
                w = max(1, round(im.width * alto / im.height))
                return ImageTk.PhotoImage(im.resize((w, alto), Image.LANCZOS))
            except Exception:
                pass
            try:
                img = tk.PhotoImage(file=p)
                f = max(1, -(-img.height() // alto))
                return img.subsample(f, f) if f > 1 else img
            except tk.TclError:
                return None
    return None


def encabezado(master, titulo, subtitulo, color):
    """Barra superior: escudo a la izquierda, textos centrados."""
    f = factor(master)
    try:
        ttk.Style(master).configure("Treeview", rowheight=int(20 * f))
    except Exception:
        pass
    fr = tk.Frame(master, bg=color)
    fr.pack(fill="x")
    img = cargar_escudo(int(72 * f))
    if img is not None:
        lb = tk.Label(fr, image=img, bg=color)
        lb.image = img
        lb.place(x=int(10 * f), rely=0.5, anchor="w")
    extra = max(0, (img.height() + int(14 * f) - int(56 * f)) // 2) if img is not None else 0
    tk.Label(fr, text=titulo, bg=color, fg="white", font=("Segoe UI", 13, "bold")).pack(pady=(int(10 * f) + extra, 0))
    tk.Label(fr, text=subtitulo, bg=color, fg="white", font=("Segoe UI", 10)).pack(pady=(0, int(10 * f) + extra))
    if img is not None:
        lb.lift()
    return fr
