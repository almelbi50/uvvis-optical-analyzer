# ==============================================================================
# Phy-Lab UV-Vis Optical Analyzer — desktop application (Windows)
# phy-lab.com
#
# A Tkinter front-end for uvvis_optical.core (same analysis engine as the Colab tool).
# Build:  python packaging/build_exe.py
# ==============================================================================

import os, sys, re, webbrowser, traceback
import tkinter as tk
from tkinter import ttk, filedialog, messagebox
import tkinter.font as tkfont

import matplotlib
matplotlib.use("TkAgg")
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk

try:
    from . import core
except ImportError:          # run as a plain script / PyInstaller entry point
    from uvvis_optical import core

APP_NAME = "Phy-Lab UV-Vis Optical Analyzer"
P = core.PHY
TRANS = [("مباشر مسموح", "direct"), ("غير مباشر مسموح", "indirect"), ("مباشر ممنوع", "direct-forbidden"),
         ("غير مباشر ممنوع", "indirect-forbidden")]
SUBS = [("غير محددة", "unknown"), ("زجاج عادي", "soda-lime"), ("كوارتز", "quartz"), ("بلا ركيزة", "none")]
METH = [("تلقائي", "auto"), ("مع تصحيح الانعكاس", "r-corrected"), ("من النفاذية وحدها", "t-only")]
BASE = [("طرح المنطقة الشفافة", "transparent"), ("دون طرح", "none")]
NMOD = [("غشاء على ركيزة", "film-on-substrate"), ("سطح واحد", "single-surface"), ("لا تحسبه", "none")]
UNITS = [("تلقائية", None), ("نانومتر", "nm"), ("ميكرومتر", "um")]
Q_AR = core._Q_AR


def resource(*parts):
    base = getattr(sys, "_MEIPASS", os.path.dirname(os.path.abspath(__file__)))
    return os.path.join(base, *parts)


def register_private_fonts():
    """Make Tosh A available to Tk for this process only (no installation)."""
    if sys.platform != "win32":
        return False
    import ctypes
    ok = False
    for f in ("ToshA-Regular.ttf", "ToshA-Bold.ttf"):
        path = resource("assets", f)
        if os.path.exists(path):
            ok |= bool(ctypes.windll.gdi32.AddFontResourceExW(path, 0x10, 0))   # FR_PRIVATE
    return ok


def _safe(name):
    return re.sub(r"[^A-Za-z0-9_-]+", "_", os.path.splitext(name)[0])[:40]


class App(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title(f"{APP_NAME}  v{core.VERSION}")
        self.k = max(1.0, float(self.tk.call("tk", "scaling")) / (96 / 72))
        sw, sh = self.winfo_screenwidth(), self.winfo_screenheight()
        self.geometry(f"{min(self.px(1400), sw - 40)}x{min(self.px(900), sh - 80)}+20+10")
        self.minsize(min(self.px(1080), sw - 40), min(self.px(660), sh - 80))
        if self.px(1400) > sw or self.px(900) > sh:
            self.state("zoomed")
        self.configure(bg=P["paper"])
        try:
            self.iconbitmap(resource("assets", "phy-lab.ico"))
        except tk.TclError:
            pass
        fam = "Tosh A" if "Tosh A" in tkfont.families(self) else "Segoe UI"
        self.f_body = tkfont.Font(family=fam, size=10)
        self.f_bold = tkfont.Font(family=fam, size=10, weight="bold")
        self.f_head = tkfont.Font(family=fam, size=15, weight="bold")
        self.f_sec = tkfont.Font(family=fam, size=11, weight="bold")
        self.f_mono = tkfont.Font(family="Consolas", size=9)
        self.f_btn = tkfont.Font(family="Segoe UI Semibold", size=10)

        self.files, self.sources, self.results = {}, {}, {}
        self._style(); self._header(); self._footer()
        body = tk.Frame(self, bg=P["paper"]); body.pack(fill="both", expand=True)
        self._sidebar(body); self._main(body)
        self._set_status("ابدأ بإضافة ملف طيف أو أكثر")

    def px(self, v):
        return int(round(v * self.k))

    # ------------------------------------------------------------------ look
    def _style(self):
        st = ttk.Style(self); st.theme_use("clam")
        st.configure(".", background=P["paper"], foreground=P["ink"], font=self.f_body)
        st.configure("TNotebook", background=P["paper"], borderwidth=0)
        st.configure("TNotebook.Tab", padding=(16, 6), font=self.f_bold, background=P["mist"], foreground=P["ink"])
        st.map("TNotebook.Tab", background=[("selected", P["white"])])
        st.configure("Treeview", font=("Segoe UI", 9), rowheight=self.px(24), background=P["white"],
                     fieldbackground=P["white"], foreground=P["ink"])
        st.configure("Treeview.Heading", font=("Segoe UI", 9, "bold"), background=P["ink"], foreground=P["white"],
                     relief="flat")
        st.map("Treeview.Heading", background=[("active", P["deep"])])
        st.configure("TCombobox", fieldbackground=P["white"], padding=4)

    def _btn(self, parent, text, cmd, kind="primary"):
        colors = {"primary": (P["ink"], P["white"], P["deep"]), "secondary": (P["white"], P["ink"], P["mist"]),
                  "accent": (P["steel"], P["white"], P["deep"])}[kind]
        return tk.Button(parent, text=text, command=cmd, bg=colors[0], fg=colors[1], activebackground=colors[2],
                         activeforeground=colors[1] if kind == "secondary" else P["white"], relief="flat",
                         bd=0, font=self.f_btn, cursor="hand2", padx=10, pady=5,
                         highlightthickness=1 if kind == "secondary" else 0, highlightbackground=P["rule"])

    def _entry(self, parent, var, width=None, justify="center"):
        return tk.Entry(parent, textvariable=var, width=width, font=self.f_mono, relief="flat", bg=P["haze"],
                        fg=P["ink"], highlightthickness=1, highlightbackground=P["rule"], justify=justify)

    def _header(self):
        h = tk.Frame(self, bg=P["ink"], height=self.px(74)); h.pack(fill="x"); h.pack_propagate(False)
        try:
            self._logo = tk.PhotoImage(file=resource("assets", "phy-lab-logo-on-dark-96.png"))
            if self.k < 1.2:
                self._logo = self._logo.subsample(2, 2)
            tk.Label(h, image=self._logo, bg=P["ink"]).pack(side="right", padx=20)
        except tk.TclError:
            pass
        box = tk.Frame(h, bg=P["ink"]); box.pack(side="right", padx=6)
        tk.Label(box, text="التحليل البصري لأطياف النفاذية والانعكاسية", font=self.f_head, fg=P["white"],
                 bg=P["ink"]).pack(anchor="e", pady=(12, 0))
        tk.Label(box, text=f"UV-Vis Optical Analyzer  ·  v{core.VERSION}", font=self.f_body, fg=P["glow"],
                 bg=P["ink"]).pack(anchor="e")
        tk.Frame(self, bg=P["glow"], height=3).pack(fill="x")

    def _footer(self):
        f = tk.Frame(self, bg=P["white"], height=self.px(30), highlightthickness=1, highlightbackground=P["rule"])
        f.pack(side="bottom", fill="x"); f.pack_propagate(False)
        link = tk.Label(f, text="phy-lab.com", font=self.f_bold, fg=P["steel"], bg=P["white"], cursor="hand2")
        link.pack(side="left", padx=14)
        link.bind("<Button-1>", lambda e: webbrowser.open(core.SITE_URL))
        self.status = tk.Label(f, text="", font=self.f_body, fg=P["slate"], bg=P["white"], anchor="e")
        self.status.pack(side="right", padx=14, fill="x", expand=True)

    def _section(self, parent, text):
        tk.Label(parent, text=text, font=self.f_sec, fg=P["ink"], bg=P["white"], anchor="e").pack(
            fill="x", padx=16, pady=(9, 3))

    def _hint(self, parent, text):
        tk.Label(parent, text=text, font=self.f_body, fg=P["slate"], bg=P["white"], anchor="e",
                 justify="right", wraplength=self.px(350)).pack(fill="x", padx=16)

    def _row(self, parent, label, widget_fn):
        row = tk.Frame(parent, bg=P["white"]); row.pack(fill="x", padx=16, pady=2)
        tk.Label(row, text=label, font=self.f_body, fg=P["slate"], bg=P["white"], anchor="e").pack(side="right")
        w = widget_fn(row); w.pack(side="left")
        return w

    def _combo(self, parent, var, items, width=18):
        return ttk.Combobox(parent, textvariable=var, state="readonly", values=[x[0] for x in items], width=width)

    def _check(self, parent, text, var):
        row = tk.Frame(parent, bg=P["white"]); row.pack(fill="x", padx=16, pady=2)
        tk.Label(row, text=text, font=self.f_body, fg=P["slate"], bg=P["white"]).pack(side="right")
        tk.Checkbutton(row, variable=var, bg=P["white"], activebackground=P["white"]).pack(side="right")

    def _sidebar(self, body):
        side = tk.Frame(body, bg=P["white"], width=self.px(410), highlightthickness=1, highlightbackground=P["rule"])
        side.pack(side="right", fill="y"); side.pack_propagate(False)
        actions = tk.Frame(side, bg=P["white"]); actions.pack(side="bottom", fill="x", pady=(0, 12))
        tk.Frame(actions, bg=P["rule"], height=1).pack(fill="x", padx=16, pady=(0, 10))
        self._btn(actions, "تحليل", self.analyze, "primary").pack(fill="x", padx=16)
        row = tk.Frame(actions, bg=P["white"]); row.pack(fill="x", padx=16, pady=(8, 0))
        self._btn(row, "التقرير بالعربية", lambda: self.save_pdf("ar"), "accent").pack(side="right", fill="x",
                                                                                  expand=True)
        self._btn(row, "English report", lambda: self.save_pdf("en"), "accent").pack(side="left", fill="x",
                                                                                     expand=True, padx=(0, 6))
        row = tk.Frame(actions, bg=P["white"]); row.pack(fill="x", padx=16, pady=(8, 0))
        self._btn(row, "حفظ الرسم", self.save_png, "secondary").pack(side="right", fill="x", expand=True)
        self._btn(row, "حفظ الجداول", self.save_csv, "secondary").pack(side="left", fill="x", expand=True,
                                                                           padx=(0, 6))

        wrap = tk.Frame(side, bg=P["white"]); wrap.pack(fill="both", expand=True)
        cv = tk.Canvas(wrap, bg=P["white"], highlightthickness=0, bd=0)
        sb = ttk.Scrollbar(wrap, orient="vertical", command=cv.yview)
        cv.configure(yscrollcommand=sb.set)
        sb.pack(side="left", fill="y"); cv.pack(side="right", fill="both", expand=True)
        outer, side = side, tk.Frame(cv, bg=P["white"])
        win = cv.create_window((0, 0), window=side, anchor="nw")
        side.bind("<Configure>", lambda e: cv.configure(scrollregion=cv.bbox("all")))
        cv.bind("<Configure>", lambda e: cv.itemconfigure(win, width=e.width))
        cv.bind_all("<MouseWheel>", lambda e: cv.yview_scroll(-int(e.delta / 120), "units")
                    if str(e.widget).startswith(str(outer)) else None)

        self._section(side, "الملفات")
        row = tk.Frame(side, bg=P["white"]); row.pack(fill="x", padx=16)
        self._btn(row, "إضافة ملفات", self.add_files, "primary").pack(side="right")
        self._btn(row, "حذف المحدد", self.remove_selected, "secondary").pack(side="right", padx=6)
        lf = tk.Frame(side, bg=P["white"]); lf.pack(fill="x", padx=16, pady=6)
        self.listbox = tk.Listbox(lf, height=4, font=self.f_mono, bg=P["haze"], fg=P["ink"], relief="flat",
                                  selectbackground=P["steel"], selectforeground=P["white"], exportselection=False,
                                  highlightthickness=0, activestyle="none")
        self.listbox.pack(fill="x")
        self.listbox.bind("<<ListboxSelect>>", lambda e: self._show_source())
        tk.Label(side, text="txt · csv · dat · asc", font=self.f_mono, fg=P["slate"], bg=P["white"],
                 anchor="e").pack(fill="x", padx=16)
        tk.Label(side, text="مصدر العينة المحددة، ويظهر في التقرير", font=self.f_body, fg=P["slate"],
                 bg=P["white"], anchor="e").pack(fill="x", padx=16, pady=(6, 0))
        self.source_var = tk.StringVar()
        self._entry(side, self.source_var, justify="left").pack(fill="x", padx=16, ipady=4)
        self.source_var.trace_add("write", lambda *a: self._save_source())

        self._section(side, "العينة")
        self.thick_var = tk.StringVar(value="")
        self._row(side, "سمك الغشاء بالنانومتر", lambda r: self._entry(r, self.thick_var, 10))
        self._hint(side, "اتركه فارغاً إن لم يكن معروفاً، ففجوة الطاقة وطاقة أورباخ لا تحتاجانه")
        self.sub_var = tk.StringVar(value=SUBS[0][0])
        self._row(side, "الركيزة", lambda r: self._combo(r, self.sub_var, SUBS))
        self.nsub_var = tk.StringVar(value="1.46")
        self._row(side, "معامل انكسار الركيزة", lambda r: self._entry(r, self.nsub_var, 10))
        self.tr_var = tk.StringVar(value=TRANS[0][0])
        self._row(side, "نوع الانتقال", lambda r: self._combo(r, self.tr_var, TRANS))

        self._section(side, "المعالجة")
        self.meth_var = tk.StringVar(value=METH[0][0])
        self._row(side, "حساب الامتصاص", lambda r: self._combo(r, self.meth_var, METH))
        self.base_var = tk.StringVar(value=BASE[0][0])
        self._row(side, "خط الأساس", lambda r: self._combo(r, self.base_var, BASE))
        self.nmod_var = tk.StringVar(value=NMOD[0][0])
        self._row(side, "معامل الانكسار من الانعكاسية", lambda r: self._combo(r, self.nmod_var, NMOD, 15))
        self.unit_var = tk.StringVar(value=UNITS[0][0])
        self._row(side, "وحدة الطول الموجي", lambda r: self._combo(r, self.unit_var, UNITS, 12))

        self._section(side, "نوافذ الملاءمة")
        self._hint(side, "تُختار آلياً، ويمكنك تحديدها يدوياً بالإلكترون فولت")
        self.tman = tk.BooleanVar(value=False)
        self._check(side, "تحديد نافذة تاوك يدوياً", self.tman)
        self.t_lo, self.t_hi = tk.StringVar(value=""), tk.StringVar(value="")
        self._row(side, "من", lambda r: self._entry(r, self.t_lo, 8))
        self._row(side, "إلى", lambda r: self._entry(r, self.t_hi, 8))
        self.uman = tk.BooleanVar(value=False)
        self._check(side, "تحديد نافذة أورباخ يدوياً", self.uman)
        self.u_lo, self.u_hi = tk.StringVar(value=""), tk.StringVar(value="")
        self._row(side, "من", lambda r: self._entry(r, self.u_lo, 8))
        self._row(side, "إلى", lambda r: self._entry(r, self.u_hi, 8))

    def _main(self, body):
        main = tk.Frame(body, bg=P["paper"]); main.pack(side="left", fill="both", expand=True, padx=12, pady=12)
        top = tk.Frame(main, bg=P["paper"]); top.pack(fill="x", pady=(0, 6))
        tk.Label(top, text="الملف المعروض", font=self.f_bold, fg=P["ink"], bg=P["paper"]).pack(side="right")
        self.show_var = tk.StringVar()
        self.show_cb = ttk.Combobox(top, textvariable=self.show_var, state="readonly", font=self.f_mono, width=48)
        self.show_cb.pack(side="right", padx=8)
        self.show_cb.bind("<<ComboboxSelected>>", lambda e: self._display())
        self.nb = ttk.Notebook(main); self.nb.pack(fill="both", expand=True)

        tab_plot = tk.Frame(self.nb, bg=P["white"]); self.nb.add(tab_plot, text="  الرسوم  ")
        self.fig = Figure(figsize=(13, 8.2), dpi=100)
        self.canvas = FigureCanvasTkAgg(self.fig, master=tab_plot)
        tb = NavigationToolbar2Tk(self.canvas, tab_plot, pack_toolbar=False)
        tb.configure(bg=P["white"]); tb.update(); tb.pack(side="bottom", fill="x")
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        self._placeholder()

        tab_res = tk.Frame(self.nb, bg=P["white"]); self.nb.add(tab_res, text="  النتائج  ")
        cols = ("method", "unit", "value", "q")
        self.tree = ttk.Treeview(tab_res, columns=cols, show="headings", height=10)
        for c, h, w, a in zip(cols, ("الطريقة", "الوحدة", "القيمة", "الكمية"), (420, 70, 170, 260),
                              ("w", "center", "center", "e")):
            self.tree.heading(c, text=h); self.tree.column(c, width=self.px(w), anchor=a)
        self.tree.tag_configure("odd", background=P["haze"])
        self.tree.pack(fill="both", expand=True, padx=10, pady=10)

        tab_cmp = tk.Frame(self.nb, bg=P["white"]); self.nb.add(tab_cmp, text="  مقارنة العينات  ")
        keys = ("Eg (eV)", "Eu (meV)", "n(550 nm)")
        self.cmp = ttk.Treeview(tab_cmp, columns=("name",) + keys, show="headings", height=12)
        self.cmp.heading("name", text="Sample"); self.cmp.column("name", width=self.px(300), anchor="w")
        for k in keys:
            self.cmp.heading(k, text=k); self.cmp.column(k, width=self.px(160), anchor="center")
        self.cmp.tag_configure("odd", background=P["haze"])
        self.cmp.pack(fill="x", padx=10, pady=10)

        tab_log = tk.Frame(self.nb, bg=P["white"]); self.nb.add(tab_log, text="  المعالجة والتنبيهات  ")
        self.log = tk.Text(tab_log, font=self.f_mono, bg=P["paper"], fg=P["ink"], relief="flat", wrap="word",
                           padx=10, pady=8)
        self.log.pack(fill="both", expand=True, padx=10, pady=10)

    def _placeholder(self):
        self.fig.clear()
        ax = self.fig.add_subplot(111); ax.axis("off")
        from matplotlib.font_manager import FontProperties
        tosh = resource("assets", "ToshA-Regular.ttf")
        fp = FontProperties(fname=tosh, size=15) if os.path.exists(tosh) else FontProperties(size=15)
        ax.text(0.5, 0.55, core._ar("أضف ملفات الأطياف، واختر الإعدادات، ثم اضغط تحليل"), ha="center",
                fontproperties=fp, color=P["slate"], transform=ax.transAxes)
        ax.text(0.5, 0.45, "phy-lab.com", ha="center", fontsize=10, color=P["steel"], transform=ax.transAxes)
        self.canvas.draw_idle()

    def _set_status(self, s):
        self.status.config(text=s); self.update_idletasks()

    # ----------------------------------------------------------------- files
    def add_files(self):
        paths = filedialog.askopenfilenames(
            title="اختر ملفات الأطياف",
            filetypes=[("Spectra", "*.txt *.csv *.dat *.asc *.prn *.tsv"), ("All files", "*.*")])
        for p in paths:
            with open(p, "rb") as fh:
                self.files[os.path.basename(p)] = fh.read()
        self._refresh_files()

    def remove_selected(self):
        for i in reversed(self.listbox.curselection()):
            name = self.listbox.get(i)
            self.files.pop(name, None); self.sources.pop(name, None); self.results.pop(name, None)
        self._refresh_files()

    def _refresh_files(self):
        self.listbox.delete(0, "end")
        for n in self.files:
            self.listbox.insert("end", n)
        if self.files:
            self.listbox.selection_set(0); self._show_source()
        self._set_status("حُمّلت الملفات، اختر الإعدادات ثم اضغط تحليل" if self.files else "لا توجد ملفات")

    def _selected(self):
        sel = self.listbox.curselection()
        return self.listbox.get(sel[0]) if sel else None

    def _show_source(self):
        self._loading = True
        self.source_var.set(self.sources.get(self._selected(), ""))
        self._loading = False

    def _save_source(self):
        if getattr(self, "_loading", False):
            return
        n = self._selected()
        if n:
            self.sources[n] = self.source_var.get().strip()
            if n in self.results:
                self.results[n]["spec"].source = self.sources[n]

    # -------------------------------------------------------------- analysis
    def _num(self, var, what, allow_blank=True):
        s = var.get().strip().replace("،", ".").replace("٫", ".")
        if s == "" and allow_blank:
            return None
        try:
            return float(s)
        except ValueError:
            raise ValueError(f"{what}: اكتب رقماً")

    def _window(self, on, lo, hi, what):
        if not on.get():
            return None
        a, b = self._num(lo, what, False), self._num(hi, what, False)
        if not 0 < a < b:
            raise ValueError(f"{what}: البداية يجب أن تكون أصغر من النهاية")
        return (a, b)

    def _analysis_options(self):
        d = self._num(self.thick_var, "سمك الغشاء")
        if d is not None and d <= 0:
            d = None
        return dict(thickness_nm=d, substrate=dict(SUBS)[self.sub_var.get()],
                    n_substrate=self._num(self.nsub_var, "معامل انكسار الركيزة") or 1.46,
                    transition=dict(TRANS)[self.tr_var.get()], absorption=dict(METH)[self.meth_var.get()],
                    baseline=dict(BASE)[self.base_var.get()], n_model=dict(NMOD)[self.nmod_var.get()],
                    tauc_window=self._window(self.tman, self.t_lo, self.t_hi, "نافذة تاوك"),
                    urbach_window=self._window(self.uman, self.u_lo, self.u_hi, "نافذة أورباخ"))

    def analyze(self):
        if not self.files:
            messagebox.showinfo("لا ملفات", "أضف ملفاً واحداً على الأقل."); return
        try:
            o = self._analysis_options()
        except ValueError as e:
            messagebox.showerror("إعدادات", str(e)); return
        unit = dict(UNITS)[self.unit_var.get()]
        self.config(cursor="watch"); self._set_status("جارٍ التحليل")
        self.results, bad = {}, []
        try:
            for name, content in self.files.items():
                try:
                    sp = core.read_spectrum(name, content, unit)
                    sp.source = self.sources.get(name, "")
                    self.results[name] = core.analyze(sp, **o)
                except Exception as e:  # noqa: BLE001
                    bad.append(f"{name}: {e}")
            names = list(self.results)
            self.show_cb["values"] = names
            if names:
                if self.show_var.get() not in names:
                    self.show_var.set(names[0])
                self._display(); self._fill_compare()
                self._set_status("اكتمل التحليل")
            else:
                self._set_status("تعذّر التحليل")
            if bad:
                messagebox.showwarning("ملفات لم تُحلَّل", "\n".join(bad))
        except Exception:  # noqa: BLE001
            messagebox.showerror("خطأ", traceback.format_exc(limit=3))
            self._set_status("تعذّر التحليل")
        finally:
            self.config(cursor="")

    def _display(self):
        r = self.results.get(self.show_var.get())
        if not r:
            return
        self.fig.clear()
        axs = self.fig.subplots(2, 3)
        core.plot_spectra(axs[0, 0], r); core.plot_absorption(axs[0, 1], r); core.plot_nk(axs[0, 2], r)
        core.plot_tauc(axs[1, 0], r); core.plot_urbach(axs[1, 1], r)
        (core.plot_sigma if r["optics"].get("sigma") is not None else core.plot_eps)(axs[1, 2], r)
        self.fig.tight_layout()
        self.canvas.draw_idle()
        self.tree.delete(*self.tree.get_children())
        for i, (q, v, u, unit, how) in enumerate(r["summary"]):
            self.tree.insert("", "end", tags=["odd"] if i % 2 else [],
                             values=(how, unit, core._pm(v, u), Q_AR.get(q, q)))
        s = r["spec"]
        lines = [s.name, f"{len(s.wl)} points  {s.wl.min():.0f}-{s.wl.max():.0f} nm", ""]
        lines += ["• " + x for x in s.notes + r["steps"]]
        if r["warnings"]:
            lines += [""] + ["! " + w for w in r["warnings"]]
        if r["n_empirical"]:
            lines += ["", "n from Eg (empirical): " + ",  ".join(f"{k}: {v:.2f}" for k, v in r["n_empirical"].items())]
        self.log.delete("1.0", "end"); self.log.insert("1.0", "\n".join(lines))

    def _fill_compare(self):
        self.cmp.delete(*self.cmp.get_children())
        for i, (n, r) in enumerate(self.results.items()):
            d = {q: (v, u) for q, v, u, *_ in r["summary"]}
            self.cmp.insert("", "end", tags=["odd"] if i % 2 else [],
                            values=(n,) + tuple(core._pm(*d[k]) if k in d else "—" for k in ("Eg", "Eu", "n(550 nm)")))

    # ----------------------------------------------------------------- export
    def _need_result(self):
        if not self.results:
            messagebox.showinfo("لا نتائج", "اضغط «تحليل» أولاً.")
            return False
        return True

    def _stem(self):
        names = list(self.results)
        return _safe(names[0]) if len(names) == 1 else f"{len(names)}_samples"

    def save_pdf(self, lang="ar"):
        if not self._need_result():
            return
        tag = "AR_" if lang == "ar" else ""
        path = filedialog.asksaveasfilename(defaultextension=".pdf", filetypes=[("PDF", "*.pdf")],
                                            initialfile=f"UVVis_Report_{tag}{self._stem()}.pdf")
        if not path:
            return
        self.config(cursor="watch"); self._set_status("جارٍ إنشاء التقرير")
        try:
            core.build_pdf_report(path, list(self.results.values()), lang=lang)
            self._set_status("حُفظ التقرير بنجاح")
            if messagebox.askyesno("تم", "حُفظ التقرير. هل تريد فتحه الآن؟"):
                os.startfile(path)
        except Exception:  # noqa: BLE001
            messagebox.showerror("خطأ", traceback.format_exc(limit=3))
        finally:
            self.config(cursor="")

    def save_png(self):
        if not self._need_result():
            return
        path = filedialog.asksaveasfilename(defaultextension=".png", filetypes=[("PNG", "*.png")],
                                            initialfile=f"UVVis_{_safe(self.show_var.get())}.png")
        if path:
            self.fig.savefig(path, dpi=300, bbox_inches="tight")
            self._set_status("حُفظ الرسم بنجاح")

    def save_csv(self):
        if not self._need_result():
            return
        folder = filedialog.askdirectory(title="اختر مجلد حفظ الجداول")
        if not folder:
            return
        for name, r in self.results.items():
            core.write_csv(os.path.join(folder, f"UVVis_{_safe(name)}.csv"), r)
        self._set_status("حُفظت الجداول بنجاح")


def main():
    if sys.platform == "win32":
        try:
            import ctypes
            ctypes.windll.shcore.SetProcessDpiAwareness(1)
        except Exception:  # noqa: BLE001
            pass
    register_private_fonts()
    app = App()
    if os.environ.get("PHYLAB_SELFTEST"):
        _selftest(app, os.environ["PHYLAB_SELFTEST"], os.environ.get("PHYLAB_SELFTEST_FILES", "").split("|"))
    app.mainloop()


def _selftest(app, out, files):
    """Headless check of the packaged app: load, analyse, export both reports, quit."""
    log = []
    filedialog.askopenfilenames = lambda **k: [f for f in files if f]
    filedialog.asksaveasfilename = lambda **k: os.path.join(out, k.get("initialfile", "x"))
    filedialog.askdirectory = lambda **k: out
    messagebox.askyesno = lambda *a, **k: False
    messagebox.showerror = messagebox.showwarning = lambda t, m, **k: log.append(f"{t}: {m}")

    def run():
        try:
            app.add_files()
            app.listbox.selection_clear(0, "end"); app.listbox.selection_set(0); app._show_source()
            app.source_var.set("selftest source")
            app.sub_var.set(SUBS[2][0])
            app.analyze(); app.save_pdf("ar"); app.save_pdf("en"); app.save_csv(); app.save_png()
            log.append("fonts: " + ", ".join(sorted(f for f in tkfont.families(app) if "Tosh" in f)))
            for n, r in app.results.items():
                d = {q: v for q, v, *_ in r["summary"]}
                log.append(f"{n}: Eg {core.fmt(d.get('Eg'))} eV, Eu {core.fmt(d.get('Eu'))} meV, "
                           f"source '{r['spec'].source}', substrate {r['opts']['substrate']}")
            log.append("OK")
        except Exception:  # noqa: BLE001
            log.append(traceback.format_exc())
        with open(os.path.join(out, "selftest.log"), "w", encoding="utf-8") as fh:
            fh.write("\n".join(log))
        app.destroy()
    app.after(1500, run)


if __name__ == "__main__":
    main()
