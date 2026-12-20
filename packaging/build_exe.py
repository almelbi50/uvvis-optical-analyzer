"""Build the Windows desktop app UVVis_Optical_Analyzer.exe (one file).

    pip install .[exe]
    python packaging/build_exe.py

Output: dist/UVVis_Optical_Analyzer.exe
"""
import os, sys, tempfile, subprocess

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # repository root
SRC = os.path.join(HERE, "src")
PKG = os.path.join(SRC, "uvvis_optical")
sys.path.insert(0, SRC)
from uvvis_optical import core

NAME = "UVVis_Optical_Analyzer"
v = [int(x) for x in core.VERSION.split(".")] + [0] * 4
ver = tuple(v[:4])

VERSION_FILE = f"""
VSVersionInfo(
  ffi=FixedFileInfo(filevers={ver}, prodvers={ver}, mask=0x3f, flags=0x0, OS=0x40004,
                    fileType=0x1, subtype=0x0, date=(0, 0)),
  kids=[
    StringFileInfo([StringTable('040904B0', [
      StringStruct('CompanyName', 'phy-lab.com'),
      StringStruct('FileDescription', 'UV-Vis Optical Analyzer - phy-lab.com'),
      StringStruct('FileVersion', '{core.VERSION}'),
      StringStruct('InternalName', '{NAME}'),
      StringStruct('LegalCopyright', 'phy-lab.com'),
      StringStruct('OriginalFilename', '{NAME}.exe'),
      StringStruct('ProductName', 'Phy-Lab UV-Vis Optical Analyzer'),
      StringStruct('ProductVersion', '{core.VERSION}')])]),
    VarFileInfo([VarStruct('Translation', [1033, 1200])])
  ]
)
"""

work = tempfile.mkdtemp(prefix="phylab_build_")
vf = os.path.join(work, "version.txt")
open(vf, "w", encoding="utf-8").write(VERSION_FILE)

excludes = ["IPython", "ipywidgets", "jupyter", "notebook", "google", "pandas", "PyQt5", "PyQt6",
            "PySide2", "PySide6", "wx", "numba", "torch", "tensorflow", "cv2", "sklearn",
            "pytest", "docutils", "sphinx", "jedi", "zmq", "tornado", "lxml"]
cmd = [sys.executable, "-m", "PyInstaller", "--noconfirm", "--clean", "--onefile", "--windowed",
       "--name", NAME, "--icon", os.path.join(PKG, "assets", "phy-lab.ico"),
       "--version-file", vf,
       "--add-data", os.path.join(PKG, "assets") + os.pathsep + "assets",
       "--hidden-import", "uvvis_optical.core", "--collect-submodules", "scipy.optimize",
       "--workpath", os.path.join(work, "build"), "--specpath", work,
       "--distpath", os.path.join(HERE, "dist"),
       "--paths", SRC]
for e in excludes:
    cmd += ["--exclude-module", e]
cmd.append(os.path.join(PKG, "app.py"))
subprocess.check_call(cmd, cwd=HERE)
exe = os.path.join(HERE, "dist", NAME + ".exe")
print(f"\nbuilt {exe}  ({os.path.getsize(exe) / 1e6:.1f} MB)")
