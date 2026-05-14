# DFT Publication Studio

Open a Materials Studio calculation folder to export chart data, publication figures and VESTA grids. The desktop workspace includes density conversion and Bader input preparation. Desktop installers include native c2x 2.42 and Henkelman Bader. Python wheel installations can use external executables. The native directory contains the corresponding sources, build script and GPL license. Set DFT_C2X, DFT_BADER and DFT_VESTA to override their locations.

Install the Windows setup executable, the macOS application package or the Ubuntu/Debian amd64 package from Releases once available. For Python installations run `python -m pip install .` followed by `dft-studio`. Desktop Python requires Tk. Figures require Times New Roman on the host.

Open DFT_Studio.ipynb in Google Colab for browser-based batch export. The notebook uses the same Python functions as the desktop application. Native QuantumATK analyses require the vendor runtime and an appropriate license. Generic numeric tables must already be in the stated axis units. Validate energy references and chart axes against the original calculation.

Builds are unsigned. Run `python -m unittest -v` for local checks. Optional backend and project integration tests require their corresponding local inputs.
