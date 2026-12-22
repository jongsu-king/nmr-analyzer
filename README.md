# NMR Analyzer

**English** · [한국어](README.ko.md)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23682459.svg)](https://doi.org/10.5281/zenodo.23682459)
[![Latest release](https://img.shields.io/github/v/release/jongsu-king/nmr-analyzer)](https://github.com/jongsu-king/nmr-analyzer/releases/latest)
[![Build applications](https://github.com/jongsu-king/nmr-analyzer/actions/workflows/build.yml/badge.svg)](https://github.com/jongsu-king/nmr-analyzer/actions/workflows/build.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

A desktop viewer and analyser for **1D and 2D NMR spectra**. Reads Bruker
experiment folders, zipped Bruker data, ACD/Labs `.esp` exports and JCAMP-DX
files; processes raw FIDs; and does peak picking, multiplet analysis,
lineshape fitting, integration with conversion and molar-ratio readout, 2D
contour display with cross-peak picking, and a SMILES structure check against
the integrals.

It is written in pure Python with tkinter and uses **no third-party packages**.
The interface is in English.

![Main window with two overlaid 1H spectra, picked peaks, shaded integration regions and the integral table](docs/01-main.png)

Two spectra overlaid in the aromatic region, baseline-corrected, with peaks
picked, integrals assigned and one multiplet deconvoluted. The integral table
gives the multiplicity and *J* for each region. The faint line across the plot
is zero, which makes a phase or baseline error obvious at a glance.

## Contents

- [Install](#install)
- [Quick start with the teaching data](#quick-start-with-the-teaching-data)
- [Supported formats](#supported-formats)
- [Workflow](#workflow)
- [Command line and Python](#command-line-and-python)
- [How it works](#how-it-works)
- [Implementation notes](#implementation-notes)
- [Tests and validation](#tests-and-validation)
- [Limits](#limits)
- [Troubleshooting](#troubleshooting)
- [Teaching material](#teaching-material)
- [Building the applications yourself](#building-the-applications-yourself)
- [Citing](#citing)
- [Contributing and problem reports](#contributing-and-problem-reports)

## Install

Pick the file for your machine from the
**[latest release](https://github.com/jongsu-king/nmr-analyzer/releases/latest)**.
None of these need Python installed.

![Release page of version 1.6.1 with the table of downloads for Windows, macOS, Linux and Python](docs/release-page.png)

*The page of release 1.6.1. The same files are listed under **Assets** at the bottom of that page.*

| Your machine | Download (1.6.2) | Size | What to do |
|---|---|---:|---|
| **Windows 10/11** | [`NMR-Analyzer-1.6.2-windows-x64-setup.exe`](https://github.com/jongsu-king/nmr-analyzer/releases/download/v1.6.2/NMR-Analyzer-1.6.2-windows-x64-setup.exe) | 10.5 MB | Run it. Installs for the current user (no administrator rights) with a Start-menu entry and *Open with* for `.esp`, `.jdx`, `.nmrs`. |
| **Windows** (no install) | [`NMR-Analyzer-1.6.2-windows-x64-portable.zip`](https://github.com/jongsu-king/nmr-analyzer/releases/download/v1.6.2/NMR-Analyzer-1.6.2-windows-x64-portable.zip) | 12.3 MB | Unzip anywhere and run `NMR-Analyzer.exe`. Nothing is written to the registry. |
| **macOS 11+, Apple silicon** (M1–M4) | [`NMR-Analyzer-1.6.2-macos-arm64.dmg`](https://github.com/jongsu-king/nmr-analyzer/releases/download/v1.6.2/NMR-Analyzer-1.6.2-macos-arm64.dmg) | 13.2 MB | Open it and drag the app to Applications. |
| **macOS 11+, Intel** | [`NMR-Analyzer-1.6.2-macos-x86_64.dmg`](https://github.com/jongsu-king/nmr-analyzer/releases/download/v1.6.2/NMR-Analyzer-1.6.2-macos-x86_64.dmg) | 13.8 MB | Open it and drag the app to Applications. |
| **Ubuntu 22.04+ / Debian 12+** | [`nmr-analyzer_1.6.2_amd64.deb`](https://github.com/jongsu-king/nmr-analyzer/releases/download/v1.6.2/nmr-analyzer_1.6.2_amd64.deb) | 19.7 MB | `sudo apt install ./nmr-analyzer_1.6.2_amd64.deb` |
| **Other Linux** (x86-64, glibc 2.35+) | [`NMR-Analyzer-1.6.2-linux-x86_64.tar.gz`](https://github.com/jongsu-king/nmr-analyzer/releases/download/v1.6.2/NMR-Analyzer-1.6.2-linux-x86_64.tar.gz) | 25.1 MB | Unpack and run `NMR-Analyzer/install.sh` (current user), or run `NMR-Analyzer/NMR-Analyzer` in place. |
| **Python 3.8+** | [`nmranalyzer-1.6.2-py3-none-any.whl`](https://github.com/jongsu-king/nmr-analyzer/releases/download/v1.6.2/nmranalyzer-1.6.2-py3-none-any.whl) | 122 KB | `pip install` it (needs tkinter). |

`SHA256SUMS.txt` on the same page lists the checksum of every file. The full
guide - which Mac you have, first-start prompts, uninstalling, unattended
installation - is **[docs/INSTALL.md](docs/INSTALL.md)**.

### Automatic updates

An installed copy keeps itself current: once a day it asks GitHub whether a
newer release exists, downloads the file for your system, checks it against
`SHA256SUMS.txt` and installs it when you close the program (or straight away
if you pick *Restart now*). **Help → Automatic updates** switches between
*download and install*, *only tell me* and *off*; **Help → Check for updates…**
checks on demand. Only the program name and version are sent. Copies run from
source or installed with pip are never modified - they show the command to
update instead. Details: [docs/INSTALL.md](docs/INSTALL.md#automatic-updates).

**If you installed 1.6.0 on a Mac or Linux, install the current version once by hand.** Version
1.6.0 could not verify GitHub's certificate there, so it never finds an update.
Windows copies of 1.6.0 update normally.

### Windows

Windows will warn about an unknown publisher, because the build is not code
signed — a certificate costs a few hundred dollars a year and this is a lab
tool. On the blue *"Windows protected your PC"* screen, click **More info**,
then **Run anyway**.

### macOS

macOS blocks unsigned apps on first launch for the same reason. Open
**System Settings → Privacy & Security**, scroll down and click **Open Anyway**
next to the NMR Analyzer message, then confirm (on macOS 14 and older,
right-clicking the app and choosing **Open** also works). You only have to do
this once.

If you see *"NMR Analyzer is damaged"* instead, macOS quarantined the download;
clear the flag with:

```bash
xattr -dr com.apple.quarantine /Applications/NMR-Analyzer.app
```

### From source

If you already have Python 3.8+ with tkinter, running from source needs no
build step at all:

```bash
git clone https://github.com/jongsu-king/nmr-analyzer.git
cd nmr-analyzer
python3 -m nmranalyzer                          # empty, then File > Open
python3 -m nmranalyzer spectrum.esp data.zip    # or open files directly
```

On macOS you can double-click **`run.command`** in Finder; on Windows,
**`run.bat`**; on Linux, `./run.sh`.

To put `nmr-analyzer` on your PATH, or to install the wheel from the release:

```bash
pip install .                                   # from a clone
pip install nmranalyzer-1.6.2-py3-none-any.whl  # from the release
nmr-analyzer
```

tkinter ships with the python.org builds. Homebrew's Python needs
`brew install python-tk`, and Debian/Ubuntu needs `sudo apt install python3-tk`.

## Quick start with the teaching data

The repository contains five small simulated spectra with known answers in
[`education/datasets/`](education/datasets). They are a safe way to learn the
program before opening your own data.

1. Open `education/datasets/01-ethyl-acetate.jdx` with **File → Open Data Files…**.
2. Press **Integrate** in the toolbar. The program picks the peaks and makes three
   regions: a quartet at 4.12 ppm, a singlet at 2.04 ppm and a triplet at 1.26 ppm,
   with *J* = 7.1 Hz for the quartet and the triplet.
3. Select the first row of the **Integrals** tab, type `2` under *Set H =* and press
   **Assign**. The column *Relative* now reads 2.00, 2.88 and 2.97. The true
   composition is 2 : 3 : 3.
4. Open the **Report** tab for the text line, or export the plot with
   **File → Export → Plot as SVG…**.

![SVG export of the simulated ethyl acetate spectrum with peak labels and three shaded integration regions](docs/04-svg-export.png)

*SVG written by the program's export routine from `01-ethyl-acetate.jdx` (simulated
teaching data). Here the region limits were set by hand, 0.12–0.14 ppm wide. The two CH₃ groups then
read 2.97 and 2.98, because the wider regions include more of the line tails.*

## Supported formats

| Input | What is read |
|---|---|
| Bruker folder or `.zip` | every experiment containing `acqus`; raw `fid`, processed `1r` + `1i`; 2D from processed `2rr` **or** from the raw `ser` |
| ACD/Labs `.esp` | real and imaginary spectrum, referenced ppm axis, acquisition metadata |
| JCAMP-DX `.jdx` / `.dx` | `XYDATA` and NTUPLES `DATA TABLE` in PAC, SQZ, DIF and DUP forms; multi-block LINK files; FIDs |

A zip containing several experiment numbers loads all of them at once. If
`pdata/1` is absent — because the data was reprocessed into `pdata/2` or later
— the lowest processing number that actually holds data is used, and the Info
tab records which one.

| Output | Contents |
|---|---|
| Session `.nmrs` | JSON with calibration, processing settings, regions and assignments. The spectra are not copied into it |
| Plot, `.svg` or `.ps` | the plot; the SVG has peak labels and integrals as real text |
| Peak list, `.csv` | `ppm, Hz, height` |
| Integrals, `.csv` | `from_ppm, to_ppm, centre_ppm, integral, relative, protons, multiplet, J_Hz` |
| Report, `.txt` | experimental-section line, relative integrals and composition |
| Structure drawing, `.svg` | from the structure window |

## Workflow

1. **Open** the data. Each spectrum gets a colour and a row in the list; click
   the *On* column to toggle it in the plot.
2. **Process** (left panel). Line broadening and zero filling need the raw FID;
   phase correction and baseline correction work on any spectrum. *Auto Phase*
   fits PH0/PH1 by minimising the negative spectral area. *Apply to all
   spectra* propagates the settings across the whole list, which is what you
   want before an overlay comparison.
3. **Navigate.**

   | | |
   |---|---|
   | drag | zoom to the selection; drag a *tall* box and it scales the intensity to match |
   | right-drag | pan |
   | wheel | zoom at the pointer, proportional to how far you scrolled |
   | shift+wheel | intensity |
   | ctrl/cmd+wheel | pan |
   | double-click | whole spectrum |
   | ← → | pan · ↑ ↓ intensity · `+` `-` zoom · `Home` reset |
   | `<` `>` buttons, ⌘\[ ⌘\] , Backspace | step back and forward through views |

   Wheel zoom scales with the size of the scroll rather than counting notches,
   so a trackpad gives a smooth zoom instead of jumping. The view is clamped
   to the data, so zooming out cannot lose the spectrum off-screen, and every
   zoom and pan is remembered — `<` walks back through them.

   A crosshair follows the pointer and the status bar reads out the shift in
   ppm and Hz, the intensity under the cursor, and the nearest picked peak.
   Dragging shows the width of the selection in both ppm and Hz.
   With several spectra loaded, the View menu stacks them, normalises each one to its
   own height, and jumps to 6–9 ppm or 0–5 ppm.
4. **Pick peaks** — operates on the *displayed* region, so zoom into the range
   you care about first. Raise *Sensitivity* to reject more noise.
5. **Integrate.** Either drag across a signal in Integrate mode, or press
   *Auto Integrate* to group the picked peaks into regions automatically.
6. **Assign.** Select a region, type its proton count and press *Assign*. Every
   other integral is then scaled to it and reported as measured, for example
   `2.88H`, not rounded to a whole number. Until you assign a region, the
   report lists relative integrals only and never invents `nH` values.
7. **Report / export.** The Report tab writes the experimental-section string
   plus composition; File > Export writes peak and integral CSVs, an SVG plot
   or a PostScript plot.

### Calibration

Press *Calibrate to solvent peak* and the residual solvent line is moved to its
book value (Fulmer *et al.*, *Organometallics* **2010**, *29*, 2176). The
solvent is taken from the file metadata and recognised in both short and long
spellings (`TFA-d`, `TRIFLUOROACETIC ACID-d`).

For anything else, switch to Reference mode, click a peak (it snaps to the
nearest maximum), type its true shift and press Apply. Either way the axis
moves and existing peaks and integration regions move with it, so integrals
stay attached to their signals.

### Lineshape fitting

Select a region and press *Fit lines*. Overlapping signals are fitted as a sum
of pseudo-Voigt lines and the Fit tab lists each resolved line with its shift,
FWHM and area; the fitted envelope and its components are drawn over the
spectrum.

Use this when two multiplets overlap, because a plain integral then depends on
where you put the boundary. Note that fitted areas **exclude the local
baseline**, so they run below the plain integral — compare fitted areas with
each other, not with the integral column. The Fit tab reports the residual as a
percentage of the tallest line; anything much above ~10 % means the model did
not describe the data well.

![Left: a mis-phased triplet before and after automatic phase correction. Right: two overlapping lines separated by the line fit](docs/05-phase-and-fit.png)

*Results of the program's own phase and fit routines on two teaching files, drawn with
matplotlib. Left: automatic phase correction moves the ethanol integrals from
2.13 : 1.03 : 3 to 1.97 : 0.98 : 3 (true values 2 : 1 : 3). Right: two lines only 8 Hz
apart, each 6 Hz wide, are recovered with the correct area ratio of 2 : 1.*

### Conversion and mole ratio

Assign proton counts to two or more regions and the Report tab adds a
composition block: integral-per-proton, mol % for each species, and the
conversion computed by treating the **highest-shift assigned region** as
starting material. With three or more, the product ratio is reported too.

Check that this rule fits your reaction. In `03-conversion.jdx` the starting material
is the signal at 2.10 ppm and the product the one at 2.35 ppm, so the reported 40.3 %
is the fraction of starting material left, and the conversion is 100 − 40.3 = 59.7 %
(true value 60 %).

### 2D spectra

Open a Bruker folder or zip that contains an `acqu2s` and the 2D viewer opens
in its own window; further ones are listed under `Tools > 2D Spectra`.

![2D window with a COSY contour plot, diagonal guide, skyline projections and the list of cross peaks](docs/02-2d.png)

A COSY transformed from the raw `ser`, with the diagonal guide, skyline
projections and picked cross peaks.

If the experiment has a processed `2rr` it is used directly. If it was
acquired but never processed in TopSpin, the raw `ser` is transformed instead:
F2 row by row, then the indirect dimension assembled according to the
detection mode in `##$FnMODE` — States, States-TPPI, TPPI, Echo-Antiecho or
QF — and transformed. The Info panel records which mode was used and whether
the data came from `2rr` or from the raw FID.

Contours are recomputed for whatever region is on screen at the resolution of
the screen, so zooming in reveals detail rather than magnifying a coarse grid.
*Base level %* sets the lowest contour as a fraction of the strongest point,
and *Lower* / *Raise* step it geometrically — the usual way to dig a weak
correlation out of the noise. Negative contours are drawn in red, which is
what separates the phase-sensitive HSQC/HMBC responses from the positive ones.

Skyline projections run along the top (F2) and left (F1), and homonuclear
experiments get a diagonal guide. *Pick Peaks* lists the cross peaks and, for
homonuclear spectra, automatically excludes the diagonal.

### Structure check

`Tools > Structure` takes a SMILES string, draws the structure and reports the
formula, molecular mass, DBE and ring count, plus the ¹H and ¹³C environments
the connectivity predicts and an estimated shift for each.

![Structure window with 3-iodocarbazole, its predicted proton environments and the measured integrals](docs/03-structure.png)

**Click an atom** in the drawing to select its proton environment, choose an
integration region in the main window, and press **Link**. The region is then
labelled with that environment in the integrals table and in the report, its
proton count is filled in from the structure, and the atom is highlighted.
Assignments survive undo and are saved with the session.

Press *Check against spectrum* and the integrals of the active spectrum are
scaled so their total equals the proton count of that formula. Each region is
then matched to an environment on **both** its size and its predicted shift.

Three caveats, all deliberate:

* Integral size alone is **not** the test. With a free scale factor almost any
  structure can be made to land near integers — an early version of this scored
  toluene higher than ethanol on a real ethanol spectrum. Requiring the shift
  to agree as well is what makes a wrong structure fail: a methyl-sized
  integral sitting at 7.9 ppm cannot be an aliphatic CH₃ however neatly the
  areas divide.
* Shifts are additivity estimates, roughly ±0.35 ppm for ¹H and ±5–12 ppm for
  ¹³C, and worse for anything strained, charged or unusually conjugated. Every
  estimate is shown as a window rather than a single number. Multiply
  substituted carbons are the weak spot: chloroform comes out at 8.1 against a
  real 7.26, because three chlorine α-effects do not simply add.
* Diastereotopic protons **are** separated. A CH₂ counts as two signals once
  the molecule has a stereocentre, the carbon sits in a ring, or it is next to
  a prochiral centre; and two identical branches split when a stereocentre
  makes them inequivalent, so valine's isopropyl reads as two three-proton
  signals rather than one six-proton one. Stereocentres are taken from `@`/`@@`
  in the SMILES when given, otherwise found from the connectivity.
  Hindered rotation is still ignored — DMF's two N-methyls count as one.

To see a structure that passes, open `05-unknown.jdx`, press **Integrate**, and check it
against `CC(=O)c1ccc(C)cc1` (4-methylacetophenone): all four signals match. A correct
structure can also fail. Ethyl acetate does, because its acetate CH₃ at 2.04 ppm lies
too far below the estimate of 2.94 (2.5–3.3) ppm. On 581 assigned spectra from nmrshiftdb2
the all-or-nothing verdict accepted only 2.8 % of the correct structures (and 0.4 % of the
wrong ones), so a failed check says little; see
[Tests and validation](#tests-and-validation).

It is a consistency check, not proof: overlapping signals and regions you
forgot to integrate look the same as a wrong structure, and the window says so.

### Sessions

*File > Save* writes a `.nmrs` JSON file holding calibration,
processing settings, integration regions and proton assignments — but not the
spectra themselves, which are re-read from their original paths on open. Move
the raw data and the session will tell you which sources it could not find.

### Documents and undo

The app works on a session document. `File > Save` writes to the current
`.nmrs` file and only asks for a name the first time; the title bar carries a
`*` while there are unsaved changes, and New, Open and Quit all offer to save
first. `File > Open Recent` remembers the last ten files.

Analysis actions (picking, integrating, assigning, calibrating) go through a
40-step undo stack, and the Edit menu names what will be undone.

### Keyboard

The modifier is ⌘ on macOS and Ctrl elsewhere. **Help → Keyboard Shortcuts** shows the
full list.

| Keys | Action |
|---|---|
| mod+O, mod+Shift+O | open data, open session |
| mod+S, mod+Shift+S | save, save as |
| mod+Z, mod+Shift+Z | undo, redo |
| mod+P | auto phase |
| mod+K, mod+I, mod+F | pick peaks, auto integrate, fit lines |
| mod+L | calibrate to the solvent peak |
| mod+D | structure window |
| mod+C | copy the report |
| `1` `2` `3` `4` | mouse mode: zoom, integrate, peak, reference |

## Command line and Python

```text
nmr-analyzer [FILE ...]     open Bruker folders or zips, .esp, .jdx/.dx, .nmrs
  -h, --help                show the usage
  -V, --version             show the version
  --selftest [--out FILE]   process a synthetic spectrum without a window
  --update                  look for a newer release and install it
```

The self-test prints a short JSON result and is what the release builds are checked with:

```console
$ python3 -m nmranalyzer --selftest
{
  "version": "1.6.2",
  "frozen": false,
  "strongest_line_hz": -399.9,
  "ok": true
}
```

The readers and the analysis do not need the window or tkinter, so they also work in a
script. From a clone:

```python
from nmranalyzer import analysis, nmrio

spec = nmrio.load("education/datasets/01-ethyl-acetate.jdx")[0]
for lo, hi, protons in ((4.05, 4.19, 2), (1.98, 2.10, None), (1.19, 1.33, None)):
    region = analysis.Region(lo, hi)
    region.protons = protons              # only the quartet is assigned
    analysis.integrate_region(spec, region)
    spec.regions.append(region)

for region, h in zip(spec.regions, analysis.normalise(spec.regions)):
    m = region.multiplet
    print("%.2f ppm  %-2s J = %s Hz  %.2f H" % (
        m.center_ppm, m.pattern, ["%.1f" % j for j in m.couplings], h))
```

```text
4.12 ppm  q  J = ['7.1'] Hz  2.00 H
2.04 ppm  s  J = [] Hz  2.97 H
1.26 ppm  t  J = ['7.1'] Hz  2.98 H
```

## How it works

```mermaid
flowchart LR
    A["Bruker folder or zip<br/>.esp · JCAMP-DX"] --> B["Readers<br/>nmrio.py · nmr2d.py"]
    B -->|raw FID| C["Apodise, zero-fill, FFT,<br/>remove group delay<br/>dsp.py"]
    B -->|processed data| D["Phase and baseline<br/>dsp.py"]
    C --> D
    D --> E["Peaks, integrals, multiplets<br/>analysis.py"]
    E --> F["Line fit<br/>fitting.py"]
    G["SMILES<br/>smiles.py · shifts.py"] --> H["Structure check<br/>verify.py"]
    E --> H
    E --> I["Report · CSV · SVG<br/>.nmrs session"]
    F --> I
```

Processing always starts again from the FID or from the data as loaded, so every
setting can be changed or undone without loss. The phase correction multiplies the
complex spectrum by a zero-order and a first-order phase; if a file has no imaginary
part, it is built with a Hilbert transform. The noise level is the standard deviation of
the quietest of 32 segments, and the peak threshold is *Sensitivity* times that level.

### Files

All modules live in the `nmranalyzer/` package.

| File | Contents |
|---|---|
| `app.py` | tkinter GUI, plotting, interaction |
| `nmrio.py` | format readers and the `Spectrum` model |
| `dsp.py` | FFT, apodisation, phasing, baseline, noise estimation |
| `analysis.py` | peak picking, integration, multiplets, composition |
| `fitting.py` | pseudo-Voigt deconvolution (Levenberg-Marquardt) |
| `solvents.py` | residual-solvent shifts and auto-calibration |
| `export.py` | SVG plot export and session save/load |
| `prefs.py` | recent files, window geometry, remembered defaults |
| `nmr2d.py` | Bruker 2D reading, de-tiling, cross-peak picking |
| `contour.py` | marching-squares contouring |
| `plot2d.py` | the 2D contour window |
| `smiles.py` | SMILES parser, formula/MW/DBE, symmetry classes |
| `depict.py` | 2D structure layout and drawing |
| `shifts.py` | additivity estimates of ¹H and ¹³C shifts |
| `verify.py` | matching of signals to predicted environments, used by the window and the benchmark |
| `structwin.py` | the structure window and the integral cross-check |
| `selfupdate.py` | update check, download, SHA-256 verification and installation |

Plus `tests/` (the suite and its data generators), `run_tests.py`,
`benchmark/` (accuracy measurements and their data), `education/` (worksheet and
simulated spectra), `packaging/` (installers), and the `run.command` / `run.sh` /
`run.bat` launchers.

## Implementation notes

**Axis convention.** Every reader normalises to Bruker's layout — index 0 is
the left-hand (high ppm) edge, and `ppm(i) = OFFSET - i * SW / (SF * SI)`.

**FID processing.** `dsp.transform` applies apodisation, zero-fills, scales the
first point by `FCOR`, transforms, then removes the Bruker digital-filter group
delay by multiplying bin *k* by `exp(2πi·k·GRPDLY/N)` — a circular shift that,
unlike an integer roll, handles the fractional part of `GRPDLY`. Output bin *i*
sits at frequency `(N/2 − i)·SW/N`.

Checked against TopSpin during development: transforming the raw `fid` of a 500 MHz
dataset and matching TopSpin's own `PHC0` reproduces the shipped `1r` with zero point
offset across all 65536 points. That dataset is not in the repository.

**Baseline.** The default method, called `spline` in the program, interpolates
linearly between many local anchors (the median of the lowest 20 % of each segment, then median-smoothed),
which follows the rolling baseline left by the tail of an intense solvent line.
A global `poly` fit cannot, and is offered only for gently tilted baselines. On
TFA-d spectra where the solvent line is ~1000× the analyte, this lifted the
aromatic region from S/N ≈ 10 to S/N ≈ 115 (our own spectra, not in the repository).

**Peak picking.** A candidate must exceed `sensitivity × noise` *and* be
prominent by the same margin, where prominence is the rise above the higher of
its two neighbouring valleys. Without the prominence test, ripples riding on a
broad line are picked as dozens of spurious "peaks". Apex positions are refined
by parabolic interpolation.

**Multiplets.** Equal line spacings plus Pascal-triangle intensities give
s/d/t/q/quint/sext/sept; four equal lines with spacings *J₂, J₁−J₂, J₂* give a
`dd`; six lines in a 2-2 pattern give a `dt`. Anything else stays `m` rather
than being forced into a pattern the data does not support.

**Fitting.** A sum of pseudo-Voigt lines — `η·Lorentzian + (1−η)·Gaussian` with
a shared η — plus a linear baseline, optimised by Levenberg-Marquardt with
analytic derivatives. Areas are computed in closed form, so they include the
intensity in the tails that lies outside the integration window.

Validated on synthetic data: two Lorentzians 4 Hz apart with 3 Hz linewidths
and a 2:1 area ratio are recovered to better than 0.25 % in area and 0.001 Hz
in width, where plain summation over the same window is 5.5 % low and cannot
separate them at all.

### JCAMP-DX

Checked against 10 real files during development: the Robert J. Lancashire conformance
suite (which exercises every ASDF form) and an ACD-exported 1H spectrum. All ten
decode to exactly their declared `##NPOINTS`, and the NMR file reproduces its
declared `FIRSTY`, `MAXY` and `MINY`. These files are not in the repository; a measured
TopSpin export is, and the tests read it.

TopSpin writes its spectra as `NTUPLES`. The unit of the axis is then in the `UNITS`
list instead of `XUNITS`, and the frequencies count from the edge of the window, so the
axis is referenced with the file's `OFFSET`.

Four things that a synthetic test would never have caught:

* In SQZ and DIF files the abscissa runs straight into the first ordinate with
  no separator (`5000.03B1399T...`), so the line cannot be split on
  whitespace. The whole line is decoded as ASDF and the leading value dropped.
* Abscissae carry decimal points, which the ordinate alphabets do not.
* **`E` is ambiguous**: it is the SQZ digit 5 *and* the exponent marker, so
  `1946E434` reads as 1946×10⁴³⁴ = infinity if AFFN exponents are honoured.
  JCAMP data tables never use scientific notation, so exponents are not parsed.
* Real files are often multi-block `LINK` documents with structure, assignment
  and peak blocks alongside the data; the spectrum block has to be selected.

`blckpac1.jdx` appears to mismatch but does not: its header declares
`MAXY= -.006136` and `MINY= .19`, i.e. a maximum below its minimum. The first
ordinate in its data really is −0.006136, so the file's own labels are wrong.

### Bruker 2D submatrix layout

`pdata/N/2rr` is **not** stored row by row. It is cut into tiles of `XDIM`
points along F2 (from `procs`) by `XDIM` points along F1 (from `proc2s`), and
the tiles are written one after another, row-major both between and within
tiles. Reading the file as a plain matrix gives a scrambled spectrum.

Verified against a synthetic dataset with peaks at known shifts: the de-tiled
matrix is bit-identical to the source, cross peaks land within 0.008 ppm, and
reading the same file row-major differs by the full peak height — so the test
would have caught a wrong layout.

Processing from the raw `ser` is tested on a measured COSY (QF) and a measured HSQC
(Echo-Antiecho): nuclei, detection mode, and the offset and width of both axes agree
with TopSpin's own `procs` and `proc2s`. The width of the indirect axis comes from `SW`,
because `SW_h` in `acqu2s` can be out of date.

**SMILES and hydrogen counting.** Implicit hydrogens come from standard
valences, with one subtlety that is easy to get wrong: an aromatic atom
carrying a formal double bond in the Kekule structure uses one more bond than
its sigma count. Carbon always does; nitrogen only does in the pyridine sense,
because once it has three sigma neighbours it must be donating its lone pair
instead. Adding the bonus unconditionally invents a hydrogen on every
N-substituted pyrrole-type nitrogen — it turned caffeine into C8H13N4O2.
Checked against 22 structures including pyridine, N-methylpyrrole, furan,
thiophene, indole and caffeine.

**Depiction.** Rings are regular polygons; a fused ring is reflected across the
bond it shares with one already placed; separate ring systems are rotated so
they grow away from the bond that reached them. The second line of a double or
aromatic bond must be drawn on the *inside* of its ring — offsetting it to a
fixed side of the bond vector makes fused aromatics look like buckled polygons.

**PNG vs SVG.** There is no PNG export. Rasterising the plot would mean
rendering text, and tkinter gives no access to a font engine that can write
into an image — a hand-rolled PNG would lose every label. SVG keeps labels as
real text, scales without blurring, handles non-ASCII spectrum titles, and
imports directly into Word, PowerPoint and Illustrator.

### The ACD `.esp` format

Undocumented, so this was worked out from the files themselves. After the two
length-prefixed strings `(C) ACD 1994` and `.ESP.( V 1.0 )` comes a simple
tag/length/value header — one byte of tag, one byte of length, then that many
bytes — terminated by a zero tag. The tags that matter:

| Tag | Meaning |
|---|---|
| `0x03` | spectral width, Hz (float32) |
| `0x04` | spectrum centre, Hz from the reference (float32) |
| `0x05` | observe frequency, MHz (float32) |
| `0x10` | **half** the number of stored real points (int32) |
| `0x0A` `0x11` `0x19` `0x0B` `0x0E` | title, solvent, pulse program, date, temperature |

Two float32 blocks follow the header — real then imaginary, each of
`2 × tag 0x10` points — ordered **low to high ppm**, the reverse of Bruker. The
axis is `right = tag0x04/SF − SW/(2·SF)`, ascending.

Cross-check: three unrelated `.esp` files from this instrument put the TFA-d
line at 11.4998, 11.5004 and 11.5001 ppm under this reading, i.e. ACD had
referenced all three to the solvent at exactly 11.50.

## Tests and validation

```bash
python3 run_tests.py
```

145 tests, which take about 20 seconds and need no window. They cover the format
traps (the `E`/SQZ ambiguity, DIF checkpoints, Bruker submatrix de-tiling, the
`.esp` axis flip), the numerical claims (FFT against a direct DFT, deconvolution
areas, aromatic hydrogen counts), measured 1D and 2D spectra, and the updater.
Most tests generate their own data, including a raw `ser` with States detection and
deliberately awkward row padding.

Two benchmarks measure the accuracy. Their data and results are in the repository:

```bash
python3 benchmark/spectra.py    # peak picking, integration, fitting; about 5 seconds
python3 benchmark/run.py        # structure check; about 3 seconds
```

| Part | Checked against | Result |
|---|---|---|
| Peak picking | synthetic spectra, 5 lines, S/N 20 | 97 % of the lines found, none wrong; at S/N 10 49 %, at S/N 5 none |
| Integration | same, S/N 20 and 100 | mean error 7.6 % and 2.0 % |
| Peak picking | measured ethylbenzene, 7 aliphatic lines | all 7 found, plus 3 small extra maxima; positions within 0.0003 ppm on average |
| Integration | measured ethylbenzene, 5 : 2 : 3 | mean error 2.2 % |
| 2D axes | measured COSY and HSQC | offsets within 0.02 ppm of TopSpin, widths within 0.1 Hz |
| Structure check, verdict | 581 assigned spectra from nmrshiftdb2 | accepts 2.8 % of correct and 0.4 % of wrong structures |
| Structure check, ranking | 1,156 pairs with the same formula | the right structure scores better with AUC 0.663, or 0.845 for the 406 pairs that predict different proton counts |

The positions of cross peaks in measured 2D spectra have not been compared with an
independent peak list. How the benchmarks work, where the data comes from and under
which licenses is described in [`benchmark/README.md`](benchmark/README.md).

Two checks were made during development with files that are not in the repository: the 1D
transform against TopSpin's own `1r`, and the JCAMP-DX reader against ten real files. See
[Implementation notes](#implementation-notes).

## Limits

- 2D processing has been checked on one measured COSY and one measured HSQC, both from
  TopSpin 2.1. Data from other instruments that comes out wrong is a useful bug report.
- Weak lines are missed: with the default *Sensitivity* of 8, a line needs a height of
  about 8 times the noise. Lower the setting for weaker lines.
- The structure check cannot confirm a structure. It rejects most correct ones, because the
  shift estimates are too coarse.
- Line broadening and zero filling need the raw FID. `.esp` files and processed-only
  data can still be phased and baseline-corrected.
- Multiplets are recognised up to a septet, plus `dd` and `dt`. Everything else is `m`.
- *Auto Integrate* groups peaks less than 20 Hz apart and keeps the 40 strongest groups.
- Shift estimates are additivity rules and are poor for natural products and other
  unusual structures. Hindered rotation is ignored.
- A session stores paths, not spectra. A spectrum whose file has moved is left out and named in a
  warning.
- There is no PNG export.

## Troubleshooting

- **`No module named '_tkinter'`**: this Python was built without Tk. See
  [From source](#from-source).
- **Windows or macOS blocks the program**: see [Windows](#windows) and [macOS](#macos).
- **"no Bruker experiment (acqus) found"**: choose the experiment folder, the one that
  contains `acqus`, or a zip of it.
- **Too many or too few peaks**: zoom to the range you need, then change *Sensitivity*
  in the Peaks tab. The default is 8 × noise.
- **"Could not identify the solvent"**: the file names no known solvent. The program
  knows CDCl₃, DMSO-d₆, D₂O, acetone-d₆, CD₃CN, CD₃OD, C₆D₆, THF-d₈, toluene-d₈,
  DMF-d₇, CD₂Cl₂, pyridine-d₅ and TFA-d. Use Reference mode for others.
- **A spectrum is missing after opening a session**: the raw data was moved. Put it back
  or load it again.
- **The conversion looks inverted**: see [Conversion and mole ratio](#conversion-and-mole-ratio).

## Teaching material

[`education/`](education/README.md) holds a three-hour session for students: a
[worksheet](education/student-worksheet.md), [instructor notes](education/instructor-notes.md),
five simulated spectra and their [answer key](education/datasets/ANSWERS.md). The spectra
are generated by `education/make_datasets.py`, so every answer is known exactly.

## Building the applications yourself

Every push of a `v*` tag builds all three platforms on GitHub Actions and
attaches the results to the release. Windows executables cannot be
cross-compiled from macOS or Linux, which is why each one is built on its own
runner rather than locally.

To build for the machine you are sitting at:

```bash
pip install pyinstaller
pyinstaller --noconfirm --clean --distpath dist-app packaging/nmr-analyzer.spec
```

## Citing

Please cite the archived release:

> Lim, J., Kim, K., Shin, J., Ji, H., Lee, S., & Lee, J. (2026). *NMR Analyzer: a
> noise-adaptive, dependency-free desktop application for reproducible 1D and 2D NMR
> analysis* (Version 1.6.2) [Computer software]. Zenodo.
> https://doi.org/10.5281/zenodo.25518919

The concept DOI [10.5281/zenodo.23682459](https://doi.org/10.5281/zenodo.23682459) always
resolves to the latest release. Full metadata is in `CITATION.cff`.

## Authors

Jongsu Lim, Kyungsik Kim, Jaeho Shin, Hyunsung Ji, Seung-Eon Lee and Jinho Lee

## Contributing and problem reports

Bug reports, spectra that fail to load, and patches are welcome in the
[issue tracker](https://github.com/jongsu-king/nmr-analyzer/issues). Say what you did,
what happened and what you expected. For a file that does not open, attach the file or
its parameter files (`acqus`, `procs`). See [CONTRIBUTING.md](CONTRIBUTING.md) and the
[code of conduct](CODE_OF_CONDUCT.md).

## Licence

MIT — see [LICENSE](LICENSE).
