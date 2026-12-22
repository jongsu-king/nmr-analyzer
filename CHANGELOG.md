# Changelog

Changes that users can see, newest first. Dates are the dates of the GitHub releases.

## 1.6.2 (2026-12-22)

### Fixed

- **JCAMP-DX files exported by TopSpin (NTUPLES) had a wrong ppm axis.** The unit of the
  axis is given in the `UNITS` list of these files, not in `XUNITS`, so values in Hz were
  shown as ppm: an ethylbenzene spectrum ran from 8223 to 0 instead of 16.45 to −4.10 ppm.
  The unit is now read from the list and the axis is referenced with the file's `OFFSET`.
- **2D spectra processed from the raw `ser` could have a wrong indirect axis.** Some
  datasets keep an outdated `SW_h` in `acqu2s`. The width is now taken from `SW`, which
  agrees with TopSpin's processed axis. In the HSQC used as a test, the ¹³C axis was
  19.9 ppm wide instead of 165.6 ppm. Spectra read from `2rr` were not affected.
- The structure benchmark now computes the ranking that its description reports. The
  numbers published before could not be reproduced and have been replaced.

### Added

- `benchmark/spectra.py`: peak picking, integration and line fitting measured on synthetic
  spectra at five signal-to-noise ratios and on measured ethylbenzene, COSY and HSQC data.
- The input data and the results of both benchmarks, with sources, licenses and checksums.
- Tests on every push and pull request, on Linux, macOS and Windows.

## 1.6.1 (2026-11-09)

- Updates work again in the installed macOS and Linux builds, which could not verify
  GitHub's certificate.

## 1.6.0 (2026-11-09)

- Automatic updates, with the download verified against `SHA256SUMS.txt`.
- Installers for Intel Macs, a portable Windows zip, a `.deb` and a Linux `.tar.gz`.
- `--selftest` and `--update` options.

## 1.5.1 (2026-10-27)

- Automatic phase correction no longer adds a first-order term that the data does not need.
- Explicit hydrogens in a SMILES are folded into their heavy atoms.
- Teaching material, a benchmark of the structure check, and citation metadata.

## 1.5.0 (2026-08-05)

- Diastereotopic protons are counted as separate signals.
- Atoms can be assigned by clicking them in the structure.

## 1.4.0 (2026-08-05)

- Installers for Windows, macOS and Linux.
- Smoother zooming and panning.

## 1.3.0 (2026-08-05)

- 2D spectra can be processed from the raw `ser`.
- Estimates of ¹H and ¹³C shifts, and a structure check that uses them.

## 1.2.0 (2026-08-05)

- First public release.
