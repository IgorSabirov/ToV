# Scalar vacuum / scalar-isoscalar phenomenology bridge

**Status:** RESEARCH DESIGN; toy calculation reproduced; physical calibration not performed.  
**Date:** 2026-12-05.  
**Parent source intake:** `SRC-VACUUM-2`, ToV PR #119.  
**Computational donor package:** vm-lab PR #247, branch `research/scalar-vacuum-fano-20261205`.

## Purpose

This ToV research note defines a falsifiable interface between the two-sector vacuum programme and the scalar-isoscalar (I=0, J^{PC}=0^{++}) resonance sector. It does not claim that the algebraic-to-physical map has already been derived.

The detailed executable package and generated data live in vm-lab PR #247:

- [vm-lab PR #247](https://github.com/IgorSabirov/vm-lab/pull/247)
- [report](https://github.com/IgorSabirov/vm-lab/blob/research/scalar-vacuum-fano-20261205/analysis/SCALAR_VACUUM_FANO_20261205/REPORT.md)
- [Python toy model](https://github.com/IgorSabirov/vm-lab/blob/research/scalar-vacuum-fano-20261205/analysis/SCALAR_VACUUM_FANO_20261205/toy_two_level.py)
- [tests](https://github.com/IgorSabirov/vm-lab/blob/research/scalar-vacuum-fano-20261205/analysis/SCALAR_VACUUM_FANO_20261205/test_toy_two_level.py)
- [generated 601-point profile](https://github.com/IgorSabirov/vm-lab/blob/research/scalar-vacuum-fano-20261205/analysis/SCALAR_VACUUM_FANO_20261205/toy_profile.csv)
- [PDG 2025 target data](https://github.com/IgorSabirov/vm-lab/blob/research/scalar-vacuum-fano-20261205/analysis/SCALAR_VACUUM_FANO_20261205/pdg2025_targets.json)
- [physical model template](https://github.com/IgorSabirov/vm-lab/blob/research/scalar-vacuum-fano-20261205/analysis/SCALAR_VACUUM_FANO_20261205/physical_model_template.json)

## Source provenance

The parent source is the immutable `SRC-VACUUM-2` intake:

- ToV PR #119: https://github.com/IgorSabirov/ToV/pull/119
- donor vm-lab PR #237: https://github.com/IgorSabirov/vm-lab/pull/237
- source path: `analysis/VACUUM_TWO_20261203/Вакуум два.txt`
- donor commit: `09c15ae17439def60c033fc7518a0a283e1377f8`
- SHA-256: `e9463e07a1e98030d9c1d9ba7a9c06d80f3bc71ac049ad68326520a3b1dbee29`
- size: 268,802 bytes; 4,325 logical lines.

This research note is derived analysis. It does not alter the source bytes, the source allocation, or existing question/result records.

## Status and exclusions

- The two-level BIC / narrow-width model is a dimensionless toy calculation.
- Its line shape is recorded as Fano-like broad/narrow pole interference; a unique real textbook (q) is not identified.
- The three-state (N,S,G) multichannel model is an uncalibrated template.
- PDG 2025 pole ranges and Breit-Wigner values are experimental targets, not bare masses and not fitted outputs.
- No QCD BIC, glueball assignment, physical coupling matrix, or successful algebra-to-phenomenology map is claimed.
- No CLM/H/OP/EXP/RUN record or status promotion is made by this note.

## Gate for future promotion

A later physical result requires: (i) channel and phase-space normalization, (ii) analytic self-energies and Riemann-sheet conventions, (iii) channel-resolved complex-amplitude data, (iv) a joint fit and uncertainty analysis, (v) held-out prediction, and (vi) an explicit derivation of the map from the vacuum algebra to (M_0,W(E),\Sigma(E)).
