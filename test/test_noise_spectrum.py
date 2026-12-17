################################################################################
# Runs 'gennoisespec' on forNoise_50x30.fits and compares the output noise     #
# spectrum (noise_50x30.fits) with the reference (noise_50x30_reference.fits). #
#                                                                              #
# Intended as a regression test while optimizing gennoisespec: numerical data  #
# must agree within RTOL and the run time is reported.                         #
#                                                                              #
# Run (from the 'test' folder, with HEADAS/SIXTE initialized):                 #
#     pytest -s -q test_noise_spectrum.py                                      #
################################################################################

import os
import shutil
import time
from pathlib import Path
from subprocess import run

import numpy as np
from astropy.io import fits

# Relative tolerance for the numerical comparison (0 => bit-for-bit identical)
RTOL = 1e-10

# If SIRENA, SIXTE or HEADAS are not initiated send message and stop
for var, script in (("SIRENA", "$SIRENA/bin/sirena-install.sh"),
                    ("SIXTE", "$SIXTE/bin/sixte-install.sh"),
                    ("HEADAS", "$HEADAS/headas-init.sh")):
    assert os.environ.get(var, "") != "", \
        f"Please set the environmental variable {var} and initiate the software using (for sh-like shell): . {script}"

TESTDIR = Path(__file__).resolve().parent
indir = TESTDIR / "data" / "input"
outdir = TESTDIR / "data" / "output"
reference = TESTDIR / "data" / "reference"

# Keywords that are expected to change from run to run
IGNORED_KEYWORDS = {"CREADATE", "SIRENAV", "HISTORY", "COMMENT", "CHECKSUM", "DATASUM"}

def compare_fits(output, ref, rtol):
    """Return a list of differences between two FITS files (empty if equal)."""
    diffs = []
    with fits.open(output) as hout, fits.open(ref) as href:
        if len(hout) != len(href):
            return [f"number of HDUs: {len(hout)} vs {len(href)}"]
        for i, (eo, er) in enumerate(zip(hout, href)):
            name = er.name or f"HDU{i}"
            # Header keywords (numeric ones within tolerance)
            ko = {k for k in eo.header if k not in IGNORED_KEYWORDS}
            kr = {k for k in er.header if k not in IGNORED_KEYWORDS}
            if ko != kr:
                diffs.append(f"{name}: keywords only in output {sorted(ko - kr)}, "
                             f"only in reference {sorted(kr - ko)}")
            for k in sorted(ko & kr):
                vo, vr = eo.header[k], er.header[k]
                if isinstance(vr, float) and isinstance(vo, (int, float)):
                    if not np.isclose(vo, vr, rtol=rtol, atol=0):
                        diffs.append(f"{name}: keyword {k} = {vo!r} (reference {vr!r})")
                elif vo != vr:
                    diffs.append(f"{name}: keyword {k} = {vo!r} (reference {vr!r})")
            # Table data
            if not isinstance(er, fits.BinTableHDU):
                continue
            if eo.columns.names != er.columns.names:
                diffs.append(f"{name}: columns {eo.columns.names} vs {er.columns.names}")
                continue
            if len(eo.data) != len(er.data):
                diffs.append(f"{name}: {len(eo.data)} rows vs {len(er.data)}")
                continue
            for col in er.columns.names:
                a = np.asarray(eo.data[col], dtype=float)
                b = np.asarray(er.data[col], dtype=float)
                if not np.allclose(a, b, rtol=rtol, atol=0, equal_nan=True):
                    with np.errstate(divide="ignore", invalid="ignore"):
                        rel = np.abs(a - b) / np.abs(b)
                    nbad = np.count_nonzero(~np.isclose(a, b, rtol=rtol, atol=0, equal_nan=True))
                    diffs.append(f"{name}.{col}: {nbad} values differ, "
                                 f"max relative difference {np.nanmax(rel):.3e}")
    return diffs

def test_gennoisespec_psd():
    """
    1. Run gennoisespec on forNoise_50x30.fits
       (same parameters as in the HISTORY of the reference file)
    2. Compare the output with noise_50x30_reference.fits (within RTOL)
    The output file is kept in data/output
    """
    gennoisespec = shutil.which("gennoisespec")
    assert gennoisespec, "gennoisespec not found in PATH: initiate SIRENA (. $SIRENA/bin/sirena-install.sh)"

    ns_input = indir / "forNoise_50x30.fits"
    ns_output = outdir / "noise_50x30.fits"
    ref_file = reference / "noise_50x30_reference.fits"
    assert ns_input.exists(), f"Input file {ns_input} does not exist"
    assert ref_file.exists(), f"Reference file {ref_file} does not exist"

    # Meant to be run with 'pytest -s -q' (no pytest header => print the test name)
    print(f"{Path(__file__).name}"
          f"\n  Input:     {ns_input.relative_to(TESTDIR)}"
          f"\n  Output:    {ns_output.relative_to(TESTDIR)}"
          f"\n  Reference: {ref_file.relative_to(TESTDIR)}")

    comm = [gennoisespec,
            f"inFile={ns_input}",
            f"outFile={ns_output}",
            "intervalMinSamples=8192",
            "nplPF=0",
            "nintervals=1000",
            "scaleFactor=0",
            "samplesUp=3",
            "nSgms=3.5",
            "weightMS=no",
            "EnergyMethod=OPTFILT",
            "Ifit=0",
            "rmNoiseIntervals=no",
            "clobber=yes"]

    t0 = time.perf_counter()
    result = run(comm, capture_output=True, text=True)
    elapsed = time.perf_counter() - t0
    print(f"  gennoisespec run time: {elapsed:.2f} s")

    assert result.returncode == 0, f"gennoisespec failed:\n{result.stdout}\n{result.stderr}"
    assert ns_output.exists(), "gennoisespec did not produce an output file"

    diffs = compare_fits(ns_output, ref_file, RTOL)
    if diffs:
        print(f"  Comparison FAILED (rtol={RTOL:g}):\n    " + "\n    ".join(diffs))
    else:
        print(f"  Comparison OK: output matches reference (rtol={RTOL:g})")
    assert not diffs, "Noise spectrum does not match reference"
