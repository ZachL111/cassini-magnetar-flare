# The 27 December 2004 giant flare of SGR 1806-20 in Cassini data

**Zachary J. Lewis** | Independent researcher

[zachthinksmedia@gmail.com](mailto:zachthinksmedia@gmail.com) | December 2026

[Read the paper](cassini-magnetar-flare.pdf) | [LaTeX source](cassini-magnetar-flare.tex) | [Verifier](verify.py) | [Data](data/README.md)

## Result

On 27 December 2004 the magnetar SGR 1806-20, a neutron star with a very strong
magnetic field, emitted a giant flare whose flash saturated almost all gamma-ray
detectors. A
[news note](https://skyandtelescope.org/astronomy-news/the-brightest-blast/) of
February 2005 named Cassini, then in orbit around Saturn, among the spacecraft
that recorded it, without details. The flash is in the public archive of the
mission. It was due at Cassini at 22:32:21.23 UTC, 62 minutes after it passed
the Earth, and it appears in three instruments, the Magnetospheric Imaging
Instrument (MIMI), the plasma spectrometer (CAPS) and the ion and neutral mass
spectrometer (INMS).

| Sensor | Time step | Counts in the flash | Start (s) |
|---|---:|---:|---:|
| MIMI, 22 counters | 3.75 s | 12 to 84 times the usual | in the expected record |
| MIMI, six counters of its particle telescopes (LEMMS) | 0.47 s | 701 | -0.1 ± 0.5 |
| CAPS, ion beam sensor | 7.8 ms | at least 996 | +1.02 |
| INMS, two detectors | 34 ms | 179 | +14.7 |

The start is counted from the expected arrival.

None of the 417,391 records of LEMMS that were tested on 20 other days comes
close to that of the flash. The ion beam sensor shows the light curve. A rule
fixed beforehand would have excluded it. The rule was dropped after the flash in
LEMMS was known, but before the counts of this sensor on that evening were
looked at. The decay time of 61.5 ms is close to published values, but the
counts end sooner than at the satellite Geotail. The time stamps of CAPS and
INMS miss their limits of 0.15 s and 0.6 s, which is explained only in part.
INMS is counted only as support. No earlier report with the sensors, the times
or the data was found. The full texts of the Astrophysics Data System could not
be searched, and an article in Sky & Telescope of May 2005 could not be read.

## Files

| File | Contents |
|---|---|
| [cassini-magnetar-flare.pdf](cassini-magnetar-flare.pdf), [cassini-magnetar-flare.tex](cassini-magnetar-flare.tex) | The paper and its source |
| [verify.py](verify.py), [verification.txt](verification.txt) | Program that recomputes the numbers in the paper, and its recorded output |
| [requirements.txt](requirements.txt) | The packages that the program needs |
| [data/](data/README.md) | Counts and time stamps of the sensors, the solar X-ray flux and the positions of the Earth and Cassini, with sources and terms |
| [figures/](figures) | The figure of the paper |
| [SHA256SUMS](SHA256SUMS) | File hashes for this copy |

## Reading the argument

1. **Section 2.** The instruments, their clocks, and what was fixed before the
   data were opened.
2. **Section 3.** The time at which the flash was due at Cassini.
3. **Section 4.** The 22 counters of MIMI in the record of the expected arrival,
   the same test on 20 other days, and two records that are not scored.
4. **Section 5.** The light curve, how the values of the beam sensor relate to
   counts, the rule that was dropped for this sensor, and the clocks.
5. **Sections 6 and 7.** Energetic particles, changes of mode, telemetry errors
   and the Sun, and what the data leave open.

## Reproduction

Run the following with Python 3.9 or later.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -I -B verify.py
```

The program checks 55 statements of the paper against the files in `data/` and
takes about half a minute. The expected output is in
[verification.txt](verification.txt). With the option `--figures` the program
also redraws the figure. To rebuild the PDF, use Tectonic or two passes of
pdfLaTeX.

```sh
tectonic cassini-magnetar-flare.tex
```

## Status and disclosure

This is an unrefereed preprint and has not undergone human peer review. The
verifier covers the arithmetic and the stated comparisons. It does not vouch for
the source data. Section 8 of the paper lists what the verifier leaves out.

Zachary J. Lewis is the sole author. The author credits **Claude Opus 5.6** and
**Claude Fable 5.2** (Anthropic) as AI research assistants. AI tools helped find
the flash in the archive, write the analysis code and prepare the manuscript.

The [MIT licence](LICENSE) covers the code and the text. The files in `data/`
keep the terms of their providers, given in [data/README.md](data/README.md).
