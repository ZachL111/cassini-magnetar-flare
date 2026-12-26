# Data

The files are extracts from public archives, downloaded on 24 December 2026
without a login. Only the rows and columns used are kept, and no count was
changed. Dates are written as year, month and day, the clock count of LEMMS as a
decimal number and the angles in degrees. The table for three evenings was
computed from the full files.

| File | Content | Source |
|---|---|---|
| `mimi_2004-12-17_to_2005-01-06.csv.gz` | Counts of 23 counters of LEMMS, CHEMS and INCA in every record of 21 days | files `LACC2_*`, `CACC0_*` and `IACC0_*` of [LEMMS](https://pds-ppi.igpp.ucla.edu/data/cassini-mimi-lemms-raw/data-accumulation-rates/), [CHEMS](https://pds-ppi.igpp.ucla.edu/data/cassini-mimi-chems-raw/data-accumulation-rates/) and [INCA](https://pds-ppi.igpp.ucla.edu/data/cassini-mimi-inca-raw/data-accumulation-rates/) |
| `lemms_counters_2004-12-27.csv.gz` | All 57 counters of LEMMS from 22:02 to 23:02, with the count of the spacecraft clock | file `LACC2_2004362_0004.CSV`, same folder |
| `lemms_half_second_2004-12-27.csv` | Six counters of LEMMS in steps of 0.47 s, one minute on each side of the flash | file `LFRT2_2004362_0004.CSV` of [LEMMS](https://pds-ppi.igpp.ucla.edu/data/cassini-mimi-lemms-raw/data-fine-accumulation-rates/) |
| `caps_beam_sensor_2004-12-27.csv.gz` | Stored values of the three detectors of the ion beam sensor and number of the voltage step, 22:29:24 to 22:34:12 | file `IBS_200436218_U3.DAT` of [CAPS](https://pds-ppi.igpp.ucla.edu/data/cassini-caps-raw/data-ibs/2004/336_366_DEC/) |
| `caps_beam_sensor_three_evenings.csv` | Summary of each block of the beam sensor from 18:00 to 24:00 on 25, 27 and 28 December | computed from the files `IBS_200436018`, `IBS_200436218` and `IBS_200436318`, same folder |
| `caps_cycle_times_2004-12-27.csv` | Start of 41 measuring cycles in the time-of-flight product and in the other products | files `TOF_200436218`, `IBS_200436218` and `ELS_200436218` of CAPS |
| `inms_2004-12-26_to_2004-12-28.csv.gz` | Counts of the two detectors of INMS in three hours of each day, with the step of the scan | files `*_L1A_05.CSV` of [INMS](https://pds-ppi.igpp.ucla.edu/data/CO-S-INMS-3-L1A-U-V1.0/DATA/SATURN/2004/336_366_DEC/) |
| `attitude_2004-12-27.csv` | Direction and twist of the spacecraft from 19:59 to 22:59 | columns of the same files |
| `cda_2004-12-26_to_2004-12-28.csv` | Impacts listed by the dust detector, and times at which it began or stopped listening | [CDA](https://sbnarchive.psi.edu/pds4/cassini/cassini_cda_v1.0/) |
| `goes12_xray_2004-12-27.csv` | Solar X-ray flux from 21:10 to 21:40 in two bands, on the original scale of the file | file `g12_xrs_3s_20041227_20041227.csv` of [NOAA, GOES-12](https://www.ncei.noaa.gov/products/goes-1-15/space-weather-instruments) |
| `positions_2004-12-27.csv` | Positions of the Earth, Cassini, Saturn and the Sun, in km from the barycentre of the solar system along the axes of J2000 | computed from the trajectory file [`200128RU_SCPSE_04303_05004.bsp`](https://naif.jpl.nasa.gov/pub/naif/CASSINI/kernels/spk/), and [Horizons](https://ssd.jpl.nasa.gov/horizons/) |

All times are UTC as in the archive. The paper adds 0.046 s to those of MIMI and
CAPS, from the clock file
[`cas00172.tsc`](https://naif.jpl.nasa.gov/pub/naif/CASSINI/kernels/sclk/).

- In the MIMI table `staring` is 0 while the turntable of LEMMS turns, and a
  count of -1 means that the sensor has no record. `lemms_AS` is the front
  detector used in Section 6. A record is a particle burst if this detector
  exceeds its usual count by at least 50 and by at least ten times the square
  root of that count.
- The stored values of the beam sensor are not counts. Section 5 shows how they
  relate. The archive's specification gives 1 as the smallest valid value of
  this sensor.
- The table for three evenings counts the readings with the smallest value of a
  block and with values 1 to 5 above it, without 1 s on each side of the flash.
  Where the files add 16 sweeps the smallest value is 16, one for each sweep,
  and 0 and 1 count are partly mixed. A step is raised if all three detectors
  are at least 3 above their median. The last two columns hold the largest
  number of counts in four consecutive steps.
- Three more files of the beam sensor were read afterwards and are not in the
  table. In `IBS_200436000` 473 steps are raised between 01:50 and 02:10 on 25
  December, around the release of the Huygens probe, up to three in a row and
  with at most 40 counts in four steps. In `IBS_200436206`, of the morning of 27
  December, two steps in a row are raised once, and four steps hold up to 72
  counts. In `IBS_200436300` the record from 00:39:34 on 28 December, a sum of
  16 sweeps, holds 1017 counts in two steps in a row. It contains the end of the
  engine burn.
- The records of MIMI cover 20.3 of the 21 days. The largest gap is of 3.1 hours
  on 21 December, and the last file ends at 11:42 on 6 January.

## Details of the measurements

These steps are not all in the paper, but they affect the numbers.

**Decay (Section 5).** The time constants are fits of maximum likelihood to the
counts, with limits where the logarithm of the likelihood is lower by a half. A
reading of 0 stands for 0 or 1 count. Least squares with the root of the counts
as errors would give 50 ms between 47 and 234 ms. The fits over other ranges
begin at 39 to 62 ms and end at 172 to 500 ms.

**Usual count.** For the scores of Section 4 it is the median of 480 records on
each side, and a pause of more than half a record counts as a gap. For the
regular pulse of INCA and for the 5230 bursts of Section 6 it is the median of
60 records on each side without the two nearest. With 480 records there would be
5797 bursts, with the same median share of D3.

**Regular pulse of INCA (Section 4).** A record holds the pulse if Start_Fast is
more than three times its usual count and Start_Pulse, Stop_Fast and Stop_Pulse
are 0.85 to 1.15 times theirs, with all four usual counts above 100. The 6704
records are the next ones after such a pulse, without the flash and one record
that is not scored.

## Terms and acknowledgements

The files keep the terms of their providers. None of the providers has reviewed
or approved this work, and NASA does not endorse it.

- **Cassini.** NASA Planetary Data System, free of restrictions
  ([CC0](https://creativecommons.org/publicdomain/zero/1.0/)).
  - LEMMS: Manweiler, J. (2023). Cassini MIMI LEMMS Raw Bundle.
    [doi:10.17189/zzh8-r924](https://doi.org/10.17189/zzh8-r924)
  - CHEMS: Manweiler, J. (2024). Cassini MIMI CHEMS Raw Bundle.
    [doi:10.17189/zrj7-fs18](https://doi.org/10.17189/zrj7-fs18)
  - INCA: Manweiler, J. (2024). Cassini MIMI INCA Raw Bundle.
    [doi:10.17189/ymbd-6t80](https://doi.org/10.17189/ymbd-6t80)
  - CAPS: Waite, J. H., Furman, J. D., Young, D. T., Crary, F. A., and Wilson,
    R. J. (2023). Cassini Orbiter Cassini Plasma Spectrometer (CAPS) Raw Data
    Bundle. [doi:10.17189/87f2-sr71](https://doi.org/10.17189/87f2-sr71)
  - INMS and attitude: Gell, D. A. (2018). CASSINI S INMS LEVEL 1A EXTRACTED
    DATA V1.0. [doi:10.17189/1519605](https://doi.org/10.17189/1519605)
  - CDA: Kempf, S., and Altobelli, N. (2026). The Cassini Orbiter Cosmic Dust
    Analyser (CDA) Instrument Bundle V1.0.
    [doi:10.26033/6esc-cn13](https://doi.org/10.26033/6esc-cn13)
- **Positions and clock.** NASA's Navigation and Ancillary Information Facility,
  Cassini SPICE Kernels V1.0,
  [doi:10.17189/1520114](https://doi.org/10.17189/1520114). Giorgini, J. D., and
  JPL Solar System Dynamics Group, NASA/JPL Horizons On-Line Ephemeris System,
  https://ssd.jpl.nasa.gov/horizons/, data retrieved 2026-DEC-24. Public domain.
- **Solar X-rays.** NOAA National Centers for Environmental Information, public
  domain in the United States.
- **Direction of the source.** Written in the program after S. A. Olausen and V.
  M. Kaspi (2014), The McGill Magnetar Catalog,
  [doi:10.1088/0067-0049/212/1/6](https://doi.org/10.1088/0067-0049/212/1/6),
  online version.
