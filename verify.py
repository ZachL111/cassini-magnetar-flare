#!/usr/bin/env python3
"""Recompute the numbers in "The 27 December 2004 giant flare of SGR 1806-20 in Cassini data".

python3 verify.py             check the paper against the files in data/
python3 verify.py --figures   also redraw the figure
"""

import argparse
import csv
import gzip
import sys
import textwrap
from pathlib import Path
from types import SimpleNamespace

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"

LIGHT = 299792.458  # km/s
AU = 1.495978707e8  # km
MIDNIGHT = np.datetime64("2004-12-27T00:00:00")  # all times are seconds after this moment, UTC
SOURCE = (272.163904, -20.411069)  # right ascension and declination of SGR 1806-20 in degrees
GEOTAIL_ONSET = "2004-12-27T21:30:26.350"
GEOTAIL_PLACE = np.array([-159970.0, -97945.0, -19671.0])  # km from the centre of the Earth
RHESSI_ONSET = "2004-12-27T21:30:26.640"
# entry of the final clock file cas00172.tsc for this date: clock count, UTC, seconds per count
CLOCK = (1481981178 + 63 / 256, "2004-12-17T13:00:27.754", 0.99999348790008)

RANK = {"lemms": 5, "chems": 5, "inca": 4}  # the score of a record is its 5th (4th) largest z
LIMIT = 10  # score that counts as a detection
BEFORE, AFTER = 0.6, 0.85  # s; the records tested overlap this interval around the arrival
ALLOWED = {"lemms": 0.6, "caps": 0.15, "inms": 0.6}  # s, limits for the start in finer time steps
STEP = 1 / 128  # s, time step of the beam sensor
DEAD_TIME = 0.86e-6 / 0.0068359375  # of the beam sensor, as a share of the counting time of a step
SCAN = 68 * 0.03403  # s, one scan of the mass spectrometer
FORERUNNER = 143.2  # s before the flash, from the onsets at RHESSI, 21:28:03.44 and 21:30:26.64 UTC

# Table 1: counts before, in and after the record of the arrival, and z
TABLE_1 = {
    "lemms": (
        [(100, 3456, 60, 190), (90, 2560, 76, 139), (180, 5120, 116, 210), (68, 2240, 70, 183)]
        + [(55, 1952, 49, 117), (24, 2688, 42, 358), (31, 2240, 48, 297), (21, 2240, 28, 298)]
    ),
    "chems": (
        [(76, 3264, 106, 358), (176, 6400, 188, 464), (132, 4224, 128, 345), (140, 6528, 152, 539)]
        + [(132, 5120, 132, 421), (160, 6144, 148, 461), (84, 3520, 80, 366), (86, 3200, 96, 320)]
        + [(84, 3200, 96, 310)]
    ),
    "inca": (
        [(22528, 45056, 2176, 394), (4992, 61440, 5248, 220), (1312, 73728, 1248, 1132)]
        + [(2944, 75776, 2880, 518), (2368, 35840, 2368, 283)]
    ),
}

results = []


def check(label, passed):
    results.append(bool(passed))
    text = f"[{'PASS' if passed else 'FAIL'}] {label}"
    print(textwrap.fill(text, 110, initial_indent="  ", subsequent_indent=" " * 9, break_on_hyphens=False))


def seconds(utc):
    return (np.asarray(utc, dtype="datetime64[us]") - MIDNIGHT) / np.timedelta64(1, "s")


def clock_time(t, digits=2):
    stamp = MIDNIGHT + np.timedelta64(round(t * 10**digits) * 10 ** (6 - digits), "us")
    return str(stamp)[11 : 20 + digits if digits else 19]


def file_time(t):
    """The time of a record as written in the files, in whole seconds."""
    return str(MIDNIGHT + np.timedelta64(int(np.floor(t)), "s"))


def lines(name):
    with (gzip.open if name.endswith(".gz") else open)(DATA / name, "rt") as f:
        return f.read().splitlines()


def rows(name):
    return list(csv.DictReader(lines(name)))


def series(name):
    """Columns of a table whose first column is a time; that column becomes "t"."""
    head, *body = lines(name)
    names = head.split(",")[1:]
    numbers = np.loadtxt(body, delimiter=",", usecols=range(1, len(names) + 1))
    return {"t": seconds([line.split(",", 1)[0] for line in body]), **dict(zip(names, numbers.T))}


# ------------------------------------------------------------------ Section 3


def places():
    """Position in km from the barycentre of the solar system, for a source, a body and a time."""
    found = {}
    for r in rows("positions_2004-12-27.csv"):
        point = [seconds(r["utc"])] + [float(r[k]) for k in ("x_km", "y_km", "z_km")]
        found.setdefault((r["source"], r["body"]), []).append(point)
    found = {key: np.array(points).T for key, points in found.items()}

    def place(body, t, source="SPICE"):
        times, *axes = found[source, body]
        return np.array([np.interp(t, times, x) for x in axes])

    return place


def separation(a, b):
    return np.degrees(np.arccos(a @ b / np.linalg.norm(a) / np.linalg.norm(b)))


def expected_arrival(place):
    print("Section 3. Expected arrival")
    ra, dec = np.radians(SOURCE)
    n = np.array([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])

    def arrival(onset, offset, source):
        """In a plane wave front t + r.n/c is the same number at every place."""
        wave, t = onset + (place("earth", onset, source) + offset) @ n / LIGHT, onset + 3700
        for _ in range(10):
            t = wave - place("cassini", t, source) @ n / LIGHT
        return t

    geotail = seconds(GEOTAIL_ONSET)
    due = arrival(geotail, GEOTAIL_PLACE, "SPICE")
    other = arrival(seconds(RHESSI_ONSET), 0, "Horizons")
    path = abs(arrival(geotail, GEOTAIL_PLACE, "Horizons") - due)
    check(
        f"due at Cassini at {clock_time(due)} UTC from the onset at Geotail and the SPICE trajectory",
        clock_time(due) == "22:32:21.23",
    )
    check(
        f"due at {clock_time(other)} UTC from the onset at RHESSI and the Horizons trajectory,"
        f" {due - other:.2f} s earlier; the change of trajectory alone makes {1000 * path:.1f} ms",
        (clock_time(other), round(due - other, 2)) == ("22:32:21.21", 0.02) and path < 0.001,
    )
    earth = geotail + GEOTAIL_PLACE @ n / LIGHT
    check(
        f"{due - earth:.2f} s or {(due - earth) / 60:.0f} minutes after the front passed the centre of the"
        f" Earth at {clock_time(earth)} UTC",
        (round(due - earth, 2), clock_time(earth)) == (3714.57, "21:30:26.66"),
    )
    here = place("cassini", due)
    base = here - place("earth", earth)
    distance, angle = np.linalg.norm(base), separation(base, n)
    check(
        f"Cassini was {distance / 1e6:.0f} million km ({distance / AU:.1f} au) from the Earth, {angle:.1f}"
        " degrees from the source",
        (round(distance / 1e6), round(distance / AU, 1), round(angle, 1)) == (1214, 8.1, 156.5),
    )
    saturn, sun = place("saturn", due) - here, place("sun", due) - here
    seen = separation(n, saturn), separation(n, sun), np.linalg.norm(saturn) / 60268
    check(
        f"seen from Cassini the source was {seen[0]:.0f} degrees from Saturn, {seen[2]:.0f} of its radii"
        f" away, and {seen[1]:.1f} degrees from the Sun",
        (round(seen[0]), round(seen[1], 1), round(seen[2])) == (124, 21.5, 58),
    )
    return due


def clock_shift():
    """Seconds by which the times in the files of MIMI and CAPS are early against the final clock file."""
    count, utc, rate = CLOCK
    data = series("lemms_counters_2004-12-27.csv.gz")
    early = seconds(utc) + (data["clock_count"] - count) * rate - data["t"]
    cycles = seconds([r["other_products_utc"] for r in rows("caps_cycle_times_2004-12-27.csv")])
    begin = (cycles + early.mean() - seconds(utc)) / rate + count
    check(
        f"the file times of MIMI are {early.mean():.3f} s early against the final clock file; with the same"
        f" shift all {len(cycles)} cycles of CAPS begin on whole clock counts",
        round(early.mean(), 3) == 0.046 and max(np.ptp(early), abs(begin - np.round(begin)).max()) < 0.002,
    )
    return early.mean()


# ------------------------------------------------------------------ Section 4


def medians(y, a, b, c, d):
    """Exact medians of y[a:b] and y[c:d] taken together, for many windows at once.

    The archive holds rounded counts with few distinct values, so it is enough to count how many samples of
    a window lie at or below each value.
    """
    values = np.unique(y)
    below = np.cumsum(y[:, None] <= values, axis=0, dtype=np.int32)
    below = np.vstack([np.zeros(len(values), np.int32), below])
    number, size = below[b] - below[a] + below[d] - below[c], (b - a) + (d - c)
    lower = values[(number >= ((size + 1) // 2)[:, None]).argmax(axis=1)]
    upper = values[(number >= (size // 2 + 1)[:, None]).argmax(axis=1)]
    return (lower + upper) / 2


def deviation(y):
    """Usual count of every record and z, the difference from it in units of the scatter.

    Both come from up to 480 records on each side without the two nearest. The scatter is at least the
    counting noise, 0.05 of the usual count (the archive rounds large counts) and one count.
    """
    i = np.arange(len(y))
    a, d = np.maximum(i - 480, 0), np.minimum(i + 481, len(y))
    window = a, np.maximum(i - 2, a), np.minimum(i + 3, d), d
    usual, spread = medians(y, *window), np.zeros(len(y))
    for m in np.unique(usual):
        k = usual == m
        spread[k] = medians(np.abs(y - m), *(w[k] for w in window))
    scatter = np.maximum.reduce([1.4826 * spread, np.sqrt(usual), 0.05 * usual, np.ones(len(y))])
    return usual, np.where(usual >= 1, (y - usual) / scatter, -np.inf)


def level(y):
    """Median of 60 records on each side without the two nearest; the ends of the day are padded.

    With the 480 records of deviation() Section 6 has 5797 bursts instead of 5230 and the same median share of
    D3. In two of them D3 is below its usual count, which makes the share larger than 1.
    """
    i, y = np.arange(len(y)) + 60, np.pad(y, 60, mode="edge")
    return medians(y, i - 60, i - 2, i + 3, i + 61)


def equal_records(s, after_gaps, smallest=200):
    """Groups of 200 records or more of one day with the same length and the same platform state."""
    day, mode = np.floor(s.t / 86400), 10 * np.round(s.length / 0.25) + s.staring
    first = np.r_[True, (np.diff(s.t) - s.length[:-1] > 0.5 * s.length[1:]) | (np.diff(day) > 0)]
    for key in np.unique(np.c_[day, mode], axis=0):
        i = np.flatnonzero((day == key[0]) & (mode == key[1]) & (after_gaps | ~first))
        if len(i) >= smallest:
            yield i


def scan(table, sensor, due):
    """Counts, usual counts, z and score of all records of a sensor; `hit` is the record of the arrival."""
    names = [k for k in table if k.startswith(sensor) and k != "lemms_AS"]
    have = table[names[0]] >= 0
    s = SimpleNamespace(names=names, counts=np.array([table[k][have] for k in names]))
    s.t, s.length, s.staring, s.front = (table[k][have] for k in ("t", "length_s", "staring", "lemms_AS"))
    s.usual, s.z = np.zeros(s.counts.shape), np.full(s.counts.shape, -np.inf)
    for i in equal_records(s, after_gaps=False):
        for k, y in enumerate(s.counts[:, i]):
            s.usual[k, i], s.z[k, i] = deviation(y)
    s.score = np.sort(s.z, axis=0)[-RANK[sensor]]
    s.tested, s.today = np.isfinite(s.score), (s.t >= 0) & (s.t < 86400)
    (s.hit,) = np.flatnonzero((s.t + s.length > due - BEFORE) & (s.t < due + AFTER))
    return s


def flash_in_sensor(sensor, s, printed):
    name, hit = sensor.upper(), s.hit
    print(
        f"    {name}: counts in the record before, in the record of the arrival, in the next; usual count; z"
    )
    table = []
    for label, y, m, z in zip(s.names, s.counts, s.usual[:, hit], s.z[:, hit]):
        table.append((*y[hit - 1 : hit + 2], round(z)))
        print("      %-17s %6.0f %6.0f %6.0f %8.0f %6.0f" % (label, *y[hit - 1 : hit + 2], m, z))
    check(f"{name}: these counts and z are those of Table 1", table == TABLE_1[sensor])
    ratio, score = s.counts[:, hit] / s.usual[:, hit], s.score
    rest = s.tested & s.today
    rest[hit] = False
    other = s.tested & ~s.today
    check(
        f"{name}: score {score[hit]:.0f}, all {len(ratio)} counters at {ratio.min():.0f} to {ratio.max():.0f}"
        f" times their usual count; score {score[hit - 1]:.1f} in the record before and {score[hit + 1]:.1f}"
        " after",
        (round(score[hit]), round(ratio.min()), round(ratio.max())) == printed[:3]
        and tuple(np.round(score[[hit - 1, hit + 1]], 1) + 0.0) == printed[3:5],
    )
    check(
        f"{name}: highest score of the {rest.sum():,} other records of the day {score[rest].max():.1f}, of"
        f" {other.sum():,} records on 20 other days {score[other].max():.1f}",
        (rest.sum(), round(score[rest].max(), 1), other.sum(), round(score[other].max(), 1))
        == (22693, *printed[5:]),
    )


def random_times(s):
    """The same test at 500 random times on each of the 20 other days: highest score each time."""
    rng, day, best = np.random.default_rng(20041227), np.floor(s.t / 86400), []
    for d in np.unique(day[day != 0]):
        i = np.flatnonzero(day == d)
        start, end = s.t[i], s.t[i] + s.length[i]
        for t in rng.uniform(start[0] + 10, end[-1] - 10, 500):
            near = s.score[i][(end > t - BEFORE) & (start < t + AFTER)]
            if np.isfinite(near).any():
                best.append(near.max())
    return np.array(best)


def all_records(found, early):
    lemms = found["lemms"]
    length = lemms.length[lemms.hit]
    limits = [clock_time(lemms.t[lemms.hit] + early + x) for x in (0, length)]
    check(
        f"the record of the arrival, {length:.2f} s long, runs from {limits[0]} to {limits[1]} UTC in all"
        " three sensors",
        limits == ["22:32:19.40", "22:32:23.15"] and len({s.t[s.hit] for s in found.values()}) == 1,
    )
    number = [s.tested.sum() for s in found.values()]
    over = np.flatnonzero(lemms.score >= LIMIT)
    check(
        f"{sum(number):,} records scored in 21 days, {number[0]:,} of them of LEMMS; {len(over)} of these"
        f" reaches the limit of {LIMIT}",
        (sum(number), number[0], list(over)) == (1301393, 440085, [lemms.hit]),
    )
    trials = random_times(lemms)
    check(
        f"the test at {len(trials)} random times on the other days: highest score {trials.max():.1f}",
        (len(trials), round(trials.max(), 1)) == (9861, 2.5),
    )


def left_out(found):
    """Would a record that is not scored pass the limit if equation (2) were applied to it all the same?"""
    high, number = [], [np.count_nonzero(~s.tested) for s in found.values()]
    for sensor, s in found.items():
        for i in equal_records(s, after_gaps=True, smallest=1):
            for k in np.flatnonzero(~s.tested[i]):
                near = s.counts[:, np.r_[i[max(k - 480, 0) : max(k - 2, 0)], i[k + 3 : k + 481]]]
                usual = np.median(near, axis=1)
                spread = 1.4826 * np.median(np.abs(near - usual[:, None]), axis=1)
                scatter = np.maximum.reduce([spread, np.sqrt(usual), 0.05 * usual, np.ones(len(usual))])
                score = np.sort((s.counts[:, i[k]] - usual) / scatter)[-RANK[sensor]]
                if score >= LIMIT:
                    high.append((sensor.upper(), file_time(s.t[i[k]]), round(score, 1)))
    check(
        f"not scored: {number[0]} records of LEMMS, {number[1]} of CHEMS and {number[2]:,} of INCA (first"
        " after a gap or of a day, fewer than 200 equal records, usual counts below 1); if all of them were"
        " scored, these would reach the limit: "
        + " and ".join(f"{sensor} at {stamp} UTC with {score}" for sensor, stamp, score in high),
        (number, high)
        == (
            [867, 9613, 11031],
            [("LEMMS", "2004-12-21T08:42:57", 10.8), ("INCA", "2004-12-25T01:59:58", 274.2)],
        ),
    )


def single_counters(lemms):
    x = np.sort(lemms.counts[0, lemms.today])
    check(
        f"counter G1 for X-rays: {x[-1]:.0f} in the flash, usually {np.median(x):.0f}, second highest of the"
        f" day {x[-2]:.0f}",
        (x[-1], np.median(x), x[-2]) == (3456, 76, 376),
    )
    counters, rose = series("lemms_counters_2004-12-27.csv.gz"), 0
    del counters["t"], counters["clock_count"]
    for y in counters.values():
        others = y[np.r_[3:481, 486:964]]  # the flash is record 483
        m = np.median(others)
        rose += y[483] - m >= 5 * max(1, np.sqrt(m), 1.4826 * np.median(np.abs(others - m)))
    check(
        f"{rose} of {len(counters)} counters of LEMMS rose by 5 times their scatter or more",
        (rose, len(counters)) == (33, 57),
    )
    ions = [k for k in counters if k[0] in "PHZ"]  # the counters for ions in the telescope of D3
    zero = [k for k in ions if counters[k][483] == 0]
    other = {k: (np.median(counters[k]), counters[k][483]) for k in ions if k not in zero}
    check(
        f"of {len(ions)} counters for ions in the telescope of D3 {len(zero)} stayed at zero; "
        + ", ".join(f"{k} {y:.0f} (usually {m:.0f})" for k, (m, y) in other.items()),
        (len(ions), len(zero), other) == (17, 14, {"P1": (1, 10), "P7": (2, 2), "P9": (2, 5)}),
    )


def regular_pulse(found):
    """Start_Fast of INCA jumps every four minutes while the other counters of the sensor stay put."""
    inca = found["inca"]
    pulse = np.zeros(len(inca.t), bool)
    for i in equal_records(inca, after_gaps=True):
        usual = np.array([level(y) for y in inca.counts[:4, i]])
        ratio = inca.counts[:4, i] / np.maximum(usual, 1)
        steady = (usual > 100).all(axis=0) & (np.abs(ratio[1:] - 1) < 0.15).all(axis=0)
        pulse[i] = steady & (ratio[0] > 3)
    t = inca.t[pulse]
    hour = np.diff(t[(t >= 22 * 3600) & (t < 23 * 3600)])
    check(
        f"Start_Fast of INCA, high in the record before the flash, has a regular pulse: {len(hour) + 1} times"
        f" from 22:00 to 23:00 UTC, every {hour.mean():.0f} s",
        pulse[inca.hit - 1] and len(hour) == 14 and np.abs(hour - 240).max() < 0.01,
    )
    every, top = 240 / inca.length[inca.hit], []
    for s in found.values():
        after = np.searchsorted(s.t, t + 0.5 * inca.length[pulse])
        after = after[(after < len(s.t)) & (after != s.hit)]
        top.append((np.count_nonzero(s.tested[after]), round(s.score[after[s.tested[after]]].max(), 1)))
    check(
        f"{len(t)} such pulses in 21 days, one in {every:.0f} records of 3.75 s; highest scores of LEMMS,"
        f" CHEMS and INCA in the {top[0][0]} other records that follow one {top[0][1]}, {top[1][1]} and"
        f" {top[2][1]}",
        (len(t), every, top) == (6706, 64, [(6704, 1.9), (6704, 1.6), (6704, 2.5)]),
    )


def forerunner_and_tail(found, due):
    """The forerunner and the pulsating tail, 8 to 308 s after the flash, are too weak for MIMI."""
    score, single, ratio = [], [], []
    for s in found.values():
        k = np.flatnonzero(s.t <= due - FORERUNNER)[-1]
        score.append(s.score[k])
        single.append(s.z[:, k].max())
        tail = (s.t > due + 8) & (s.t < due + 308)
        rest = (np.abs(s.t - due) < 1300) & ~tail & ((s.t < due - 8) | (s.t > due + 400))
        ratio.append(s.counts[:, tail].mean(axis=1) / s.counts[:, rest].mean(axis=1))
    ratio = np.concatenate(ratio)
    check(
        f"forerunner, {FORERUNNER} s before the flash: scores at most {max(score):.1f}, z of a single counter"
        f" at most {max(single):.1f}; tail: the mean counts of the 22 counters from 8 to 308 s after the"
        f" flash are {ratio.min():.3f} to {ratio.max():.3f} times those around",
        max(score) < 0.5 and round(max(single), 1) == 1.6 and np.abs(ratio - 1).max() < 0.04,
    )


def section_mimi(due, early):
    print("\nSection 4. The flash in MIMI")
    table = series("mimi_2004-12-17_to_2005-01-06.csv.gz")
    found = {sensor: scan(table, sensor, due) for sensor in RANK}
    flash_in_sensor("lemms", found["lemms"], (190, 31, 84, 0.2, -0.3, 2.5, 417391, 3.2))
    flash_in_sensor("chems", found["chems"], (366, 31, 49, -0.3, 0.0, 2.0, 408670, 2.4))
    flash_in_sensor("inca", found["inca"], (283, 12, 58, 0.0, 0.0, 3.5, 407250, 3.7))
    all_records(found, early)
    left_out(found)
    single_counters(found["lemms"])
    regular_pulse(found)
    forerunner_and_tail(found, due)
    return found


# ------------------------------------------------------------------ Section 5


def beam_sensor():
    """Counts of the ion beam sensor on the evening of the flare.

    A reading in the file is the count plus one (see added_constant). The smallest reading of this block, 2,
    stands for 0 or 1 count and is taken as 0 here. A step is raised if the readings of all three detectors
    are at least 3 above their usual value.
    """
    data = series("caps_beam_sensor_2004-12-27.csv.gz")
    readings = np.array([data[f"detector_{k}"] for k in (1, 2, 3)])
    counts = np.where(readings > readings.min(), readings - 1, 0)
    raised = (readings >= np.median(readings, axis=1, keepdims=True) + 3).all(axis=0)
    return SimpleNamespace(
        t=data["t"],
        voltage=data["voltage_step"],
        counts=counts,
        less_two=readings - 2,
        light=counts.sum(axis=0),
        raised=raised,
        first=np.flatnonzero(raised)[0],
    )


def added_constant(table):
    """Only if the count is the reading minus one do the quiet readings follow a Poisson law."""
    single, quiet = [r for r in table if r["sweeps_added"] == "1"], []
    for smallest in "12":
        blocks = [r for r in single if r["smallest"] == smallest]
        names = ["readings_smallest"] + [f"readings_plus_{k}" for k in (1, 2, 3)]
        quiet.append(np.array([sum(int(r[name]) for r in blocks) for name in names]))
    one, two = quiet
    mean = np.log(one.sum() / one[0])
    law = one[0] * mean ** np.arange(4) / [1, 1, 2, 6]
    check(
        f"beam sensor, quiet blocks with the smallest reading 1: {one[0]:,} readings of 1, {one[1]:,} of 2,"
        f" {one[2]} of 3, {one[3]} of 4; a Poisson law for the reading minus one, with a mean of {mean:.3f}"
        f" counts, gives {law[1]:,.0f}, {law[2]:.0f} and {law[3]:.0f}",
        (one.sum(), round(mean, 3)) == (9657360, 0.013) and (np.abs(one - law) < 3 * np.sqrt(law)).all(),
    )
    share, other = 1e6 * two[1] / two.sum(), 1e6 * one[2] / one.sum()
    check(
        f"quiet blocks with the smallest reading 2: {two[1]} of {two.sum():,} readings are a 3, {share:.0f}"
        f" in a million, against {other:.0f} in the other blocks, where a single count has"
        f" {1e6 * one[1] / one.sum():,.0f}; so a 3 is 2 counts and a 2 is 0 or 1 count",
        (two[1], two.sum(), round(share), round(other)) == (222, 2349315, 94, 87),
    )
    blocks = [r for r in table if r["sweeps_added"] == "16"]
    names = ["readings_smallest"] + [f"readings_plus_{k}" for k in (1, 2, 3)]
    added = np.array([sum(int(r[name]) for r in blocks) for name in names])
    total = added.sum() + sum(int(r[f"readings_plus_{k}"]) for r in blocks for k in (4, 5))
    law = total * np.exp(-16 * mean) * (16 * mean) ** np.arange(4) / [1, 1, 2, 6]
    ratio = added / law
    check(
        f"{len(blocks)} blocks with 16 sweeps added, smallest reading 16: 0 or 1 count in"
        f" {added[:2].sum():,} readings ({law[:2].sum():,.0f} by the same law), 2 in {added[2]:,}"
        f" ({law[2]:,.0f}), 3 in {added[3]} ({law[3]:.0f}), but 1 alone in {added[1]:,} ({law[1]:,.0f})",
        {r["smallest"] for r in blocks} == {"16"}
        and abs(added[:2].sum() / law[:2].sum() - 1) < 0.001
        and tuple(np.round(ratio[1:], 2)) == (1.9, 1.04, 1.12),
    )
    return mean


def decay(b, first, last, slowest=100, less_two=False):
    """Exponential fitted to the counts in some steps, numbered from the first raised one.

    Returns the decay time with its limits (ln L lower by 1/2) and the expected counts of all readings. The
    probability of a 0, which stands for 0 or 1 count, is (1 + m) exp(-m) for m expected counts. With
    less_two the count is instead taken as the reading minus two, and a 0 is a 0.
    """
    counts = (b.less_two if less_two else b.counts)[:, b.first + first : b.first + last]
    ms = 1000 * STEP * np.arange(last - first)
    share = counts.sum(axis=1) / counts.sum()
    tau, size = np.arange(slowest - 60, slowest, 0.25), np.arange(3, 120, 0.5)
    curve = np.exp(-ms / tau[:, None])
    expected = size[:, None, None, None] * share[:, None] * curve[:, None] + b.background
    none = 0 if less_two else np.log1p(expected)
    chance = np.where(counts > 0, counts * np.log(expected), none) - expected
    chance = chance.sum(axis=(2, 3))
    k, i = np.unravel_index(chance.argmax(), chance.shape)
    inside = tau[chance.max(axis=0) > chance.max() - 0.5]
    return tau[i], inside[0], inside[-1], expected[k, i]


def light_curve(b, due, early):
    run, late = np.flatnonzero(~b.raised[b.first :])[0], b.t[b.first] - due
    check(
        f"{run} consecutive steps are raised in all three detectors; the first begins {late:.2f} s after the"
        f" expected arrival by its time stamp, at {clock_time(b.t[b.first] + early)} UTC, against a limit of"
        f" {ALLOWED['caps']} s",
        (run, round(late, 2), clock_time(b.t[b.first] + early)) == (16, 1.02, "22:32:22.24")
        and late > ALLOWED["caps"],
    )
    flash, before, most = b.light[b.first : b.first + 64], b.counts[:, b.first - 1], b.counts.max()
    print("    counts per step of 7.8 ms in the three detectors, from the step before the first raised one:")
    print("     ", *b.light[b.first - 1 : b.first + 31].astype(int))
    ninety = np.searchsorted(np.cumsum(flash) / flash.sum(), 0.9) + 1
    check(
        f"{flash.sum():.0f} counts in 0.5 s, nine tenths of them within {1000 * STEP * ninety:.0f} ms; at"
        f" most {most:.0f} counts per detector and step, {1000 * most * DEAD_TIME:.0f} in 1000 lost to dead"
        " time",
        (flash.sum(), round(1000 * STEP * ninety), most, b.light[b.first + 64]) == (996, 141, 32, 0)
        and round(1000 * most * DEAD_TIME) == 4,
    )
    top = flash.argmax()
    check(
        f"{before.sum():.0f} counts in the step before, in one detector, {flash[0]:.0f} in the first raised"
        f" step; maximum of {flash.max():.0f} between {1000 * STEP * top:.0f} and"
        f" {1000 * STEP * (top + 1):.0f} ms after the start of the first raised step",
        (sorted(before), flash[0], flash.max(), top) == ([0, 0, 2], 58, 89, 5),
    )
    share = flash[:3] / flash.max()
    check(
        f"{share.min():.2f} to {share.max():.2f} of the maximum in the first three raised steps",
        (round(share.min(), 2), round(share.max(), 2)) == (0.53, 0.67),
    )
    y = b.counts[:, b.first + 6 : b.first + 30]
    tau, low, high, m = decay(b, 6, 30)
    seen = m - m * np.exp(-m)  # expected counts and their variance if single counts are not seen
    variance = seen + m**2 - seen**2
    chi2 = ((y - seen).sum(axis=0) ** 2 / variance.sum(axis=0)).sum()
    check(
        f"decay time {tau:.1f} ms ({low:.1f} to {high:.1f}) between {6000 * STEP:.0f} and"
        f" {30000 * STEP:.0f} ms; chi-square {chi2:.0f} for {y.shape[1] - 2} degrees of freedom",
        (tau, low, high, round(chi2)) == (61.5, 58, 65, 39),
    )
    others = [decay(b, first, last)[0] for first in (5, 6, 7, 8) for last in (22, 30, 64)]
    check(
        f"other ranges, which begin at {5000 * STEP:.0f} to {8000 * STEP:.0f} ms and end at"
        f" {22000 * STEP:.0f} to {64000 * STEP:.0f} ms: decay times of {min(others):.0f} to"
        f" {max(others):.0f} ms",
        (round(min(others)), round(max(others))) == (55, 64),
    )
    two = decay(b, 6, 30, less_two=True)[:3]
    check(
        f"if the count were the reading minus two, the decay time would be {two[0]:.0f} ms ({two[1]:.0f} to"
        f" {two[2]:.0f})",
        round(two[0]) == 53,
    )
    late = [decay(b, first, 48, slowest=70)[:3] for first in (21, 22)]
    check(
        f"from {21000 * STEP:.0f} or {22000 * STEP:.0f} ms to {48000 * STEP:.0f} ms the decay time is"
        f" {late[0][0]:.0f} ms ({late[0][1]:.0f} to {late[0][2]:.0f}) or {late[1][0]:.0f} ms"
        f" ({late[1][1]:.0f} to {late[1][2]:.0f}); at Geotail it was 66 ms in this part",
        [round(x[0]) for x in late] == [37, 30] and max(x[2] for x in late) < 50,
    )
    m = (m[:, :1] - b.background) * np.exp(-1000 * STEP * np.arange(24, 58) / tau) + b.background
    visible, seen = 1 - (1 + m) * np.exp(-m), np.count_nonzero(b.counts[:, b.first + 30 : b.first + 64])
    none = np.exp(np.log1p(-visible).sum())
    check(
        f"between {30000 * STEP:.0f} and {64000 * STEP:.0f} ms the exponential would leave"
        f" {visible.sum():.1f} readings with 2 counts or more; there are {seen} (chance {none:.3f})",
        (round(visible.sum(), 1), seen, round(none, 3)) == (5.6, 0, 0.002),
    )


def quiet_beam_sensor(b, due, table):
    away = np.abs(b.t - b.t[b.first])
    rest = away > 0.5
    same = (away > 1) & (away < 41) & np.isin(b.voltage, b.voltage[b.first : b.first + 24])
    check(
        f"the {rest.sum():,} other steps of the same {np.ptp(b.t):.0f} s: none raised,"
        f" {np.count_nonzero(b.light[rest])} with visible counts, at most {b.light[rest].max():.0f}; at the"
        f" voltages of the flash in 40 neighbouring sweeps ({same.sum()} steps) at most"
        f" {b.light[same].max():.0f}",
        (b.raised[rest].any(), np.count_nonzero(b.light[rest]), b.light[rest].max()) == (False, 9, 6)
        and (same.sum(), b.light[same].max()) == (960, 2),
    )
    table = [r for r in table if r["evening"] != "2004-12-27"]
    alike = [r for r in table if r["mode"] == "16"]
    changed = [r for a, r in zip(table, table[1:]) if a["evening"] == r["evening"]]

    def column(name, chosen):
        return np.array([int(r[name]) for r in chosen])

    steps = column("steps", alike).sum(), column("steps", table).sum()
    check(
        f"evenings of 25 and 28 December: none of {steps[0]:,} steps in the same mode raised, and never two"
        f" in a row among {steps[1]:,} steps in all modes",
        steps == (595680, 2843448)
        and (column("raised_steps", alike).sum(), column("raised_in_a_row", table).max()) == (0, 1),
    )
    four = np.convolve(b.light, np.ones(4), "valid").max()
    most = column("largest_sum_of_4_first_300_s", changed).max(), column("largest_sum_of_4", table).max()
    check(
        f"at most {most[0]} counts in four steps within 5 minutes after {len(changed)} changes of mode and"
        f" {most[1]} at any time; {four:.0f} in the flash, {due - b.t[0]:.0f} s after a change",
        (len(changed), *most, four, round(due - b.t[0])) == (34, 19, 28, 327, 177),
    )


def clock_of_caps(b, due):
    table = rows("caps_cycle_times_2004-12-27.csv")
    lag = [round(seconds(r["other_products_utc"]) - seconds(r["time_of_flight_utc"])) for r in table]
    late = b.t[b.first] - due - 1
    check(
        f"the time-of-flight product of CAPS starts its cycles 1 s earlier in {lag.count(1)} of {len(lag)}"
        f" cases and 2 s earlier in {lag.count(2)}; on such a clock the flash starts at {late:+.2f} s",
        (lag.count(1), lag.count(2), len(lag), round(late, 2)) == (40, 1, 41, 0.02),
    )
    start = seconds([r["time_of_flight_utc"] for r in table])
    before, after = due - start[start < due].max(), start[start > due].min() - due
    check(
        f"none of these cycles of {np.diff(start).min():.0f} s covers the flash: the last one before it began"
        f" {before:.0f} s earlier, the next one {after:.0f} s later",
        (round(np.diff(start).min()), round(before)) == (256, 370) and after > 0,
    )


def half_second_counts(b, due, early):
    data = series("lemms_half_second_2004-12-27.csv")
    t, counts = data["t"], np.array([data[k] for k in ("A0", "A1", "C1", "C5", "E4", "P2")])
    k = np.flatnonzero(t <= due)[-1]
    print("    LEMMS counters A0, A1, C1, C5, E4, P2 in steps of 0.47 s:")
    for name, y in zip(("before", "with the flash", "after"), counts[:, k - 1 : k + 2].T.astype(int)):
        print(f"      {name + ':':16s}", *y, "together", y.sum())
    check(
        "together these are the counts of Table 2",
        list(counts[:, k - 1 : k + 2].sum(axis=0)) == [4, 701, 44],
    )
    normal = counts[:, np.r_[k - 40 : k - 2, k + 5 : k + 43]].mean(axis=1)
    now, later = (counts[:, k] - normal).sum(), (counts[:, k + 1] - normal).sum()
    # the share of the light in the next step tells how long before its beginning the flash began
    flash = b.light[b.first : b.first + 64]
    begin = t[k + 1] - np.interp(now / (now + later), np.cumsum(flash) / flash.sum(), STEP * np.arange(1, 65))
    ends = [clock_time(x + early) for x in t[[k, k + 1]]]
    check(
        f"{now:.0f} extra counts from {ends[0]} to {ends[1]} UTC and {later:.0f} in the next step: the flash"
        f" starts at {clock_time(begin + early, 1)} UTC, {begin - due:+.1f} s from the expected arrival,"
        f" within the limit of {ALLOWED['lemms']} s",
        (round(now), *ends, round(later), clock_time(begin + early, 1), round(begin - due, 1))
        == (696, "22:32:20.81", "22:32:21.28", 39, "22:32:21.1", -0.1)
        and abs(begin - due) < ALLOWED["lemms"],
    )


def mass_spectrometer(due, early):
    data = series("inms_2004-12-26_to_2004-12-28.csv.gz")
    t, one, two = data["t"], data["detector_1"].astype(int), data["detector_2"].astype(int)
    hour = (t >= 22 * 3600) & (t < 23 * 3600)
    high = (one >= 6) & (two >= 5)
    hits = np.flatnonzero(high & hour)
    k = hits[0]
    print(
        "    counts of the mass spectrometer in its two detectors:",
        *one[k - 1 : k + 6],
        "and",
        *two[k - 1 : k + 6],
    )
    both = (one + two)[k - 1 : k + 6]
    check(
        f"mass spectrometer: {both[1:6].sum()} counts in the five steps of the flash, {both[0]} in the step"
        f" before and {both[6]} in the next",
        (both[0], both[1:6].sum(), both[6]) == (0, 179, 1),
    )
    check(
        f"{len(hits)} consecutive steps with at least 6 and 5 counts, none among {(~hour).sum():,} steps in"
        f" eight other hours, where the highest counts are {one[~hour].max()} and {two[~hour].max()}",
        (len(hits), np.ptp(hits), high[~hour].sum(), (~hour).sum()) == (4, 3, 0, 56440)
        and (one[~hour].max(), two[~hour].max()) == (5, 4),
    )
    late = t[k] - due
    rest = [(late - x) % SCAN for x in (early, 0)]  # the clock file behind these times is not known
    check(
        f"stamped {late:.1f} s after the expected arrival, that is {late // SCAN:.0f} scans of {SCAN:.3f} s"
        f" and {rest[0]:.2f} to {rest[1]:.2f} s, more than the limit of {ALLOWED['inms']} s",
        (round(late, 1), late // SCAN, round(SCAN, 3)) == (14.7, 6, 2.314)
        and (round(rest[0], 2), round(rest[1], 2)) == (0.81, 0.86)
        and rest[0] > ALLOWED["inms"],
    )


def dust_detector(due):
    table = rows("cda_2004-12-26_to_2004-12-28.csv")
    events = [r["utc"][8:10] for r in table if r["entry"] == "event"]
    states = [r for r in table if r["entry"] != "event"]
    last = [r for r in states if seconds(r["utc"]) < due][-1]
    end = next(r["utc"][11:] for r in states if seconds(r["utc"]) > due)
    check(
        f"the dust detector lists {events.count('26')} event on 26 December, {events.count('27')} on the 27th"
        f" and {events.count('28')} on the 28th; it was {last['entry']} until {end} UTC",
        ([events.count(d) for d in ("26", "27", "28")], last["entry"], end)
        == ([1, 0, 35], "listening", "22:37:10"),
    )


# ------------------------------------------------------------------ Section 6


def fast_particles(lemms):
    print("\nSection 6. Other explanations")
    buried, share = lemms.counts[lemms.names.index("lemms_D3")], np.full(len(lemms.t), np.nan)
    for i in equal_records(lemms, after_gaps=True):
        usual = level(lemms.front[i])
        more, deep = lemms.front[i] - usual, buried[i] - level(buried[i])
        burst = (more >= 50) & (more >= 10 * np.sqrt(np.maximum(usual, 1)))
        share[i[burst]] = deep[burst] / (more[burst] + deep[burst])
    flash, bursts = share[lemms.hit], np.delete(share, lemms.hit)
    bursts = bursts[np.isfinite(bursts)]
    check(
        f"the buried detector D3 has a share of {flash:.2f} in the extra counts of the flash; in"
        f" {len(bursts)} particle bursts the median share is {np.median(bursts):.2f} and the highest"
        f" {bursts.max():.2f}",
        (round(flash, 2), len(bursts), round(np.median(bursts), 2), round(bursts.max(), 2))
        == (0.91, 5230, 0.02, 0.7),
    )
    top, second = np.argsort(np.where(np.isfinite(share), share, -np.inf))[-2:-4:-1]
    stamp = file_time(lemms.t[top])
    front, back = np.median(lemms.front[lemms.today]), np.median(buried[lemms.today])
    steady = back / (front + back)
    check(
        f"the share of {share[top]:.2f} belongs to the record at {stamp} UTC, the first after a gap; the next"
        f" highest is {share[second]:.2f}; the usual counts of the day, {front:.0f} and {back:.0f}, give"
        f" {steady:.2f}",
        (round(share[top], 2), stamp, bool(lemms.tested[top])) == (0.7, "2004-12-21T08:42:57", False)
        and (round(share[second], 2), round(steady, 2)) == (0.54, 0.79),
    )


def state_of_spacecraft(lemms, inca, due):
    change = np.flatnonzero(np.diff(10 * np.round(lemms.length / 0.25) + lemms.staring)) + 1
    since, until = lemms.t[change[change <= lemms.hit][-1]], lemms.t[change[change > lemms.hit][0]]
    check(
        f"record length and platform state of MIMI unchanged from {(due - since) / 3600:.0f} h before to"
        f" {(until - due) / 60:.0f} min after the flash",
        (round((due - since) / 3600), round((until - due) / 60)) == (68, 68),
    )
    angles = series("attitude_2004-12-27.csv")
    t = angles.pop("t")
    drift, ends = max(np.ptp(x) for x in angles.values()), [clock_time(x, 0)[:5] for x in t[[0, -1]]]
    check(
        f"attitude of the spacecraft constant within {drift:.2f} degrees from {ends[0]} to {ends[1]} UTC",
        (round(drift, 2), ends) == (0.01, ["19:59", "22:59"]),
    )
    top = []
    for begin, end in (("25T01:55", "25T02:05"), ("28T00:20", "28T01:10")):
        near = (lemms.t >= seconds(f"2004-12-{begin}")) & (lemms.t < seconds(f"2004-12-{end}"))
        top.append(lemms.score[near].max())
    check(
        f"highest score of LEMMS around the release of the Huygens probe {top[0]:.1f} (25 December, 01:55 to"
        f" 02:05 UTC) and around the engine burn {top[1]:.1f} (28 December, 00:20 to 01:10 UTC)",
        [round(x, 1) for x in top] == [1.3, 2.7],
    )
    k = np.flatnonzero(inca.t <= seconds("2004-12-25T02:00"))[-1]
    release, usual = inca.counts[:, k], np.median(inca.counts[:, k - 40 : k - 2], axis=1)
    single = lemms.z[:, np.flatnonzero(lemms.t <= seconds("2004-12-25T02:00"))[-1]].max()
    check(
        "INCA, with its plates off, in the record of the release of the probe: "
        + ", ".join(f"{x:.0f}" for x in release)
        + " counts, usually "
        + ", ".join(f"{x:.0f}" for x in usual)
        + f"; no counter of LEMMS has a z above {single:.1f} in this record",
        list(release) == [6656, 1, 4224, 496, 2752]
        and list(usual[1:]) == [0, 0, 0, 0]
        and round(single, 1) == 1.5,
    )


def solar_flare(place, due):
    sun, earth = place("sun", due), place("earth", seconds(GEOTAIL_ONSET))
    passed = due - (np.linalg.norm(place("cassini", due) - sun) - np.linalg.norm(earth - sun)) / LIGHT
    goes = series("goes12_xray_2004-12-27.csv")
    # NOAA asks to divide the long band of these files by 0.7 to get the true flux
    flux, away = 1e7 * goes["long_band_w_m2"] / 0.7, np.abs(goes["t"] - passed)
    now, most = flux[away.argmin()], flux[away < 600].max()
    check(
        f"light of the Sun reaching Cassini with the flash passed the Earth at {clock_time(passed, 0)} UTC;"
        f" GOES-12 then measured {now:.1f} x 10^-7 W/m^2, and at most {most:.1f} x 10^-7 W/m^2 within 10"
        " minutes",
        (clock_time(passed, 0), round(now, 1), round(most, 1)) == ("21:25:15", 2.6, 4.5),
    )


# ------------------------------------------------------------------ Figure


def figure(found, b, due):
    import logging
    import matplotlib

    matplotlib.use("Agg")
    logging.getLogger("fontTools").setLevel(logging.ERROR)
    import matplotlib.pyplot as plt

    ink, warm, grey = "#173757", "#c8501e", "#6b6b6b"
    plt.rcParams.update(
        {"font.family": "cmr10", "mathtext.fontset": "cm", "axes.formatter.use_mathtext": True}
    )
    plt.rcParams.update({"font.size": 9.5, "axes.linewidth": 0.6, "pdf.fonttype": 42})
    plt.rcParams.update({"xtick.major.width": 0.6, "ytick.major.width": 0.6})
    fig = plt.figure(figsize=(6.26, 3.5))
    grid = fig.add_gridspec(2, 2, left=0.085, right=0.98, bottom=0.122, top=0.935, hspace=0.62, wspace=0.27)
    day, seconds_, curve = (fig.add_subplot(grid[k]) for k in ((0, 0), (0, 1), (1, slice(None))))

    s = found["lemms"]
    k = np.flatnonzero(s.today & s.tested)
    day.plot(s.t[k] / 3600, s.score[k], ".", ms=1.6, mew=0, color=ink)
    day.plot(s.t[s.hit] / 3600, s.score[s.hit], "o", ms=4.5, mew=0, color=warm)
    day.set(xlim=(0, 24), ylim=(-8, 205), xticks=range(0, 25, 6), xlabel="hour of 27 December 2004 (UTC)")
    day.set(ylabel="score $S$ of the record")
    day.set_title("(a) LEMMS, whole day", loc="left", fontsize=9.5)

    for s in found.values():
        w = np.arange(s.hit - 9, s.hit + 10)
        for y, usual in zip(s.counts, s.usual[:, s.hit]):
            seconds_.stairs(y[w[:-1]] / usual, s.t[w] - due, baseline=None, color=ink, lw=0.7, alpha=0.6)
    seconds_.axvline(0, color=warm, lw=1, zorder=0)
    seconds_.set(xlim=(-30, 30), yscale="log", ylim=(0.4, 130), yticks=[1, 10, 100], yticklabels=[1, 10, 100])
    seconds_.set(xlabel="time after the expected arrival (s)", ylabel="counts / usual counts")
    seconds_.set_title("(b) The 22 tested counters of MIMI", loc="left", fontsize=9.5)

    k = np.arange(b.first - 6, b.first + 42)
    ms, y = 1000 * STEP * np.arange(-6, 43), b.light[k]
    curve.stairs(y, ms, color=ink, lw=1)
    curve.errorbar(ms[:-1] + 500 * STEP, y, np.sqrt(y), fmt="none", ecolor=grey, elinewidth=0.6)
    curve.plot(1000 * STEP * np.arange(6.5, 30), decay(b, 6, 30)[3].sum(axis=0), color=warm, lw=1.2)
    curve.set(xlim=(-45, 325), ylim=(0, 100), xlabel="time after the start of the first raised step (ms)")
    curve.set(ylabel="counts per 7.8 ms")
    curve.set_title("(c) Ion beam sensor", loc="left", fontsize=9.5)
    for axes in (day, seconds_, curve):
        axes.spines[["top", "right"]].set_visible(False)
    (HERE / "figures").mkdir(exist_ok=True)
    empty = {"CreationDate": None, "Creator": None, "Producer": None}
    fig.savefig(HERE / "figures" / "flash.pdf", metadata=empty)
    print("\nfigures/flash.pdf written")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--figures", action="store_true", help="redraw the figure")
    arguments = parser.parse_args()
    place = places()
    due, early = expected_arrival(place), clock_shift()
    in_files = due - early  # the expected arrival on the clock of the files
    found, beam = section_mimi(in_files, early), beam_sensor()
    evenings = rows("caps_beam_sensor_three_evenings.csv")
    print("\nSection 5. Light curve and clocks")
    beam.background = added_constant(evenings)
    light_curve(beam, in_files, early)
    quiet_beam_sensor(beam, in_files, evenings)
    clock_of_caps(beam, in_files)
    half_second_counts(beam, in_files, early)
    mass_spectrometer(in_files, early)
    dust_detector(due)
    fast_particles(found["lemms"])
    state_of_spacecraft(found["lemms"], found["inca"], in_files)
    solar_flare(place, due)
    if arguments.figures:
        figure(found, beam, in_files)
    failed = results.count(False)
    print(f"\n{len(results) - failed} of {len(results)} checks passed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
