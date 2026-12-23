# cycle_coding/ - D25: a code in the sequence of solar cycles (shelved)

As of 2026-12-22.

D25 was shelved before any registration was drafted. Only a power calculation by simulation was made. Nothing was sealed and no solar data was scored.

It was the third of four studies drawn from a note on the solar magnetic field as a technosignature channel (2026-12-21). The others are D23 ([../pmode_shifts/README.md](../pmode_shifts/README.md)), D24 ([../meanfield/README.md](../meanfield/README.md)) and D26 ([../neighbours/README.md](../neighbours/README.md)).

## Question

Could a code in the sequence of solar cycles, in their lengths and timing, be detected with the cycles that exist? Three patterns were simulated, each in its strongest form that still gives the observed scatter of cycle lengths (standard deviation 1.2 years):

- **Clock:** cycle minima on a strict 11-year clock with independent jitter.
- **Levels:** two cycle lengths in random order.
- **Repeat:** a fixed sequence of 2 to 8 lengths, repeated.

The natural case was a random walk of phase: independent cycle lengths of 11.0 ± 1.2 years. Two samples were simulated: the 24 sunspot cycles (minima timed to 0.3 years), and 96 cycles made of 72 from annual carbon-14 (timed to 1.0 year) followed by the 24. Each of the three tests was held at 0.33%, 1% for the family.

## Power

The table gives the share of simulated patterns detected, for the strongest form of each pattern and for one weaker form.

| Pattern | 24 cycles | 96 cycles |
| --- | --- | --- |
| Clock, pure | 57% | 100% |
| Clock with a quarter of the variance a random walk | 12% | 37% |
| Two levels, no scatter within a level | 72% | 5% |
| Repeated sequence, all variance in the sequence | 93 to 100% | 82 to 97% |
| Repeated sequence, half the variance in the sequence | 4 to 33% | 12 to 33% |

All figures are in `POWER_1.txt`.

## Why it was shelved

The shelve rule written in the script before the first run was not triggered: with 96 cycles a pure clock and a strictly repeated sequence both exceed 80% power. The study was shelved on the PI's instruction for other reasons.

- **Only the strongest forms are detectable.** Power falls quickly once part of the variance is unpatterned, and two-level coding is not detectable with 96 cycles at all.
- **The 96-cycle sample was not in hand.** The carbon-14 cycle table could not be obtained on the day.
- **Cycle counting is uncertain.** In grand minima the number of cycles in the carbon-14 record is itself disputed, and the clock test depends on the count.
- **Not blind.** Whether the solar cycle keeps a clock has been argued on these same records, so the outcome of that test is not unknown in advance.
- **24 cycles are too few.** With the sunspot cycles alone only strict repetition would be testable.

## Files

    d25_power.py   the simulation, with the shelve rule in its header
    POWER_1.txt    its output
    SHELVED.txt    the shelving note of 2026-12-22

No data is included or was analysed.
