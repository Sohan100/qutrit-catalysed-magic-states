
### Screening

`code/screen_all.sh` rebuilds each variant on top of the final knobs and runs 6,000 attempts with seed 101
(`logs/screen_all.log`). The table gives the catalyst-level yield per attempt, the fraction of attempts that pass the
post-selected detectors, the catalyst rule and $\lambda$, before any outer decoding. The fault-distance column is the
number of faults of the half-cancelled class, as follows:

| variant | half-cancelled class | SD6 $5\times10^{-4}$ | SD6 $10^{-3}$ | SI1000 $5\times10^{-4}$ | SI1000 $10^{-3}$ |
|---|---|---|---|---|---|
| set-2a cadence, doubled check after every second layer, copies reused from six pools | 5 | | 0.011 | | |
| one doubled check per gate, no Z cycle before the readout | 1, fails single faults | | 0.335 | | |
| one doubled check per gate, Z cycle before the readout | 2 | 0.526 | 0.280 | 0.403 | 0.155 |
| doubled check after every second layer, three controls, no outer round inside the gates | 5 | 0.254 | 0.063 | | |
| check after every layer, three controls, no outer round inside the gates | 6 | 0.146 | 0.024 | | |
| the same with four controls | 6 | 0.197 | 0.035 | | |
| the same with seven controls | 6 | 0.234 | 0.047 | | |
| the same with outer rounds after layers 2 and 4 | 6 | 0.143 | 0.024 | | |
| check after every layer, outer round after layer 3, three controls | 6 | | | 0.120 | 0.011 |
| the same with four controls | 6 | | | 0.111 | 0.012 |
| the same with seven controls | 6 | | | 0.070 | 0.005 |
| final design | 6 | 0.176 | 0.032 | 0.120 | 0.011 |

The outer round after the third layer costs about a quarter of the SD6 yield, and in a 12,000-attempt decoding check
it cut the loosest-cut failure rate from $1.9\times10^{-3}$ to $1.2\times10^{-3}$ at $5\times10^{-4}$ and from
$1.5\times10^{-2}$ to below $2.5\times10^{-3}$ at $10^{-3}$, so we kept it.
