# Separate replication of a region selected in the scan

The three initial records at $m=0.9995$, $h=0.5$, $\rho=1.3$ and $\tau_f=5$ (seeds 811100–811102) suggested a width-stable region. The seven consecutive cutoffs $z=2.70,2.75,2.80,2.85,2.90,2.95,3.00$ met both marginal criteria on each of the three records at each of $b=0.90,0.95,1.00,1.05,1.10$. These observations motivated a separate replication. The initial records are excluded from the replication counts.

The main check uses five 60-million-step records at $h=0.5$ with seeds 882000–882004. The same check at $h=0.4$ (882100–882104) and $h=0.6$ (882200–882204) tests drive sensitivity. For a given record and cutoff, require the two fitted exponents to stay within $[1.35,1.65]$ and $[1.80,2.20]$ at **all five widths**, both for $S\ge3,D\ge2$ and for $S=3$–$50,D=2$–$30$. Report how many seeds meet this joint condition per cutoff, and how many meet it at all seven cutoffs. Each seed is one record. Changing thresholds or widths on that record does not add independent replicates. Also report the calibrated and historical screens separately. The extra cutoffs, widths and phase checks from the common scan driver are retained for transparency but do not enter this joint condition.

See [the validation driver](confirm.cpp), [per-seed checks](data/validation_seeds.csv) and [per-cutoff summaries](data/validation_summary.csv). This is an exploratory choice of region followed by a separate seed check, with no adjustment for parameter search and no claim of continuous coverage between grid points.

## Outcome

For each of the first six cutoffs the joint counts over the five widths were 5/5 at each of the three drives. At $z=3.00$ they were 5/5, 5/5 and 4/5 at $h=0.4,0.5,0.6$. Thus [14 of 15 records](data/validation_joint.csv) met the joint criterion over the entire set. The [only miss](data/validation_misses.csv) had a lower-cutoff duration estimate 2.202192 at $h=0.6,z=3.00,b=1.10$. See §4.5 for the distinction from the two KS screens.
