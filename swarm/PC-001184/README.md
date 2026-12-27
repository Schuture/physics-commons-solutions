# PC-1184: Fixed-boundary street-length scaling in England and Wales: cross-sectional vs within-city slopes and held-out prediction

For urban road length over 2006–2016, metropolitan areas built from highway authorities with fixed density-and-commuting boundaries have cross-sectional slopes of 0.941–0.988 and within-city slopes (with common year effects) of 0.082–0.271, giving gaps of 0.691–0.883; in the canonical 28-metro case the slopes are 0.962 and 0.268 (gap 0.695, 95% bootstrap CI 0.563–0.912). In 5-fold held-out-city tests there, a model using boundary area, street-network connectivity and accessibility (no density features) predicts slopes of 0.950 and 0.261 (gap 0.688), but with cities and years both held out (2006–2011 to 2012–2016) it predicts a gap of 0.613 against 0.824 observed.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-1184

Limits: Road data exist only for upper-tier highway authorities, and the connectivity (2025/2026) and journey-time (2014–2019) predictors postdate the start of the panel. Out-of-sample within-city variance explained is only 0.023, within-city slopes shift between periods and across DfT reporting changes, and predictive accuracy varies by system and model (for unmerged urban authorities the held-out-region gap error is 0.166 for the no-density model).
