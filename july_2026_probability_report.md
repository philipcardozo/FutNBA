# July 2026 global-temperature probability model

## Result

As of the supplied July 11 data cutoff, my best estimate that NOAA's current
series prints **at least 1.19°C** for July 2026 is **2.4%**.

- Ensemble-only estimate: **3.3%**.
- Hierarchical estimate using ENS plus the cooler HRES/GFS evidence: **2.4%**.
- Sensitivity across reasonable structural assumptions: approximately **1–4%**
  (the mechanical grid is roughly 0.6–3.3%).
- Practical rounded conclusion: **about 2–3%, with low confidence in the second
  decimal place**.

This is an estimated probability, not a knowable "true probability." Its main
uncertainty is model calibration, not Monte Carlo noise.

## Inputs and verified arithmetic

The current-series event is modeled as a latent NOAA anomaly of at least
1.185°C, which rounds to 1.19°C. Using the supplied July regression,

\[
\text{NOAA}=0.566+0.892\,\text{ERA5},
\]

the ERA5 threshold is

\[
\frac{1.185-0.566}{0.892}=0.69395.
\]

With 7.132 anomaly-degree-days observed across the first 11 days, the remaining
20 days must average

\[
\frac{31(0.69395)-7.132}{20}=0.71902.
\]

This does **not** require every remaining day to exceed the previous daily high.
It requires only that their average reach 0.71902°C. The supplied model's
0.717°C figure is also an arithmetic error.

## Model structure

1. **Ensemble distribution.** The raw 51 values were unavailable, so I use two
   equally weighted reconstructions from the reported anchors: coolest 0.510,
   median 0.586, p95 0.633, and hottest 0.691. One is monotone piecewise-linear;
   the other is a normal 50-member bulk plus the reported hottest outlier. This
   avoids pretending the four supplied percentiles uniquely determine all 51
   members.

2. **Regression uncertainty.** The first-26-days completion error (0.024°C ERA5)
   and ERA5-to-NOAA error (0.036°C NOAA) are simulated separately. Student-t
   innovations with 34 degrees of freedom replace the original Gaussian-tail
   assumption because both residual estimates came from only 36 Julys.

3. **HRES/GFS evidence.** Their shared 0.09°C cooler path is not treated as two
   independent confirmations and is not converted into an arbitrary haircut.
   The default Bayesian layer treats the two deterministic paths as moderately
   correlated (0.50) and noisier than the ensemble center. It updates the ENS
   center downward by about 0.017°C ERA5, not the full 0.09°C.

4. **Sensitivity.** The ensemble-center structural uncertainty, deterministic
   path noise and HRES/GFS correlation are varied over a grid. This changes the
   answer more than changing Gaussian errors to Student-t errors.

## Threshold-version issue

NOAA's August 2024 report printed July 2024 at **1.21°C above the 20th-century
average**. NOAA now identifies **NOAAGlobalTemp v6.1.0** as the current version;
it changed the SST reconstruction to ERSST v6 and changed the anomaly reference
period to 1991–2020. Therefore, the exact event must specify the dataset version
and resolution source.

If the relevant printed threshold were 1.21°C rather than 1.19°C, the same
hierarchical model gives only **about 1.1%**.

## Comparison with the supplied model

The supplied model's final **2%** happens to be close to my **2.4%** estimate,
but two parts of its reasoning should not be retained:

- "Twenty consecutive days hotter than the month's hottest day" is false.
- The required remaining average is 0.719°C, not 0.717°C.
- The 50/35/15 multi-model haircut is subjective and gives deterministic runs
  too much apparent independence.

The defensible conclusion is not "exactly 2%." It is **single digits, most
likely around 2–3%, with a reasonable sensitivity range near 1–4%**.

## Sources

- NOAA current dataset and version notes:
  https://www.ncei.noaa.gov/products/land-based-station/noaa-global-temp
- NOAA July 2024 report:
  https://www.ncei.noaa.gov/access/monitoring/monthly-report/global/202407
- NOAA Climate at a Glance:
  https://www.ncei.noaa.gov/access/monitoring/climate-at-a-glance/global/time-series
- Copernicus Climate Pulse:
  https://pulse.climate.copernicus.eu/
- Climate Reanalyzer ERA5 daily methodology and lag:
  https://climatereanalyzer.org/clim/t2_daily/
- ECMWF ensemble forecast documentation:
  https://www.ecmwf.int/en/forecasts/documentation-and-support
- ERA5 monthly data description and processing:
  https://ourworldindata.org/grapher/average-monthly-surface-temperature

## Reproduction

Run:

```bash
python3 july_2026_probability_model.py
```

The script prints all assumptions, central results, predictive quantiles and the
sensitivity grid as JSON. A future update should replace the reconstructed
member arrays with the raw 51 member means and replace the structural priors
with out-of-sample July hindcast scores.
